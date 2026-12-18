//! Pure-Rust VCF / BCF variant readers, writers, header helpers, and indexed query layer.
//!
//! Built on top of `noodles-vcf`, `noodles-bcf`, `noodles-bgzf`, `noodles-tabix`, and
//! `noodles-csi`, with format sniffing, `pysam`-compatible mode parsing, header mutation,
//! record coordinate/INFO/FORMAT helpers, and `Send`-safe stream abstractions suitable for
//! PyO3 `#[pymodule(gil_used = false)]`.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use noodles::bgzf;
use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::csi::{self, BinningIndex};
use noodles::tabix;
use noodles::vcf::header::StringMaps;
use noodles::vcf::header::record::value::map::format::{
    Number as FormatNumber, Type as FormatType,
};
use noodles::vcf::header::record::value::map::info::{Number as InfoNumber, Type as InfoType};
use noodles::vcf::variant::io::Write as VariantWrite;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record_buf::samples::Keys as SampleKeys;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use noodles::vcf::variant::record_buf::samples::sample::value::genotype::{Allele, Genotype};
use noodles::vcf::variant::record_buf::{
    AlternateBases, Filters, Ids, Info, RecordBuf, Samples, info::field::Value as InfoValue,
    info::field::value::Array as InfoArray,
};
use noodles::{bcf, vcf};

use crate::io_bridge::{SNIFF_BYTES, SeekableInput, bgzf_check_header};

/// BCF magic prefix (`BCF\x02`).
const BCF_MAGIC: &[u8; 3] = b"BCF";

/// Variant stream container format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VariantFormat {
    /// Uncompressed plain-text VCF.
    Vcf,
    /// BGZF-compressed VCF (`.vcf.gz`).
    VcfGz,
    /// BGZF-compressed BCF (`.bcf`).
    Bcf,
    /// Uncompressed BCF (`wbu` / `rbu`).
    BcfUncompressed,
}

impl VariantFormat {
    pub fn is_vcf(self) -> bool {
        matches!(self, Self::Vcf | Self::VcfGz)
    }

    pub fn is_bcf(self) -> bool {
        matches!(self, Self::Bcf | Self::BcfUncompressed)
    }

    pub fn is_bgzf(self) -> bool {
        matches!(self, Self::VcfGz | Self::Bcf)
    }

    pub fn format_name(self) -> &'static str {
        if self.is_bcf() { "BCF" } else { "VCF" }
    }

    pub fn compression_name(self) -> &'static str {
        if self.is_bgzf() { "BGZF" } else { "NONE" }
    }

    pub fn version(self, file_format: vcf::header::FileFormat) -> (u32, u32) {
        if self.is_bcf() {
            (2, 2)
        } else {
            (file_format.major(), file_format.minor())
        }
    }

    pub fn description(self, file_format: vcf::header::FileFormat) -> String {
        match self {
            Self::Vcf => format!(
                "VCF version {}.{} variant calling text",
                file_format.major(),
                file_format.minor()
            ),
            Self::VcfGz => format!(
                "VCF version {}.{} BGZF-compressed variant calling data",
                file_format.major(),
                file_format.minor()
            ),
            Self::Bcf => "BCF version 2.2 compressed variant calling data".to_owned(),
            Self::BcfUncompressed => "BCF version 2.2 uncompressed variant calling data".to_owned(),
        }
    }
}

/// Parsed `VariantFile` open mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VariantOpenMode {
    pub is_write: bool,
    /// Explicit format when writing (or when user requests `rb`/`rbu`), `None` for auto-detect read.
    pub format: Option<VariantFormat>,
    /// Optional explicit BGZF compression level `0..=9`.
    pub compression_level: Option<u8>,
}

/// Parse a `pysam.VariantFile` mode string (`r`, `rb`, `rbu`, `w`, `wz`, `wb`, `wbu`, `wb0`..`wb9`, `wz0`..`wz9`).
pub fn parse_mode(mode: &str) -> io::Result<VariantOpenMode> {
    if mode.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "mode string must not be empty",
        ));
    }
    let bytes = mode.as_bytes();
    let is_write = match bytes[0] {
        b'r' => false,
        b'w' => true,
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid VariantFile mode {mode:?}"),
            ));
        }
    };
    let rest = &bytes[1..];
    if !is_write {
        // Read modes: "r", "rt", "rb", "rbu", "r0".."r9" (trailing flags accepted like pysam).
        return Ok(VariantOpenMode {
            is_write: false,
            format: match rest {
                b"bu" => Some(VariantFormat::BcfUncompressed),
                b"b" => None, // auto-detect VCF/VCF.gz/BCF just like htslib
                _ => None,
            },
            compression_level: None,
        });
    }

    let mut fmt = VariantFormat::Vcf;
    let mut level: Option<u8> = None;
    let mut i = 0;
    while i < rest.len() {
        match rest[i] {
            b'b' => fmt = VariantFormat::Bcf,
            b'z' => fmt = VariantFormat::VcfGz,
            b't' | b'v' => fmt = VariantFormat::Vcf,
            b'u' => {
                if fmt == VariantFormat::Bcf {
                    fmt = VariantFormat::BcfUncompressed;
                } else {
                    level = Some(0);
                }
            }
            c @ b'0'..=b'9' => {
                let d = c - b'0';
                level = Some(d);
                if d == 0 && fmt == VariantFormat::Bcf {
                    fmt = VariantFormat::BcfUncompressed;
                }
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid mode character {:?} in {mode:?}", other as char),
                ));
            }
        }
        i += 1;
    }

    Ok(VariantOpenMode {
        is_write: true,
        format: Some(fmt),
        compression_level: level,
    })
}

/// Detect variant format from leading uncompressed or BGZF-compressed bytes.
pub fn sniff_variant_format(head: &[u8]) -> VariantFormat {
    if head.len() >= 4 && &head[..3] == BCF_MAGIC && head[3] == 2 {
        return VariantFormat::BcfUncompressed;
    }
    if bgzf_check_header(head) == Some(true) {
        let mut r = bgzf::io::Reader::new(Cursor::new(head));
        let mut peek = [0u8; 4];
        let mut got = 0;
        while got < 4 {
            match r.read(&mut peek[got..]) {
                Ok(0) => break,
                Ok(n) => got += n,
                Err(_) => break,
            }
        }
        if got >= 4 && &peek[..3] == BCF_MAGIC && peek[3] == 2 {
            return VariantFormat::Bcf;
        }
        return VariantFormat::VcfGz;
    }
    VariantFormat::Vcf
}

/// Sniff variant format from a seekable reader and rewind back to its original offset.
pub fn sniff_variant_reader<R: Read + Seek>(r: &mut R) -> io::Result<VariantFormat> {
    let origin = r.stream_position()?;
    let mut head = [0u8; SNIFF_BYTES];
    let mut filled = 0usize;
    while filled < head.len() {
        match r.read(&mut head[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    let slice = &head[..filled];
    let fmt = if slice.len() >= 4 && &slice[..3] == BCF_MAGIC && slice[3] == 2 {
        VariantFormat::BcfUncompressed
    } else if bgzf_check_header(slice) == Some(true) {
        r.seek(SeekFrom::Start(origin))?;
        let mut bgzf_r = bgzf::io::Reader::new(&mut *r);
        let mut peek = [0u8; 4];
        let mut got = 0usize;
        while got < 4 {
            match bgzf_r.read(&mut peek[got..]) {
                Ok(0) => break,
                Ok(n) => got += n,
                Err(_) => break,
            }
        }
        if got >= 4 && &peek[..3] == BCF_MAGIC && peek[3] == 2 {
            VariantFormat::Bcf
        } else {
            VariantFormat::VcfGz
        }
    } else {
        VariantFormat::Vcf
    };
    r.seek(SeekFrom::Start(origin))?;
    Ok(fmt)
}

// ---------------------------------------------------------------------------
// Header helpers
// ---------------------------------------------------------------------------

/// Ensure `header.string_maps` is synchronized with contigs, INFO, FILTER, and FORMAT maps.
pub fn sync_string_maps(header: &mut vcf::Header) -> io::Result<()> {
    let maps = StringMaps::try_from(&*header)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    *header.string_maps_mut() = maps;
    Ok(())
}

/// Create a minimal valid VCFv4.2 header.
pub fn default_header() -> vcf::Header {
    let mut h = vcf::Header::default();
    let _ = sync_string_maps(&mut h);
    h
}

/// Parse VCF header text into a `noodles::vcf::Header` with synchronized `StringMaps`.
pub fn parse_header_str(text: &str) -> io::Result<vcf::Header> {
    let mut buf = String::with_capacity(text.len() + 64);
    let trimmed = text.trim_start_matches(['\r', '\n']);
    let has_fileformat = trimmed.lines().any(|l| l.starts_with("##fileformat="));
    if !has_fileformat {
        buf.push_str("##fileformat=VCFv4.2\n");
    }
    let mut has_chrom = false;
    for line in trimmed.lines() {
        let l = line.strip_suffix('\r').unwrap_or(line);
        if l.is_empty() {
            continue;
        }
        if l.starts_with("#CHROM\t") || l == "#CHROM" {
            has_chrom = true;
        }
        buf.push_str(l);
        buf.push('\n');
    }
    if !has_chrom {
        buf.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    }

    let mut reader = vcf::io::Reader::new(Cursor::new(buf.as_bytes()));
    let mut header = reader.read_header()?;
    sync_string_maps(&mut header)?;
    Ok(header)
}

/// Serialize a `noodles::vcf::Header` into complete VCF header text (ending with `\n`).
pub fn format_header(header: &vcf::Header) -> io::Result<String> {
    let mut out = Vec::new();
    {
        let mut writer = vcf::io::Writer::new(&mut out);
        writer.write_header(header)?;
    }
    String::from_utf8(out).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// Return all `##...` meta lines of a VCF header.
pub fn header_meta_lines(header: &vcf::Header) -> io::Result<Vec<String>> {
    let text = format_header(header)?;
    Ok(text
        .lines()
        .filter(|l| l.starts_with("##"))
        .map(ToOwned::to_owned)
        .collect())
}

/// Parse a VCF header `FORMAT` `Number` token, including VCF 4.4/4.5 `P`, `LA`, `LR`, `LG`, `M`.
pub fn parse_format_number(s: &str) -> io::Result<FormatNumber> {
    match s {
        "A" => Ok(FormatNumber::AlternateBases),
        "R" => Ok(FormatNumber::ReferenceAlternateBases),
        "G" => Ok(FormatNumber::Samples),
        "LA" => Ok(FormatNumber::LocalAlternateBases),
        "LR" => Ok(FormatNumber::LocalReferenceAlternateBases),
        "LG" => Ok(FormatNumber::LocalSamples),
        "P" => Ok(FormatNumber::Ploidy),
        "M" => Ok(FormatNumber::BaseModifications),
        "." => Ok(FormatNumber::Unknown),
        other => other
            .parse::<usize>()
            .map(FormatNumber::Count)
            .map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid FORMAT Number {other:?}: {e}"),
                )
            }),
    }
}

/// Parse a VCF header `FORMAT` `Type` token.
pub fn parse_format_type(s: &str) -> io::Result<FormatType> {
    match s {
        "Integer" => Ok(FormatType::Integer),
        "Float" => Ok(FormatType::Float),
        "Character" => Ok(FormatType::Character),
        "String" => Ok(FormatType::String),
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid FORMAT Type {other:?}"),
        )),
    }
}

/// Add or replace a `FORMAT` header entry directly, bypassing version-gated text parsing
/// so VCF 4.4/4.5 `Number=P/LA/LR/LG/M` are accepted on any header version.
pub fn header_add_format(
    header: &mut vcf::Header,
    id: &str,
    number: &str,
    ty: &str,
    description: &str,
) -> io::Result<()> {
    if id.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "FORMAT ID must not be empty",
        ));
    }
    let num = parse_format_number(number)?;
    let fty = parse_format_type(ty)?;
    let map = vcf::header::record::value::Map::<vcf::header::record::value::map::Format>::new(
        num,
        fty,
        description.to_owned(),
    );
    header.formats_mut().insert(id.to_owned(), map);
    sync_string_maps(header)?;
    Ok(())
}

/// Ensure a contig name exists in `header.contigs`, preserving insertion order.
pub fn header_ensure_contig(header: &mut vcf::Header, name: &str) {
    if !header.contigs().contains_key(name) {
        header.contigs_mut().insert(
            name.to_owned(),
            vcf::header::record::value::Map::<vcf::header::record::value::map::Contig>::new(),
        );
    }
}

/// Insert a single `##...` meta line into `header` (replacing an existing `##fileformat=` if given).
pub fn header_add_line(header: &mut vcf::Header, raw_line: &str) -> io::Result<()> {
    let line = raw_line.trim_end_matches(['\r', '\n']).trim();
    if line.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "header line must not be empty",
        ));
    }
    let normalized = if line.starts_with("##") {
        line.to_owned()
    } else if line.starts_with('#') {
        // Ignore #CHROM line updates or return error if malformed
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("expected '##' meta line, got {line:?}"),
        ));
    } else {
        format!("##{line}")
    };

    let current = format_header(header)?;
    let mut rebuilt = String::with_capacity(current.len() + normalized.len() + 2);
    let is_ff = normalized.starts_with("##fileformat=");
    let mut inserted = false;

    for existing in current.lines() {
        if is_ff && existing.starts_with("##fileformat=") {
            rebuilt.push_str(&normalized);
            rebuilt.push('\n');
            inserted = true;
            continue;
        }
        if !inserted && existing.starts_with("#CHROM") {
            rebuilt.push_str(&normalized);
            rebuilt.push('\n');
            inserted = true;
        }
        rebuilt.push_str(existing);
        rebuilt.push('\n');
    }
    if !inserted {
        rebuilt.push_str(&normalized);
        rebuilt.push('\n');
    }

    *header = parse_header_str(&rebuilt)?;
    Ok(())
}

/// Quote a VCF structured header attribute value when needed (always quotes `Description`).
fn quote_meta_value(key: &str, val: &str) -> String {
    if val.starts_with('"') && val.ends_with('"') && val.len() >= 2 {
        return val.to_owned();
    }
    let needs_quote = key.eq_ignore_ascii_case("Description")
        || val.contains(',')
        || val.contains('=')
        || val.contains('"')
        || val.contains(' ')
        || val.contains('<')
        || val.contains('>');
    if needs_quote {
        let escaped = val.replace('\\', "\\\\").replace('"', "\\\"");
        format!("\"{escaped}\"")
    } else {
        val.to_owned()
    }
}

/// Add a meta record using either `value` (`##key=value`) or `items` (`##key=<k=v,...>`).
pub fn header_add_meta(
    header: &mut vcf::Header,
    key: &str,
    value: Option<&str>,
    items: Option<&[(String, String)]>,
) -> io::Result<()> {
    let key = key.trim_start_matches('#');
    if key.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "meta key must not be empty",
        ));
    }
    let line = if let Some(pairs) = items {
        let mut parts = Vec::with_capacity(pairs.len());
        for (k, v) in pairs {
            parts.push(format!("{k}={}", quote_meta_value(k, v)));
        }
        format!("##{key}=<{}>", parts.join(","))
    } else if let Some(val) = value {
        format!("##{key}={val}")
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "add_meta requires either value or items",
        ));
    };
    header_add_line(header, &line)
}

/// Append a sample name to `header` and synchronize `StringMaps`.
pub fn header_add_sample(header: &mut vcf::Header, name: &str) -> io::Result<()> {
    if name.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "sample name must not be empty",
        ));
    }
    if header.sample_names().contains(name) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("sample {name:?} already exists in header"),
        ));
    }
    header.sample_names_mut().insert(name.to_owned());
    sync_string_maps(header)?;
    Ok(())
}

/// Build a subsetted header retaining matching samples in **header order** (matching `pysam`).
/// Returns `(new_header, retained_sample_indices)`.
pub fn subset_header(
    header: &vcf::Header,
    include_samples: &[String],
) -> io::Result<(vcf::Header, Vec<usize>)> {
    let mut keep_indices = Vec::new();
    let mut keep_names = Vec::new();
    for (idx, name) in header.sample_names().iter().enumerate() {
        if include_samples.iter().any(|s| s == name) {
            keep_indices.push(idx);
            keep_names.push(name.clone());
        }
    }
    // Check for unknown sample names? pysam raises ValueError if a sample isn't present.
    for req in include_samples {
        if !header.sample_names().contains(req.as_str()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unknown sample {req:?}"),
            ));
        }
    }

    let mut new_header = header.clone();
    new_header.sample_names_mut().clear();
    for name in keep_names {
        new_header.sample_names_mut().insert(name);
    }
    sync_string_maps(&mut new_header)?;
    Ok((new_header, keep_indices))
}

/// Subset a `RecordBuf`'s sample columns in-place using `keep_indices`.
pub fn subset_record_samples(rec: &mut RecordBuf, keep_indices: &[usize]) {
    let (keys, values): (SampleKeys, Vec<Vec<Option<SampleValue>>>) =
        std::mem::take(rec.samples_mut()).into();
    if keep_indices.is_empty() {
        *rec.samples_mut() = Samples::default();
        return;
    }
    let mut new_values = Vec::with_capacity(keep_indices.len());
    for &idx in keep_indices {
        if let Some(row) = values.get(idx) {
            new_values.push(row.clone());
        } else {
            new_values.push(vec![None; keys.as_ref().len()]);
        }
    }
    *rec.samples_mut() = Samples::new(keys, new_values);
}

/// Return header `fileformat` string (e.g. `"VCFv4.2"`).
pub fn header_version(header: &vcf::Header) -> String {
    let ff = header.file_format();
    format!("VCFv{}.{}", ff.major(), ff.minor())
}

/// Return `InfoNumber` as `(Option<usize>, &'static str)` so Python can emit `int` or `str`.
pub fn info_number_repr(n: InfoNumber) -> (Option<usize>, &'static str) {
    match n {
        InfoNumber::Count(k) => (Some(k), ""),
        InfoNumber::AlternateBases => (None, "A"),
        InfoNumber::ReferenceAlternateBases => (None, "R"),
        InfoNumber::Samples => (None, "G"),
        InfoNumber::Unknown => (None, "."),
    }
}

/// Return `FormatNumber` as `(Option<usize>, &'static str)` so Python can emit `int` or `str`.
pub fn format_number_repr(n: FormatNumber) -> (Option<usize>, &'static str) {
    match n {
        FormatNumber::Count(k) => (Some(k), ""),
        FormatNumber::AlternateBases => (None, "A"),
        FormatNumber::ReferenceAlternateBases => (None, "R"),
        FormatNumber::Samples => (None, "G"),
        FormatNumber::LocalAlternateBases => (None, "LA"),
        FormatNumber::LocalReferenceAlternateBases => (None, "LR"),
        FormatNumber::LocalSamples => (None, "LG"),
        FormatNumber::Ploidy => (None, "P"),
        FormatNumber::BaseModifications => (None, "M"),
        FormatNumber::Unknown => (None, "."),
    }
}

pub fn info_type_str(t: InfoType) -> &'static str {
    match t {
        InfoType::Integer => "Integer",
        InfoType::Float => "Float",
        InfoType::Flag => "Flag",
        InfoType::Character => "Character",
        InfoType::String => "String",
    }
}

/// Return the `Number=` token if this `INFO` field cardinality is only valid for `FORMAT`.
pub fn info_number_is_format_only(n: InfoNumber) -> Option<&'static str> {
    match n {
        InfoNumber::Samples => Some("G"),
        _ => None,
    }
}

pub fn format_type_str(t: FormatType) -> &'static str {
    match t {
        FormatType::Integer => "Integer",
        FormatType::Float => "Float",
        FormatType::Character => "Character",
        FormatType::String => "String",
    }
}

// ---------------------------------------------------------------------------
// Record helpers
// ---------------------------------------------------------------------------

/// Compute 0-based start coordinate of `record`.
pub fn record_start(rec: &RecordBuf) -> i64 {
    rec.variant_start()
        .map(|p| (usize::from(p) as i64) - 1)
        .unwrap_or(-1)
}

/// Compute 1-based POS coordinate of `record`.
pub fn record_pos(rec: &RecordBuf) -> i64 {
    rec.variant_start()
        .map(|p| usize::from(p) as i64)
        .unwrap_or(0)
}

/// Compute 0-based exclusive STOP coordinate of `record` (honors integer `INFO/END` if present).
pub fn record_stop(rec: &RecordBuf) -> i64 {
    let start = record_start(rec);
    if let Some(Some(InfoValue::Integer(end))) = rec.info().get("END") {
        let end_i64 = i64::from(*end);
        if end_i64 >= start {
            return end_i64;
        }
    }
    if start < 0 {
        return 0;
    }
    start + rec.reference_bases().len() as i64
}

/// Set 0-based exclusive STOP coordinate (updates `INFO/END` if different from `start + len(ref)`).
pub fn set_record_stop(rec: &mut RecordBuf, stop: i64) {
    let start = record_start(rec);
    let default_stop = start + rec.reference_bases().len() as i64;
    if stop == default_stop {
        remove_info_key(rec.info_mut(), "END");
    } else {
        rec.info_mut()
            .insert("END".to_owned(), Some(InfoValue::Integer(stop as i32)));
    }
}

/// Remove a key from `Info` while preserving insertion order of all other keys.
pub fn remove_info_key(info: &mut Info, target: &str) -> bool {
    let old = std::mem::take(info);
    let mut removed = false;
    for (k, v) in old.as_ref().iter() {
        if k == target {
            removed = true;
            continue;
        }
        info.insert(k.clone(), v.clone());
    }
    removed
}

/// Replace `rec.ids` from an `Option<&str>` (`None` or `"."` clears IDs; `;`-separated splits).
pub fn set_record_id(rec: &mut RecordBuf, id: Option<&str>) {
    let mut new_ids = Ids::default();
    if let Some(s) = id {
        let trimmed = s.trim();
        if !trimmed.is_empty() && trimmed != "." {
            for part in trimmed.split(';') {
                if !part.is_empty() {
                    new_ids.as_mut().insert(part.to_owned());
                }
            }
        }
    }
    *rec.ids_mut() = new_ids;
}

/// Replace `rec.alternate_bases` from a list of ALT allele strings.
pub fn set_record_alts(rec: &mut RecordBuf, alts: Option<&[String]>) {
    let mut out: Vec<Option<String>> = Vec::new();
    if let Some(list) = alts {
        for a in list {
            if !a.is_empty() && a != "." {
                out.push(Some(a.clone()));
            }
        }
    }
    *rec.alternate_bases_mut() = AlternateBases::from(out);
}

/// Replace `rec.filters` with the given list (empty clears).
pub fn set_record_filters(rec: &mut RecordBuf, names: &[String]) {
    let mut f = Filters::default();
    for name in names {
        if !name.is_empty() && name != "." {
            f.as_mut().insert(name.clone());
        }
    }
    *rec.filters_mut() = f;
}

/// Check whether any text field of `rec` contains non-ASCII UTF-8 characters.
fn record_has_non_ascii(rec: &RecordBuf) -> bool {
    if !rec.reference_sequence_name().is_ascii()
        || !rec.reference_bases().is_ascii()
        || rec
            .alternate_bases()
            .as_ref()
            .iter()
            .any(|a| a.as_deref().is_some_and(|s| !s.is_ascii()))
        || rec.ids().as_ref().iter().any(|s| !s.is_ascii())
        || rec.filters().as_ref().iter().any(|s| !s.is_ascii())
    {
        return true;
    }
    for (k, v) in rec.info().as_ref().iter() {
        if !k.is_ascii() {
            return true;
        }
        match v {
            Some(InfoValue::String(s)) if !s.is_ascii() => return true,
            Some(InfoValue::Character(c)) if !c.is_ascii() => return true,
            Some(InfoValue::Array(InfoArray::String(vs)))
                if vs
                    .iter()
                    .any(|s| s.as_deref().is_some_and(|x| !x.is_ascii())) =>
            {
                return true;
            }
            Some(InfoValue::Array(InfoArray::Character(vs)))
                if vs.iter().any(|c| c.is_some_and(|x| !x.is_ascii())) =>
            {
                return true;
            }
            _ => {}
        }
    }
    for k in rec.samples().keys().as_ref().iter() {
        if !k.is_ascii() {
            return true;
        }
    }
    for row in rec.samples().values() {
        for cell in row.values() {
            match cell {
                Some(SampleValue::String(s)) if !s.is_ascii() => return true,
                Some(SampleValue::Character(c)) if !c.is_ascii() => return true,
                Some(SampleValue::Array(SampleArray::String(vs)))
                    if vs
                        .iter()
                        .any(|s| s.as_deref().is_some_and(|x| !x.is_ascii())) =>
                {
                    return true;
                }
                Some(SampleValue::Array(SampleArray::Character(vs)))
                    if vs.iter().any(|c| c.is_some_and(|x| !x.is_ascii())) =>
                {
                    return true;
                }
                _ => {}
            }
        }
    }
    false
}

#[inline]
fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

/// Decode contiguous percent-encoded non-ASCII UTF-8 byte runs (`>= 0x80`) back to raw UTF-8,
/// leaving ASCII percent-escapes (`%3A`, `%25`, `%2C`, `%2E`, etc.) untouched.
fn restore_non_ascii_utf8(bytes: &[u8]) -> Option<Vec<u8>> {
    if !bytes.contains(&b'%') {
        return None;
    }
    let mut out = Vec::with_capacity(bytes.len());
    let mut changed = false;
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%'
            && i + 2 < bytes.len()
            && let (Some(hi), Some(lo)) = (hex_val(bytes[i + 1]), hex_val(bytes[i + 2]))
        {
            let first = (hi << 4) | lo;
            if first >= 0x80 {
                let mut run = Vec::with_capacity(4);
                let mut j = i;
                while j + 2 < bytes.len() && bytes[j] == b'%' {
                    if let (Some(h), Some(l)) = (hex_val(bytes[j + 1]), hex_val(bytes[j + 2])) {
                        let b = (h << 4) | l;
                        if b >= 0x80 {
                            run.push(b);
                            j += 3;
                            continue;
                        }
                    }
                    break;
                }
                if std::str::from_utf8(&run).is_ok() {
                    out.extend_from_slice(&run);
                    i = j;
                    changed = true;
                    continue;
                }
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    if changed { Some(out) } else { None }
}

/// Format a single `RecordBuf` into a VCF text line ending with `\n`.
/// Preserves raw UTF-8 characters (matching htslib / pysam) instead of percent-encoding them.
pub fn format_record(header: &vcf::Header, rec: &RecordBuf) -> io::Result<String> {
    let mut buf = Vec::with_capacity(128);
    {
        let mut writer = vcf::io::Writer::new(&mut buf);
        writer.write_variant_record(header, rec)?;
    }
    if record_has_non_ascii(rec)
        && let Some(decoded) = restore_non_ascii_utf8(&buf)
    {
        buf = decoded;
    }
    String::from_utf8(buf).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// Compute htslib-compatible `alleles_variant_types` for `rec` (`REF`, `SNP`, `MNP`, `INDEL`, `BND`, `OVERLAP`, `OTHER`).
pub fn record_alleles_variant_types(rec: &RecordBuf) -> Vec<&'static str> {
    let ref_bases = rec.reference_bases();
    let alts = rec.alternate_bases().as_ref();
    let mut out = Vec::with_capacity(1 + alts.len());
    out.push("REF");
    for alt_opt in alts {
        let Some(alt) = alt_opt.as_deref() else {
            continue;
        };
        let vt = if alt == "*" {
            "OVERLAP"
        } else if alt.starts_with('<') || alt == "." {
            "OTHER"
        } else if alt.contains('[')
            || alt.contains(']')
            || (alt.len() > 1 && (alt.starts_with('.') || alt.ends_with('.')))
        {
            "BND"
        } else if !alt.bytes().all(|b| {
            matches!(
                b,
                b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n'
            )
        }) {
            "OTHER"
        } else if alt.len() != ref_bases.len() {
            "INDEL"
        } else {
            let diffs = ref_bases
                .bytes()
                .zip(alt.bytes())
                .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
                .count();
            match diffs {
                0 => "REF",
                1 => "SNP",
                _ => "MNP",
            }
        };
        out.push(vt);
    }
    out
}

/// Parse a single VCF record line (without header) using `header`.
pub fn parse_record_line(header: &vcf::Header, line: &str) -> io::Result<RecordBuf> {
    let mut rec = RecordBuf::default();
    parse_vcf_line_lenient(header, line, &mut rec)?;
    Ok(rec)
}

/// Read a single `sample`'s field value by key, returning `None` if key is absent from FORMAT.
pub fn sample_get<'a>(
    rec: &'a RecordBuf,
    sample_idx: usize,
    key: &str,
) -> Option<Option<&'a SampleValue>> {
    rec.samples().get_index(sample_idx)?.get(key)
}

/// Mutate a `sample`'s field value for `key` (appends `key` to FORMAT keys if not yet present,
/// or places `"GT"` first at index 0 to comply with the VCF specification).
pub fn sample_set(
    rec: &mut RecordBuf,
    num_header_samples: usize,
    sample_idx: usize,
    key: &str,
    value: Option<SampleValue>,
) {
    let (mut keys, mut values): (SampleKeys, Vec<Vec<Option<SampleValue>>>) =
        std::mem::take(rec.samples_mut()).into();
    let n_samples = values.len().max(num_header_samples);
    let key_count = keys.as_ref().len();
    if values.len() < n_samples {
        values.resize_with(n_samples, || vec![None; key_count]);
    }
    let key_idx = if let Some(pos) = keys.as_ref().iter().position(|k| k == key) {
        pos
    } else if key == "GT" && !keys.as_ref().is_empty() {
        let mut new_keys = SampleKeys::default();
        new_keys.as_mut().insert("GT".to_owned());
        for existing in keys.as_ref().iter() {
            new_keys.as_mut().insert(existing.clone());
        }
        keys = new_keys;
        for row in &mut values {
            row.insert(0, None);
        }
        0
    } else {
        keys.as_mut().insert(key.to_owned());
        for row in &mut values {
            row.push(None);
        }
        keys.as_ref().len() - 1
    };
    let new_key_count = keys.as_ref().len();
    if let Some(row) = values.get_mut(sample_idx) {
        if row.len() < new_key_count {
            row.resize(new_key_count, None);
        }
        row[key_idx] = value;
    }
    *rec.samples_mut() = Samples::new(keys, values);
}

/// Determine `pysam`-compatible `sample.phased` flag for a genotype.
///
/// In `pysam 0.24.1` / htslib:
/// - Empty or missing GT -> `False` (WAIT: haploid `0` -> `True`, `./.` -> `False`, `0/1` -> `False`, `0|1` -> `True`, `./1` -> `False`).
pub fn genotype_is_phased(gt: &Genotype) -> bool {
    let alleles: Vec<&Allele> = gt.as_ref().iter().collect();
    if alleles.is_empty() {
        return false;
    }
    if alleles.len() == 1 {
        return alleles[0].position().is_some();
    }
    // Check allele[1..]: phased if all trailing separators are Phased (htslib stores per-allele phased bit on allele 1..).
    alleles[1..].iter().any(|a| a.phasing() == Phasing::Phased)
}

/// Build a `Genotype` from `Vec<Option<usize>>` and a single `phased` flag.
pub fn build_genotype(indices: &[Option<usize>], phased: bool) -> Genotype {
    let phasing = if phased {
        Phasing::Phased
    } else {
        Phasing::Unphased
    };
    let alleles: Vec<Allele> = indices
        .iter()
        .enumerate()
        .map(|(i, &pos)| {
            let p = if i == 0 { Phasing::Unphased } else { phasing };
            Allele::new(pos, p)
        })
        .collect();
    alleles.into_iter().collect()
}

/// Convert `InfoArray` length check for `pysam` typed coercion.
pub fn info_value_is_single(header: &vcf::Header, key: &str) -> Option<bool> {
    let map = header.infos().get(key)?;
    Some(match map.number() {
        InfoNumber::Count(1) => true,
        InfoNumber::Count(0) => true, // Flag
        _ => false,
    })
}

/// Convert `FormatNumber` single-value check for `pysam` typed coercion.
pub fn format_value_is_single(header: &vcf::Header, key: &str) -> Option<bool> {
    let map = header.formats().get(key)?;
    Some(matches!(map.number(), FormatNumber::Count(1)))
}

/// Parse an `InfoValue` helper from string representation of a record (unused directly, kept for tests).
pub fn parse_position(pos_1based: i64) -> io::Result<Position> {
    if pos_1based < 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("VCF position must be >= 1, got {pos_1based}"),
        ));
    }
    Position::new(pos_1based as usize)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "VCF position must be >= 1"))
}

/// Build an `InfoArray::Integer` helper (convenience).
pub fn info_int_array(vals: Vec<Option<i32>>) -> InfoValue {
    InfoValue::Array(InfoArray::Integer(vals))
}

/// Build a `SampleArray::Integer` helper (convenience).
pub fn sample_int_array(vals: Vec<Option<i32>>) -> SampleValue {
    SampleValue::Array(SampleArray::Integer(vals))
}

// ---------------------------------------------------------------------------
// Variant index (`.tbi` / `.csi`)
// ---------------------------------------------------------------------------

/// Loaded Tabix or CSI index for indexed VCF.gz / BCF queries.
pub enum VariantIndex {
    Tabix(tabix::Index),
    Csi(csi::Index),
}

impl VariantIndex {
    pub fn load(path: &Path) -> io::Result<Self> {
        let ext = path
            .extension()
            .and_then(|e| e.to_str())
            .map(|s| s.to_ascii_lowercase());
        match ext.as_deref() {
            Some("tbi") => Ok(Self::Tabix(tabix::fs::read(path)?)),
            Some("csi") => Ok(Self::Csi(csi::fs::read(path)?)),
            _ => {
                // Fall back to trying TBI first, then CSI.
                tabix::fs::read(path)
                    .map(Self::Tabix)
                    .or_else(|_| csi::fs::read(path).map(Self::Csi))
            }
        }
    }

    /// Locate `<data_path>.tbi` or `<data_path>.csi` automatically.
    pub fn discover(data_path: &Path) -> Option<PathBuf> {
        let base = data_path.as_os_str();
        let mut tbi = base.to_os_string();
        tbi.push(".tbi");
        let tbi_path = PathBuf::from(tbi);
        if tbi_path.exists() {
            return Some(tbi_path);
        }
        let mut csi = base.to_os_string();
        csi.push(".csi");
        let csi_path = PathBuf::from(csi);
        if csi_path.exists() {
            return Some(csi_path);
        }
        None
    }

    /// Return reference sequence names stored in the index header (if present).
    pub fn reference_names(&self) -> Vec<String> {
        let header = match self {
            Self::Tabix(idx) => idx.header(),
            Self::Csi(idx) => idx.header(),
        };
        header
            .map(|h| {
                h.reference_sequence_names()
                    .iter()
                    .map(|b| String::from_utf8_lossy(b).into_owned())
                    .collect()
            })
            .unwrap_or_default()
    }
}

/// Convert 0-based half-open `(start, stop)` into a `noodles::core::Region`.
pub fn make_noodles_region(
    contig: &str,
    start: Option<i64>,
    stop: Option<i64>,
) -> io::Result<Option<noodles::core::Region>> {
    let s = start.unwrap_or(0).max(0);
    if let Some(e) = stop {
        if e <= s {
            return Ok(None);
        }
        let beg = Position::try_from((s + 1) as usize)
            .map_err(|err| io::Error::new(io::ErrorKind::InvalidInput, err))?;
        let end = Position::try_from(e as usize)
            .map_err(|err| io::Error::new(io::ErrorKind::InvalidInput, err))?;
        let interval = Interval::from(beg..=end);
        Ok(Some(noodles::core::Region::new(contig, interval)))
    } else if s > 0 {
        let beg = Position::try_from((s + 1) as usize)
            .map_err(|err| io::Error::new(io::ErrorKind::InvalidInput, err))?;
        let interval = Interval::from(beg..);
        Ok(Some(noodles::core::Region::new(contig, interval)))
    } else {
        Ok(Some(noodles::core::Region::new(contig, Interval::from(..))))
    }
}

/// Parse a `contig:start-stop` region string (1-based inclusive syntax -> 0-based half-open).
/// Supports `chr`, `chr:beg`, `chr:beg-`, `chr:beg-end`, `{chr:1}:beg-end`, and commas in numbers.
pub fn parse_region_str(region: &str) -> io::Result<(String, Option<i64>, Option<i64>)> {
    let s = region.trim();
    if s.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "region string must not be empty",
        ));
    }
    let (contig, rest) = if let Some(after_brace) = s.strip_prefix('{') {
        let Some(end_brace) = after_brace.find('}') else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unclosed '{{' in region {region:?}"),
            ));
        };
        let name = &after_brace[..end_brace];
        let tail = after_brace[end_brace + 1..].strip_prefix(':');
        (name.to_owned(), tail)
    } else if let Some(colon) = s.rfind(':') {
        let candidate = &s[colon + 1..];
        if candidate.is_empty()
            || candidate
                .bytes()
                .all(|b| b.is_ascii_digit() || b == b'-' || b == b',')
        {
            (s[..colon].to_owned(), Some(candidate))
        } else {
            (s.to_owned(), None)
        }
    } else {
        (s.to_owned(), None)
    };

    let Some(range_str) = rest else {
        return Ok((contig, None, None));
    };
    if range_str.is_empty() {
        return Ok((contig, None, None));
    }
    let clean = |v: &str| -> io::Result<i64> {
        let digits: String = v.chars().filter(|&c| c != ',').collect();
        digits.parse::<i64>().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid coordinate {v:?} in region {region:?}: {e}"),
            )
        })
    };
    if let Some((beg_s, end_s)) = range_str.split_once('-') {
        let s0 = if beg_s.is_empty() {
            None
        } else {
            Some((clean(beg_s)? - 1).max(0))
        };
        let e0 = if end_s.is_empty() {
            None
        } else {
            Some(clean(end_s)?)
        };
        Ok((contig, s0, e0))
    } else {
        let p = clean(range_str)?;
        Ok((contig, Some((p - 1).max(0)), Some(p)))
    }
}

/// Check if a record overlaps a 0-based half-open interval `[q_start, q_stop)`.
pub fn record_overlaps(rec: &RecordBuf, contig: &str, q_start: i64, q_stop: Option<i64>) -> bool {
    if rec.reference_sequence_name() != contig {
        return false;
    }
    let rs = record_start(rec);
    let re = record_stop(rec).max(rs + 1);
    if re <= q_start {
        return false;
    }
    if let Some(qe) = q_stop
        && rs >= qe
    {
        return false;
    }
    true
}

// ---------------------------------------------------------------------------
// Unified VariantReader (`Send`)
// ---------------------------------------------------------------------------

/// Replace empty FORMAT subfields (`::`, leading `:`, trailing `:`) in sample columns (>= 9)
/// with `.` so `noodles-vcf` matches htslib's lenient parsing of real-world VCFs.
/// Returns `None` when the line already has no empty subfields (fast path, zero allocation).
pub fn normalize_vcf_empty_sample_fields(line: &str) -> Option<String> {
    let body = line.trim_end_matches(['\r', '\n']);
    let bytes = body.as_bytes();
    let mut tabs = 0usize;
    let mut first_sample_tab = None;
    for (i, &b) in bytes.iter().enumerate() {
        if b == b'\t' {
            tabs += 1;
            if tabs == 9 {
                first_sample_tab = Some(i);
                break;
            }
        }
    }
    let split_at = first_sample_tab?;
    let sample_part = &bytes[split_at + 1..];
    let needs_fix = sample_part.split(|&b| b == b'\t').any(|col| {
        col.is_empty()
            || col[0] == b':'
            || col[col.len() - 1] == b':'
            || col.windows(2).any(|w| w == b"::")
    });
    if !needs_fix {
        return None;
    }

    let mut out = String::with_capacity(line.len() + 16);
    out.push_str(&body[..split_at + 1]);
    for (ci, col) in body[split_at + 1..].split('\t').enumerate() {
        if ci > 0 {
            out.push('\t');
        }
        if col.is_empty() {
            out.push('.');
            continue;
        }
        for (fi, field) in col.split(':').enumerate() {
            if fi > 0 {
                out.push(':');
            }
            if field.is_empty() {
                out.push('.');
            } else {
                out.push_str(field);
            }
        }
    }
    out.push('\n');
    Some(out)
}

/// Parse a single VCF line using `header`, tolerating htslib-style empty sample subfields.
fn parse_vcf_line_lenient(header: &vcf::Header, line: &str, rec: &mut RecordBuf) -> io::Result<()> {
    let normalized = normalize_vcf_empty_sample_fields(line);
    let src = normalized.as_deref().unwrap_or(line);
    let mut r = vcf::io::Reader::new(Cursor::new(src.as_bytes()));
    let n = r.read_record_buf(header, rec)?;
    if n == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to parse VCF record line",
        ));
    }
    Ok(())
}

/// Read the next VCF record from a `BufRead`, skipping blank/comment lines and normalizing
/// empty sample subfields to match htslib.
fn read_next_vcf_record_buf<R: BufRead>(
    reader: &mut R,
    header: &vcf::Header,
    rec: &mut RecordBuf,
) -> io::Result<bool> {
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            return Ok(false);
        }
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        parse_vcf_line_lenient(header, &line, rec)?;
        return Ok(true);
    }
}

/// `Send`-safe VCF / VCF.gz / BCF / uncompressed-BCF sequential reader.
pub enum VariantReader {
    VcfPlain(vcf::io::Reader<BufReader<SeekableInput>>),
    VcfGz(vcf::io::Reader<bgzf::io::Reader<SeekableInput>>),
    BcfGz(bcf::io::Reader<bgzf::io::Reader<SeekableInput>>),
    BcfPlain(bcf::io::Reader<BufReader<SeekableInput>>),
}

impl VariantReader {
    /// Open a reader from a `SeekableInput`, sniffing format unless forced, and reading the header.
    pub fn open(
        mut input: SeekableInput,
        forced_format: Option<VariantFormat>,
    ) -> io::Result<(Self, vcf::Header, VariantFormat, u64)> {
        let format = match forced_format {
            Some(f) => f,
            None => sniff_variant_reader(&mut input)?,
        };
        let mut reader = match format {
            VariantFormat::Vcf => Self::VcfPlain(vcf::io::Reader::new(BufReader::new(input))),
            VariantFormat::VcfGz => Self::VcfGz(vcf::io::Reader::new(bgzf::io::Reader::new(input))),
            VariantFormat::Bcf => Self::BcfGz(bcf::io::Reader::new(input)),
            VariantFormat::BcfUncompressed => {
                Self::BcfPlain(bcf::io::Reader::from(BufReader::new(input)))
            }
        };
        let mut header = reader.read_header()?;
        // Ensure StringMaps exist even for plain VCF headers.
        let _ = sync_string_maps(&mut header);
        let data_start = reader.tell()?;
        Ok((reader, header, format, data_start))
    }

    pub fn format(&self) -> VariantFormat {
        match self {
            Self::VcfPlain(_) => VariantFormat::Vcf,
            Self::VcfGz(_) => VariantFormat::VcfGz,
            Self::BcfGz(_) => VariantFormat::Bcf,
            Self::BcfPlain(_) => VariantFormat::BcfUncompressed,
        }
    }

    fn read_header(&mut self) -> io::Result<vcf::Header> {
        match self {
            Self::VcfPlain(r) => r.read_header(),
            Self::VcfGz(r) => r.read_header(),
            Self::BcfGz(r) => r.read_header(),
            Self::BcfPlain(r) => r.read_header(),
        }
    }

    /// Read the next record into `rec`. Returns `Ok(false)` on EOF.
    pub fn read_record(&mut self, header: &vcf::Header, rec: &mut RecordBuf) -> io::Result<bool> {
        match self {
            Self::VcfPlain(r) => read_next_vcf_record_buf(r.get_mut(), header, rec),
            Self::VcfGz(r) => read_next_vcf_record_buf(r.get_mut(), header, rec),
            Self::BcfGz(r) => Ok(r.read_record_buf(header, rec)? > 0),
            Self::BcfPlain(r) => Ok(r.read_record_buf(header, rec)? > 0),
        }
    }

    /// Return current cursor position (virtual position for BGZF, byte offset for plain).
    pub fn tell(&mut self) -> io::Result<u64> {
        match self {
            Self::VcfPlain(r) => r.get_mut().stream_position(),
            Self::VcfGz(r) => Ok(u64::from(r.get_ref().virtual_position())),
            Self::BcfGz(r) => Ok(u64::from(r.get_ref().virtual_position())),
            Self::BcfPlain(r) => r.get_mut().stream_position(),
        }
    }

    /// Seek to a position previously returned by `tell()`.
    pub fn seek(&mut self, pos: u64) -> io::Result<u64> {
        match self {
            Self::VcfPlain(r) => r.get_mut().seek(SeekFrom::Start(pos)),
            Self::VcfGz(r) => {
                let vp = bgzf::VirtualPosition::from(pos);
                let out = r.get_mut().seek(vp)?;
                Ok(u64::from(out))
            }
            Self::BcfGz(r) => {
                let vp = bgzf::VirtualPosition::from(pos);
                let out = r.get_mut().seek(vp)?;
                Ok(u64::from(out))
            }
            Self::BcfPlain(r) => r.get_mut().seek(SeekFrom::Start(pos)),
        }
    }
}

/// Run an indexed region query on a filesystem path, returning all matching `RecordBuf`s.
pub fn query_indexed_file(
    data_path: &Path,
    format: VariantFormat,
    header: &vcf::Header,
    index: &VariantIndex,
    contig: &str,
    start: Option<i64>,
    stop: Option<i64>,
) -> io::Result<Vec<RecordBuf>> {
    let Some(region) = make_noodles_region(contig, start, stop)? else {
        return Ok(Vec::new());
    };
    let q_start = start.unwrap_or(0).max(0);
    let file = File::open(data_path)?;
    let mut out = Vec::new();

    match format {
        VariantFormat::VcfGz => {
            let mut reader = vcf::io::Reader::new(bgzf::io::Reader::new(file));
            let _ = reader.read_header()?;
            #[allow(clippy::too_many_arguments)]
            fn run_vcf<I: BinningIndex>(
                reader: &mut vcf::io::Reader<bgzf::io::Reader<File>>,
                header: &vcf::Header,
                idx: &I,
                region: &noodles::core::Region,
                contig: &str,
                q_start: i64,
                stop: Option<i64>,
                out: &mut Vec<RecordBuf>,
            ) -> io::Result<()> {
                let Some(ref_seq_id) = idx
                    .header()
                    .and_then(|h| h.reference_sequence_names().get_index_of(contig.as_bytes()))
                else {
                    return Ok(());
                };
                let chunks = idx.query(ref_seq_id, region.interval())?;
                let bgzf_r = reader.get_mut();
                let mut rec = RecordBuf::default();
                let mut last_end = bgzf::VirtualPosition::MIN;
                for chunk in chunks {
                    let start_vp = chunk.start().max(last_end);
                    let end_vp = chunk.end();
                    if start_vp >= end_vp {
                        continue;
                    }
                    bgzf_r.seek(start_vp)?;
                    while bgzf_r.virtual_position() < end_vp {
                        if !read_next_vcf_record_buf(bgzf_r, header, &mut rec)? {
                            break;
                        }
                        if record_overlaps(&rec, contig, q_start, stop) {
                            out.push(rec.clone());
                        }
                    }
                    last_end = bgzf_r.virtual_position().max(end_vp);
                }
                Ok(())
            }
            match index {
                VariantIndex::Tabix(idx) => {
                    run_vcf(
                        &mut reader,
                        header,
                        idx,
                        &region,
                        contig,
                        q_start,
                        stop,
                        &mut out,
                    )?;
                }
                VariantIndex::Csi(idx) => {
                    run_vcf(
                        &mut reader,
                        header,
                        idx,
                        &region,
                        contig,
                        q_start,
                        stop,
                        &mut out,
                    )?;
                }
            }
        }
        VariantFormat::Bcf => {
            let mut reader = bcf::io::Reader::new(file);
            let bcf_header = reader.read_header()?;
            #[allow(clippy::too_many_arguments)]
            fn run_bcf<I: BinningIndex>(
                reader: &mut bcf::io::Reader<bgzf::io::Reader<File>>,
                bcf_header: &vcf::Header,
                idx: &I,
                region: &noodles::core::Region,
                contig: &str,
                q_start: i64,
                stop: Option<i64>,
                out: &mut Vec<RecordBuf>,
            ) -> io::Result<()> {
                if bcf_header
                    .string_maps()
                    .contigs()
                    .get_index_of(contig)
                    .is_none()
                {
                    return Ok(());
                }
                let query = reader.query(bcf_header, idx, region)?;
                for item in query.records() {
                    let raw = item?;
                    let rec = RecordBuf::try_from_variant_record(bcf_header, &raw)?;
                    if record_overlaps(&rec, contig, q_start, stop) {
                        out.push(rec);
                    }
                }
                Ok(())
            }
            match index {
                VariantIndex::Tabix(idx) => {
                    run_bcf(
                        &mut reader,
                        &bcf_header,
                        idx,
                        &region,
                        contig,
                        q_start,
                        stop,
                        &mut out,
                    )?;
                }
                VariantIndex::Csi(idx) => {
                    run_bcf(
                        &mut reader,
                        &bcf_header,
                        idx,
                        &region,
                        contig,
                        q_start,
                        stop,
                        &mut out,
                    )?;
                }
            }
        }
        VariantFormat::Vcf | VariantFormat::BcfUncompressed => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "indexed fetch requires BGZF-compressed VCF.gz or BCF",
            ));
        }
    }

    Ok(out)
}

// ---------------------------------------------------------------------------
// Unified VariantWriter (`Send`)
// ---------------------------------------------------------------------------

/// `Send`-safe VCF / VCF.gz / BCF / uncompressed-BCF writer.
pub enum VariantWriter {
    VcfPlain(vcf::io::Writer<Box<dyn Write + Send>>),
    VcfGz(vcf::io::Writer<bgzf::io::Writer<Box<dyn Write + Send>>>),
    BcfGz(bcf::io::Writer<bgzf::io::Writer<Box<dyn Write + Send>>>),
    BcfPlain(bcf::io::Writer<Box<dyn Write + Send>>),
}

fn build_bgzf_writer(
    sink: Box<dyn Write + Send>,
    level: Option<u8>,
) -> io::Result<bgzf::io::Writer<Box<dyn Write + Send>>> {
    let mut builder = bgzf::io::writer::Builder::default();
    if let Some(lvl) = level {
        let cl = bgzf::io::writer::CompressionLevel::new(lvl).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid compression level {lvl}"),
            )
        })?;
        builder = builder.set_compression_level(cl);
    }
    Ok(builder.build_from_writer(sink))
}

impl VariantWriter {
    pub fn open(
        sink: Box<dyn Write + Send>,
        format: VariantFormat,
        compression_level: Option<u8>,
        header: &vcf::Header,
    ) -> io::Result<(Self, vcf::Header)> {
        let mut h = header.clone();
        sync_string_maps(&mut h)?;

        let mut writer = match format {
            VariantFormat::Vcf => Self::VcfPlain(vcf::io::Writer::new(sink)),
            VariantFormat::VcfGz => {
                let bgzf_w = build_bgzf_writer(sink, compression_level)?;
                Self::VcfGz(vcf::io::Writer::new(bgzf_w))
            }
            VariantFormat::Bcf => {
                let bgzf_w = build_bgzf_writer(sink, compression_level)?;
                Self::BcfGz(bcf::io::Writer::from(bgzf_w))
            }
            VariantFormat::BcfUncompressed => Self::BcfPlain(bcf::io::Writer::from(sink)),
        };

        writer.write_header(&h)?;
        Ok((writer, h))
    }

    pub fn format(&self) -> VariantFormat {
        match self {
            Self::VcfPlain(_) => VariantFormat::Vcf,
            Self::VcfGz(_) => VariantFormat::VcfGz,
            Self::BcfGz(_) => VariantFormat::Bcf,
            Self::BcfPlain(_) => VariantFormat::BcfUncompressed,
        }
    }

    fn write_header(&mut self, header: &vcf::Header) -> io::Result<()> {
        match self {
            Self::VcfPlain(w) => w.write_header(header),
            Self::VcfGz(w) => w.write_header(header),
            Self::BcfGz(w) => w.write_header(header),
            Self::BcfPlain(w) => w.write_header(header),
        }
    }

    pub fn write_record(&mut self, header: &vcf::Header, rec: &RecordBuf) -> io::Result<()> {
        match self {
            Self::VcfPlain(w) => w.write_variant_record(header, rec),
            Self::VcfGz(w) => w.write_variant_record(header, rec),
            Self::BcfGz(w) => w.write_variant_record(header, rec),
            Self::BcfPlain(w) => w.write_variant_record(header, rec),
        }
    }

    pub fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::VcfPlain(w) => w.get_mut().flush(),
            Self::VcfGz(w) => w.get_mut().flush(),
            Self::BcfGz(w) => w.get_mut().flush(),
            Self::BcfPlain(w) => w.get_mut().flush(),
        }
    }

    pub fn finish(self) -> io::Result<()> {
        match self {
            Self::VcfPlain(w) => {
                let mut inner = w.into_inner();
                inner.flush()
            }
            Self::VcfGz(w) => {
                let bgzf_w = w.into_inner();
                let mut inner = bgzf_w.finish()?;
                inner.flush()
            }
            Self::BcfGz(w) => {
                let bgzf_w = w.into_inner();
                let mut inner = bgzf_w.finish()?;
                inner.flush()
            }
            Self::BcfPlain(w) => {
                let mut inner = w.into_inner();
                inner.flush()
            }
        }
    }
}

/// Convert a string into a `noodles::vcf::header::FileFormat` major/minor pair helper.
pub fn parse_file_format_str(s: &str) -> io::Result<vcf::header::FileFormat> {
    let cleaned = s.strip_prefix("VCFv").unwrap_or(s);
    let (maj_s, min_s) = cleaned.split_once('.').ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid VCF fileformat {s:?}"),
        )
    })?;
    let major: u32 = maj_s
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    let minor: u32 = min_s
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    Ok(vcf::header::FileFormat::new(major, minor))
}
