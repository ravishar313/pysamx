//! Pure-Rust VCF / BCF variant readers, writers, header helpers, and indexed query layer.
//!
//! Built on top of `noodles-vcf`, `noodles-bcf`, `noodles-bgzf`, `noodles-tabix`, and
//! `noodles-csi`, with format sniffing, `pysam`-compatible mode parsing, header mutation,
//! record coordinate/INFO/FORMAT helpers, and `Send`-safe stream abstractions suitable for
//! PyO3 `#[pymodule(gil_used = false)]`.

use std::borrow::Cow;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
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

use crate::io_bridge::{PrefixReader, SeekableInput, bgzf_check_header};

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
pub fn sniff_variant_format(head: &[u8]) -> io::Result<VariantFormat> {
    if head.starts_with(b"BAM\x01") {
        return Err(invalid_bam());
    }
    if head.starts_with(b"BCF\x02") {
        return Ok(VariantFormat::BcfUncompressed);
    }
    if head.starts_with(&[0x1f, 0x8b]) {
        let mut peek = [0; 4];
        let mut decoder = flate2::read::MultiGzDecoder::new(head);
        let _ = decoder.read_exact(&mut peek);
        if &peek == b"BAM\x01" {
            return Err(invalid_bam());
        }
        return Ok(if &peek == b"BCF\x02" {
            VariantFormat::Bcf
        } else {
            VariantFormat::VcfGz
        });
    }
    Ok(VariantFormat::Vcf)
}

fn invalid_bam() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "invalid VCF/BCF file (BAM magic detected)",
    )
}

/// Sniff the decompressed magic and restore the original stream position, even on error.
pub fn sniff_variant_reader<R: Read + Seek>(r: &mut R) -> io::Result<VariantFormat> {
    let origin = r.stream_position()?;
    let result = (|| {
        let mut head = [0; 4];
        let mut n = 0;
        while n < head.len() {
            match r.read(&mut head[n..]) {
                Ok(0) => break,
                Ok(count) => n += count,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        if head[..n].starts_with(&[0x1f, 0x8b]) {
            r.seek(SeekFrom::Start(origin))?;
            let mut decoder = flate2::read::MultiGzDecoder::new(&mut *r);
            let mut peek = [0; 4];
            decoder.read_exact(&mut peek)?;
            if &peek == b"BAM\x01" {
                return Err(invalid_bam());
            }
            Ok(if &peek == b"BCF\x02" {
                VariantFormat::Bcf
            } else {
                VariantFormat::VcfGz
            })
        } else {
            sniff_variant_format(&head[..n])
        }
    })();
    r.seek(SeekFrom::Start(origin))?;
    result
}

/// Preserve invalid UTF-8 bytes while keeping valid UTF-8 on a borrowed fast path.
pub fn decode_vcf_bytes_lossless(mut bytes: &[u8]) -> Cow<'_, str> {
    if let Ok(s) = std::str::from_utf8(bytes) {
        return Cow::Borrowed(s);
    }
    let mut out = String::with_capacity(bytes.len());
    loop {
        match std::str::from_utf8(bytes) {
            Ok(s) => {
                out.push_str(s);
                break;
            }
            Err(err) => {
                let (valid, rest) = bytes.split_at(err.valid_up_to());
                out.push_str(std::str::from_utf8(valid).expect("validated UTF-8 prefix"));
                let n = err.error_len().unwrap_or(rest.len());
                for &b in &rest[..n] {
                    out.push(char::from_u32(0xe000 + u32::from(b)).unwrap());
                }
                bytes = &rest[n..];
            }
        }
    }
    Cow::Owned(out)
}

/// Restore bytes escaped by `decode_vcf_bytes_lossless`.
pub fn encode_vcf_bytes_lossless(s: &str) -> Cow<'_, [u8]> {
    if !s.chars().any(|c| (0xe080..=0xe0ff).contains(&(c as u32))) {
        return Cow::Borrowed(s.as_bytes());
    }
    let mut out = Vec::with_capacity(s.len());
    for c in s.chars() {
        if (0xe080..=0xe0ff).contains(&(c as u32)) {
            out.push((c as u32 - 0xe000) as u8);
        } else {
            out.extend_from_slice(c.encode_utf8(&mut [0; 4]).as_bytes());
        }
    }
    Cow::Owned(out)
}

fn catch_bcf<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).unwrap_or_else(|_| {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF data",
        ))
    })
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
    parse_header_str("##fileformat=VCFv4.2\n").expect("valid default header")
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
        let normalized = normalize_header_line(line.strip_suffix('\r').unwrap_or(line));
        let l = normalized.as_str();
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

    let mut parser = vcf::header::Parser::default();
    let mut order = Vec::new();
    // htslib installs PASS before processing input declarations, keeping its standard description.
    let pass = "##FILTER=<ID=PASS,Description=\"All filters passed\">";
    for line in buf.lines() {
        if line.starts_with("##fileformat=") {
            parser
                .parse_partial(line.as_bytes())
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            parser
                .parse_partial(pass.as_bytes())
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            order.push(line.to_owned());
            order.push(pass.to_owned());
            continue;
        }
        match parser.parse_partial(line.as_bytes()) {
            Ok(_) => {
                if line.starts_with("##") {
                    order.push(line.to_owned());
                }
            }
            Err(
                vcf::header::parser::ParseError::DuplicateInfoId(_)
                | vcf::header::parser::ParseError::DuplicateFilterId(_)
                | vcf::header::parser::ParseError::DuplicateFormatId(_)
                | vcf::header::parser::ParseError::DuplicateAlternativeAlleleId(_)
                | vcf::header::parser::ParseError::DuplicateContigId(_),
            ) => {}
            Err(e) => return Err(io::Error::new(io::ErrorKind::InvalidData, e)),
        }
    }
    let mut header = parser
        .finish()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    // Retain a canonical snapshot so mutations never emit stale source attributes.
    let mut canonical = Vec::new();
    vcf::io::Writer::new(&mut canonical).write_header(&header)?;
    header.other_records_mut().insert(
        HEADER_SNAPSHOT.parse().unwrap(),
        vcf::header::record::value::Collection::Unstructured(
            String::from_utf8_lossy(&canonical)
                .lines()
                .map(str::to_owned)
                .collect(),
        ),
    );
    // Carry source order through Header clones without a process-global cache.
    header.other_records_mut().insert(
        HEADER_ORDER.parse().unwrap(),
        vcf::header::record::value::Collection::Unstructured(order),
    );
    sync_string_maps(&mut header)?;
    Ok(header)
}

/// htslib permits spaces before structured attribute names.
fn normalize_header_line(line: &str) -> String {
    if !line.contains("=<") {
        return line.to_owned();
    }
    let mut out = String::new();
    let mut quoted = false;
    let mut escaped = false;
    let mut skip_space = false;
    for c in line.chars() {
        if skip_space && c.is_ascii_whitespace() {
            continue;
        }
        if c == '"' && !escaped {
            quoted = !quoted;
        }
        out.push(c);
        skip_space = !quoted && (c == ',' || c == '<' || c == '=');
        escaped = c == '\\' && !escaped;
    }
    out
}

/// Remember dynamically inferred declarations in encounter order, too.
pub fn remember_header_line(h: &mut vcf::Header, line: String) {
    if let Some(vcf::header::record::value::Collection::Unstructured(order)) =
        h.other_records_mut().get_mut(HEADER_ORDER)
    {
        order.push(line);
    }
}

const HEADER_ORDER: &str = "pysamx_internal_header_order";
const HEADER_SNAPSHOT: &str = "pysamx_internal_header_snapshot";

fn without_header_idx(line: &str) -> String {
    if let Some(start) = line.find(",IDX=") {
        let end = line[start + 1..]
            .find([',', '>'])
            .map(|i| start + 1 + i)
            .unwrap_or(line.len());
        format!("{}{}", &line[..start], &line[end..])
    } else {
        line.to_owned()
    }
}

fn header_line_key(line: &str) -> &str {
    if line.contains("=<ID=")
        && let Some(i) = line.find([',', '>'])
    {
        &line[..i]
    } else {
        line
    }
}

/// Serialize header entries in their original order, appending new declarations.
pub fn format_header(header: &vcf::Header) -> io::Result<String> {
    let mut h = header.clone();
    let order = h.other_records_mut().shift_remove(HEADER_ORDER);
    let snapshot = h.other_records_mut().shift_remove(HEADER_SNAPSHOT);
    let snapshot = match snapshot {
        Some(vcf::header::record::value::Collection::Unstructured(lines)) => lines,
        _ => Vec::new(),
    };
    let mut out = Vec::new();
    vcf::io::Writer::new(&mut out).write_header(&h)?;
    let text = String::from_utf8_lossy(&out);
    let mut lines: Vec<&str> = text.lines().collect();
    let mut result = String::new();
    if let Some(vcf::header::record::value::Collection::Unstructured(order)) = order {
        for old in order {
            if let Some(i) = lines
                .iter()
                .position(|l| header_line_key(l) == header_line_key(&old))
            {
                let current = lines.remove(i);
                let unchanged = snapshot
                    .iter()
                    .find(|l| header_line_key(l) == header_line_key(&old))
                    .is_none_or(|l| l == current);
                result.push_str(&without_header_idx(if unchanged { &old } else { current }));
                result.push('\n');
            }
        }
    }
    for line in lines {
        result.push_str(&without_header_idx(line));
        result.push('\n');
    }
    Ok(result)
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
    if stop == default_stop
        && !rec
            .alternate_bases()
            .as_ref()
            .iter()
            .any(|a| a.as_deref().is_some_and(|s| s.starts_with('<')))
    {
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

/// Format text directly: noodles' VCF writer normalizes REF and escapes string values.
/// htslib emits these values literally, including percent signs and UTF-8.
pub fn format_record(header: &vcf::Header, rec: &RecordBuf) -> io::Result<String> {
    let missing = |s: &str| {
        if s.is_empty() {
            ".".to_owned()
        } else {
            s.to_owned()
        }
    };
    let join = |xs: Vec<String>, sep: &str| {
        if xs.is_empty() {
            ".".to_owned()
        } else {
            xs.join(sep)
        }
    };
    let mut fields = vec![
        missing(rec.reference_sequence_name()),
        record_pos(rec).to_string(),
        join(rec.ids().as_ref().iter().cloned().collect(), ";"),
        missing(rec.reference_bases()),
        join(
            rec.alternate_bases()
                .as_ref()
                .iter()
                .map(|a| a.clone().unwrap_or_else(|| ".".into()))
                .collect(),
            ",",
        ),
        rec.quality_score()
            .map(format_float)
            .unwrap_or_else(|| ".".into()),
        join(rec.filters().as_ref().iter().cloned().collect(), ";"),
    ];
    let info = rec
        .info()
        .as_ref()
        .iter()
        .map(|(k, v)| match v {
            Some(InfoValue::Flag) => k.clone(),
            Some(InfoValue::Array(a))
                if match a {
                    InfoArray::Integer(v) => v.is_empty(),
                    InfoArray::Float(v) => v.is_empty(),
                    InfoArray::String(v) => v.is_empty(),
                    InfoArray::Character(v) => v.is_empty(),
                } =>
            {
                k.clone()
            }
            _ => format!("{k}={}", format_info(v.as_ref())),
        })
        .collect();
    fields.push(join(info, ";"));
    if !header.sample_names().is_empty() && rec.samples().values().next().is_some() {
        let keys = rec.samples().keys().as_ref();
        fields.push(join(keys.iter().cloned().collect(), ":"));
        for row in rec.samples().values() {
            // Keep every FORMAT column, even trailing missing values.
            fields.push(join(
                row.values()
                    .iter()
                    .map(|v| format_sample(v.as_ref()))
                    .collect(),
                ":",
            ));
        }
    }
    Ok(fields.join("\t") + "\n")
}

fn format_float(f: f32) -> String {
    if f.is_nan() {
        return "nan".into();
    }
    // htslib's VCF text conversion uses six significant digits (%g).
    if !f.is_finite() || f == 0.0 {
        return f.to_string();
    }
    let exponent = f.abs().log10().floor() as i32;
    if !(-4..6).contains(&exponent) {
        let s = format!("{f:.5e}");
        let (m, e) = s.split_once('e').unwrap();
        let n: i32 = e.parse().unwrap();
        format!("{}e{n:+03}", m.trim_end_matches('0').trim_end_matches('.'))
    } else {
        let s = format!("{:.*}", (5 - exponent).max(0) as usize, f);
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_owned()
        } else {
            s
        }
    }
}

fn format_array<T>(xs: &[Option<T>], f: impl Fn(&T) -> String) -> String {
    if xs.is_empty() {
        return ".".into();
    }
    xs.iter()
        .map(|v| v.as_ref().map(&f).unwrap_or_else(|| ".".into()))
        .collect::<Vec<_>>()
        .join(",")
}

fn format_info(v: Option<&InfoValue>) -> String {
    match v {
        None => ".".into(),
        Some(InfoValue::Flag) => String::new(),
        Some(InfoValue::Integer(n)) => n.to_string(),
        Some(InfoValue::Float(n)) => format_float(*n),
        Some(InfoValue::Character(c)) => c.to_string(),
        Some(InfoValue::String(s)) => s.clone(),
        Some(InfoValue::Array(a)) => match a {
            InfoArray::Integer(v) => format_array(v, ToString::to_string),
            InfoArray::Float(v) => format_array(v, |f| format_float(*f)),
            InfoArray::Character(v) => format_array(v, ToString::to_string),
            InfoArray::String(v) => format_array(v, Clone::clone),
        },
    }
}

fn format_sample(v: Option<&SampleValue>) -> String {
    match v {
        None => ".".into(),
        Some(SampleValue::Integer(n)) => n.to_string(),
        Some(SampleValue::Float(n)) => format_float(*n),
        Some(SampleValue::Character(c)) => c.to_string(),
        Some(SampleValue::String(s)) => s.clone(),
        Some(SampleValue::Genotype(gt)) => {
            let mut s = String::new();
            for (i, a) in gt.as_ref().iter().enumerate() {
                if i > 0 {
                    s.push(if a.phasing() == Phasing::Phased {
                        '|'
                    } else {
                        '/'
                    });
                }
                s.push_str(
                    &a.position()
                        .map(|n| n.to_string())
                        .unwrap_or_else(|| ".".into()),
                );
            }
            if s.is_empty() { ".".into() } else { s }
        }
        Some(SampleValue::Array(a)) => match a {
            SampleArray::Integer(v) => format_array(v, ToString::to_string),
            SampleArray::Float(v) => format_array(v, |f| format_float(*f)),
            SampleArray::Character(v) => format_array(v, ToString::to_string),
            SampleArray::String(v) => format_array(v, Clone::clone),
        },
    }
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
        return true;
    }
    // Check allele[1..]: phased if all trailing separators are Phased (htslib stores per-allele phased bit on allele 1..).
    alleles[1..].iter().all(|a| a.phasing() == Phasing::Phased)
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
        InfoNumber::Count(0) => map.ty() == InfoType::Flag,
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
        Ok((contig, Some((p - 1).max(0)), None))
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
    let cols: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
    if cols.len() < 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "VCF record has fewer than eight columns",
        ));
    }
    *rec = RecordBuf::default();
    *rec.reference_sequence_name_mut() = cols[0].into();
    let pos = cols[1]
        .parse::<usize>()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    *rec.variant_start_mut() = Position::new(pos);
    set_record_id(rec, Some(cols[2]));
    *rec.reference_bases_mut() = cols[3].to_owned();
    set_record_alts(
        rec,
        Some(&cols[4].split(',').map(str::to_owned).collect::<Vec<_>>()),
    );
    *rec.quality_score_mut() = if cols[5] == "." {
        None
    } else {
        cols[5].parse().ok()
    };
    set_record_filters(
        rec,
        &cols[6].split(';').map(str::to_owned).collect::<Vec<_>>(),
    );
    if cols[7] != "." {
        for field in cols[7].split(';').filter(|s| !s.is_empty()) {
            let (key, value) = field.split_once('=').unwrap_or((field, ""));
            let meta = header.infos().get(key);
            let ty = meta.map(|m| m.ty()).unwrap_or(InfoType::String);
            let single = info_value_is_single(header, key).unwrap_or(true);
            let v = parse_text_info(value, ty, single);
            rec.info_mut().insert(key.into(), v);
        }
    }
    if let Some(format) = cols.get(8) {
        let keys: SampleKeys = if *format == "." {
            Default::default()
        } else {
            format.split(':').map(str::to_owned).collect()
        };
        let mut rows = Vec::new();
        for col in &cols[9..] {
            let values: Vec<&str> = col.split(':').collect();
            let mut row = Vec::new();
            for (i, key) in keys.as_ref().iter().enumerate() {
                let val = values.get(i).copied().unwrap_or(".");
                let val = if val.is_empty() { "." } else { val };
                let v = if key == "GT" && i != 0 {
                    Some(SampleValue::String(val.to_owned()))
                } else if key == "GT" {
                    let mut alleles = Vec::new();
                    let mut phased = Phasing::Unphased;
                    let mut begin = 0;
                    for (j, ch) in val.bytes().enumerate() {
                        if ch == b'/' || ch == b'|' {
                            alleles.push(Allele::new(val[begin..j].parse().ok(), phased));
                            phased = if ch == b'|' {
                                Phasing::Phased
                            } else {
                                Phasing::Unphased
                            };
                            begin = j + 1;
                        }
                    }
                    alleles.push(Allele::new(val[begin..].parse().ok(), phased));
                    Some(SampleValue::Genotype(alleles.into_iter().collect()))
                } else {
                    let meta = header.formats().get(key);
                    let ty = meta.map(|m| m.ty()).unwrap_or(FormatType::String);
                    let it = match ty {
                        FormatType::Integer => InfoType::Integer,
                        FormatType::Float => InfoType::Float,
                        FormatType::Character => InfoType::Character,
                        FormatType::String => InfoType::String,
                    };
                    if ty == FormatType::String && values.get(i) == Some(&"") {
                        row.push(Some(SampleValue::String(String::new())));
                        continue;
                    }
                    if ty == FormatType::String && val == "." {
                        row.push(None);
                        continue;
                    }
                    parse_text_info(val, it, format_value_is_single(header, key).unwrap_or(true))
                        .and_then(|v| match v {
                            InfoValue::Integer(n) => Some(SampleValue::Integer(n)),
                            InfoValue::Float(f) => Some(SampleValue::Float(f)),
                            InfoValue::String(s) => Some(SampleValue::String(s)),
                            InfoValue::Character(c) => Some(SampleValue::Character(c)),
                            InfoValue::Flag => None,
                            InfoValue::Array(a) => Some(SampleValue::Array(match a {
                                InfoArray::Integer(v) => SampleArray::Integer(v),
                                InfoArray::Float(v) => SampleArray::Float(v),
                                InfoArray::Character(v) => SampleArray::Character(v),
                                InfoArray::String(v) => SampleArray::String(v),
                            })),
                        })
                };
                row.push(v);
            }
            rows.push(row);
        }
        *rec.samples_mut() = Samples::new(keys, rows);
    }
    Ok(())
}

fn parse_text_info(s: &str, ty: InfoType, single: bool) -> Option<InfoValue> {
    if ty == InfoType::Flag {
        return Some(InfoValue::Flag);
    }
    if ty == InfoType::String {
        if s.is_empty() {
            return None;
        }
        if single {
            return Some(InfoValue::String(s.to_owned()));
        }
        return Some(InfoValue::Array(InfoArray::String(
            s.split(',').map(|v| Some(v.to_owned())).collect(),
        )));
    }
    if s.is_empty() {
        return Some(InfoValue::Array(match ty {
            InfoType::Integer => InfoArray::Integer(Vec::new()),
            InfoType::Float => InfoArray::Float(Vec::new()),
            InfoType::Character => InfoArray::Character(Vec::new()),
            _ => unreachable!(),
        }));
    }
    if single && !s.contains(',') {
        if s == "." {
            return None;
        }
        return match ty {
            InfoType::Integer => s.parse().ok().map(InfoValue::Integer),
            InfoType::Float => s.parse().ok().map(InfoValue::Float),
            InfoType::Character => s.chars().next().map(InfoValue::Character),
            _ => Some(InfoValue::String(s.into())),
        };
    }
    Some(InfoValue::Array(match ty {
        InfoType::Integer => InfoArray::Integer(s.split(',').map(|v| v.parse().ok()).collect()),
        InfoType::Float => InfoArray::Float(s.split(',').map(|v| v.parse().ok()).collect()),
        InfoType::Character => InfoArray::Character(
            s.split(',')
                .map(|v| if v == "." { None } else { v.chars().next() })
                .collect(),
        ),
        _ => InfoArray::String(
            s.split(',')
                .map(|v| {
                    if v == "." || v.is_empty() {
                        None
                    } else {
                        Some(v.into())
                    }
                })
                .collect(),
        ),
    }))
}

fn read_next_vcf_record_buf<R: BufRead>(
    reader: &mut R,
    header: &vcf::Header,
    rec: &mut RecordBuf,
) -> io::Result<bool> {
    let mut line = Vec::new();
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            return Ok(false);
        }
        let text = decode_vcf_bytes_lossless(&line);
        if text.trim().is_empty() || text.starts_with('#') {
            continue;
        }
        parse_vcf_line_lenient(header, &text, rec)?;
        return Ok(true);
    }
}

fn read_text_header<R: BufRead>(reader: &mut R) -> io::Result<vcf::Header> {
    const HEADER_LIMIT: usize = 64 * 1024 * 1024;
    const LINE_LIMIT: usize = 1024 * 1024;
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid VCF header");
    let mut text = String::new();
    let mut total = 0;
    loop {
        // Inspect the first byte before allocating or scanning a potentially binary line.
        let first = reader.fill_buf()?.first().copied().ok_or_else(invalid)?;
        if !matches!(first, b'#' | b'\r' | b'\n') {
            return Err(invalid());
        }
        let mut line = Vec::new();
        let limit = LINE_LIMIT.min(HEADER_LIMIT - total);
        let n = reader
            .by_ref()
            .take(limit as u64 + 1)
            .read_until(b'\n', &mut line)?;
        total += n;
        if n == 0 || n > limit || line.contains(&0) {
            return Err(invalid());
        }
        if line.iter().all(|b| matches!(b, b'\r' | b'\n')) {
            continue;
        }
        if line[0] != b'#' {
            return Err(invalid());
        }
        let last = line.starts_with(b"#CHROM\t");
        text.push_str(&decode_vcf_bytes_lossless(&line));
        if last {
            return parse_header_str(&text);
        }
    }
}

fn read_bcf_header<R: Read>(reader: &mut bcf::io::Reader<R>) -> io::Result<vcf::Header> {
    catch_bcf(|| {
        let mut reader = reader.header_reader();
        if reader.read_magic_number()? != *b"BCF" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF magic",
            ));
        }
        reader.read_format_version()?;
        let mut raw = reader.raw_vcf_header_reader()?;
        let mut bytes = Vec::new();
        raw.by_ref()
            .take(64 * 1024 * 1024 + 1)
            .read_to_end(&mut bytes)?;
        if bytes.len() > 64 * 1024 * 1024 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF header",
            ));
        }
        raw.discard_to_end()?;
        parse_header_str(&decode_vcf_bytes_lossless(&bytes))
    })
}

fn read_bcf_record<R: Read>(
    reader: &mut bcf::io::Reader<R>,
    header: &vcf::Header,
    rec: &mut RecordBuf,
) -> io::Result<bool> {
    catch_bcf(|| {
        let mut raw = bcf::Record::default();
        if reader.read_record(&mut raw)? == 0 {
            return Ok(false);
        }
        decode_bcf_record(header, &raw, rec)?;
        Ok(true)
    })
}

/// Decode raw BCF without noodles' strict duplicate/empty String-array checks.
fn decode_bcf_record(
    header: &vcf::Header,
    raw: &bcf::Record,
    rec: &mut RecordBuf,
) -> io::Result<()> {
    use vcf::variant::record::samples::Sample as _;
    use vcf::variant::record::{
        AlternateBases as _, Filters as _, Ids as _, Info as _, Samples as _,
    };
    *rec = RecordBuf::default();
    *rec.reference_sequence_name_mut() = raw
        .reference_sequence_name(header.string_maps())?
        .to_owned();
    *rec.variant_start_mut() = raw.variant_start().transpose()?;
    *rec.ids_mut() = raw.ids().iter().map(str::to_owned).collect();
    *rec.reference_bases_mut() =
        decode_vcf_bytes_lossless(raw.reference_bases().as_ref()).into_owned();
    for base in raw.alternate_bases().iter() {
        rec.alternate_bases_mut()
            .as_mut()
            .push(base?.map(str::to_owned));
    }
    *rec.quality_score_mut() = raw.quality_score()?;
    for filter in raw.filters().iter(header) {
        rec.filters_mut().as_mut().insert(filter?.to_owned());
    }
    let info = raw.info();
    let bytes = info.as_ref();
    let mut offset = 0;
    for field in info.iter(header) {
        let (key, value) = field?;
        let (_, key_range) = bcf_typed_range(bytes, &mut offset)?;
        offset = key_range.end;
        let (ty, payload) = bcf_typed_range(bytes, &mut offset)?;
        offset = payload.end;
        let mut value = if ty == 7
            && header
                .infos()
                .get(key)
                .is_some_and(|m| m.ty() == InfoType::String)
        {
            let text = decode_vcf_bytes_lossless(&bytes[payload]);
            parse_text_info(
                &text,
                InfoType::String,
                info_value_is_single(header, key).unwrap_or(true),
            )
        } else {
            value.map(TryInto::try_into).transpose()?
        };
        if value.is_none() && !info_value_is_single(header, key).unwrap_or(true) {
            value = header.infos().get(key).and_then(|meta| match meta.ty() {
                InfoType::Integer => Some(InfoValue::Array(InfoArray::Integer(vec![None]))),
                InfoType::Float => Some(InfoValue::Array(InfoArray::Float(vec![None]))),
                InfoType::Character => Some(InfoValue::Array(InfoArray::Character(vec![None]))),
                _ => None,
            });
        }
        rec.info_mut().insert(key.to_owned(), value);
    }
    let samples = raw.samples()?;
    let keys = samples
        .column_names(header)
        .map(|v| v.map(str::to_owned))
        .collect::<io::Result<SampleKeys>>()?;
    let rows = samples
        .iter()
        .map(|sample| {
            sample
                .iter(header)
                .map(|v| v.and_then(|(_, value)| value.map(TryInto::try_into).transpose()))
                .collect::<io::Result<Vec<Option<SampleValue>>>>()
        })
        .collect::<io::Result<Vec<_>>>()?;
    *rec.samples_mut() = Samples::new(keys, rows);
    Ok(())
}

/// `Send`-safe VCF / VCF.gz / BCF / uncompressed-BCF sequential reader.
pub enum VariantReader {
    VcfPlain(vcf::io::Reader<BufReader<SeekableInput>>),
    VcfGz(vcf::io::Reader<bgzf::io::Reader<SeekableInput>>),
    VcfGzip(BufReader<flate2::read::MultiGzDecoder<SeekableInput>>),
    BcfGz(bcf::io::Reader<bgzf::io::Reader<SeekableInput>>),
    BcfGzip(bcf::io::Reader<BufReader<flate2::read::MultiGzDecoder<SeekableInput>>>),
    BcfPlain(bcf::io::Reader<BufReader<SeekableInput>>),
}

impl VariantReader {
    /// Open a reader from a `SeekableInput`, sniffing format unless forced, and reading the header.
    pub fn open(
        mut input: SeekableInput,
        forced_format: Option<VariantFormat>,
    ) -> io::Result<(Self, vcf::Header, VariantFormat, u64)> {
        let origin = input.stream_position().ok();
        let mut head = Vec::new();
        input.by_ref().take(18).read_to_end(&mut head)?;
        if bgzf_check_header(&head) == Some(true) {
            let size = usize::from(u16::from_le_bytes([head[16], head[17]])) + 1;
            input
                .by_ref()
                .take(size.saturating_sub(head.len()) as u64)
                .read_to_end(&mut head)?;
        }
        let gzip = head.starts_with(&[0x1f, 0x8b]) && bgzf_check_header(&head) != Some(true);
        let mut format = forced_format.unwrap_or(sniff_variant_format(&head)?);
        if !origin.is_some_and(|pos| input.seek(SeekFrom::Start(pos)).is_ok()) {
            input = SeekableInput::Prefixed(Box::new(PrefixReader::new(head, input)));
        }
        let mut reader = if gzip {
            let mut decoded = BufReader::new(flate2::read::MultiGzDecoder::new(input));
            let detected = sniff_variant_format(decoded.fill_buf()?)?;
            if detected.is_bcf() {
                format = VariantFormat::Bcf;
                Self::BcfGzip(bcf::io::Reader::from(decoded))
            } else {
                Self::VcfGzip(decoded)
            }
        } else {
            match format {
                VariantFormat::Vcf => Self::VcfPlain(vcf::io::Reader::new(BufReader::new(input))),
                VariantFormat::VcfGz => {
                    Self::VcfGz(vcf::io::Reader::new(bgzf::io::Reader::new(input)))
                }
                VariantFormat::Bcf => Self::BcfGz(bcf::io::Reader::new(input)),
                VariantFormat::BcfUncompressed => {
                    Self::BcfPlain(bcf::io::Reader::from(BufReader::new(input)))
                }
            }
        };
        let mut header = reader.read_header()?;
        // Ensure StringMaps exist even for plain VCF headers.
        let _ = sync_string_maps(&mut header);
        let data_start = reader.tell().unwrap_or(0);
        Ok((reader, header, format, data_start))
    }

    pub fn format(&self) -> VariantFormat {
        match self {
            Self::VcfPlain(_) => VariantFormat::Vcf,
            Self::VcfGz(_) | Self::VcfGzip(_) => VariantFormat::VcfGz,
            Self::BcfGz(_) | Self::BcfGzip(_) => VariantFormat::Bcf,
            Self::BcfPlain(_) => VariantFormat::BcfUncompressed,
        }
    }

    fn read_header(&mut self) -> io::Result<vcf::Header> {
        match self {
            Self::VcfPlain(r) => read_text_header(r.get_mut()),
            Self::VcfGz(r) => read_text_header(r.get_mut()),
            Self::VcfGzip(r) => read_text_header(r),
            Self::BcfGz(r) => read_bcf_header(r),
            Self::BcfGzip(r) => read_bcf_header(r),
            Self::BcfPlain(r) => read_bcf_header(r),
        }
    }

    /// Read the next record into `rec`. Returns `Ok(false)` on EOF.
    pub fn read_record(&mut self, header: &vcf::Header, rec: &mut RecordBuf) -> io::Result<bool> {
        match self {
            Self::VcfPlain(r) => read_next_vcf_record_buf(r.get_mut(), header, rec),
            Self::VcfGzip(r) => read_next_vcf_record_buf(r, header, rec),
            Self::VcfGz(r) => read_next_vcf_record_buf(r.get_mut(), header, rec),
            Self::BcfGz(r) => read_bcf_record(r, header, rec),
            Self::BcfGzip(r) => read_bcf_record(r, header, rec),
            Self::BcfPlain(r) => read_bcf_record(r, header, rec),
        }
    }

    /// Return current cursor position (virtual position for BGZF, byte offset for plain).
    pub fn tell(&mut self) -> io::Result<u64> {
        match self {
            Self::VcfPlain(r) => r.get_mut().stream_position(),
            Self::VcfGzip(_) | Self::BcfGzip(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "ordinary gzip is not seekable",
            )),
            Self::VcfGz(r) => Ok(u64::from(r.get_ref().virtual_position())),
            Self::BcfGz(r) => Ok(u64::from(r.get_ref().virtual_position())),
            Self::BcfPlain(r) => r.get_mut().stream_position(),
        }
    }

    /// Seek to a position previously returned by `tell()`.
    pub fn seek(&mut self, pos: u64) -> io::Result<u64> {
        match self {
            Self::VcfPlain(r) => r.get_mut().seek(SeekFrom::Start(pos)),
            Self::VcfGzip(_) | Self::BcfGzip(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "ordinary gzip is not seekable",
            )),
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

/// Incremental indexed query. Only index chunks and the current record are retained.
pub struct IndexedVariantQuery {
    reader: VariantReader,
    header: vcf::Header,
    chunks: std::collections::VecDeque<
        noodles::csi::binning_index::index::reference_sequence::bin::Chunk,
    >,
    end: u64,
    last_end: u64,
    contig: String,
    start: i64,
    stop: Option<i64>,
    done: bool,
}

impl Iterator for IndexedVariantQuery {
    type Item = io::Result<RecordBuf>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let result = (|| {
            loop {
                if self.end == 0 || self.reader.tell()? >= self.end {
                    let Some(chunk) = self.chunks.pop_front() else {
                        return Ok(None);
                    };
                    let start = u64::from(chunk.start()).max(self.last_end);
                    self.end = u64::from(chunk.end());
                    if start >= self.end {
                        self.end = 0;
                        continue;
                    }
                    self.reader.seek(start)?;
                }
                let mut rec = RecordBuf::default();
                if !self.reader.read_record(&self.header, &mut rec)? {
                    return Ok(None);
                }
                self.last_end = self.reader.tell()?;
                if record_overlaps(&rec, &self.contig, self.start, self.stop) {
                    return Ok(Some(rec));
                }
            }
        })();
        match result {
            Ok(Some(rec)) => Some(Ok(rec)),
            Ok(None) => {
                self.done = true;
                None
            }
            Err(e) => {
                self.done = true;
                Some(Err(e))
            }
        }
    }
}

/// Open a streaming indexed query, seeking directly to its first chunk on demand.
pub fn query_indexed_file(
    data_path: &Path,
    format: VariantFormat,
    header: &vcf::Header,
    index: &VariantIndex,
    contig: &str,
    start: Option<i64>,
    stop: Option<i64>,
) -> io::Result<IndexedVariantQuery> {
    let query = |idx: &dyn BinningIndex| -> io::Result<Vec<_>> {
        let bits = u32::from(idx.min_shift()) + 3 * u32::from(idx.depth());
        let max = 1usize
            .checked_shl(bits)
            .unwrap_or(usize::MAX)
            .saturating_sub(1)
            .min(i64::MAX as usize) as i64;
        if start.unwrap_or(0) >= max {
            return Ok(Vec::new());
        }
        let region = make_noodles_region(contig, start, Some(stop.unwrap_or(max).min(max)))?;
        let id = idx
            .header()
            .and_then(|h| h.reference_sequence_names().get_index_of(contig.as_bytes()))
            .or_else(|| {
                if format.is_bcf() {
                    header.contigs().get_index_of(contig)
                } else {
                    None
                }
            });
        match (id, region.as_ref()) {
            (Some(id), Some(r)) => idx.query(id, r.interval()),
            _ => Ok(Vec::new()),
        }
    };
    let chunks = match index {
        VariantIndex::Tabix(i) => query(i)?,
        VariantIndex::Csi(i) => query(i)?,
    };
    let input = SeekableInput::Stream(samx_core::io::open_stream(data_path)?);
    let reader = match format {
        VariantFormat::VcfGz => {
            VariantReader::VcfGz(vcf::io::Reader::new(bgzf::io::Reader::new(input)))
        }
        VariantFormat::Bcf => VariantReader::BcfGz(bcf::io::Reader::new(input)),
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "indexed fetch requires BGZF-compressed VCF or BCF",
            ));
        }
    };
    Ok(IndexedVariantQuery {
        reader,
        header: header.clone(),
        chunks: chunks.into(),
        end: 0,
        last_end: 0,
        contig: contig.into(),
        start: start.unwrap_or(0),
        stop,
        done: false,
    })
}

// ---------------------------------------------------------------------------
// Unified VariantWriter (`Send`)
// ---------------------------------------------------------------------------

/// `Send`-safe VCF / VCF.gz / BCF / uncompressed-BCF writer.
pub struct VariantWriter {
    inner: VariantWriterInner,
    header: vcf::Header,
    header_written: bool,
}

enum VariantWriterInner {
    VcfPlain(vcf::io::Writer<Box<dyn Write + Send>>),
    VcfGz(vcf::io::Writer<bgzf::io::Writer<Box<dyn Write + Send>>>),
    BcfGz(bcf::io::Writer<bgzf::io::Writer<Box<dyn Write + Send>>>),
    BcfPlain(bcf::io::Writer<Box<dyn Write + Send>>),
}

/// Encode through noodles, repairing only the REF payload it normalizes internally.
fn write_bcf_record<W: Write>(
    writer: &mut bcf::io::Writer<W>,
    header: &vcf::Header,
    rec: &RecordBuf,
) -> io::Result<()> {
    let needs_ref = rec
        .reference_bases()
        .bytes()
        .any(|b| !b"ACGTN".contains(&b));
    let needs_info = rec.info().as_ref().values().any(|v| matches!(v, Some(InfoValue::Array(InfoArray::String(v))) if v.iter().any(|s| s.as_deref() == Some(""))));
    if !needs_ref && !needs_info {
        return writer.write_variant_record(header, rec);
    }
    let mut tmp = rec.clone();
    if needs_ref {
        *tmp.reference_bases_mut() = "A".repeat(rec.reference_bases().len());
    }
    if needs_info {
        for v in tmp.info_mut().as_mut().values_mut() {
            if let Some(InfoValue::Array(InfoArray::String(values))) = v {
                let joined = values
                    .iter()
                    .map(|s| s.as_deref().unwrap_or("."))
                    .collect::<Vec<_>>()
                    .join(",");
                *v = Some(InfoValue::String(joined));
            }
        }
    }
    let mut encoder = bcf::io::Writer::from(Vec::new());
    // noodles caches string maps in the writer only when writing its header.
    encoder.write_header(header)?;
    encoder.get_mut().clear();
    encoder.write_variant_record(header, &tmp)?;
    let mut encoded = encoder.into_inner();
    if needs_ref {
        let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid encoded BCF REF");
        let mut offset = 32;
        let id = bcf_string_range(&encoded, &mut offset)?;
        offset = id.end;
        let reference = bcf_string_range(&encoded, &mut offset)?;
        if reference.len() != rec.reference_bases().len() {
            return Err(invalid());
        }
        encoded[reference].copy_from_slice(rec.reference_bases().as_bytes());
    }
    writer.get_mut().write_all(&encoded)
}

/// Locate one BCF typed string, including an extended-length integer descriptor.
fn bcf_string_range(bytes: &[u8], offset: &mut usize) -> io::Result<std::ops::Range<usize>> {
    let (ty, range) = bcf_typed_range(bytes, offset)?;
    if ty != 7 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF typed string",
        ));
    }
    Ok(range)
}

fn bcf_typed_range(bytes: &[u8], offset: &mut usize) -> io::Result<(u8, std::ops::Range<usize>)> {
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid BCF typed value");
    let descriptor = *bytes.get(*offset).ok_or_else(invalid)?;
    *offset += 1;
    let ty = descriptor & 15;
    let width = match ty {
        0 => 0,
        1 | 7 => 1,
        2 => 2,
        3 | 5 => 4,
        _ => return Err(invalid()),
    };
    let mut len = usize::from(descriptor >> 4);
    if len == 15 {
        let d = *bytes.get(*offset).ok_or_else(invalid)?;
        *offset += 1;
        if d >> 4 != 1 {
            return Err(invalid());
        }
        let width = match d & 15 {
            1 => 1,
            2 => 2,
            3 => 4,
            _ => return Err(invalid()),
        };
        let end = offset.checked_add(width).ok_or_else(invalid)?;
        let src = bytes.get(*offset..end).ok_or_else(invalid)?;
        if src.last().is_some_and(|b| b & 0x80 != 0) {
            return Err(invalid());
        }
        len = src
            .iter()
            .enumerate()
            .map(|(i, b)| usize::from(*b) << (8 * i))
            .sum();
        *offset = end;
    }
    let end = offset
        .checked_add(len.checked_mul(width).ok_or_else(invalid)?)
        .ok_or_else(invalid)?;
    if end > bytes.len() {
        return Err(invalid());
    }
    Ok((ty, *offset..end))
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

        let inner = match format {
            VariantFormat::Vcf => {
                VariantWriterInner::VcfPlain(vcf::io::Writer::new(Box::new(BufWriter::new(sink))))
            }
            VariantFormat::VcfGz => {
                let bgzf_w = build_bgzf_writer(sink, compression_level)?;
                VariantWriterInner::VcfGz(vcf::io::Writer::new(bgzf_w))
            }
            VariantFormat::Bcf => {
                let bgzf_w = build_bgzf_writer(sink, compression_level)?;
                VariantWriterInner::BcfGz(bcf::io::Writer::from(bgzf_w))
            }
            VariantFormat::BcfUncompressed => {
                VariantWriterInner::BcfPlain(bcf::io::Writer::from(sink))
            }
        };

        let writer = Self {
            inner,
            header: h.clone(),
            header_written: false,
        };
        Ok((writer, h))
    }

    /// Keep a deferred header synchronized with the Python header until the first record.
    pub fn set_deferred_header(&mut self, header: &vcf::Header) {
        if !self.header_written {
            self.header = header.clone();
        }
    }

    pub fn header_written(&self) -> bool {
        self.header_written
    }

    pub fn format(&self) -> VariantFormat {
        match &self.inner {
            VariantWriterInner::VcfPlain(_) => VariantFormat::Vcf,
            VariantWriterInner::VcfGz(_) => VariantFormat::VcfGz,
            VariantWriterInner::BcfGz(_) => VariantFormat::Bcf,
            VariantWriterInner::BcfPlain(_) => VariantFormat::BcfUncompressed,
        }
    }

    fn write_header(&mut self, header: &vcf::Header) -> io::Result<()> {
        self.header_written = true;
        match &mut self.inner {
            VariantWriterInner::VcfPlain(w) => w
                .get_mut()
                .write_all(&encode_vcf_bytes_lossless(&format_header(header)?)),
            VariantWriterInner::VcfGz(w) => w
                .get_mut()
                .write_all(&encode_vcf_bytes_lossless(&format_header(header)?)),
            VariantWriterInner::BcfGz(w) => {
                let mut h = header.clone();
                h.other_records_mut().shift_remove(HEADER_ORDER);
                h.other_records_mut().shift_remove(HEADER_SNAPSHOT);
                w.write_header(&h)
            }
            VariantWriterInner::BcfPlain(w) => {
                let mut h = header.clone();
                h.other_records_mut().shift_remove(HEADER_ORDER);
                h.other_records_mut().shift_remove(HEADER_SNAPSHOT);
                w.write_header(&h)
            }
        }
    }

    pub fn write_record(&mut self, header: &vcf::Header, rec: &RecordBuf) -> io::Result<()> {
        if !self.header_written {
            self.write_header(header)?;
        }
        // Empty String values represent htslib's empty FORMAT string in text. The
        // noodles BCF encoder accepts the equivalent missing value instead.
        let mut binary_record;
        let rec = if self.format().is_bcf()
            && rec.samples().values().any(|row| {
                row.values()
                    .iter()
                    .any(|v| matches!(v, Some(SampleValue::String(s)) if s.is_empty()))
            }) {
            binary_record = rec.clone();
            let (keys, mut rows): (SampleKeys, Vec<Vec<Option<SampleValue>>>) =
                std::mem::take(binary_record.samples_mut()).into();
            for row in &mut rows {
                for value in row {
                    if matches!(value, Some(SampleValue::String(s)) if s.is_empty()) {
                        *value = None;
                    }
                }
            }
            *binary_record.samples_mut() = Samples::new(keys, rows);
            &binary_record
        } else {
            rec
        };
        match &mut self.inner {
            VariantWriterInner::VcfPlain(w) => w
                .get_mut()
                .write_all(&encode_vcf_bytes_lossless(&format_record(header, rec)?)),
            VariantWriterInner::VcfGz(w) => w
                .get_mut()
                .write_all(&encode_vcf_bytes_lossless(&format_record(header, rec)?)),
            VariantWriterInner::BcfGz(w) => write_bcf_record(w, header, rec),
            VariantWriterInner::BcfPlain(w) => write_bcf_record(w, header, rec),
        }
    }

    pub fn flush(&mut self) -> io::Result<()> {
        match &mut self.inner {
            VariantWriterInner::VcfPlain(w) => w.get_mut().flush(),
            VariantWriterInner::VcfGz(w) => w.get_mut().flush(),
            VariantWriterInner::BcfGz(w) => w.get_mut().flush(),
            VariantWriterInner::BcfPlain(w) => w.get_mut().flush(),
        }
    }

    pub fn finish(mut self) -> io::Result<()> {
        if !self.header_written {
            self.write_header(&self.header.clone())?;
        }
        match self.inner {
            VariantWriterInner::VcfPlain(w) => {
                let mut inner = w.into_inner();
                inner.flush()
            }
            VariantWriterInner::VcfGz(w) => {
                let bgzf_w = w.into_inner();
                let mut inner = bgzf_w.finish()?;
                inner.flush()
            }
            VariantWriterInner::BcfGz(w) => {
                let bgzf_w = w.into_inner();
                let mut inner = bgzf_w.finish()?;
                inner.flush()
            }
            VariantWriterInner::BcfPlain(w) => {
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

#[cfg(test)]
mod vcf_regressions {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn lossless_vcf_codec_preserves_utf8_and_invalid_runs() {
        let valid = "NOTE=Mün";
        assert!(matches!(
            decode_vcf_bytes_lossless(valid.as_bytes()),
            Cow::Borrowed(_)
        ));
        assert!(matches!(encode_vcf_bytes_lossless(valid), Cow::Borrowed(_)));
        for raw in [
            b"NOTE=M\xfcn".as_slice(),
            b"UTF8=\xc3\xbc;BAD=\xff\xe2\x82;END=x",
        ] {
            let decoded = decode_vcf_bytes_lossless(raw);
            assert_eq!(encode_vcf_bytes_lossless(&decoded).as_ref(), raw);
        }
    }

    #[test]
    fn text_header_rejects_binary_before_reading_the_line() {
        let mut reader = Cursor::new(vec![b'A'; 2 * 1024 * 1024]);
        assert_eq!(
            read_text_header(&mut reader).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(reader.position(), 0);
        let mut reader = Cursor::new(b"##fileformat=VCFv4.2\n##source=bad\0\n#CHROM\tPOS\n");
        assert_eq!(
            read_text_header(&mut reader).unwrap_err().to_string(),
            "invalid VCF header"
        );
        let mut line = vec![b'#'; 2 * 1024 * 1024];
        line.push(b'\n');
        let mut reader = Cursor::new(line);
        assert!(read_text_header(&mut reader).is_err());
        assert_eq!(reader.position(), 1024 * 1024 + 1);
    }

    #[test]
    fn bcf_reference_and_empty_string_elements_roundtrip() -> io::Result<()> {
        let mut header = parse_header_str(concat!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n",
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequences\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        ))?;
        sync_string_maps(&mut header)?;
        for reference in [
            "R",
            "M",
            "acgt",
            "ACGTN",
            "WMRDHVSYBKwmrdhvsybk",
            "acgtacgtacgtacgtacgtacgt",
        ] {
            let mut rec = RecordBuf::default();
            parse_vcf_line_lenient(
                &header,
                &format!("chr1\t1\tlong_variant_identifier\t{reference}\tA\t.\tPASS\tCSQ=a,b,,c\n"),
                &mut rec,
            )?;
            let mut writer = bcf::io::Writer::from(Vec::new());
            writer.write_header(&header)?;
            writer.get_mut().clear();
            write_bcf_record(&mut writer, &header, &rec)?;
            let mut reader = bcf::io::Reader::from(Cursor::new(writer.into_inner()));
            let mut decoded = RecordBuf::default();
            assert!(read_bcf_record(&mut reader, &header, &mut decoded)?);
            assert_eq!(decoded.reference_bases(), reference);
            assert_eq!(
                format_record(&header, &decoded)?,
                format_record(&header, &rec)?
            );
        }
        Ok(())
    }

    fn text_header() -> vcf::Header {
        parse_header_str(concat!(
            "##fileformat=VCFv4.2\n",
            "##source=first\n",
            "##contig=<ID=chr1>\n",
            "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"note\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        ))
        .unwrap()
    }

    #[test]
    fn literal_text_roundtrip_including_trailing_missing_format() {
        let header = text_header();
        let line = "chr1\t200\tid%Mün\tR\tM\t50\tPASS\tNOTE=a%3Db50%Mün\tGT:DP\t0|1:.\n";
        let rec = parse_record_line(&header, line).unwrap();
        assert_eq!(rec.reference_bases(), "R");
        assert_eq!(
            rec.info().get("NOTE"),
            Some(Some(&InfoValue::String("a%3Db50%Mün".into())))
        );
        assert_eq!(format_record(&header, &rec).unwrap(), line);
    }

    #[test]
    fn duplicate_headers_and_spaced_attributes_preserve_source_order() {
        let text = concat!(
            "##fileformat=VCFv4.2\n##source=before\n",
            "##INFO=<ID=X, Number=1, Type=Integer, Description=\"first\">\n",
            "##fileDate=20261219\n",
            "##INFO=<ID=X,Number=1,Type=String,Description=\"ignored\">\n",
            "##contig=<ID=c,length=100,assembly=b37,md5=abc>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        );
        let h = parse_header_str(text).unwrap();
        assert_eq!(h.infos()["X"].ty(), InfoType::Integer);
        let formatted = format_header(&h).unwrap();
        assert_eq!(formatted.matches("##INFO=").count(), 1);
        assert!(formatted.find("##source").unwrap() < formatted.find("##INFO").unwrap());
        assert!(formatted.find("##INFO").unwrap() < formatted.find("##fileDate").unwrap());
        assert!(formatted.contains("assembly=b37,md5=abc"));
        assert!(h.filters().contains_key("PASS"));
        assert!(!formatted.contains(HEADER_ORDER));
        let mut changed = h;
        *changed.contigs_mut().get_mut("c").unwrap().length_mut() = Some(200);
        assert!(format_header(&changed).unwrap().contains("length=200"));
    }

    #[test]
    fn mixed_phasing_and_haploid_missing_match_htslib() {
        let h = text_header();
        for (gt, expected) in [
            ("0|1/2", false),
            ("0|1|2", true),
            (".", true),
            ("./.", false),
        ] {
            let rec =
                parse_record_line(&h, &format!("chr1\t1\t.\tA\tG,T\t.\t.\t.\tGT\t{gt}\n")).unwrap();
            let Some(Some(SampleValue::Genotype(gt))) = sample_get(&rec, 0, "GT") else {
                panic!("missing GT")
            };
            assert_eq!(genotype_is_phased(gt), expected);
        }
    }

    struct ForwardOnly(Cursor<Vec<u8>>);
    impl Read for ForwardOnly {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            self.0.read(buf)
        }
    }
    impl Seek for ForwardOnly {
        fn seek(&mut self, _: SeekFrom) -> io::Result<u64> {
            Err(io::ErrorKind::Unsupported.into())
        }
    }

    #[test]
    fn regular_gzip_and_nonseekable_sniffing() {
        let text = format_header(&text_header()).unwrap()
            + "chr1\t1\t.\tR\tM\t.\t.\tNOTE=a%3Db\tGT:DP\t.:.\n";
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(text.as_bytes()).unwrap();
        let compressed = encoder.finish().unwrap();
        assert_eq!(
            sniff_variant_format(&compressed).unwrap(),
            VariantFormat::VcfGz
        );
        for bytes in [text.into_bytes(), compressed] {
            let input = SeekableInput::Custom(Box::new(ForwardOnly(Cursor::new(bytes))));
            let (mut reader, header, _, _) = VariantReader::open(input, None).unwrap();
            let mut rec = RecordBuf::default();
            assert!(reader.read_record(&header, &mut rec).unwrap());
            assert_eq!(rec.reference_bases(), "R");
            assert!(!reader.read_record(&header, &mut rec).unwrap());
        }
    }
}
