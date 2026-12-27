//! Pure-Rust VCF / BCF variant readers, writers, header helpers, and indexed query layer.
//!
//! Built on top of `noodles-vcf`, `noodles-bcf`, `noodles-bgzf`, `noodles-tabix`, and
//! `noodles-csi`, with format sniffing, `pysam`-compatible mode parsing, header mutation,
//! record coordinate/INFO/FORMAT helpers, and `Send`-safe stream abstractions suitable for
//! PyO3 `#[pymodule(gil_used = false)]`.

use std::borrow::Cow;
use std::collections::{HashMap, VecDeque};
use std::io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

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

/// Private-use escape sentinel used by `decode_vcf_bytes_lossless` /
/// `encode_vcf_bytes_lossless` so raw non-UTF-8 bytes round-trip losslessly
/// without colliding with valid UTF-8 `U+E080..=U+E0FF` code points.
const BYTE_ESC: char = '\u{E000}';
/// Internal marker for an empty element inside a FORMAT string array (`a,,c`)
/// so `noodles-bcf` accepts it before `rewrite_bcf_record_strings` strips it.
const EMPTY_ELEM_MARK: &str = "\u{E000}\u{E001}";

/// Preserve invalid UTF-8 bytes while keeping valid UTF-8 (without `U+E000`) on
/// a zero-copy borrowed fast path.
pub fn decode_vcf_bytes_lossless(mut bytes: &[u8]) -> Cow<'_, str> {
    if let Ok(s) = std::str::from_utf8(bytes)
        && !s.contains(BYTE_ESC)
    {
        return Cow::Borrowed(s);
    }
    let mut out = String::with_capacity(bytes.len());
    loop {
        match std::str::from_utf8(bytes) {
            Ok(s) => {
                for ch in s.chars() {
                    if ch == BYTE_ESC {
                        out.push(BYTE_ESC);
                        out.push(BYTE_ESC);
                    } else {
                        out.push(ch);
                    }
                }
                break;
            }
            Err(err) => {
                let (valid, rest) = bytes.split_at(err.valid_up_to());
                for ch in std::str::from_utf8(valid)
                    .expect("validated UTF-8 prefix")
                    .chars()
                {
                    if ch == BYTE_ESC {
                        out.push(BYTE_ESC);
                        out.push(BYTE_ESC);
                    } else {
                        out.push(ch);
                    }
                }
                let n = err.error_len().unwrap_or(rest.len());
                for &b in &rest[..n] {
                    out.push(BYTE_ESC);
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
    if !s.contains(BYTE_ESC) {
        return Cow::Borrowed(s.as_bytes());
    }
    let mut out = Vec::with_capacity(s.len());
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c == BYTE_ESC {
            match chars.next() {
                Some(BYTE_ESC) => {
                    out.extend_from_slice(BYTE_ESC.encode_utf8(&mut [0; 4]).as_bytes());
                }
                Some(next) if (0xe080..=0xe0ff).contains(&(next as u32)) => {
                    out.push((next as u32 - 0xe000) as u8);
                }
                Some(other) => {
                    out.extend_from_slice(BYTE_ESC.encode_utf8(&mut [0; 4]).as_bytes());
                    out.extend_from_slice(other.encode_utf8(&mut [0; 4]).as_bytes());
                }
                None => {
                    out.extend_from_slice(BYTE_ESC.encode_utf8(&mut [0; 4]).as_bytes());
                }
            }
        } else {
            out.extend_from_slice(c.encode_utf8(&mut [0; 4]).as_bytes());
        }
    }
    Cow::Owned(out)
}

/// Unescape both lossless raw-byte escapes (`U+E000` + `U+E080..=U+E0FF`) and
/// internal empty-element markers (`U+E000` + `U+E001`) for binary BCF payloads.
fn unescape_bcf_string_bytes(bytes: &[u8]) -> Cow<'_, [u8]> {
    const ESC_UTF8: [u8; 3] = [0xee, 0x80, 0x80];
    if !bytes.windows(3).any(|w| w == ESC_UTF8) {
        return Cow::Borrowed(bytes);
    }
    let Ok(s) = std::str::from_utf8(bytes) else {
        return Cow::Borrowed(bytes);
    };
    let mut out = Vec::with_capacity(bytes.len());
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c == BYTE_ESC {
            match chars.next() {
                Some(BYTE_ESC) => {
                    out.extend_from_slice(BYTE_ESC.encode_utf8(&mut [0; 4]).as_bytes());
                }
                Some('\u{E001}') => {
                    // Empty string element inside a FORMAT string array -> 0 bytes.
                }
                Some(next) if (0xe080..=0xe0ff).contains(&(next as u32)) => {
                    out.push((next as u32 - 0xe000) as u8);
                }
                Some(other) => {
                    out.extend_from_slice(BYTE_ESC.encode_utf8(&mut [0; 4]).as_bytes());
                    out.extend_from_slice(other.encode_utf8(&mut [0; 4]).as_bytes());
                }
                None => {
                    out.extend_from_slice(BYTE_ESC.encode_utf8(&mut [0; 4]).as_bytes());
                }
            }
        } else {
            out.extend_from_slice(c.encode_utf8(&mut [0; 4]).as_bytes());
        }
    }
    Cow::Owned(out)
}

fn catch_bcf<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    crate::tabix::catch_index_silent(f).map_err(|e| {
        if e.kind() == io::ErrorKind::InvalidData && e.to_string() == "corrupt or invalid index" {
            io::Error::new(io::ErrorKind::InvalidData, "invalid BCF data")
        } else {
            e
        }
    })
}

fn catch_index<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    crate::tabix::catch_index_silent(f)
}

// ---------------------------------------------------------------------------
// Header helpers
// ---------------------------------------------------------------------------

/// Maximum explicit `IDX=` accepted on VCF/BCF header records.
///
/// `noodles::vcf::header::StringMap` stores entries in a dense `Vec<Option<String>>`
/// indexed by `IDX`, so an unvalidated `IDX=2_000_000_000` allocates ~48 GiB per map.
/// Capping at 1,048,576 matches our ~1M header-line budget (<=24 MiB worst case per map).
const MAX_HEADER_IDX: usize = 1_048_576;

fn validate_header_idx(idx: Option<usize>) -> io::Result<()> {
    if let Some(i) = idx
        && i >= MAX_HEADER_IDX
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("VCF/BCF header IDX={i} exceeds safety limit ({MAX_HEADER_IDX})"),
        ));
    }
    Ok(())
}

fn validate_entry_idx(entry: &vcf::header::parser::Entry<'_>) -> io::Result<()> {
    let idx = match entry {
        vcf::header::parser::Entry::Contig(_, m) => m.idx(),
        vcf::header::parser::Entry::Filter(_, m) => m.idx(),
        vcf::header::parser::Entry::Format(_, m) => m.idx(),
        vcf::header::parser::Entry::Info(_, m) => m.idx(),
        _ => None,
    };
    validate_header_idx(idx)
}

fn validate_header_indices(header: &vcf::Header) -> io::Result<()> {
    for m in header.contigs().values() {
        validate_header_idx(m.idx())?;
    }
    for m in header.filters().values() {
        validate_header_idx(m.idx())?;
    }
    for m in header.infos().values() {
        validate_header_idx(m.idx())?;
    }
    for m in header.formats().values() {
        validate_header_idx(m.idx())?;
    }
    Ok(())
}

/// Ensure `header.string_maps` is synchronized with contigs, INFO, FILTER, and FORMAT maps.
pub fn sync_string_maps(header: &mut vcf::Header) -> io::Result<()> {
    validate_header_indices(header)?;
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
    let trimmed = text.trim_start_matches(['\r', '\n']);
    let has_fileformat = trimmed.starts_with("##fileformat=")
        || trimmed.lines().any(|l| l.starts_with("##fileformat="));
    let mut parser = vcf::header::Parser::default();
    let mut string_maps = StringMaps::default();
    let mut order_buf = String::with_capacity(trimmed.len() + 64);
    // htslib installs PASS before processing input declarations, keeping its standard description.
    let pass = "##FILTER=<ID=PASS,Description=\"All filters passed\">";
    let mut saw_fileformat = false;
    let mut has_chrom = false;

    let mut parse_line = |l: &str| -> io::Result<()> {
        if l.starts_with("##fileformat=") {
            if saw_fileformat {
                return Ok(());
            }
            saw_fileformat = true;
            parser
                .parse_partial(l.as_bytes())
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            parser
                .parse_partial(pass.as_bytes())
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            order_buf.push_str(l);
            order_buf.push('\n');
            order_buf.push_str(pass);
            order_buf.push('\n');
            return Ok(());
        }
        if l.starts_with("#CHROM\t") || l == "#CHROM" {
            has_chrom = true;
        }
        match parser.parse_partial(l.as_bytes()) {
            Ok(entry) => {
                validate_entry_idx(&entry)?;
                let _ = string_maps.insert_entry(&entry);
                if l.starts_with("##") {
                    order_buf.push_str(l);
                    order_buf.push('\n');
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
        Ok(())
    };

    if !has_fileformat {
        parse_line("##fileformat=VCFv4.2")?;
    }
    for raw_line in trimmed.lines() {
        let stripped = raw_line.strip_suffix('\r').unwrap_or(raw_line);
        if stripped.is_empty() {
            continue;
        }
        // htslib ignores malformed `##key` meta lines missing `=` (e.g., `##empty`).
        if stripped.starts_with("##") && !stripped.contains('=') {
            continue;
        }
        let normalized = normalize_header_line(stripped);
        parse_line(normalized.as_ref())?;
    }
    drop(parse_line);
    if !has_chrom {
        let chrom_line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        let entry = parser
            .parse_partial(chrom_line.as_bytes())
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let _ = string_maps.insert_entry(&entry);
    }

    let mut header = parser
        .finish()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    *header.string_maps_mut() = string_maps;
    // Retain a compact canonical snapshot (1 String instead of N line allocations)
    // so mutations never emit stale source attributes.
    let mut canonical = Vec::with_capacity(trimmed.len() + 64);
    vcf::io::Writer::new(&mut canonical).write_header(&header)?;
    let canonical_str = match String::from_utf8(canonical) {
        Ok(s) => s,
        Err(e) => String::from_utf8_lossy(e.as_bytes()).into_owned(),
    };
    header.other_records_mut().insert(
        HEADER_SNAPSHOT.parse().unwrap(),
        vcf::header::record::value::Collection::Unstructured(vec![canonical_str]),
    );
    // Carry source order through Header clones as a single compact String without per-line Vec allocs.
    header.other_records_mut().insert(
        HEADER_ORDER.parse().unwrap(),
        vcf::header::record::value::Collection::Unstructured(vec![order_buf]),
    );
    // Do NOT overwrite `header.string_maps()` with `StringMaps::try_from(&header)` here:
    // `parser.finish()` already built the exact line-order / IDX=-respecting dictionary
    // matching htslib, whereas `StringMaps::try_from` regroups into INFO->FILTER->FORMAT
    // when IDX= tags are absent.
    Ok(header)
}

/// Remove internal formatting caches from a read-only decoding header snapshot (`raw_header`).
pub fn strip_header_internal_caches(header: &mut vcf::Header) {
    header.other_records_mut().shift_remove(HEADER_ORDER);
    header.other_records_mut().shift_remove(HEADER_SNAPSHOT);
}

/// htslib permits spaces before structured attribute names, omitting `Description=` on
/// `##INFO`/`##FORMAT`/`##FILTER`/`##ALT` declarations, negative `Number=` (e.g., `-1`),
/// and non-canonical/lowercase `Type=` values (coerced to `String`).
fn normalize_header_line(line: &str) -> Cow<'_, str> {
    let bytes = line.as_bytes();
    if !line.contains("=<") {
        return Cow::Borrowed(line);
    }
    let is_info_or_fmt = line.starts_with("##INFO=<") || line.starts_with("##FORMAT=<");
    let needs_desc =
        (is_info_or_fmt || line.starts_with("##FILTER=<") || line.starts_with("##ALT=<"))
            && line.ends_with('>')
            && !structured_has_attr(line, "Description");
    // Zero-alloc fast check: most structured header lines have no whitespace after ',', '<', '='.
    let mut needs_ws_norm = false;
    for i in 0..bytes.len().saturating_sub(1) {
        if matches!(bytes[i], b',' | b'<' | b'=') && bytes[i + 1].is_ascii_whitespace() {
            needs_ws_norm = true;
            break;
        }
    }
    let needs_type_or_num =
        is_info_or_fmt && line.ends_with('>') && structured_needs_type_or_number_norm(line);
    if !needs_ws_norm && !needs_desc && !needs_type_or_num {
        return Cow::Borrowed(line);
    }
    let mut out = if needs_ws_norm {
        let mut s = String::with_capacity(line.len() + 20);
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
            s.push(c);
            skip_space = !quoted && (c == ',' || c == '<' || c == '=');
            escaped = c == '\\' && !escaped;
        }
        s
    } else {
        let mut s = String::with_capacity(line.len() + 20);
        s.push_str(line);
        s
    };
    if needs_type_or_num {
        out = normalize_structured_type_and_number(&out);
    }
    if needs_desc && out.ends_with('>') {
        out.pop();
        if !out.ends_with('<') {
            out.push(',');
        }
        out.push_str("Description=\"\">");
    }
    Cow::Owned(out)
}

fn is_canonical_vcf_type(val: &str) -> bool {
    matches!(val, "Integer" | "Float" | "Flag" | "Character" | "String")
}

fn is_negative_number(val: &str) -> bool {
    val.strip_prefix('-')
        .is_some_and(|rest| !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()))
}

fn structured_needs_type_or_number_norm(line: &str) -> bool {
    let Some((_, rest)) = line.split_once("=<") else {
        return false;
    };
    let Some(body) = rest.strip_suffix('>') else {
        return false;
    };
    let bytes = body.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let key_start = i;
        while i < bytes.len() && bytes[i] != b'=' && bytes[i] != b',' {
            i += 1;
        }
        let key = body[key_start..i].trim();
        if i >= bytes.len() || bytes[i] != b'=' {
            while i < bytes.len() && bytes[i] != b',' {
                i += 1;
            }
            if i < bytes.len() {
                i += 1;
            }
            continue;
        }
        i += 1; // skip '='
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i < bytes.len() && bytes[i] == b'"' {
            i += 1;
            let mut esc = false;
            while i < bytes.len() {
                if esc {
                    esc = false;
                } else if bytes[i] == b'\\' {
                    esc = true;
                } else if bytes[i] == b'"' {
                    i += 1;
                    break;
                }
                i += 1;
            }
            while i < bytes.len() && bytes[i] != b',' {
                i += 1;
            }
            if i < bytes.len() {
                i += 1;
            }
            continue;
        }
        let val_start = i;
        while i < bytes.len() && bytes[i] != b',' {
            i += 1;
        }
        let val = body[val_start..i].trim();
        if (key == "Type" && !is_canonical_vcf_type(val))
            || (key == "Number" && is_negative_number(val))
        {
            return true;
        }
        if i < bytes.len() {
            i += 1;
        }
    }
    false
}

fn normalize_structured_type_and_number(line: &str) -> String {
    let Some((prefix, rest)) = line.split_once("=<") else {
        return line.to_owned();
    };
    let Some(body) = rest.strip_suffix('>') else {
        return line.to_owned();
    };
    let mut out = String::with_capacity(line.len() + 8);
    out.push_str(prefix);
    out.push_str("=<");
    let bytes = body.as_bytes();
    let mut i = 0;
    let mut first = true;
    while i < bytes.len() {
        if !first {
            out.push(',');
        }
        first = false;
        let seg_start = i;
        while i < bytes.len() && bytes[i] != b'=' && bytes[i] != b',' {
            i += 1;
        }
        let key = body[seg_start..i].trim();
        if i >= bytes.len() || bytes[i] != b'=' {
            while i < bytes.len() && bytes[i] != b',' {
                i += 1;
            }
            out.push_str(&body[seg_start..i]);
            if i < bytes.len() {
                i += 1;
            }
            continue;
        }
        let eq_pos = i;
        i += 1;
        if i < bytes.len() && bytes[i] == b'"' {
            i += 1;
            let mut esc = false;
            while i < bytes.len() {
                if esc {
                    esc = false;
                } else if bytes[i] == b'\\' {
                    esc = true;
                } else if bytes[i] == b'"' {
                    i += 1;
                    break;
                }
                i += 1;
            }
            while i < bytes.len() && bytes[i] != b',' {
                i += 1;
            }
            out.push_str(&body[seg_start..i]);
            if i < bytes.len() {
                i += 1;
            }
            continue;
        }
        let val_start = i;
        while i < bytes.len() && bytes[i] != b',' {
            i += 1;
        }
        let val = body[val_start..i].trim();
        if key == "Type" && !is_canonical_vcf_type(val) {
            out.push_str(&body[seg_start..=eq_pos]);
            out.push_str("String");
        } else if key == "Number" && is_negative_number(val) {
            out.push_str(&body[seg_start..=eq_pos]);
            out.push('.');
        } else {
            out.push_str(&body[seg_start..i]);
        }
        if i < bytes.len() {
            i += 1;
        }
    }
    out.push('>');
    out
}

fn structured_has_attr(line: &str, target: &str) -> bool {
    let Some((_, rest)) = line.split_once("=<") else {
        return false;
    };
    let Some(body) = rest.strip_suffix('>') else {
        return false;
    };
    let mut quoted = false;
    let mut escaped = false;
    let mut at_key_start = true;
    let bytes = body.as_bytes();
    let tbytes = target.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        let b = bytes[i];
        if quoted {
            if escaped {
                escaped = false;
            } else if b == b'\\' {
                escaped = true;
            } else if b == b'"' {
                quoted = false;
            }
            i += 1;
            continue;
        }
        if at_key_start {
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if bytes[i..].starts_with(tbytes) {
                let mut j = i + tbytes.len();
                while j < bytes.len() && bytes[j].is_ascii_whitespace() {
                    j += 1;
                }
                if j < bytes.len() && bytes[j] == b'=' {
                    return true;
                }
            }
            at_key_start = false;
            continue;
        }
        if b == b'"' {
            quoted = true;
        } else if b == b',' {
            at_key_start = true;
        }
        i += 1;
    }
    false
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
    let lines: Vec<&str> = text.lines().collect();
    let mut result = String::with_capacity(text.len());
    if let Some(vcf::header::record::value::Collection::Unstructured(order)) = order {
        let mut line_queues: HashMap<&str, VecDeque<usize>> = HashMap::with_capacity(lines.len());
        for (idx, line) in lines.iter().enumerate() {
            line_queues
                .entry(header_line_key(line))
                .or_default()
                .push_back(idx);
        }
        let mut snap_first: HashMap<&str, &str> = HashMap::with_capacity(lines.len());
        for snap_chunk in &snapshot {
            for snap in snap_chunk.lines() {
                snap_first.entry(header_line_key(snap)).or_insert(snap);
            }
        }
        let mut used = vec![false; lines.len()];
        for old_chunk in &order {
            for old in old_chunk.lines() {
                let key = header_line_key(old);
                if let Some(i) = line_queues.get_mut(key).and_then(VecDeque::pop_front) {
                    used[i] = true;
                    let current = lines[i];
                    let unchanged = snap_first.get(key).is_none_or(|&l| l == current);
                    result.push_str(&without_header_idx(if unchanged { old } else { current }));
                    result.push('\n');
                }
            }
        }
        for (i, line) in lines.iter().enumerate() {
            if !used[i] {
                result.push_str(&without_header_idx(line));
                result.push('\n');
            }
        }
    } else {
        for line in lines {
            result.push_str(&without_header_idx(line));
            result.push('\n');
        }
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

fn classify_alt_variant_type(ref_bases: &str, alt: &str) -> &'static str {
    if alt == "*" {
        "OVERLAP"
    } else if alt == "<NON_REF>" || alt == "<*>" {
        "REF"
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
        out.push(classify_alt_variant_type(ref_bases, alt));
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
        let bytes = std::fs::read(path)?;
        crate::tabix::validate_tbi_csi_bytes(&bytes)?;
        let ext = path
            .extension()
            .and_then(|e| e.to_str())
            .map(|s| s.to_ascii_lowercase());
        catch_index(|| match ext.as_deref() {
            Some("tbi") => tabix::io::Reader::new(Cursor::new(&bytes))
                .read_index()
                .map(Self::Tabix),
            Some("csi") => csi::io::Reader::new(Cursor::new(&bytes))
                .read_index()
                .map(Self::Csi),
            _ => {
                // Fall back to trying TBI first, then CSI.
                tabix::io::Reader::new(Cursor::new(&bytes))
                    .read_index()
                    .map(Self::Tabix)
                    .or_else(|_| {
                        csi::io::Reader::new(Cursor::new(&bytes))
                            .read_index()
                            .map(Self::Csi)
                    })
            }
        })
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
        if ty == InfoType::Character {
            return s.chars().next().map(InfoValue::Character);
        }
        if s == "." {
            return None;
        }
        return match ty {
            InfoType::Integer => s.parse().ok().map(InfoValue::Integer),
            InfoType::Float => s.parse().ok().map(InfoValue::Float),
            InfoType::Character => unreachable!(),
            _ => Some(InfoValue::String(s.into())),
        };
    }
    Some(InfoValue::Array(match ty {
        InfoType::Integer => InfoArray::Integer(s.split(',').map(|v| v.parse().ok()).collect()),
        InfoType::Float => InfoArray::Float(s.split(',').map(|v| v.parse().ok()).collect()),
        InfoType::Character => InfoArray::Character(
            s.split(',')
                .map(|v| if v.is_empty() { None } else { v.chars().next() })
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

fn is_valid_vcf_header_prefix(line: &[u8]) -> bool {
    if line.starts_with(b"#CHROM\t") {
        return true;
    }
    if let Some(rest) = line.strip_prefix(b"##") {
        let scan = &rest[..rest.len().min(256)];
        if let Some(eq) = scan.iter().position(|&b| b == b'=') {
            return eq > 0
                && scan[..eq]
                    .iter()
                    .all(|&b| b > 0x20 && b < 0x7f && b != b'#');
        }
        // Accept short bare `##key` lines (e.g., `##empty`) that htslib ignores leniently,
        // while still rejecting `###...` bombs and unbounded non-VCF lines within 256 bytes.
        if let Some(nl) = scan.iter().position(|&b| matches!(b, b'\r' | b'\n')) {
            return nl > 0
                && scan[..nl]
                    .iter()
                    .all(|&b| b > 0x20 && b < 0x7f && b != b'#');
        }
    }
    false
}

fn read_text_header<R: BufRead>(reader: &mut R) -> io::Result<vcf::Header> {
    const HEADER_LIMIT: usize = 512 * 1024 * 1024;
    const LINE_LIMIT: usize = 256 * 1024 * 1024;
    const LINE_OVERHEAD: usize = 512;
    const MAX_BLANK_LINES: usize = 16;
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid VCF header");
    let mut text = String::new();
    let mut total = 0usize;
    let mut line_count = 0usize;
    let mut blank_lines = 0usize;
    loop {
        // Inspect the first byte before allocating or scanning a potentially binary line.
        let first = reader.fill_buf()?.first().copied().ok_or_else(invalid)?;
        if matches!(first, b'\r' | b'\n') {
            blank_lines += 1;
            if blank_lines > MAX_BLANK_LINES {
                return Err(invalid());
            }
            let mut blank = Vec::new();
            let n = reader.by_ref().take(64).read_until(b'\n', &mut blank)?;
            if n == 0 || !blank.iter().all(|b| matches!(b, b'\r' | b'\n')) {
                return Err(invalid());
            }
            continue;
        }
        if first != b'#' {
            return Err(invalid());
        }
        line_count += 1;
        let overhead_budget = HEADER_LIMIT
            .checked_sub(total.saturating_add(line_count.saturating_mul(LINE_OVERHEAD)))
            .ok_or_else(invalid)?;
        let line_cap = LINE_LIMIT.min(overhead_budget);
        let mut line = Vec::new();
        let mut prefix_checked = false;
        loop {
            let avail = reader.fill_buf()?;
            if avail.is_empty() {
                return Err(invalid());
            }
            let max_step = if !prefix_checked { 258 } else { 65_536 };
            let window = &avail[..avail.len().min(max_step)];
            let newline_pos = window.iter().position(|&b| b == b'\n');
            let take_len = newline_pos.map_or(window.len(), |p| p + 1);
            let slice = &window[..take_len];
            if slice.contains(&0) {
                return Err(invalid());
            }
            if line.len().saturating_add(take_len) > line_cap {
                return Err(invalid());
            }
            line.extend_from_slice(slice);
            reader.consume(take_len);
            if !prefix_checked && (newline_pos.is_some() || line.len() >= 258) {
                if !is_valid_vcf_header_prefix(&line) {
                    return Err(invalid());
                }
                prefix_checked = true;
            }
            if newline_pos.is_some() {
                break;
            }
        }
        if !prefix_checked && !is_valid_vcf_header_prefix(&line) {
            return Err(invalid());
        }
        total += line.len();
        let last = line.starts_with(b"#CHROM\t");
        text.push_str(&decode_vcf_bytes_lossless(&line));
        if last {
            return parse_header_str(&text);
        }
    }
}

fn read_bcf_header<R: Read>(reader: &mut bcf::io::Reader<R>) -> io::Result<vcf::Header> {
    const BCF_HEADER_LIMIT: usize = 512 * 1024 * 1024;
    const BCF_LINE_LIMIT: usize = 256 * 1024 * 1024;
    const BCF_LINE_OVERHEAD: usize = 512;
    catch_bcf(|| {
        {
            let mut header_reader = reader.header_reader();
            if header_reader.read_magic_number()? != *b"BCF" {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid BCF magic",
                ));
            }
            header_reader.read_format_version()?;
        }
        let inner = reader.get_mut();
        let mut l_text_buf = [0u8; 4];
        inner.read_exact(&mut l_text_buf)?;
        let l_text = u32::from_le_bytes(l_text_buf) as usize;
        if l_text == 0 || l_text > BCF_HEADER_LIMIT {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF header",
            ));
        }
        let mut bytes = Vec::new();
        let mut remaining = l_text;
        let mut line_count = 0usize;
        let mut cur_line_len = 0usize;
        let mut reached_nul = false;
        let mut chunk = [0u8; 64 * 1024];
        while remaining > 0 {
            let to_read = remaining.min(chunk.len());
            let n = match inner.read(&mut chunk[..to_read]) {
                Ok(0) => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BCF header",
                    ));
                }
                Ok(n) => n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            };
            remaining -= n;
            if !reached_nul {
                let slice = &chunk[..n];
                let text_part = if let Some(nul_pos) = slice.iter().position(|&b| b == 0) {
                    reached_nul = true;
                    &slice[..nul_pos]
                } else {
                    slice
                };
                for &b in text_part {
                    if b == b'\n' {
                        line_count += 1;
                        cur_line_len = 0;
                    } else {
                        cur_line_len += 1;
                        if cur_line_len > BCF_LINE_LIMIT {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BCF header",
                            ));
                        }
                    }
                }
                bytes.extend_from_slice(text_part);
                if bytes.len() > BCF_HEADER_LIMIT
                    || bytes
                        .len()
                        .saturating_add(line_count.saturating_mul(BCF_LINE_OVERHEAD))
                        > BCF_HEADER_LIMIT
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF header",
                    ));
                }
            }
        }
        parse_header_str(&decode_vcf_bytes_lossless(&bytes))
    })
}

/// Stack-allocated genotype for ploidy <= 4 (zero heap allocation on the hot path),
/// spilling to `Vec` only for polyploid (> 4) genotypes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SmallGt {
    Inline {
        alleles: [Option<usize>; 4],
        len: u8,
        phased: bool,
    },
    Heap {
        alleles: Vec<Option<usize>>,
        phased: bool,
    },
}

impl SmallGt {
    #[inline]
    pub fn as_slice(&self) -> &[Option<usize>] {
        match self {
            Self::Inline { alleles, len, .. } => &alleles[..usize::from(*len)],
            Self::Heap { alleles, .. } => alleles.as_slice(),
        }
    }

    #[inline]
    pub fn is_phased(&self) -> bool {
        match self {
            Self::Inline { phased, .. } | Self::Heap { phased, .. } => *phased,
        }
    }
}

/// Precomputed immutable header metadata shared (`Arc`) across lazy records from one `VariantFile`.
#[derive(Clone)]
pub struct BcfHeaderCache {
    pub raw_header: Arc<vcf::Header>,
    pub end_key_idx: Option<usize>,
    /// Bitmask per BCF string-map index: bit 0 = FILTER, bit 1 = INFO, bit 2 = FORMAT.
    pub key_flags: Arc<[u8]>,
    /// True iff `raw_header.string_maps().contigs()` matches `raw_header.contigs()` 1-to-1.
    pub contigs_identity: bool,
}

impl BcfHeaderCache {
    pub fn new(raw_header: Arc<vcf::Header>) -> Self {
        const MAX_FLAG_TABLE: usize = 65_536;
        let strings = raw_header.string_maps().strings();
        let end_key_idx = strings.get_index_of("END");
        let mut flags: Vec<u8> = Vec::new();
        let mut mark = |name: &str, bit: u8| {
            if let Some(idx) = strings.get_index_of(name)
                && idx < MAX_FLAG_TABLE
            {
                if flags.len() <= idx {
                    flags.resize(idx + 1, 0);
                }
                flags[idx] |= bit;
            }
        };
        for name in raw_header.filters().keys() {
            mark(name, 1);
        }
        for name in raw_header.infos().keys() {
            mark(name, 2);
        }
        for name in raw_header.formats().keys() {
            mark(name, 4);
        }
        let map_contigs = raw_header.string_maps().contigs();
        let contigs_identity = raw_header
            .contigs()
            .keys()
            .enumerate()
            .all(|(i, name)| map_contigs.get_index(i) == Some(name.as_str()));
        Self {
            raw_header,
            end_key_idx,
            key_flags: flags.into(),
            contigs_identity,
        }
    }
}

/// Lazy binary BCF record backed by a single contiguous `[shared][indiv]` byte buffer.
///
/// Framing, contig/string-map indices, `n_sample`, `n_fmt`, duplicate FORMAT keys, and the
/// 16M sample-format cell cap are validated eagerly on read; INFO and FORMAT payloads are
/// decoded on demand per accessed key/sample or materialized into `RecordBuf` only when
/// mutated or serialized.
#[derive(Clone)]
pub struct RawBcfRecord {
    pub data: Vec<u8>,
    pub l_shared: usize,
    pub id_range: (u32, u32),
    pub ref_range: (u32, u32),
    pub filter_off: usize,
    pub info_off: usize,
    pub has_undeclared: bool,
    pub cache: BcfHeaderCache,
    pub subset: Option<Arc<[usize]>>,
}

/// Lazy plain-text VCF record backed by the raw line bytes (stripped of `\r`/`\n`) and
/// pre-scanned tab offsets for columns 0..=8.
#[derive(Clone)]
pub struct RawVcfRecord {
    pub line: Vec<u8>,
    pub tabs: [u32; 9],
    /// 8 = 8 columns (no FORMAT), 9 = 9 columns (FORMAT only), 10 = FORMAT + >=1 sample.
    pub col_kind: u8,
    pub pos_1based: u64,
    pub is_clean_utf8: bool,
    pub raw_header: Arc<vcf::Header>,
    pub subset: Option<Arc<[usize]>>,
}

/// Unified lazy variant record yielded by `VariantReader::read_raw_record`.
#[derive(Clone)]
pub enum RawVariantRecord {
    Bcf(RawBcfRecord),
    Vcf(RawVcfRecord),
}

impl RawVariantRecord {
    pub fn materialize(&self) -> io::Result<RecordBuf> {
        match self {
            Self::Bcf(r) => r.materialize(),
            Self::Vcf(r) => r.materialize(),
        }
    }

    pub fn overlaps(&self, contig: &str, q_start: i64, q_stop: Option<i64>) -> bool {
        match self {
            Self::Bcf(r) => r.overlaps(contig, q_start, q_stop),
            Self::Vcf(r) => r.overlaps(contig, q_start, q_stop),
        }
    }
}

fn read_bcf_raw_frame<R: Read>(
    inner: &mut R,
    cache: &BcfHeaderCache,
    subset: Option<Arc<[usize]>>,
) -> io::Result<Option<RawBcfRecord>> {
    const MAX_BCF_RECORD_BYTES: usize = 512 * 1024 * 1024;
    catch_bcf(|| {
        let mut hdr_buf = [0u8; 8];
        let mut got = 0usize;
        while got < 4 {
            match inner.read(&mut hdr_buf[got..4]) {
                Ok(0) => {
                    if got == 0 {
                        return Ok(None);
                    }
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BCF record header",
                    ));
                }
                Ok(n) => got += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        inner.read_exact(&mut hdr_buf[4..8])?;
        let l_shared =
            u32::from_le_bytes([hdr_buf[0], hdr_buf[1], hdr_buf[2], hdr_buf[3]]) as usize;
        let l_indiv = u32::from_le_bytes([hdr_buf[4], hdr_buf[5], hdr_buf[6], hdr_buf[7]]) as usize;
        if l_shared < 24 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF record length",
            ));
        }
        let block_size = l_shared.checked_add(l_indiv).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "invalid BCF record length")
        })?;
        if block_size > MAX_BCF_RECORD_BYTES {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF record length",
            ));
        }
        let data = if block_size <= 64 * 1024 {
            let mut v = vec![0u8; block_size];
            inner.read_exact(&mut v)?;
            v
        } else {
            // Read incrementally so corrupt records claiming hundreds of MB on
            // a tiny file hit EOF before allocating big buffers.
            let mut v = Vec::with_capacity(64 * 1024);
            let n = inner.take(block_size as u64).read_to_end(&mut v)?;
            if n < block_size {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BCF record",
                ));
            }
            v
        };
        validate_raw_bcf(data, l_shared, cache, subset).map(Some)
    })
}

fn validate_raw_bcf(
    data: Vec<u8>,
    l_shared: usize,
    cache: &BcfHeaderCache,
    subset: Option<Arc<[usize]>>,
) -> io::Result<RawBcfRecord> {
    const MAX_BCF_SAMPLE_CELLS: usize = 16 * 1024 * 1024;
    let shared = &data[..l_shared];
    let indiv = &data[l_shared..];
    let header = &cache.raw_header;
    let strings = header.string_maps().strings();

    let rid = i32::from_le_bytes([shared[0], shared[1], shared[2], shared[3]]);
    if rid < 0
        || header
            .string_maps()
            .contigs()
            .get_index(rid as usize)
            .is_none()
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF contig id",
        ));
    }
    let pos = i32::from_le_bytes([shared[4], shared[5], shared[6], shared[7]]);
    if pos < -1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF position",
        ));
    }
    let qual_bits = u32::from_le_bytes([shared[12], shared[13], shared[14], shared[15]]);
    if (0x7f80_0002..=0x7f80_0007).contains(&qual_bits) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF quality score",
        ));
    }
    let n_info = usize::from(u16::from_le_bytes([shared[16], shared[17]]));
    let n_allele = usize::from(u16::from_le_bytes([shared[18], shared[19]]));
    let n_sample = u32::from_le_bytes([shared[20], shared[21], shared[22], 0]) as usize;
    let n_fmt = usize::from(shared[23]);

    let mut off = 24usize;
    let id_r = bcf_string_range(shared, &mut off)?;
    off = id_r.end;
    let ref_r = if n_allele >= 1 {
        let r = bcf_string_range(shared, &mut off)?;
        off = r.end;
        r
    } else {
        off..off
    };
    for _ in 1..n_allele {
        let alt_r = bcf_string_range(shared, &mut off)?;
        off = alt_r.end;
    }
    let filter_off = off;
    let (flt_ty, flt_r) = bcf_typed_range(shared, &mut off)?;
    off = flt_r.end;
    let info_off = off;

    let mut has_undeclared = false;
    let key_flags = &cache.key_flags;
    // Validate FILTER integer IDs.
    match flt_ty {
        0 => {}
        1 => {
            for &b in &shared[flt_r] {
                let v = b as i8;
                if v == i8::MIN + 1 {
                    break;
                }
                let idx = usize::try_from(v).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid BCF filter id")
                })?;
                if strings.get_index(idx).is_none() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF filter id",
                    ));
                }
                if key_flags.get(idx).copied().unwrap_or(0) & 1 == 0 {
                    has_undeclared = true;
                }
            }
        }
        2 => {
            for &ch in shared[flt_r].as_chunks::<2>().0 {
                let v = i16::from_le_bytes(ch);
                if v == i16::MIN + 1 {
                    break;
                }
                let idx = usize::try_from(v).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid BCF filter id")
                })?;
                if strings.get_index(idx).is_none() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF filter id",
                    ));
                }
                if key_flags.get(idx).copied().unwrap_or(0) & 1 == 0 {
                    has_undeclared = true;
                }
            }
        }
        3 => {
            for &ch in shared[flt_r].as_chunks::<4>().0 {
                let v = i32::from_le_bytes(ch);
                if v == i32::MIN + 1 {
                    break;
                }
                let idx = usize::try_from(v).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid BCF filter id")
                })?;
                if strings.get_index(idx).is_none() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF filter id",
                    ));
                }
                if key_flags.get(idx).copied().unwrap_or(0) & 1 == 0 {
                    has_undeclared = true;
                }
            }
        }
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF filter type",
            ));
        }
    }

    // Validate INFO framing and string-map indices in O(n_info) with zero allocations.
    for _ in 0..n_info {
        let key_idx = bcf_typed_int_index(shared, &mut off)?;
        if strings.get_index(key_idx).is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF INFO key id",
            ));
        }
        if key_flags.get(key_idx).copied().unwrap_or(0) & 2 == 0 {
            has_undeclared = true;
        }
        let (_ty, payload) = bcf_typed_range(shared, &mut off)?;
        off = payload.end;
    }

    // Validate sample/FORMAT header & cell bounds in O(n_fmt) with zero allocations for n_fmt <= 32.
    let expected_samples = header.sample_names().len();
    if n_sample != expected_samples && !(n_sample == 0 && n_fmt == 0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "invalid BCF sample count: record has {n_sample}, header has {expected_samples}"
            ),
        ));
    }
    if n_fmt > indiv.len() / 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF FORMAT count",
        ));
    }
    if n_sample
        .checked_mul(n_fmt)
        .is_none_or(|cells| cells > MAX_BCF_SAMPLE_CELLS)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "BCF record sample-format matrix ({n_sample} x {n_fmt}) exceeds cell limit ({MAX_BCF_SAMPLE_CELLS})"
            ),
        ));
    }

    let mut seen_inline = [0usize; 32];
    let mut seen_len = 0usize;
    let mut seen_heap: Option<std::collections::HashSet<usize>> = if n_fmt > 32 {
        Some(std::collections::HashSet::with_capacity(n_fmt))
    } else {
        None
    };
    let mut check_off = 0usize;
    for _ in 0..n_fmt {
        let key_idx = bcf_typed_int_index(indiv, &mut check_off)?;
        if strings.get_index(key_idx).is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF FORMAT key id",
            ));
        }
        if key_flags.get(key_idx).copied().unwrap_or(0) & 4 == 0 {
            has_undeclared = true;
        }
        if let Some(ref mut set) = seen_heap {
            if !set.insert(key_idx) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "duplicate BCF FORMAT key",
                ));
            }
        } else {
            if seen_inline[..seen_len].contains(&key_idx) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "duplicate BCF FORMAT key",
                ));
            }
            seen_inline[seen_len] = key_idx;
            seen_len += 1;
        }
        let (ty, width, stride) = bcf_typed_header_and_len(indiv, &mut check_off)?;
        if ty == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BCF FORMAT type",
            ));
        }
        let payload_len = stride
            .checked_mul(width)
            .and_then(|v| v.checked_mul(n_sample))
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid BCF FORMAT length")
            })?;
        // Type 7 (string/char) with length 0 is valid in htslib/BCF2 (e.g. trailing dropped
        // string FORMAT fields or all-empty string arrays); reject empty non-string payloads.
        if payload_len == 0 && n_sample > 0 && ty != 7 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid empty BCF FORMAT payload",
            ));
        }
        let payload_end = check_off.checked_add(payload_len).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "invalid BCF FORMAT length")
        })?;
        if payload_end > indiv.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated BCF FORMAT data",
            ));
        }
        check_off = payload_end;
    }

    Ok(RawBcfRecord {
        data,
        l_shared,
        id_range: (id_r.start as u32, id_r.end as u32),
        ref_range: (ref_r.start as u32, ref_r.end as u32),
        filter_off,
        info_off,
        has_undeclared,
        cache: cache.clone(),
        subset,
    })
}

fn read_bcf_record<R: Read>(
    reader: &mut bcf::io::Reader<R>,
    header: &vcf::Header,
    rec: &mut RecordBuf,
) -> io::Result<bool> {
    let cache = BcfHeaderCache::new(Arc::new(header.clone()));
    let Some(raw) = read_bcf_raw_frame(reader.get_mut(), &cache, None)? else {
        return Ok(false);
    };
    decode_bcf_raw_to_record_buf(&raw, rec)?;
    Ok(true)
}

fn bcf_typed_int_index(bytes: &[u8], offset: &mut usize) -> io::Result<usize> {
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid BCF integer key");
    let (ty, range) = bcf_typed_range(bytes, offset)?;
    *offset = range.end;
    let slice = &bytes[range];
    let v: i64 = match (ty, slice.len()) {
        (1, 1) => i64::from(slice[0] as i8),
        (2, 2) => i64::from(i16::from_le_bytes([slice[0], slice[1]])),
        (3, 4) => i64::from(i32::from_le_bytes([slice[0], slice[1], slice[2], slice[3]])),
        _ => return Err(invalid()),
    };
    usize::try_from(v).map_err(|_| invalid())
}

fn decode_bcf_info_typed_value(
    header: &vcf::Header,
    key: &str,
    ty: u8,
    payload: &[u8],
) -> io::Result<Option<InfoValue>> {
    let info_ty = header.infos().get(key).map(|m| m.ty());
    let single = info_value_is_single(header, key).unwrap_or(true);
    if info_ty == Some(InfoType::Flag) {
        return Ok(Some(InfoValue::Flag));
    }
    if ty == 0 || payload.is_empty() {
        return Ok(None);
    }
    // Zero-allocation scalar fast path for single-value Integer/Float INFO fields (e.g. DP, MQ).
    if single {
        match (ty, payload.len()) {
            (1, 1) => {
                let v = payload[0] as i8;
                return Ok(if v == i8::MIN || v == i8::MIN + 1 {
                    None
                } else {
                    Some(InfoValue::Integer(i32::from(v)))
                });
            }
            (2, 2) => {
                let v = i16::from_le_bytes([payload[0], payload[1]]);
                return Ok(if v == i16::MIN || v == i16::MIN + 1 {
                    None
                } else {
                    Some(InfoValue::Integer(i32::from(v)))
                });
            }
            (3, 4) => {
                let v = i32::from_le_bytes([payload[0], payload[1], payload[2], payload[3]]);
                return Ok(if v == i32::MIN || v == i32::MIN + 1 {
                    None
                } else {
                    Some(InfoValue::Integer(v))
                });
            }
            (5, 4) => {
                let bits = u32::from_le_bytes([payload[0], payload[1], payload[2], payload[3]]);
                return Ok(if bits == 0x7f80_0001 || bits == 0x7f80_0002 {
                    None
                } else {
                    Some(InfoValue::Float(f32::from_bits(bits)))
                });
            }
            _ => {}
        }
    }
    match ty {
        1..=3 => {
            let mut vals: Vec<Option<i32>> = Vec::new();
            match ty {
                1 => {
                    for &b in payload {
                        let v = b as i8;
                        if v == i8::MIN + 1 {
                            break;
                        }
                        vals.push((v != i8::MIN).then_some(i32::from(v)));
                    }
                }
                2 => {
                    for &ch in payload.as_chunks::<2>().0 {
                        let v = i16::from_le_bytes(ch);
                        if v == i16::MIN + 1 {
                            break;
                        }
                        vals.push((v != i16::MIN).then_some(i32::from(v)));
                    }
                }
                3 => {
                    for &ch in payload.as_chunks::<4>().0 {
                        let v = i32::from_le_bytes(ch);
                        if v == i32::MIN + 1 {
                            break;
                        }
                        vals.push((v != i32::MIN).then_some(v));
                    }
                }
                _ => unreachable!(),
            }
            if vals.is_empty() {
                return Ok(None);
            }
            if single && vals.len() == 1 {
                Ok(vals[0].map(InfoValue::Integer))
            } else {
                Ok(Some(InfoValue::Array(InfoArray::Integer(vals))))
            }
        }
        5 => {
            let mut vals: Vec<Option<f32>> = Vec::new();
            for &ch in payload.as_chunks::<4>().0 {
                let bits = u32::from_le_bytes(ch);
                if bits == 0x7f80_0002 {
                    break;
                }
                if bits == 0x7f80_0001 {
                    vals.push(None);
                } else {
                    vals.push(Some(f32::from_bits(bits)));
                }
            }
            if vals.is_empty() {
                return Ok(None);
            }
            if single && vals.len() == 1 {
                Ok(vals[0].map(InfoValue::Float))
            } else {
                Ok(Some(InfoValue::Array(InfoArray::Float(vals))))
            }
        }
        7 => {
            let end = memchr::memchr(0, payload).unwrap_or(payload.len());
            let text = decode_vcf_bytes_lossless(&payload[..end]);
            match info_ty {
                Some(InfoType::Character) => {
                    if text.is_empty() {
                        Ok(None)
                    } else if single {
                        let mut chars = text.chars();
                        match (chars.next(), chars.next()) {
                            (Some(c), None) => Ok(Some(InfoValue::Character(c))),
                            _ => Ok(Some(InfoValue::String(text.into_owned()))),
                        }
                    } else {
                        Ok(Some(InfoValue::Array(InfoArray::Character(
                            text.split(',')
                                .map(|v| if v.is_empty() { None } else { v.chars().next() })
                                .collect(),
                        ))))
                    }
                }
                _ => Ok(parse_text_info(&text, InfoType::String, single)),
            }
        }
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF INFO value type",
        )),
    }
}

fn decode_bcf_info_entry(
    header: &vcf::Header,
    key: &str,
    ty: u8,
    payload: &[u8],
) -> io::Result<Option<InfoValue>> {
    let mut value = decode_bcf_info_typed_value(header, key, ty, payload)?;
    if value.is_none() && !info_value_is_single(header, key).unwrap_or(true) {
        value = header.infos().get(key).and_then(|meta| match meta.ty() {
            InfoType::Integer => Some(InfoValue::Array(InfoArray::Integer(vec![None]))),
            InfoType::Float => Some(InfoValue::Array(InfoArray::Float(vec![None]))),
            InfoType::Character => Some(InfoValue::Array(InfoArray::Character(vec![None]))),
            _ => None,
        });
    }
    Ok(value)
}

#[inline]
fn decode_bcf_gt_elem(n: i32) -> io::Result<(Option<usize>, bool)> {
    if n < 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF genotype allele",
        ));
    }
    let phased = (n & 1) != 0;
    let pos = match n >> 1 {
        0 => None,
        m => Some((m - 1) as usize),
    };
    Ok((pos, phased))
}

/// Zero-allocation BCF genotype decoder for ploidy <= 4 (falling back to heap for > 4).
fn decode_bcf_gt_fast(ty: u8, raw_cell: &[u8]) -> io::Result<SmallGt> {
    let mut inline = [None; 4];
    let mut heap: Option<Vec<Option<usize>>> = None;
    let mut len = 0usize;
    let mut all_trailing_phased = true;

    let mut push = |n: i32| -> io::Result<()> {
        let (pos, ph) = decode_bcf_gt_elem(n)?;
        if len >= 1 && !ph {
            all_trailing_phased = false;
        }
        if let Some(ref mut v) = heap {
            v.push(pos);
        } else if len < 4 {
            inline[len] = pos;
        } else {
            let mut v = Vec::with_capacity(8);
            v.extend_from_slice(&inline);
            v.push(pos);
            heap = Some(v);
        }
        len += 1;
        Ok(())
    };

    match ty {
        1 => {
            for &b in raw_cell {
                let v = b as i8;
                if v == i8::MIN + 1 {
                    break;
                }
                if v == i8::MIN || (i8::MIN + 2..=i8::MIN + 7).contains(&v) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF genotype value",
                    ));
                }
                push(i32::from(v))?;
            }
        }
        2 => {
            for &ch in raw_cell.as_chunks::<2>().0 {
                let v = i16::from_le_bytes(ch);
                if v == i16::MIN + 1 {
                    break;
                }
                if v == i16::MIN || (i16::MIN + 2..=i16::MIN + 7).contains(&v) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF genotype value",
                    ));
                }
                push(i32::from(v))?;
            }
        }
        3 => {
            for &ch in raw_cell.as_chunks::<4>().0 {
                let v = i32::from_le_bytes(ch);
                if v == i32::MIN + 1 {
                    break;
                }
                if v == i32::MIN || (i32::MIN + 2..=i32::MIN + 7).contains(&v) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF genotype value",
                    ));
                }
                push(v)?;
            }
        }
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid type for genotype (GT) value",
            ));
        }
    }

    let phased = len > 0 && (len == 1 || all_trailing_phased);
    Ok(match heap {
        Some(alleles) => SmallGt::Heap { alleles, phased },
        None => SmallGt::Inline {
            alleles: inline,
            len: len as u8,
            phased,
        },
    })
}

fn decode_bcf_gt_to_genotype(
    file_format: vcf::header::FileFormat,
    ty: u8,
    raw_cell: &[u8],
) -> io::Result<Genotype> {
    let mut pairs: Vec<(Option<usize>, bool)> = Vec::with_capacity(4);
    match ty {
        1 => {
            for &b in raw_cell {
                let v = b as i8;
                if v == i8::MIN + 1 {
                    break;
                }
                if v == i8::MIN || (i8::MIN + 2..=i8::MIN + 7).contains(&v) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF genotype value",
                    ));
                }
                pairs.push(decode_bcf_gt_elem(i32::from(v))?);
            }
        }
        2 => {
            for &ch in raw_cell.as_chunks::<2>().0 {
                let v = i16::from_le_bytes(ch);
                if v == i16::MIN + 1 {
                    break;
                }
                if v == i16::MIN || (i16::MIN + 2..=i16::MIN + 7).contains(&v) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF genotype value",
                    ));
                }
                pairs.push(decode_bcf_gt_elem(i32::from(v))?);
            }
        }
        3 => {
            for &ch in raw_cell.as_chunks::<4>().0 {
                let v = i32::from_le_bytes(ch);
                if v == i32::MIN + 1 {
                    break;
                }
                if v == i32::MIN || (i32::MIN + 2..=i32::MIN + 7).contains(&v) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF genotype value",
                    ));
                }
                pairs.push(decode_bcf_gt_elem(v)?);
            }
        }
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid type for genotype (GT) value",
            ));
        }
    }
    const VCF_4_4: vcf::header::FileFormat = vcf::header::FileFormat::new(4, 4);
    let first_phasing = if file_format < VCF_4_4 {
        if pairs.iter().skip(1).all(|(_, ph)| *ph) {
            Phasing::Phased
        } else {
            Phasing::Unphased
        }
    } else if let Some(&(_, ph)) = pairs.first() {
        if ph {
            Phasing::Phased
        } else {
            Phasing::Unphased
        }
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "empty BCF genotype",
        ));
    };
    let alleles = pairs.into_iter().enumerate().map(|(i, (pos, ph))| {
        let p = if i == 0 {
            first_phasing
        } else if ph {
            Phasing::Phased
        } else {
            Phasing::Unphased
        };
        Allele::new(pos, p)
    });
    Ok(alleles.collect())
}

/// Direct panic-free single-cell BCF FORMAT decoder shared by both lazy sample lookups
/// and full `RecordBuf` materialization.
fn decode_bcf_sample_cell(
    header: &vcf::Header,
    key: &str,
    ty: u8,
    stride: usize,
    raw_cell: &[u8],
) -> io::Result<Option<SampleValue>> {
    if key == "GT" {
        return decode_bcf_gt_to_genotype(header.file_format(), ty, raw_cell)
            .map(|g| Some(SampleValue::Genotype(g)));
    }
    let fmt_meta = header.formats().get(key);
    let fmt_ty = fmt_meta.map(|m| m.ty());
    let single = fmt_meta.is_none_or(|m| matches!(m.number(), FormatNumber::Count(1)));
    if ty == 7 {
        if raw_cell.is_empty() {
            return Ok(None);
        }
        let end = memchr::memchr(0, raw_cell).unwrap_or(raw_cell.len());
        let cell = &raw_cell[..end];
        if cell.is_empty() {
            return Ok(Some(SampleValue::String(String::new())));
        }
        if cell.iter().all(|&b| b == 0x07) {
            return Ok(None);
        }
        return Ok(if fmt_ty == Some(FormatType::Character) {
            if single {
                let s = decode_vcf_bytes_lossless(cell);
                let mut chars = s.chars();
                match (chars.next(), chars.next()) {
                    (Some(c), None) => Some(SampleValue::Character(c)),
                    _ => Some(SampleValue::String(s.into_owned())),
                }
            } else {
                Some(SampleValue::Array(SampleArray::Character(
                    cell.split(|&b| b == b',')
                        .map(|part| {
                            if part.is_empty() {
                                None
                            } else {
                                decode_vcf_bytes_lossless(part).chars().next()
                            }
                        })
                        .collect(),
                )))
            }
        } else if single {
            Some(SampleValue::String(
                decode_vcf_bytes_lossless(cell).into_owned(),
            ))
        } else {
            Some(SampleValue::Array(SampleArray::String(
                cell.split(|&b| b == b',')
                    .map(|part| {
                        if part.is_empty() {
                            Some(String::new())
                        } else {
                            Some(decode_vcf_bytes_lossless(part).into_owned())
                        }
                    })
                    .collect(),
            )))
        });
    }

    if stride == 0 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid length"));
    }

    match ty {
        1..=3 => {
            if let Some(m) = fmt_meta
                && m.ty() != FormatType::Integer
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "type mismatch in BCF FORMAT field",
                ));
            }
            if single {
                if stride != 1 {
                    return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid length"));
                }
                return match ty {
                    1 => {
                        let v = raw_cell[0] as i8;
                        if v == i8::MIN {
                            Ok(None)
                        } else if (i8::MIN + 1..=i8::MIN + 7).contains(&v) {
                            Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BCF int8 value",
                            ))
                        } else {
                            Ok(Some(SampleValue::Integer(i32::from(v))))
                        }
                    }
                    2 => {
                        let v = i16::from_le_bytes([raw_cell[0], raw_cell[1]]);
                        if v == i16::MIN {
                            Ok(None)
                        } else if (i16::MIN + 1..=i16::MIN + 7).contains(&v) {
                            Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BCF int16 value",
                            ))
                        } else {
                            Ok(Some(SampleValue::Integer(i32::from(v))))
                        }
                    }
                    3 => {
                        let v = i32::from_le_bytes([
                            raw_cell[0],
                            raw_cell[1],
                            raw_cell[2],
                            raw_cell[3],
                        ]);
                        if v == i32::MIN {
                            Ok(None)
                        } else if (i32::MIN + 1..=i32::MIN + 7).contains(&v) {
                            Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BCF int32 value",
                            ))
                        } else {
                            Ok(Some(SampleValue::Integer(v)))
                        }
                    }
                    _ => unreachable!(),
                };
            }
            let mut vals: Vec<Option<i32>> = Vec::with_capacity(stride);
            match ty {
                1 => {
                    for &b in raw_cell {
                        let v = b as i8;
                        if v == i8::MIN + 1 {
                            break;
                        }
                        if (i8::MIN + 2..=i8::MIN + 7).contains(&v) {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BCF int8 array value",
                            ));
                        }
                        vals.push((v != i8::MIN).then_some(i32::from(v)));
                    }
                }
                2 => {
                    for &ch in raw_cell.as_chunks::<2>().0 {
                        let v = i16::from_le_bytes(ch);
                        if v == i16::MIN + 1 {
                            break;
                        }
                        if (i16::MIN + 2..=i16::MIN + 7).contains(&v) {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BCF int16 array value",
                            ));
                        }
                        vals.push((v != i16::MIN).then_some(i32::from(v)));
                    }
                }
                3 => {
                    for &ch in raw_cell.as_chunks::<4>().0 {
                        let v = i32::from_le_bytes(ch);
                        if v == i32::MIN + 1 {
                            break;
                        }
                        if (i32::MIN + 2..=i32::MIN + 7).contains(&v) {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BCF int32 array value",
                            ));
                        }
                        vals.push((v != i32::MIN).then_some(v));
                    }
                }
                _ => unreachable!(),
            }
            if vals.is_empty() {
                Ok(Some(SampleValue::String(String::new())))
            } else if vals.len() == 1 && vals[0].is_none() {
                Ok(None)
            } else {
                Ok(Some(SampleValue::Array(SampleArray::Integer(vals))))
            }
        }
        5 => {
            if let Some(m) = fmt_meta
                && m.ty() != FormatType::Float
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "type mismatch in BCF FORMAT field",
                ));
            }
            if single {
                if stride != 1 {
                    return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid length"));
                }
                let bits = u32::from_le_bytes([raw_cell[0], raw_cell[1], raw_cell[2], raw_cell[3]]);
                return if bits == 0x7f80_0001 {
                    Ok(None)
                } else if (0x7f80_0002..=0x7f80_0007).contains(&bits) {
                    Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF float value",
                    ))
                } else {
                    Ok(Some(SampleValue::Float(f32::from_bits(bits))))
                };
            }
            let mut vals: Vec<Option<f32>> = Vec::with_capacity(stride);
            for &ch in raw_cell.as_chunks::<4>().0 {
                let bits = u32::from_le_bytes(ch);
                if bits == 0x7f80_0002 {
                    break;
                }
                if (0x7f80_0003..=0x7f80_0007).contains(&bits) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BCF float array value",
                    ));
                }
                vals.push((bits != 0x7f80_0001).then(|| f32::from_bits(bits)));
            }
            if vals.is_empty() {
                Ok(Some(SampleValue::String(String::new())))
            } else if vals.len() == 1 && vals[0].is_none() {
                Ok(None)
            } else {
                Ok(Some(SampleValue::Array(SampleArray::Float(vals))))
            }
        }
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BCF FORMAT type",
        )),
    }
}

/// Materialize a validated `RawBcfRecord` directly into `RecordBuf` (without noodles `bcf::Record`).
fn decode_bcf_raw_to_record_buf(raw: &RawBcfRecord, rec: &mut RecordBuf) -> io::Result<()> {
    let header = &raw.cache.raw_header;
    let strings = header.string_maps().strings();
    let shared = &raw.data[..raw.l_shared];
    let indiv = &raw.data[raw.l_shared..];

    *rec = RecordBuf::default();
    *rec.reference_sequence_name_mut() = raw.chrom().to_owned();
    let start0 = raw.start();
    *rec.variant_start_mut() = if start0 >= 0 {
        Position::new((start0 + 1) as usize)
    } else {
        None
    };

    let raw_ids = raw.id_bytes();
    if !raw_ids.is_empty() {
        *rec.ids_mut() = raw_ids
            .split(|&b| b == b';')
            .filter(|part| !part.is_empty())
            .map(|part| decode_vcf_bytes_lossless(part).into_owned())
            .collect();
    }
    *rec.reference_bases_mut() = decode_vcf_bytes_lossless(raw.ref_bytes()).into_owned();
    for alt in raw.alt_slices() {
        if alt.is_empty() || alt == b"." {
            rec.alternate_bases_mut().as_mut().push(None);
        } else {
            rec.alternate_bases_mut()
                .as_mut()
                .push(Some(decode_vcf_bytes_lossless(alt).into_owned()));
        }
    }
    *rec.quality_score_mut() = raw.qual();
    for flt in raw.filter_keys() {
        rec.filters_mut().as_mut().insert(flt.to_owned());
    }

    let n_info = raw.n_info();
    let mut off = raw.info_off;
    for _ in 0..n_info {
        let key_idx = bcf_typed_int_index(shared, &mut off)?;
        let key = strings
            .get_index(key_idx)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid BCF INFO key id"))?;
        let (ty, payload) = bcf_typed_range(shared, &mut off)?;
        off = payload.end;
        let value = decode_bcf_info_entry(header, key, ty, &shared[payload])?;
        rec.info_mut().insert(key.to_owned(), value);
    }

    let n_fmt = raw.n_fmt_raw();
    let n_sample_raw = raw.n_sample_raw();
    if let Some(keep) = &raw.subset
        && keep.is_empty()
    {
        return Ok(());
    }
    let sample_indices: Option<&[usize]> = raw.subset.as_deref();
    let out_samples = sample_indices.map_or(n_sample_raw, |s| s.len());
    let mut keys: Vec<String> = Vec::with_capacity(n_fmt);
    let mut rows: Vec<Vec<Option<SampleValue>>> = (0..out_samples)
        .map(|_| Vec::with_capacity(n_fmt))
        .collect();

    let mut ioff = 0usize;
    for _ in 0..n_fmt {
        let key_idx = bcf_typed_int_index(indiv, &mut ioff)?;
        let key = strings.get_index(key_idx).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "invalid BCF FORMAT key id")
        })?;
        keys.push(key.to_owned());
        let (ty, width, stride) = bcf_typed_header_and_len(indiv, &mut ioff)?;
        let cell_bytes = stride * width;
        let payload_len = cell_bytes * n_sample_raw;
        let payload = &indiv[ioff..ioff + payload_len];
        ioff += payload_len;
        if let Some(keep) = sample_indices {
            for (row, &src_idx) in rows.iter_mut().zip(keep.iter()) {
                let val = if src_idx < n_sample_raw {
                    let cell = if cell_bytes == 0 {
                        &[][..]
                    } else {
                        &payload[src_idx * cell_bytes..(src_idx + 1) * cell_bytes]
                    };
                    decode_bcf_sample_cell(header, key, ty, stride, cell)?
                } else {
                    None
                };
                row.push(val);
            }
        } else {
            for (s_idx, row) in rows.iter_mut().enumerate() {
                let cell = if cell_bytes == 0 {
                    &[][..]
                } else {
                    &payload[s_idx * cell_bytes..(s_idx + 1) * cell_bytes]
                };
                row.push(decode_bcf_sample_cell(header, key, ty, stride, cell)?);
            }
        }
    }
    *rec.samples_mut() = Samples::new(keys.into_iter().collect(), rows);
    Ok(())
}

impl RawBcfRecord {
    #[inline]
    pub fn rid_raw(&self) -> i32 {
        i32::from_le_bytes([self.data[0], self.data[1], self.data[2], self.data[3]])
    }

    #[inline]
    pub fn chrom(&self) -> &str {
        self.cache
            .raw_header
            .string_maps()
            .contigs()
            .get_index(self.rid_raw() as usize)
            .unwrap_or("")
    }

    #[inline]
    pub fn start(&self) -> i64 {
        i64::from(i32::from_le_bytes([
            self.data[4],
            self.data[5],
            self.data[6],
            self.data[7],
        ]))
    }

    #[inline]
    pub fn pos(&self) -> i64 {
        let s = self.start();
        if s >= 0 { s + 1 } else { 0 }
    }

    #[inline]
    pub fn qual(&self) -> Option<f32> {
        let bits = u32::from_le_bytes([self.data[12], self.data[13], self.data[14], self.data[15]]);
        if bits == 0x7f80_0001 {
            None
        } else {
            Some(f32::from_bits(bits))
        }
    }

    #[inline]
    pub fn n_info(&self) -> usize {
        usize::from(u16::from_le_bytes([self.data[16], self.data[17]]))
    }

    #[inline]
    pub fn n_allele(&self) -> usize {
        usize::from(u16::from_le_bytes([self.data[18], self.data[19]]))
    }

    #[inline]
    pub fn n_sample_raw(&self) -> usize {
        u32::from_le_bytes([self.data[20], self.data[21], self.data[22], 0]) as usize
    }

    #[inline]
    pub fn n_fmt_raw(&self) -> usize {
        usize::from(self.data[23])
    }

    #[inline]
    pub fn sample_count(&self) -> usize {
        match &self.subset {
            Some(keep) => keep.len(),
            None => self.n_sample_raw(),
        }
    }

    #[inline]
    pub fn id_bytes(&self) -> &[u8] {
        &self.data[self.id_range.0 as usize..self.id_range.1 as usize]
    }

    #[inline]
    pub fn ref_bytes(&self) -> &[u8] {
        &self.data[self.ref_range.0 as usize..self.ref_range.1 as usize]
    }

    pub fn alt_slices(&self) -> Vec<&[u8]> {
        let n_alt = self.n_allele().saturating_sub(1);
        let mut out = Vec::with_capacity(n_alt);
        let shared = &self.data[..self.l_shared];
        let mut off = self.ref_range.1 as usize;
        for _ in 0..n_alt {
            if let Ok(r) = bcf_string_range(shared, &mut off) {
                off = r.end;
                out.push(&shared[r]);
            }
        }
        out
    }

    pub fn alleles_variant_types(&self) -> Vec<&'static str> {
        let ref_s = decode_vcf_bytes_lossless(self.ref_bytes());
        let alts = self.alt_slices();
        let mut out = Vec::with_capacity(1 + alts.len());
        out.push("REF");
        for alt_b in alts {
            if alt_b.is_empty() || alt_b == b"." {
                continue;
            }
            let alt_s = decode_vcf_bytes_lossless(alt_b);
            out.push(classify_alt_variant_type(&ref_s, &alt_s));
        }
        out
    }

    pub fn stop(&self) -> i64 {
        let start = self.start();
        if let Some(end_idx) = self.cache.end_key_idx
            && let Some(end_val) = self.find_info_int_by_idx(end_idx)
        {
            let end_i64 = i64::from(end_val);
            if end_i64 >= start {
                return end_i64;
            }
        }
        if start < 0 {
            return 0;
        }
        let ref_b = self.ref_bytes();
        let ref_len = if ref_b.is_ascii() {
            ref_b.len()
        } else {
            decode_vcf_bytes_lossless(ref_b).len()
        };
        start + ref_len as i64
    }

    #[inline]
    pub fn rlen(&self) -> i64 {
        self.stop() - self.start()
    }

    pub fn overlaps(&self, contig: &str, q_start: i64, q_stop: Option<i64>) -> bool {
        if self.chrom() != contig {
            return false;
        }
        let rs = self.start();
        let re = self.stop().max(rs + 1);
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

    fn find_info_int_by_idx(&self, target_idx: usize) -> Option<i32> {
        let shared = &self.data[..self.l_shared];
        let mut off = self.info_off;
        let mut found: Option<(u8, std::ops::Range<usize>)> = None;
        for _ in 0..self.n_info() {
            let key_idx = bcf_typed_int_index(shared, &mut off).ok()?;
            let (ty, payload) = bcf_typed_range(shared, &mut off).ok()?;
            off = payload.end;
            if key_idx == target_idx {
                found = Some((ty, payload));
            }
        }
        let (ty, range) = found?;
        let p = &shared[range];
        match (ty, p.len()) {
            (1, 1) => {
                let v = p[0] as i8;
                (v != i8::MIN && v != i8::MIN + 1).then_some(i32::from(v))
            }
            (2, 2) => {
                let v = i16::from_le_bytes([p[0], p[1]]);
                (v != i16::MIN && v != i16::MIN + 1).then_some(i32::from(v))
            }
            (3, 4) => {
                let v = i32::from_le_bytes([p[0], p[1], p[2], p[3]]);
                (v != i32::MIN && v != i32::MIN + 1).then_some(v)
            }
            _ => None,
        }
    }

    pub fn filter_keys(&self) -> Vec<&str> {
        let shared = &self.data[..self.l_shared];
        let strings = self.cache.raw_header.string_maps().strings();
        let mut off = self.filter_off;
        let Ok((ty, range)) = bcf_typed_range(shared, &mut off) else {
            return Vec::new();
        };
        let slice = &shared[range];
        let mut out: Vec<&str> = Vec::new();
        let mut push_idx = |v: i32| {
            if let Ok(idx) = usize::try_from(v)
                && let Some(name) = strings.get_index(idx)
                && !out.contains(&name)
            {
                out.push(name);
            }
        };
        match ty {
            1 => {
                for &b in slice {
                    let v = b as i8;
                    if v == i8::MIN + 1 {
                        break;
                    }
                    push_idx(i32::from(v));
                }
            }
            2 => {
                for &ch in slice.as_chunks::<2>().0 {
                    let v = i16::from_le_bytes(ch);
                    if v == i16::MIN + 1 {
                        break;
                    }
                    push_idx(i32::from(v));
                }
            }
            3 => {
                for &ch in slice.as_chunks::<4>().0 {
                    let v = i32::from_le_bytes(ch);
                    if v == i32::MIN + 1 {
                        break;
                    }
                    push_idx(v);
                }
            }
            _ => {}
        }
        out
    }

    pub fn info_keys(&self) -> Vec<&str> {
        let shared = &self.data[..self.l_shared];
        let strings = self.cache.raw_header.string_maps().strings();
        let mut off = self.info_off;
        let mut out: Vec<&str> = Vec::with_capacity(self.n_info());
        for _ in 0..self.n_info() {
            let Ok(key_idx) = bcf_typed_int_index(shared, &mut off) else {
                break;
            };
            let Ok((_, payload)) = bcf_typed_range(shared, &mut off) else {
                break;
            };
            off = payload.end;
            if let Some(name) = strings.get_index(key_idx)
                && !out.contains(&name)
            {
                out.push(name);
            }
        }
        out
    }

    pub fn has_info_key(&self, key: &str) -> bool {
        let Some(target_idx) = self
            .cache
            .raw_header
            .string_maps()
            .strings()
            .get_index_of(key)
        else {
            return false;
        };
        let shared = &self.data[..self.l_shared];
        let mut off = self.info_off;
        for _ in 0..self.n_info() {
            let Ok(key_idx) = bcf_typed_int_index(shared, &mut off) else {
                break;
            };
            let Ok((_, payload)) = bcf_typed_range(shared, &mut off) else {
                break;
            };
            off = payload.end;
            if key_idx == target_idx {
                return true;
            }
        }
        false
    }

    pub fn get_info(
        &self,
        header: &vcf::Header,
        key: &str,
    ) -> io::Result<Option<Option<InfoValue>>> {
        let Some(target_idx) = self
            .cache
            .raw_header
            .string_maps()
            .strings()
            .get_index_of(key)
        else {
            return Ok(None);
        };
        let shared = &self.data[..self.l_shared];
        let mut off = self.info_off;
        let mut found: Option<(u8, std::ops::Range<usize>)> = None;
        for _ in 0..self.n_info() {
            let key_idx = bcf_typed_int_index(shared, &mut off)?;
            let (ty, payload) = bcf_typed_range(shared, &mut off)?;
            off = payload.end;
            if key_idx == target_idx {
                found = Some((ty, payload));
            }
        }
        match found {
            Some((ty, range)) => decode_bcf_info_entry(header, key, ty, &shared[range]).map(Some),
            None => Ok(None),
        }
    }

    pub fn decode_all_info(
        &self,
        header: &vcf::Header,
    ) -> io::Result<Vec<(String, Option<InfoValue>)>> {
        let shared = &self.data[..self.l_shared];
        let strings = self.cache.raw_header.string_maps().strings();
        let mut off = self.info_off;
        let mut out: Vec<(String, Option<InfoValue>)> = Vec::with_capacity(self.n_info());
        for _ in 0..self.n_info() {
            let key_idx = bcf_typed_int_index(shared, &mut off)?;
            let key = strings.get_index(key_idx).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid BCF INFO key id")
            })?;
            let (ty, payload) = bcf_typed_range(shared, &mut off)?;
            off = payload.end;
            let val = decode_bcf_info_entry(header, key, ty, &shared[payload])?;
            if let Some(pos) = out.iter().position(|(k, _)| k == key) {
                out[pos].1 = val;
            } else {
                out.push((key.to_owned(), val));
            }
        }
        Ok(out)
    }

    pub fn format_keys(&self) -> Vec<&str> {
        if matches!(&self.subset, Some(keep) if keep.is_empty()) {
            return Vec::new();
        }
        let indiv = &self.data[self.l_shared..];
        let strings = self.cache.raw_header.string_maps().strings();
        let n_fmt = self.n_fmt_raw();
        let n_sample_raw = self.n_sample_raw();
        let mut off = 0usize;
        let mut out = Vec::with_capacity(n_fmt);
        for _ in 0..n_fmt {
            let Ok(key_idx) = bcf_typed_int_index(indiv, &mut off) else {
                break;
            };
            let Ok((_, width, stride)) = bcf_typed_header_and_len(indiv, &mut off) else {
                break;
            };
            off += stride * width * n_sample_raw;
            if let Some(name) = strings.get_index(key_idx) {
                out.push(name);
            }
        }
        out
    }

    pub fn has_format_key(&self, key: &str) -> bool {
        if matches!(&self.subset, Some(keep) if keep.is_empty()) {
            return false;
        }
        let Some(target_idx) = self
            .cache
            .raw_header
            .string_maps()
            .strings()
            .get_index_of(key)
        else {
            return false;
        };
        let indiv = &self.data[self.l_shared..];
        let n_fmt = self.n_fmt_raw();
        let n_sample_raw = self.n_sample_raw();
        let mut off = 0usize;
        for _ in 0..n_fmt {
            let Ok(key_idx) = bcf_typed_int_index(indiv, &mut off) else {
                break;
            };
            if key_idx == target_idx {
                return true;
            }
            let Ok((_, width, stride)) = bcf_typed_header_and_len(indiv, &mut off) else {
                break;
            };
            off += stride * width * n_sample_raw;
        }
        false
    }

    fn map_sample_idx(&self, sample_idx: usize) -> Option<Option<usize>> {
        let n_raw = self.n_sample_raw();
        match &self.subset {
            Some(keep) => {
                let &src = keep.get(sample_idx)?;
                Some((src < n_raw).then_some(src))
            }
            None => (sample_idx < n_raw).then_some(Some(sample_idx)),
        }
    }

    /// Zero-allocation lookup of a single sample's `GT` directly from `indiv` bytes.
    /// Returns `Ok(None)` if `"GT"` is not in FORMAT or `sample_idx` is out of range.
    pub fn get_sample_gt_fast(&self, sample_idx: usize) -> io::Result<Option<Option<SmallGt>>> {
        if matches!(&self.subset, Some(keep) if keep.is_empty()) {
            return Ok(None);
        }
        let Some(mapped) = self.map_sample_idx(sample_idx) else {
            return Ok(None);
        };
        let Some(gt_idx) = self
            .cache
            .raw_header
            .string_maps()
            .strings()
            .get_index_of("GT")
        else {
            return Ok(None);
        };
        let indiv = &self.data[self.l_shared..];
        let n_fmt = self.n_fmt_raw();
        let n_sample_raw = self.n_sample_raw();
        let mut off = 0usize;
        for _ in 0..n_fmt {
            let key_idx = bcf_typed_int_index(indiv, &mut off)?;
            let (ty, width, stride) = bcf_typed_header_and_len(indiv, &mut off)?;
            let cell_bytes = stride * width;
            let payload_len = cell_bytes * n_sample_raw;
            if key_idx == gt_idx {
                let Some(src_idx) = mapped else {
                    return Ok(Some(None));
                };
                let cell = if cell_bytes == 0 {
                    &[][..]
                } else {
                    &indiv[off + src_idx * cell_bytes..off + (src_idx + 1) * cell_bytes]
                };
                return decode_bcf_gt_fast(ty, cell).map(|gt| Some(Some(gt)));
            }
            off += payload_len;
        }
        Ok(None)
    }

    /// Direct O(n_fmt) lookup of a single `(sample_idx, key)` cell from `indiv` bytes.
    pub fn get_sample_field(
        &self,
        header: &vcf::Header,
        sample_idx: usize,
        key: &str,
    ) -> io::Result<Option<Option<SampleValue>>> {
        if matches!(&self.subset, Some(keep) if keep.is_empty()) {
            return Ok(None);
        }
        let Some(mapped) = self.map_sample_idx(sample_idx) else {
            return Ok(None);
        };
        let Some(target_idx) = self
            .cache
            .raw_header
            .string_maps()
            .strings()
            .get_index_of(key)
        else {
            return Ok(None);
        };
        let indiv = &self.data[self.l_shared..];
        let n_fmt = self.n_fmt_raw();
        let n_sample_raw = self.n_sample_raw();
        let mut off = 0usize;
        for _ in 0..n_fmt {
            let key_idx = bcf_typed_int_index(indiv, &mut off)?;
            let (ty, width, stride) = bcf_typed_header_and_len(indiv, &mut off)?;
            let cell_bytes = stride * width;
            let payload_len = cell_bytes * n_sample_raw;
            if key_idx == target_idx {
                let Some(src_idx) = mapped else {
                    return Ok(Some(None));
                };
                let cell = if cell_bytes == 0 {
                    &[][..]
                } else {
                    &indiv[off + src_idx * cell_bytes..off + (src_idx + 1) * cell_bytes]
                };
                return decode_bcf_sample_cell(header, key, ty, stride, cell).map(Some);
            }
            off += payload_len;
        }
        Ok(None)
    }

    pub fn materialize(&self) -> io::Result<RecordBuf> {
        let mut rec = RecordBuf::default();
        decode_bcf_raw_to_record_buf(self, &mut rec)?;
        Ok(rec)
    }
}

// ---------------------------------------------------------------------------
// Lazy VCF record helpers
// ---------------------------------------------------------------------------

#[inline]
fn parse_ascii_u64(bytes: &[u8]) -> Option<u64> {
    if bytes.is_empty() {
        return None;
    }
    let mut val: u64 = 0;
    for &b in bytes {
        if !b.is_ascii_digit() {
            return None;
        }
        val = val.checked_mul(10)?.checked_add(u64::from(b - b'0'))?;
    }
    Some(val)
}

#[inline]
fn nth_delim_field(bytes: &[u8], delim: u8, mut idx: usize) -> Option<&[u8]> {
    let mut start = 0usize;
    while idx > 0 {
        let pos = memchr::memchr(delim, &bytes[start..])?;
        start += pos + 1;
        idx -= 1;
    }
    let end = match memchr::memchr(delim, &bytes[start..]) {
        Some(pos) => start + pos,
        None => bytes.len(),
    };
    Some(&bytes[start..end])
}

/// Zero-allocation VCF text genotype parser matching `parse_vcf_line_lenient` + `genotype_is_phased`.
fn parse_vcf_gt_fast(raw: &[u8]) -> SmallGt {
    let val = if raw.is_empty() { b".".as_slice() } else { raw };
    let mut inline = [None; 4];
    let mut heap: Option<Vec<Option<usize>>> = None;
    let mut len = 0usize;
    let mut all_trailing_phased = true;
    let mut begin = 0usize;

    let mut push_token = |tok: &[u8], is_phased_sep: bool| {
        let allele = parse_ascii_u64(tok).and_then(|n| usize::try_from(n).ok());
        if len >= 1 && !is_phased_sep {
            all_trailing_phased = false;
        }
        if let Some(ref mut v) = heap {
            v.push(allele);
        } else if len < 4 {
            inline[len] = allele;
        } else {
            let mut v = Vec::with_capacity(8);
            v.extend_from_slice(&inline);
            v.push(allele);
            heap = Some(v);
        }
        len += 1;
    };

    let mut next_phased = false;
    for (j, &ch) in val.iter().enumerate() {
        if ch == b'/' || ch == b'|' {
            push_token(&val[begin..j], next_phased);
            next_phased = ch == b'|';
            begin = j + 1;
        }
    }
    push_token(&val[begin..], next_phased);

    let phased = len > 0 && (len == 1 || all_trailing_phased);
    match heap {
        Some(alleles) => SmallGt::Heap { alleles, phased },
        None => SmallGt::Inline {
            alleles: inline,
            len: len as u8,
            phased,
        },
    }
}

fn parse_vcf_sample_subfield(
    header: &vcf::Header,
    key: &str,
    fmt_pos: usize,
    raw_sub: Option<&[u8]>,
    is_clean_utf8: bool,
) -> Option<SampleValue> {
    let raw_str_cow: Option<Cow<'_, str>> = raw_sub.map(|b| {
        if is_clean_utf8 {
            Cow::Borrowed(std::str::from_utf8(b).expect("validated utf8"))
        } else {
            decode_vcf_bytes_lossless(b)
        }
    });
    let raw_opt = raw_str_cow.as_deref();
    let val = raw_opt.unwrap_or(".");
    let val = if val.is_empty() { "." } else { val };
    if key == "GT" && fmt_pos != 0 {
        return Some(SampleValue::String(val.to_owned()));
    }
    if key == "GT" {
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
        return Some(SampleValue::Genotype(alleles.into_iter().collect()));
    }
    let meta = header.formats().get(key);
    let ty = meta.map(|m| m.ty()).unwrap_or(FormatType::String);
    let it = match ty {
        FormatType::Integer => InfoType::Integer,
        FormatType::Float => InfoType::Float,
        FormatType::Character => InfoType::Character,
        FormatType::String => InfoType::String,
    };
    if ty == FormatType::String && raw_opt == Some("") {
        return Some(SampleValue::String(String::new()));
    }
    parse_text_info(val, it, format_value_is_single(header, key).unwrap_or(true)).and_then(|v| {
        match v {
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
        }
    })
}

fn read_vcf_raw_line<R: BufRead>(
    reader: &mut R,
    raw_header: &Arc<vcf::Header>,
    subset: Option<Arc<[usize]>>,
    cap_hint: &mut usize,
) -> io::Result<Option<RawVcfRecord>> {
    let mut line = Vec::with_capacity((*cap_hint).clamp(64, 16 * 1024));
    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            return Ok(None);
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() || line[0] == b'#' || line.iter().all(|b| b.is_ascii_whitespace()) {
            continue;
        }
        *cap_hint = line.len().saturating_add(16);
        let mut tabs = [0u32; 9];
        let mut found = 0usize;
        let mut pos = 0usize;
        while found < 9 {
            let Some(rel) = memchr::memchr(b'\t', &line[pos..]) else {
                break;
            };
            let abs = pos + rel;
            tabs[found] = abs as u32;
            found += 1;
            pos = abs + 1;
        }
        if found < 7 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "VCF record has fewer than eight columns",
            ));
        }
        let col_kind = match found {
            7 => 8u8,
            8 => 9u8,
            _ => 10u8,
        };
        let pos_bytes = &line[tabs[0] as usize + 1..tabs[1] as usize];
        let pos_1based = parse_ascii_u64(pos_bytes)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid VCF POS integer"))?;
        let is_clean_utf8 =
            line.is_ascii() || std::str::from_utf8(&line).is_ok_and(|s| !s.contains(BYTE_ESC));
        return Ok(Some(RawVcfRecord {
            line,
            tabs,
            col_kind,
            pos_1based,
            is_clean_utf8,
            raw_header: Arc::clone(raw_header),
            subset,
        }));
    }
}

impl RawVcfRecord {
    #[inline]
    pub fn chrom_bytes(&self) -> &[u8] {
        &self.line[..self.tabs[0] as usize]
    }

    #[inline]
    pub fn pos(&self) -> i64 {
        self.pos_1based as i64
    }

    #[inline]
    pub fn start(&self) -> i64 {
        if self.pos_1based > 0 {
            self.pos_1based as i64 - 1
        } else {
            -1
        }
    }

    #[inline]
    pub fn id_bytes(&self) -> &[u8] {
        &self.line[self.tabs[1] as usize + 1..self.tabs[2] as usize]
    }

    #[inline]
    pub fn ref_bytes(&self) -> &[u8] {
        &self.line[self.tabs[2] as usize + 1..self.tabs[3] as usize]
    }

    #[inline]
    pub fn alt_bytes(&self) -> &[u8] {
        &self.line[self.tabs[3] as usize + 1..self.tabs[4] as usize]
    }

    #[inline]
    pub fn qual_bytes(&self) -> &[u8] {
        &self.line[self.tabs[4] as usize + 1..self.tabs[5] as usize]
    }

    #[inline]
    pub fn filter_bytes(&self) -> &[u8] {
        &self.line[self.tabs[5] as usize + 1..self.tabs[6] as usize]
    }

    #[inline]
    pub fn info_bytes(&self) -> &[u8] {
        let start = self.tabs[6] as usize + 1;
        let end = if self.col_kind >= 9 {
            self.tabs[7] as usize
        } else {
            self.line.len()
        };
        &self.line[start..end]
    }

    #[inline]
    pub fn format_bytes(&self) -> Option<&[u8]> {
        if self.col_kind < 9 {
            return None;
        }
        let start = self.tabs[7] as usize + 1;
        let end = if self.col_kind >= 10 {
            self.tabs[8] as usize
        } else {
            self.line.len()
        };
        Some(&self.line[start..end])
    }

    #[inline]
    pub fn samples_bytes(&self) -> Option<&[u8]> {
        if self.col_kind < 10 {
            return None;
        }
        Some(&self.line[self.tabs[8] as usize + 1..])
    }

    #[inline]
    pub fn qual(&self) -> Option<f32> {
        let q = self.qual_bytes();
        if q == b"." {
            None
        } else {
            std::str::from_utf8(q).ok().and_then(|s| s.parse().ok())
        }
    }

    pub fn n_alleles(&self) -> usize {
        let alt = self.alt_bytes();
        if alt.is_empty() || alt == b"." {
            return 1;
        }
        if memchr::memchr(b',', alt).is_none() {
            return 2;
        }
        1 + alt
            .split(|&b| b == b',')
            .filter(|a| !a.is_empty() && *a != b".")
            .count()
    }

    pub fn alleles_variant_types(&self) -> Vec<&'static str> {
        let ref_s = self.decode_slice(self.ref_bytes());
        let alt = self.alt_bytes();
        if alt.is_empty() || alt == b"." {
            return vec!["REF"];
        }
        let mut out = Vec::with_capacity(2);
        out.push("REF");
        for part in alt.split(|&b| b == b',') {
            if part.is_empty() || part == b"." {
                continue;
            }
            let alt_s = self.decode_slice(part);
            out.push(classify_alt_variant_type(&ref_s, &alt_s));
        }
        out
    }

    #[inline]
    fn decode_slice<'a>(&self, bytes: &'a [u8]) -> Cow<'a, str> {
        if self.is_clean_utf8 {
            Cow::Borrowed(std::str::from_utf8(bytes).expect("validated utf8"))
        } else {
            decode_vcf_bytes_lossless(bytes)
        }
    }

    pub fn stop(&self) -> i64 {
        let start = self.start();
        let info = self.info_bytes();
        if info != b"." && info.len() >= 5 {
            // Scan for the last INFO token with key == "END" and an integer value.
            let mut last_end: Option<i32> = None;
            let mut pos = 0usize;
            while pos < info.len() {
                let tok_end = match memchr::memchr(b';', &info[pos..]) {
                    Some(rel) => pos + rel,
                    None => info.len(),
                };
                let tok = &info[pos..tok_end];
                if let Some(val_b) = tok.strip_prefix(b"END=")
                    && let Ok(val_s) = std::str::from_utf8(val_b)
                    && let Ok(v) = val_s.parse::<i32>()
                {
                    last_end = Some(v);
                }
                pos = tok_end + 1;
            }
            if let Some(end) = last_end {
                let end_i64 = i64::from(end);
                if end_i64 >= start {
                    return end_i64;
                }
            }
        }
        if start < 0 {
            return 0;
        }
        let ref_b = self.ref_bytes();
        let ref_len = if self.is_clean_utf8 {
            ref_b.len()
        } else {
            decode_vcf_bytes_lossless(ref_b).len()
        };
        start + ref_len as i64
    }

    #[inline]
    pub fn rlen(&self) -> i64 {
        self.stop() - self.start()
    }

    pub fn overlaps(&self, contig: &str, q_start: i64, q_stop: Option<i64>) -> bool {
        if self.chrom_bytes() != contig.as_bytes() {
            return false;
        }
        let rs = self.start();
        let re = self.stop().max(rs + 1);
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

    pub fn filter_keys(&self) -> Vec<&[u8]> {
        let f = self.filter_bytes();
        if f.is_empty() || f == b"." {
            return Vec::new();
        }
        if memchr::memchr(b';', f).is_none() {
            return vec![f];
        }
        let mut out: Vec<&[u8]> = Vec::new();
        for part in f.split(|&b| b == b';') {
            if !part.is_empty() && part != b"." && !out.contains(&part) {
                out.push(part);
            }
        }
        out
    }

    pub fn info_keys(&self) -> Vec<&[u8]> {
        let info = self.info_bytes();
        if info.is_empty() || info == b"." {
            return Vec::new();
        }
        let mut out: Vec<&[u8]> = Vec::new();
        let mut pos = 0usize;
        while pos < info.len() {
            let tok_end = match memchr::memchr(b';', &info[pos..]) {
                Some(rel) => pos + rel,
                None => info.len(),
            };
            let tok = &info[pos..tok_end];
            if !tok.is_empty() {
                let k = match memchr::memchr(b'=', tok) {
                    Some(eq) => &tok[..eq],
                    None => tok,
                };
                if !out.contains(&k) {
                    out.push(k);
                }
            }
            pos = tok_end + 1;
        }
        out
    }

    pub fn has_info_key(&self, key: &str) -> bool {
        let info = self.info_bytes();
        if info.is_empty() || info == b"." {
            return false;
        }
        let kb = key.as_bytes();
        let mut pos = 0usize;
        while pos < info.len() {
            let tok_end = match memchr::memchr(b';', &info[pos..]) {
                Some(rel) => pos + rel,
                None => info.len(),
            };
            let tok = &info[pos..tok_end];
            if !tok.is_empty() {
                let k = match memchr::memchr(b'=', tok) {
                    Some(eq) => &tok[..eq],
                    None => tok,
                };
                if k == kb {
                    return true;
                }
            }
            pos = tok_end + 1;
        }
        false
    }

    pub fn get_info(&self, header: &vcf::Header, key: &str) -> Option<Option<InfoValue>> {
        let info = self.info_bytes();
        if info.is_empty() || info == b"." {
            return None;
        }
        let kb = key.as_bytes();
        let mut found: Option<&[u8]> = None;
        let mut pos = 0usize;
        while pos < info.len() {
            let tok_end = match memchr::memchr(b';', &info[pos..]) {
                Some(rel) => pos + rel,
                None => info.len(),
            };
            let tok = &info[pos..tok_end];
            if !tok.is_empty() {
                match memchr::memchr(b'=', tok) {
                    Some(eq) => {
                        if &tok[..eq] == kb {
                            found = Some(&tok[eq + 1..]);
                        }
                    }
                    None => {
                        if tok == kb {
                            found = Some(&[]);
                        }
                    }
                }
            }
            pos = tok_end + 1;
        }
        let val_bytes = found?;
        let meta = header.infos().get(key);
        let ty = meta.map(|m| m.ty()).unwrap_or(InfoType::String);
        let single = info_value_is_single(header, key).unwrap_or(true);
        let val_str = self.decode_slice(val_bytes);
        Some(parse_text_info(&val_str, ty, single))
    }

    pub fn decode_all_info(&self, header: &vcf::Header) -> Vec<(String, Option<InfoValue>)> {
        let info = self.info_bytes();
        if info.is_empty() || info == b"." {
            return Vec::new();
        }
        let mut out: Vec<(String, Option<InfoValue>)> = Vec::new();
        let mut pos = 0usize;
        while pos < info.len() {
            let tok_end = match memchr::memchr(b';', &info[pos..]) {
                Some(rel) => pos + rel,
                None => info.len(),
            };
            let tok = &info[pos..tok_end];
            if !tok.is_empty() {
                let (k_b, v_b) = match memchr::memchr(b'=', tok) {
                    Some(eq) => (&tok[..eq], &tok[eq + 1..]),
                    None => (tok, &[][..]),
                };
                let k_str = self.decode_slice(k_b);
                let meta = header.infos().get(k_str.as_ref());
                let ty = meta.map(|m| m.ty()).unwrap_or(InfoType::String);
                let single = info_value_is_single(header, k_str.as_ref()).unwrap_or(true);
                let v_str = self.decode_slice(v_b);
                let v = parse_text_info(&v_str, ty, single);
                if let Some(idx) = out.iter().position(|(k, _)| k == k_str.as_ref()) {
                    out[idx].1 = v;
                } else {
                    out.push((k_str.into_owned(), v));
                }
            }
            pos = tok_end + 1;
        }
        out
    }

    pub fn format_keys(&self) -> Vec<&[u8]> {
        if matches!(&self.subset, Some(keep) if keep.is_empty()) {
            return Vec::new();
        }
        let Some(fmt) = self.format_bytes() else {
            return Vec::new();
        };
        if fmt.is_empty() || fmt == b"." {
            return Vec::new();
        }
        let mut out: Vec<&[u8]> = Vec::new();
        for part in fmt.split(|&b| b == b':') {
            if !out.contains(&part) {
                out.push(part);
            }
        }
        out
    }

    /// Find the unique `SampleKeys` index of `key` in col 8 (`FORMAT`), matching `IndexSet` dedup.
    fn format_key_index(&self, key: &[u8]) -> Option<usize> {
        if matches!(&self.subset, Some(keep) if keep.is_empty()) {
            return None;
        }
        let fmt = self.format_bytes()?;
        if fmt.is_empty() || fmt == b"." {
            return None;
        }
        // Ultra-fast path for GT at index 0 (99.9% of all VCF files).
        if key == b"GT" && (fmt == b"GT" || fmt.starts_with(b"GT:")) {
            return Some(0);
        }
        let mut seen: Vec<&[u8]> = Vec::new();
        for part in fmt.split(|&b| b == b':') {
            if part == key {
                return Some(seen.len());
            }
            if !seen.contains(&part) {
                seen.push(part);
            }
        }
        None
    }

    pub fn has_format_key(&self, key: &str) -> bool {
        self.format_key_index(key.as_bytes()).is_some()
    }

    pub fn sample_count(&self) -> usize {
        if let Some(keep) = &self.subset {
            return keep.len();
        }
        let Some(sb) = self.samples_bytes() else {
            return 0;
        };
        1 + memchr::memchr_iter(b'\t', sb).count()
    }

    fn raw_sample_col(&self, sample_idx: usize) -> Option<Option<&[u8]>> {
        let sb = self.samples_bytes();
        match &self.subset {
            Some(keep) => {
                let &src_idx = keep.get(sample_idx)?;
                Some(sb.and_then(|s| nth_delim_field(s, b'\t', src_idx)))
            }
            None => {
                let col = sb.and_then(|s| nth_delim_field(s, b'\t', sample_idx))?;
                Some(Some(col))
            }
        }
    }

    /// Zero-allocation lookup of a single sample's `GT` directly from raw VCF line bytes.
    /// Returns `None` if `"GT"` is not in FORMAT or `sample_idx` is out of range;
    /// `Some(None)` if the sample column is missing due to subsetting past available columns.
    pub fn get_sample_gt_fast(&self, sample_idx: usize) -> Option<Option<SmallGt>> {
        let fmt_pos = self.format_key_index(b"GT")?;
        let Some(col) = self.raw_sample_col(sample_idx)? else {
            return Some(None);
        };
        if fmt_pos != 0 {
            // Matches `parse_vcf_line_lenient` + `sample_value_to_py`: non-first GT is String -> empty tuple ().
            return Some(Some(SmallGt::Inline {
                alleles: [None; 4],
                len: 0,
                phased: false,
            }));
        }
        let gt_bytes = nth_delim_field(col, b':', 0).unwrap_or(b".");
        Some(Some(parse_vcf_gt_fast(gt_bytes)))
    }

    /// Direct O(1) lookup of a single `(sample_idx, key)` cell from raw VCF line bytes.
    pub fn get_sample_field(
        &self,
        header: &vcf::Header,
        sample_idx: usize,
        key: &str,
    ) -> Option<Option<SampleValue>> {
        let fmt_pos = self.format_key_index(key.as_bytes())?;
        let Some(col) = self.raw_sample_col(sample_idx)? else {
            return Some(None);
        };
        let raw_sub = nth_delim_field(col, b':', fmt_pos);
        Some(parse_vcf_sample_subfield(
            header,
            key,
            fmt_pos,
            raw_sub,
            self.is_clean_utf8,
        ))
    }

    pub fn materialize(&self) -> io::Result<RecordBuf> {
        let mut rec = RecordBuf::default();
        let text = self.decode_slice(&self.line);
        parse_vcf_line_lenient(&self.raw_header, &text, &mut rec)?;
        if let Some(keep) = &self.subset {
            subset_record_samples(&mut rec, keep);
        }
        Ok(rec)
    }
}

/// `Send`-safe VCF / VCF.gz / BCF / uncompressed-BCF sequential reader.
pub enum VariantReader {
    VcfPlain {
        reader: vcf::io::Reader<BufReader<SeekableInput>>,
        line_cap: usize,
    },
    VcfGz {
        reader: vcf::io::Reader<bgzf::io::Reader<SeekableInput>>,
        line_cap: usize,
    },
    VcfGzip {
        reader: BufReader<flate2::read::MultiGzDecoder<SeekableInput>>,
        line_cap: usize,
    },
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
            let mut decoded =
                BufReader::with_capacity(64 * 1024, flate2::read::MultiGzDecoder::new(input));
            let detected = sniff_variant_format(decoded.fill_buf()?)?;
            if detected.is_bcf() {
                format = VariantFormat::Bcf;
                Self::BcfGzip(bcf::io::Reader::from(decoded))
            } else {
                Self::VcfGzip {
                    reader: decoded,
                    line_cap: 128,
                }
            }
        } else {
            match format {
                VariantFormat::Vcf => Self::VcfPlain {
                    reader: vcf::io::Reader::new(BufReader::with_capacity(64 * 1024, input)),
                    line_cap: 128,
                },
                VariantFormat::VcfGz => Self::VcfGz {
                    reader: vcf::io::Reader::new(bgzf::io::Reader::new(input)),
                    line_cap: 128,
                },
                VariantFormat::Bcf => Self::BcfGz(bcf::io::Reader::new(input)),
                VariantFormat::BcfUncompressed => Self::BcfPlain(bcf::io::Reader::from(
                    BufReader::with_capacity(64 * 1024, input),
                )),
            }
        };
        let header = reader.read_header()?;
        let data_start = reader.tell().unwrap_or(0);
        Ok((reader, header, format, data_start))
    }

    pub fn format(&self) -> VariantFormat {
        match self {
            Self::VcfPlain { .. } => VariantFormat::Vcf,
            Self::VcfGz { .. } | Self::VcfGzip { .. } => VariantFormat::VcfGz,
            Self::BcfGz(_) | Self::BcfGzip(_) => VariantFormat::Bcf,
            Self::BcfPlain(_) => VariantFormat::BcfUncompressed,
        }
    }

    fn read_header(&mut self) -> io::Result<vcf::Header> {
        match self {
            Self::VcfPlain { reader, .. } => read_text_header(reader.get_mut()),
            Self::VcfGz { reader, .. } => read_text_header(reader.get_mut()),
            Self::VcfGzip { reader, .. } => read_text_header(reader),
            Self::BcfGz(r) => read_bcf_header(r),
            Self::BcfGzip(r) => read_bcf_header(r),
            Self::BcfPlain(r) => read_bcf_header(r),
        }
    }

    /// Read the next record lazily without decoding INFO or sample payloads.
    pub fn read_raw_record(
        &mut self,
        cache: &BcfHeaderCache,
        subset: Option<Arc<[usize]>>,
    ) -> io::Result<Option<RawVariantRecord>> {
        match self {
            Self::VcfPlain { reader, line_cap } => {
                read_vcf_raw_line(reader.get_mut(), &cache.raw_header, subset, line_cap)
                    .map(|opt| opt.map(RawVariantRecord::Vcf))
            }
            Self::VcfGz { reader, line_cap } => {
                read_vcf_raw_line(reader.get_mut(), &cache.raw_header, subset, line_cap)
                    .map(|opt| opt.map(RawVariantRecord::Vcf))
            }
            Self::VcfGzip { reader, line_cap } => {
                read_vcf_raw_line(reader, &cache.raw_header, subset, line_cap)
                    .map(|opt| opt.map(RawVariantRecord::Vcf))
            }
            Self::BcfGz(r) => read_bcf_raw_frame(r.get_mut(), cache, subset)
                .map(|opt| opt.map(RawVariantRecord::Bcf)),
            Self::BcfGzip(r) => read_bcf_raw_frame(r.get_mut(), cache, subset)
                .map(|opt| opt.map(RawVariantRecord::Bcf)),
            Self::BcfPlain(r) => read_bcf_raw_frame(r.get_mut(), cache, subset)
                .map(|opt| opt.map(RawVariantRecord::Bcf)),
        }
    }

    /// Read the next record into `rec`. Returns `Ok(false)` on EOF.
    pub fn read_record(&mut self, header: &vcf::Header, rec: &mut RecordBuf) -> io::Result<bool> {
        match self {
            Self::VcfPlain { reader, .. } => {
                read_next_vcf_record_buf(reader.get_mut(), header, rec)
            }
            Self::VcfGzip { reader, .. } => read_next_vcf_record_buf(reader, header, rec),
            Self::VcfGz { reader, .. } => read_next_vcf_record_buf(reader.get_mut(), header, rec),
            Self::BcfGz(r) => read_bcf_record(r, header, rec),
            Self::BcfGzip(r) => read_bcf_record(r, header, rec),
            Self::BcfPlain(r) => read_bcf_record(r, header, rec),
        }
    }

    /// Return current cursor position (virtual position for BGZF, byte offset for plain).
    pub fn tell(&mut self) -> io::Result<u64> {
        match self {
            Self::VcfPlain { reader, .. } => reader.get_mut().stream_position(),
            Self::VcfGzip { .. } | Self::BcfGzip(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "ordinary gzip is not seekable",
            )),
            Self::VcfGz { reader, .. } => Ok(u64::from(reader.get_ref().virtual_position())),
            Self::BcfGz(r) => Ok(u64::from(r.get_ref().virtual_position())),
            Self::BcfPlain(r) => r.get_mut().stream_position(),
        }
    }

    /// Seek to a position previously returned by `tell()`.
    pub fn seek(&mut self, pos: u64) -> io::Result<u64> {
        match self {
            Self::VcfPlain { reader, .. } => reader.get_mut().seek(SeekFrom::Start(pos)),
            Self::VcfGzip { .. } | Self::BcfGzip(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "ordinary gzip is not seekable",
            )),
            Self::VcfGz { reader, .. } => {
                let vp = bgzf::VirtualPosition::from(pos);
                let out = reader.get_mut().seek(vp)?;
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
    cache: BcfHeaderCache,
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

impl IndexedVariantQuery {
    /// Yield the next overlapping record lazily, skipping out-of-range chunk records without full decode.
    pub fn next_raw(
        &mut self,
        subset: Option<Arc<[usize]>>,
    ) -> Option<io::Result<RawVariantRecord>> {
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
                let Some(raw) = self.reader.read_raw_record(&self.cache, subset.clone())? else {
                    return Ok(None);
                };
                self.last_end = self.reader.tell()?;
                if raw.overlaps(&self.contig, self.start, self.stop) {
                    return Ok(Some(raw));
                }
            }
        })();
        match result {
            Ok(Some(raw)) => Some(Ok(raw)),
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

impl Iterator for IndexedVariantQuery {
    type Item = io::Result<RecordBuf>;
    fn next(&mut self) -> Option<Self::Item> {
        self.next_raw(None)
            .map(|res| res.and_then(|raw| raw.materialize()))
    }
}

/// Open a streaming indexed query, seeking directly to its first chunk on demand.
pub fn query_indexed_file(
    data_path: &Path,
    format: VariantFormat,
    cache: &BcfHeaderCache,
    index: &VariantIndex,
    contig: &str,
    start: Option<i64>,
    stop: Option<i64>,
) -> io::Result<IndexedVariantQuery> {
    let header = &cache.raw_header;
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
            (Some(id), Some(r)) => catch_index(|| idx.query(id, r.interval())),
            _ => Ok(Vec::new()),
        }
    };
    let chunks = match index {
        VariantIndex::Tabix(i) => query(i)?,
        VariantIndex::Csi(i) => query(i)?,
    };
    let input = SeekableInput::Stream(samx_core::io::open_stream(data_path)?);
    let reader = match format {
        VariantFormat::VcfGz => VariantReader::VcfGz {
            reader: vcf::io::Reader::new(bgzf::io::Reader::new(input)),
            line_cap: 128,
        },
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
        cache: cache.clone(),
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
    bcf_header: Option<vcf::Header>,
    bcf_encoder: Option<bcf::io::Writer<Vec<u8>>>,
}

enum VariantWriterInner {
    VcfPlain(vcf::io::Writer<Box<dyn Write + Send>>),
    VcfGz(vcf::io::Writer<bgzf::io::Writer<Box<dyn Write + Send>>>),
    BcfGz(bcf::io::Writer<bgzf::io::Writer<Box<dyn Write + Send>>>),
    BcfPlain(bcf::io::Writer<Box<dyn Write + Send>>),
}

fn push_bcf_typed_header(out: &mut Vec<u8>, ty: u8, len: usize) -> io::Result<()> {
    if len < 15 {
        out.push(((len as u8) << 4) | (ty & 0x0f));
    } else {
        out.push(0xf0 | (ty & 0x0f));
        if len <= i8::MAX as usize {
            out.push(0x11);
            out.push(len as u8);
        } else if len <= i16::MAX as usize {
            out.push(0x12);
            out.extend_from_slice(&(len as i16).to_le_bytes());
        } else if len <= i32::MAX as usize {
            out.push(0x13);
            out.extend_from_slice(&(len as i32).to_le_bytes());
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BCF typed value exceeds i32::MAX",
            ));
        }
    }
    Ok(())
}

fn bcf_typed_header_and_len(bytes: &[u8], offset: &mut usize) -> io::Result<(u8, usize, usize)> {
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
        let iw = match d & 15 {
            1 => 1,
            2 => 2,
            3 => 4,
            _ => return Err(invalid()),
        };
        let end = offset.checked_add(iw).ok_or_else(invalid)?;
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
    Ok((ty, width, len))
}

fn rewrite_bcf_record_strings(
    encoded: &[u8],
    ref_override: Option<&[u8]>,
    unescape: bool,
) -> io::Result<Vec<u8>> {
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid encoded BCF record");
    if encoded.len() < 32 {
        return Err(invalid());
    }
    let l_shared = u32::from_le_bytes([encoded[0], encoded[1], encoded[2], encoded[3]]) as usize;
    let l_indiv = u32::from_le_bytes([encoded[4], encoded[5], encoded[6], encoded[7]]) as usize;
    let shared_end = 8usize.checked_add(l_shared).ok_or_else(invalid)?;
    let total_end = shared_end.checked_add(l_indiv).ok_or_else(invalid)?;
    if total_end > encoded.len() || shared_end < 32 {
        return Err(invalid());
    }
    let n_info = usize::from(u16::from_le_bytes([encoded[24], encoded[25]]));
    let n_allele = usize::from(u16::from_le_bytes([encoded[26], encoded[27]]));
    let n_sample = u32::from_le_bytes([encoded[28], encoded[29], encoded[30], 0]) as usize;
    let n_fmt = usize::from(encoded[31]);

    let mut new_shared = Vec::with_capacity(l_shared);
    new_shared.extend_from_slice(&encoded[8..32]);
    let mut off = 32usize;

    // 1. ID
    let id_range = bcf_string_range(encoded, &mut off)?;
    off = id_range.end;
    let id_bytes = if unescape {
        unescape_bcf_string_bytes(&encoded[id_range])
    } else {
        Cow::Borrowed(&encoded[id_range])
    };
    push_bcf_typed_header(&mut new_shared, 7, id_bytes.len())?;
    new_shared.extend_from_slice(&id_bytes);

    // 2. REF
    let ref_range = bcf_string_range(encoded, &mut off)?;
    off = ref_range.end;
    let ref_bytes: Cow<'_, [u8]> = if let Some(ov) = ref_override {
        Cow::Borrowed(ov)
    } else if unescape {
        unescape_bcf_string_bytes(&encoded[ref_range])
    } else {
        Cow::Borrowed(&encoded[ref_range])
    };
    push_bcf_typed_header(&mut new_shared, 7, ref_bytes.len())?;
    new_shared.extend_from_slice(&ref_bytes);

    // 3. ALTs
    for _ in 1..n_allele {
        let alt_range = bcf_string_range(encoded, &mut off)?;
        off = alt_range.end;
        let alt_bytes = if unescape {
            unescape_bcf_string_bytes(&encoded[alt_range])
        } else {
            Cow::Borrowed(&encoded[alt_range])
        };
        push_bcf_typed_header(&mut new_shared, 7, alt_bytes.len())?;
        new_shared.extend_from_slice(&alt_bytes);
    }

    // 4. FILTER (verbatim)
    let flt_start = off;
    let (_, flt_range) = bcf_typed_range(encoded, &mut off)?;
    off = flt_range.end;
    new_shared.extend_from_slice(&encoded[flt_start..off]);

    // 5. INFO fields
    for _ in 0..n_info {
        let key_start = off;
        let (_, key_range) = bcf_typed_range(encoded, &mut off)?;
        off = key_range.end;
        new_shared.extend_from_slice(&encoded[key_start..off]);

        let val_start = off;
        let (ty, val_range) = bcf_typed_range(encoded, &mut off)?;
        off = val_range.end;
        if ty == 7 && unescape {
            let unescaped = unescape_bcf_string_bytes(&encoded[val_range]);
            push_bcf_typed_header(&mut new_shared, 7, unescaped.len())?;
            new_shared.extend_from_slice(&unescaped);
        } else {
            new_shared.extend_from_slice(&encoded[val_start..off]);
        }
    }
    if off != shared_end {
        return Err(invalid());
    }

    // 6. Indiv (FORMAT) fields
    let mut new_indiv = Vec::with_capacity(l_indiv);
    if !unescape {
        new_indiv.extend_from_slice(&encoded[shared_end..total_end]);
    } else {
        for _ in 0..n_fmt {
            let key_start = off;
            let (_, key_range) = bcf_typed_range(encoded, &mut off)?;
            off = key_range.end;
            new_indiv.extend_from_slice(&encoded[key_start..off]);

            let val_start = off;
            let (ty, width, stride) = bcf_typed_header_and_len(encoded, &mut off)?;
            let payload_len = stride
                .checked_mul(width)
                .and_then(|v| v.checked_mul(n_sample))
                .ok_or_else(invalid)?;
            let payload_end = off.checked_add(payload_len).ok_or_else(invalid)?;
            if payload_end > total_end {
                return Err(invalid());
            }
            if ty == 7 && n_sample > 0 && stride > 0 {
                let mut per_sample: Vec<Vec<u8>> = Vec::with_capacity(n_sample);
                let mut new_stride = 0usize;
                for s_idx in 0..n_sample {
                    let s_start = off + s_idx * stride;
                    let raw_slice = &encoded[s_start..s_start + stride];
                    let trim_end = raw_slice.iter().position(|&b| b == 0).unwrap_or(stride);
                    let unescaped = unescape_bcf_string_bytes(&raw_slice[..trim_end]).into_owned();
                    new_stride = new_stride.max(unescaped.len());
                    per_sample.push(unescaped);
                }
                push_bcf_typed_header(&mut new_indiv, 7, new_stride)?;
                for sample_bytes in per_sample {
                    new_indiv.extend_from_slice(&sample_bytes);
                    new_indiv.resize(new_indiv.len() + (new_stride - sample_bytes.len()), 0);
                }
            } else {
                new_indiv.extend_from_slice(&encoded[val_start..payload_end]);
            }
            off = payload_end;
        }
        if off != total_end {
            return Err(invalid());
        }
    }

    let mut out = Vec::with_capacity(8 + new_shared.len() + new_indiv.len());
    out.extend_from_slice(&(new_shared.len() as u32).to_le_bytes());
    out.extend_from_slice(&(new_indiv.len() as u32).to_le_bytes());
    out.extend_from_slice(&new_shared);
    out.extend_from_slice(&new_indiv);
    Ok(out)
}

fn record_contains_byte_esc(rec: &RecordBuf) -> bool {
    if rec.ids().as_ref().iter().any(|s| s.contains(BYTE_ESC))
        || rec.reference_bases().contains(BYTE_ESC)
        || rec
            .alternate_bases()
            .as_ref()
            .iter()
            .any(|a| a.as_deref().is_some_and(|s| s.contains(BYTE_ESC)))
    {
        return true;
    }
    if rec.info().as_ref().values().any(|v| match v {
        Some(InfoValue::String(s)) => s.contains(BYTE_ESC),
        Some(InfoValue::Array(InfoArray::String(vs))) => vs
            .iter()
            .any(|s| s.as_deref().is_some_and(|t| t.contains(BYTE_ESC))),
        _ => false,
    }) {
        return true;
    }
    rec.samples().values().any(|row| {
        row.values().iter().any(|v| match v {
            Some(SampleValue::String(s)) => s.contains(BYTE_ESC),
            Some(SampleValue::Array(SampleArray::String(vs))) => vs
                .iter()
                .any(|s| s.as_deref().is_some_and(|t| t.contains(BYTE_ESC))),
            _ => false,
        })
    })
}

/// Extract the `ID=` value from a structured VCF header line (`##KIND=<ID=...,...>`).
fn header_structured_id(line: &str) -> Option<&str> {
    let (_, rest) = line.split_once("=<ID=")?;
    let end = rest.find([',', '>']).unwrap_or(rest.len());
    Some(&rest[..end])
}

/// Build an htslib-compatible BCF header text (exact source order, no stale `IDX=`)
/// together with a `vcf::Header` whose `idx()` fields and `string_maps` match the
/// exact line-by-line dictionary indices that both htslib and noodles derive when
/// reading that emitted header text.
fn prepare_bcf_header(header: &vcf::Header) -> io::Result<(vcf::Header, String)> {
    let hdr_text = format_header(header)?;
    let mut contig_idx: HashMap<&str, usize> = HashMap::new();
    let mut string_idx: HashMap<&str, usize> = HashMap::new();
    string_idx.insert("PASS", 0);
    let mut next_contig = 0usize;
    let mut next_str = 1usize;

    for line in hdr_text.lines() {
        if line.starts_with("##contig=<ID=") {
            if let Some(id) = header_structured_id(line)
                && !contig_idx.contains_key(id)
            {
                contig_idx.insert(id, next_contig);
                next_contig += 1;
            }
        } else if (line.starts_with("##FILTER=<ID=")
            || line.starts_with("##INFO=<ID=")
            || line.starts_with("##FORMAT=<ID="))
            && let Some(id) = header_structured_id(line)
            && !string_idx.contains_key(id)
        {
            string_idx.insert(id, next_str);
            next_str += 1;
        }
    }

    let mut bcf_h = header.clone();
    bcf_h.other_records_mut().shift_remove(HEADER_ORDER);
    bcf_h.other_records_mut().shift_remove(HEADER_SNAPSHOT);

    for (id, entry) in bcf_h.contigs_mut() {
        let idx = contig_idx.get(id.as_str()).copied().unwrap_or_else(|| {
            let n = next_contig;
            next_contig += 1;
            n
        });
        *entry.idx_mut() = Some(idx);
    }
    let mut extra_str: HashMap<String, usize> = HashMap::new();
    let mut assign_str = |id: &str| -> usize {
        if let Some(&idx) = string_idx.get(id) {
            return idx;
        }
        *extra_str.entry(id.to_owned()).or_insert_with(|| {
            let n = next_str;
            next_str += 1;
            n
        })
    };
    for (id, entry) in bcf_h.infos_mut() {
        *entry.idx_mut() = Some(assign_str(id.as_str()));
    }
    for (id, entry) in bcf_h.filters_mut() {
        *entry.idx_mut() = Some(assign_str(id.as_str()));
    }
    for (id, entry) in bcf_h.formats_mut() {
        *entry.idx_mut() = Some(assign_str(id.as_str()));
    }
    sync_string_maps(&mut bcf_h)?;
    Ok((bcf_h, hdr_text))
}

/// Encode through a reusable cached BCF encoder, repairing REF normalization,
/// missing scalar INFO (`DP=.`/`FL=.`/`NOTE=.`), `.`/`""` string-array elements,
/// and lossless non-UTF-8 byte escapes.
fn write_bcf_record<W: Write>(
    sink: &mut W,
    encoder: &mut bcf::io::Writer<Vec<u8>>,
    header: &vcf::Header,
    rec: &RecordBuf,
) -> io::Result<()> {
    let needs_ref = rec
        .reference_bases()
        .bytes()
        .any(|b| !b"ACGTN".contains(&b));
    let needs_info = rec.info().as_ref().iter().any(|(k, v)| match v {
        None => header
            .infos()
            .get(k)
            .is_some_and(|m| m.ty() != InfoType::Flag),
        Some(InfoValue::Array(InfoArray::String(vs))) => {
            vs.is_empty() || vs.iter().any(|s| matches!(s.as_deref(), Some("" | ".")))
        }
        _ => false,
    });
    let needs_sample_fix = rec.samples().values().any(|row| {
        row.values().iter().any(|v| match v {
            Some(SampleValue::String(s)) => s.is_empty() || s == ".",
            Some(SampleValue::Character('.')) => true,
            Some(SampleValue::Array(SampleArray::String(vs))) => {
                vs.iter().any(|s| matches!(s.as_deref(), Some("" | ".")))
            }
            Some(SampleValue::Array(SampleArray::Character(vs))) => vs.contains(&Some('.')),
            _ => false,
        })
    });
    let needs_unescape = record_contains_byte_esc(rec);

    if !needs_ref && !needs_info && !needs_sample_fix && !needs_unescape {
        encoder.get_mut().clear();
        encoder.write_variant_record(header, rec)?;
        return sink.write_all(encoder.get_ref());
    }

    let mut tmp = rec.clone();
    let mut has_empty_elem_marker = false;
    let ref_bytes =
        needs_ref.then(|| encode_vcf_bytes_lossless(rec.reference_bases()).into_owned());
    if let Some(ref rb) = ref_bytes {
        *tmp.reference_bases_mut() = "A".repeat(rb.len());
    }
    if needs_info {
        for (k, v) in tmp.info_mut().as_mut().iter_mut() {
            match v {
                None => {
                    if let Some(meta) = header.infos().get(k) {
                        match meta.ty() {
                            InfoType::Integer => {
                                *v = Some(InfoValue::Array(InfoArray::Integer(vec![None])));
                            }
                            InfoType::Float => {
                                *v = Some(InfoValue::Array(InfoArray::Float(vec![None])));
                            }
                            InfoType::String => {
                                *v = Some(InfoValue::String(".".to_owned()));
                            }
                            InfoType::Character => {
                                *v = Some(InfoValue::Character('.'));
                            }
                            InfoType::Flag => {}
                        }
                    }
                }
                Some(InfoValue::Array(InfoArray::String(values))) => {
                    let joined = values
                        .iter()
                        .map(|s| s.as_deref().unwrap_or("."))
                        .collect::<Vec<_>>()
                        .join(",");
                    if joined.is_empty() {
                        *v = Some(InfoValue::String(EMPTY_ELEM_MARK.to_owned()));
                        has_empty_elem_marker = true;
                    } else {
                        *v = Some(InfoValue::String(joined));
                    }
                }
                _ => {}
            }
        }
    }
    if needs_sample_fix {
        let (keys, mut rows): (SampleKeys, Vec<Vec<Option<SampleValue>>>) =
            std::mem::take(tmp.samples_mut()).into();
        for row in &mut rows {
            for value in row {
                match value {
                    Some(SampleValue::String(s)) if s.is_empty() => {
                        *value = Some(SampleValue::String(EMPTY_ELEM_MARK.to_owned()));
                        has_empty_elem_marker = true;
                    }
                    Some(SampleValue::String(s)) if s == "." => {
                        *value = None;
                    }
                    Some(SampleValue::Character('.')) => {
                        *value = None;
                    }
                    Some(SampleValue::Array(SampleArray::String(values))) => {
                        for elem in values.iter_mut() {
                            match elem.as_deref() {
                                Some(".") => *elem = None,
                                Some("") => {
                                    *elem = Some(EMPTY_ELEM_MARK.to_owned());
                                    has_empty_elem_marker = true;
                                }
                                _ => {}
                            }
                        }
                    }
                    Some(SampleValue::Array(SampleArray::Character(values))) => {
                        for elem in values.iter_mut() {
                            if *elem == Some('.') {
                                *elem = None;
                            }
                        }
                    }
                    _ => {}
                }
            }
        }
        *tmp.samples_mut() = Samples::new(keys, rows);
    }
    encoder.get_mut().clear();
    encoder.write_variant_record(header, &tmp)?;
    if needs_ref || needs_unescape || has_empty_elem_marker {
        let rewritten = rewrite_bcf_record_strings(
            encoder.get_ref(),
            ref_bytes.as_deref(),
            needs_unescape || has_empty_elem_marker,
        )?;
        sink.write_all(&rewritten)
    } else {
        sink.write_all(encoder.get_ref())
    }
}

/// Write a BCF 2.2 header in exact source line order, restoring any raw non-UTF-8
/// bytes escaped with `BYTE_ESC`.
fn write_bcf_header_bytes<W: Write>(sink: &mut W, hdr_text: &str) -> io::Result<()> {
    let mut unescaped = encode_vcf_bytes_lossless(hdr_text).into_owned();
    unescaped.push(0);
    let l_text = u32::try_from(unescaped.len())
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    sink.write_all(b"BCF\x02\x02")?;
    sink.write_all(&l_text.to_le_bytes())?;
    sink.write_all(&unescaped)?;
    Ok(())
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
        let h = header.clone();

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
            bcf_header: None,
            bcf_encoder: None,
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
                let (bcf_h, hdr_text) = prepare_bcf_header(header)?;
                let mut enc = bcf::io::Writer::from(Vec::new());
                enc.write_header(&bcf_h)?;
                enc.get_mut().clear();
                write_bcf_header_bytes(w.get_mut(), &hdr_text)?;
                self.bcf_header = Some(bcf_h);
                self.bcf_encoder = Some(enc);
                Ok(())
            }
            VariantWriterInner::BcfPlain(w) => {
                let (bcf_h, hdr_text) = prepare_bcf_header(header)?;
                let mut enc = bcf::io::Writer::from(Vec::new());
                enc.write_header(&bcf_h)?;
                enc.get_mut().clear();
                write_bcf_header_bytes(w.get_mut(), &hdr_text)?;
                self.bcf_header = Some(bcf_h);
                self.bcf_encoder = Some(enc);
                Ok(())
            }
        }
    }

    pub fn write_record(&mut self, header: &vcf::Header, rec: &RecordBuf) -> io::Result<()> {
        if !self.header_written {
            self.write_header(header)?;
        }
        match &mut self.inner {
            VariantWriterInner::VcfPlain(w) => w
                .get_mut()
                .write_all(&encode_vcf_bytes_lossless(&format_record(header, rec)?)),
            VariantWriterInner::VcfGz(w) => w
                .get_mut()
                .write_all(&encode_vcf_bytes_lossless(&format_record(header, rec)?)),
            VariantWriterInner::BcfGz(w) => {
                let bcf_hdr = self.bcf_header.as_ref().unwrap_or(header);
                let enc = self
                    .bcf_encoder
                    .as_mut()
                    .ok_or_else(|| io::Error::other("BCF encoder not initialized"))?;
                write_bcf_record(w.get_mut(), enc, bcf_hdr, rec)
            }
            VariantWriterInner::BcfPlain(w) => {
                let bcf_hdr = self.bcf_header.as_ref().unwrap_or(header);
                let enc = self
                    .bcf_encoder
                    .as_mut()
                    .ok_or_else(|| io::Error::other("BCF encoder not initialized"))?;
                write_bcf_record(w.get_mut(), enc, bcf_hdr, rec)
            }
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
            "PUA=\u{E0E9}\u{E080}\u{E000}ok".as_bytes(),
        ] {
            let decoded = decode_vcf_bytes_lossless(raw);
            assert_eq!(encode_vcf_bytes_lossless(&decoded).as_ref(), raw);
        }
        // Legitimate UTF-8 PUA characters in U+E080..=U+E0FF must stay untouched.
        let pua = "pua\u{E0E9}\u{E080}ok";
        assert_eq!(decode_vcf_bytes_lossless(pua.as_bytes()).as_ref(), pua);
        assert_eq!(encode_vcf_bytes_lossless(pua).as_ref(), pua.as_bytes());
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
        assert!(reader.position() <= 258);
        // Valid >1 MiB #CHROM header line (e.g. 150k+ samples) must be accepted.
        let mut big_hdr = String::from(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
        );
        for i in 0..150_000 {
            big_hdr.push_str(&format!("\tS{i:06}"));
        }
        big_hdr.push('\n');
        assert!(big_hdr.len() > 1024 * 1024);
        let mut reader = Cursor::new(big_hdr.into_bytes());
        let parsed = read_text_header(&mut reader).expect("valid large #CHROM header must parse");
        assert_eq!(parsed.sample_names().len(), 150_000);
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
            let mut enc = bcf::io::Writer::from(Vec::new());
            enc.write_header(&header)?;
            enc.get_mut().clear();
            let mut out = Vec::new();
            write_bcf_record(&mut out, &mut enc, &header, &rec)?;
            let mut reader = bcf::io::Reader::from(Cursor::new(out));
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

    #[test]
    fn bcf_to_bcf_gatk_header_order_roundtrip() -> io::Result<()> {
        // Non-PASS FILTER and FORMAT before INFO (default GATK layout).
        let text = concat!(
            "##fileformat=VCFv4.2\n",
            "##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n",
            "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n",
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele freq\">\n",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">\n",
            "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS MQ\">\n",
            "##contig=<ID=chr1,length=100000>\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        );
        let h = parse_header_str(text)?;
        let line = "chr1\t10002\trs1\tA\tG\t9.5\tLowQual\tAC=2;AF=1;DP=4;MQ=22.5\tGT:AD:DP:GQ\t1/1:0,4:4:12\n";
        let rec = parse_record_line(&h, line)?;

        // Write BCF #1
        let buf1 = std::sync::Arc::new(std::sync::Mutex::new(Vec::<u8>::new()));
        struct SharedVec(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);
        impl Write for SharedVec {
            fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                self.0.lock().unwrap().extend_from_slice(b);
                Ok(b.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let (mut w1, h1) = VariantWriter::open(
            Box::new(SharedVec(std::sync::Arc::clone(&buf1))),
            VariantFormat::BcfUncompressed,
            None,
            &h,
        )?;
        w1.write_record(&h1, &rec)?;
        w1.finish()?;

        // Read BCF #1 and copy into BCF #2
        let bytes1 = buf1.lock().unwrap().clone();
        let (mut r1, rh1, _, _) = VariantReader::open(
            SeekableInput::Custom(Box::new(Cursor::new(bytes1))),
            Some(VariantFormat::BcfUncompressed),
        )?;
        let mut rec1 = RecordBuf::default();
        assert!(r1.read_record(&rh1, &mut rec1)?);
        assert_eq!(format_record(&rh1, &rec1)?, line);

        let buf2 = std::sync::Arc::new(std::sync::Mutex::new(Vec::<u8>::new()));
        let (mut w2, h2) = VariantWriter::open(
            Box::new(SharedVec(std::sync::Arc::clone(&buf2))),
            VariantFormat::BcfUncompressed,
            None,
            &rh1,
        )?;
        w2.write_record(&h2, &rec1)?;
        w2.finish()?;

        // Read BCF #2 and verify zero field shifting
        let bytes2 = buf2.lock().unwrap().clone();
        let (mut r2, rh2, _, _) = VariantReader::open(
            SeekableInput::Custom(Box::new(Cursor::new(bytes2))),
            Some(VariantFormat::BcfUncompressed),
        )?;
        let mut rec2 = RecordBuf::default();
        assert!(r2.read_record(&rh2, &mut rec2)?);
        assert_eq!(format_record(&rh2, &rec2)?, line);
        Ok(())
    }

    #[test]
    fn bcf_latin1_format_u_e000_and_missing_dp_roundtrip() -> io::Result<()> {
        let raw_vcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=1000>\n",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
            "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"Note\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=FS,Number=1,Type=String,Description=\"FS\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        );
        let h = parse_header_str(raw_vcf)?;
        let mut line_bytes = b"chr1\t10\t.\tA\tG\t.\tPASS\tDP=.;NOTE=caf".to_vec();
        line_bytes.push(0xe9);
        line_bytes.extend_from_slice(b"\tGT:FS\t0/1:f");
        line_bytes.push(0xe9);
        line_bytes.extend_from_slice(
            "_\u{E000}_\u{E000}\u{E000}_\u{E000}\u{E001}_\u{E000}\u{E0E9}\n".as_bytes(),
        );
        let decoded_line = decode_vcf_bytes_lossless(&line_bytes);
        let rec = parse_record_line(&h, &decoded_line)?;

        let buf = std::sync::Arc::new(std::sync::Mutex::new(Vec::<u8>::new()));
        struct SharedVec(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);
        impl Write for SharedVec {
            fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                self.0.lock().unwrap().extend_from_slice(b);
                Ok(b.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let (mut w, wh) = VariantWriter::open(
            Box::new(SharedVec(std::sync::Arc::clone(&buf))),
            VariantFormat::BcfUncompressed,
            None,
            &h,
        )?;
        w.write_record(&wh, &rec)?;
        w.finish()?;

        let bcf_bytes = buf.lock().unwrap().clone();
        let (mut r, rh, _, _) = VariantReader::open(
            SeekableInput::Custom(Box::new(Cursor::new(bcf_bytes))),
            Some(VariantFormat::BcfUncompressed),
        )?;
        let mut out = RecordBuf::default();
        assert!(r.read_record(&rh, &mut out)?);
        let formatted = encode_vcf_bytes_lossless(&format_record(&rh, &out)?).into_owned();
        assert_eq!(formatted, line_bytes);
        assert_eq!(out.info().get("DP"), Some(None));
        Ok(())
    }

    #[test]
    fn corrupt_tbi_csi_bai_counts_and_aux_rejected_fast() {
        // Inflated n_bin in TBI
        let mut bad_tbi = b"TBI\x01".to_vec();
        bad_tbi.extend_from_slice(&1i32.to_le_bytes()); // n_ref = 1
        bad_tbi.extend_from_slice(&[0u8; 24]); // 6 header i32s
        bad_tbi.extend_from_slice(&0i32.to_le_bytes()); // l_nm = 0
        bad_tbi.extend_from_slice(&100_000_000i32.to_le_bytes()); // n_bin = 1e8
        assert!(crate::tabix::validate_tbi_csi_bytes(&bad_tbi).is_err());

        // Mismatched CSI l_aux vs l_nm
        let mut bad_csi = b"CSI\x01".to_vec();
        bad_csi.extend_from_slice(&14i32.to_le_bytes());
        bad_csi.extend_from_slice(&5i32.to_le_bytes());
        bad_csi.extend_from_slice(&43i32.to_le_bytes()); // l_aux = 43
        bad_csi.extend_from_slice(&[0u8; 28]); // l_nm = 0 (28 + 0 != 43)
        bad_csi.extend_from_slice(b"chr1\0chr2\0chr3\0");
        bad_csi.extend_from_slice(&0i32.to_le_bytes()); // n_ref = 0
        assert!(crate::tabix::validate_tbi_csi_bytes(&bad_csi).is_err());

        // Inflated n_bin in BAI
        let mut bad_bai = b"BAI\x01".to_vec();
        bad_bai.extend_from_slice(&1i32.to_le_bytes());
        bad_bai.extend_from_slice(&100_000_000i32.to_le_bytes());
        assert!(crate::tabix::validate_tbi_csi_bytes(&bad_bai).is_err());
    }

    #[test]
    fn corrupt_bcf_nsample_and_truncated_l_text_rejected_fast() -> io::Result<()> {
        let text = concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=1000>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        );
        let h = parse_header_str(text)?;
        let rec = parse_record_line(&h, "chr1\t10\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")?;
        let buf = std::sync::Arc::new(std::sync::Mutex::new(Vec::<u8>::new()));
        struct SharedVec(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);
        impl Write for SharedVec {
            fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                self.0.lock().unwrap().extend_from_slice(b);
                Ok(b.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let (mut w, wh) = VariantWriter::open(
            Box::new(SharedVec(std::sync::Arc::clone(&buf))),
            VariantFormat::BcfUncompressed,
            None,
            &h,
        )?;
        w.write_record(&wh, &rec)?;
        w.finish()?;
        let valid = buf.lock().unwrap().clone();
        let l_text = u32::from_le_bytes([valid[5], valid[6], valid[7], valid[8]]) as usize;
        let rec_off = 9 + l_text;

        // Corrupt n_fmt_sample words must fail immediately without huge allocations.
        for word in [
            0xffff_ffffu32,
            0x40ff_ffffu32,
            0x01ff_ffffu32,
            0x00ff_ffffu32,
            0x0100_0002u32,
            0xff00_0001u32,
        ] {
            let mut bad = valid.clone();
            bad[rec_off + 8 + 20..rec_off + 8 + 24].copy_from_slice(&word.to_le_bytes());
            let (mut r, rh, _, _) = VariantReader::open(
                SeekableInput::Custom(Box::new(Cursor::new(bad))),
                Some(VariantFormat::BcfUncompressed),
            )?;
            let mut out = RecordBuf::default();
            assert!(
                r.read_record(&rh, &mut out).is_err(),
                "expected error for n_fmt_sample={word:#010x}"
            );
        }

        // Inflated l_text (4 GiB) or truncated l_text (10 KiB with ~200 B present) must fail at open.
        for fake_len in [u32::MAX, 10_000u32] {
            let mut bad_hdr = valid.clone();
            bad_hdr[5..9].copy_from_slice(&fake_len.to_le_bytes());
            let res = VariantReader::open(
                SeekableInput::Custom(Box::new(Cursor::new(bad_hdr))),
                Some(VariantFormat::BcfUncompressed),
            );
            assert!(res.is_err(), "expected error for fake l_text={fake_len}");
        }

        // Invalid empty non-string / type-0 FORMAT payloads with n_sample > 0 must be rejected.
        let l_shared = u32::from_le_bytes([
            valid[rec_off],
            valid[rec_off + 1],
            valid[rec_off + 2],
            valid[rec_off + 3],
        ]) as usize;
        let shared_slice = &valid[rec_off + 8..rec_off + 8 + l_shared];
        for bad_indiv in [[0x11u8, 0x01u8, 0x00u8], [0x11u8, 0x01u8, 0x01u8]] {
            let mut zero_fmt = valid[..rec_off].to_vec();
            zero_fmt.extend_from_slice(&(l_shared as u32).to_le_bytes());
            zero_fmt.extend_from_slice(&(bad_indiv.len() as u32).to_le_bytes());
            zero_fmt.extend_from_slice(shared_slice);
            zero_fmt.extend_from_slice(&bad_indiv);
            let (mut rz, rhz, _, _) = VariantReader::open(
                SeekableInput::Custom(Box::new(Cursor::new(zero_fmt))),
                Some(VariantFormat::BcfUncompressed),
            )?;
            let mut outz = RecordBuf::default();
            assert!(rz.read_record(&rhz, &mut outz).is_err());
        }
        Ok(())
    }

    #[test]
    fn lazy_vcf_and_bcf_match_materialized_and_reject_corrupt_fast() -> io::Result<()> {
        let vcf_text = concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=10000>\n",
            "##contig=<ID=chr2,length=5000>\n",
            "##FILTER=<ID=LowQual,Description=\"Low qual\">\n",
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n",
            "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP\">\n",
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample depth\">\n",
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n",
            "chr1\t10\trs1;rs2\tA\tG,T\t30.5\tPASS\tDP=50;AF=0.25,0.1;DB\tGT:DP:AD\t0|1:20:10,10,0\t./1:15:.,8,7\t0|1|2|0|1:5:1,2,2\n",
            "chr1\t25\t.\tC\t.\t.\tLowQual\tDP=10;END=40\tGT:DP\t0:10\t./.:.\t.:.\n",
            "chr2\t50\trs3\tACGT\tA\t99\tPASS\tDP=80;AF=0.5\tGT:DP\t1/1:40\t0|1/0:20\t0/0:20\n",
        );

        // Build matching uncompressed BCF bytes from the same VCF.
        let hdr_text: String = vcf_text
            .lines()
            .filter(|l| l.starts_with('#'))
            .map(|l| format!("{l}\n"))
            .collect();
        let hdr = parse_header_str(&hdr_text)?;
        let buf = std::sync::Arc::new(std::sync::Mutex::new(Vec::<u8>::new()));
        struct SharedVec(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);
        impl Write for SharedVec {
            fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                self.0.lock().unwrap().extend_from_slice(b);
                Ok(b.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let (mut w, wh) = VariantWriter::open(
            Box::new(SharedVec(std::sync::Arc::clone(&buf))),
            VariantFormat::BcfUncompressed,
            None,
            &hdr,
        )?;
        for line in vcf_text.lines().filter(|l| !l.starts_with('#')) {
            let rec = parse_record_line(&hdr, line)?;
            w.write_record(&wh, &rec)?;
        }
        w.finish()?;
        let bcf_bytes = buf.lock().unwrap().clone();

        let subsets: [Option<Arc<[usize]>>; 3] = [
            None,
            Some(Arc::from(&[0usize, 2usize][..])),
            Some(Arc::from(&[][..])),
        ];

        for (fmt_opt, bytes) in [
            (Some(VariantFormat::Vcf), vcf_text.as_bytes().to_vec()),
            (Some(VariantFormat::BcfUncompressed), bcf_bytes),
        ] {
            for subset in &subsets {
                let (mut reader, rh, _, _) = VariantReader::open(
                    SeekableInput::Custom(Box::new(Cursor::new(bytes.clone()))),
                    fmt_opt,
                )?;
                let mut clean_rh = rh.clone();
                strip_header_internal_caches(&mut clean_rh);
                let cache = BcfHeaderCache::new(Arc::new(clean_rh));
                let mut count = 0usize;
                while let Some(raw) = reader.read_raw_record(&cache, subset.clone())? {
                    count += 1;
                    let mat = raw.materialize()?;
                    match &raw {
                        RawVariantRecord::Bcf(b) => {
                            assert_eq!(b.chrom(), mat.reference_sequence_name());
                            assert_eq!(b.pos(), record_pos(&mat));
                            assert_eq!(b.start(), record_start(&mat));
                            assert_eq!(b.stop(), record_stop(&mat));
                            assert_eq!(b.rlen(), record_stop(&mat) - record_start(&mat));
                            assert_eq!(b.qual(), mat.quality_score());
                            assert_eq!(
                                b.alleles_variant_types(),
                                record_alleles_variant_types(&mat)
                            );
                            assert_eq!(
                                b.filter_keys(),
                                mat.filters()
                                    .as_ref()
                                    .iter()
                                    .map(String::as_str)
                                    .collect::<Vec<_>>()
                            );
                            assert_eq!(b.sample_count(), mat.samples().values().count());
                            assert_eq!(
                                b.format_keys(),
                                mat.samples()
                                    .keys()
                                    .as_ref()
                                    .iter()
                                    .map(String::as_str)
                                    .collect::<Vec<_>>()
                            );
                            for k in ["DP", "AF", "DB", "END", "NOPE"] {
                                assert_eq!(b.has_info_key(k), mat.info().get(k).is_some());
                                assert_eq!(
                                    b.get_info(&rh, k)?,
                                    mat.info().get(k).map(|o| o.cloned())
                                );
                            }
                            for si in 0..b.sample_count() {
                                let gt_fast = b.get_sample_gt_fast(si)?.flatten();
                                let mat_gt = match sample_get(&mat, si, "GT") {
                                    Some(Some(SampleValue::Genotype(g))) => Some(g),
                                    _ => None,
                                };
                                assert_eq!(gt_fast.is_some(), mat_gt.is_some());
                                if let (Some(gf), Some(mg)) = (gt_fast, mat_gt) {
                                    let exp_alleles: Vec<Option<usize>> =
                                        mg.as_ref().iter().map(|a| a.position()).collect();
                                    assert_eq!(gf.as_slice(), exp_alleles.as_slice());
                                    assert_eq!(gf.is_phased(), genotype_is_phased(mg));
                                }
                                for fk in ["GT", "DP", "AD", "MISSING"] {
                                    assert_eq!(
                                        b.get_sample_field(&rh, si, fk)?,
                                        sample_get(&mat, si, fk).map(|o| o.cloned())
                                    );
                                }
                            }
                        }
                        RawVariantRecord::Vcf(v) => {
                            assert_eq!(v.chrom_bytes(), mat.reference_sequence_name().as_bytes());
                            assert_eq!(v.pos(), record_pos(&mat));
                            assert_eq!(v.start(), record_start(&mat));
                            assert_eq!(v.stop(), record_stop(&mat));
                            assert_eq!(v.rlen(), record_stop(&mat) - record_start(&mat));
                            assert_eq!(v.qual(), mat.quality_score());
                            assert_eq!(
                                v.alleles_variant_types(),
                                record_alleles_variant_types(&mat)
                            );
                            assert_eq!(v.sample_count(), mat.samples().values().count());
                            for k in ["DP", "AF", "DB", "END", "NOPE"] {
                                assert_eq!(v.has_info_key(k), mat.info().get(k).is_some());
                                assert_eq!(
                                    v.get_info(&rh, k),
                                    mat.info().get(k).map(|o| o.cloned())
                                );
                            }
                            for si in 0..v.sample_count() {
                                let gt_fast = v.get_sample_gt_fast(si).flatten();
                                let mat_gt = match sample_get(&mat, si, "GT") {
                                    Some(Some(SampleValue::Genotype(g))) => Some(g),
                                    _ => None,
                                };
                                assert_eq!(gt_fast.is_some(), mat_gt.is_some());
                                if let (Some(gf), Some(mg)) = (gt_fast, mat_gt) {
                                    let exp_alleles: Vec<Option<usize>> =
                                        mg.as_ref().iter().map(|a| a.position()).collect();
                                    assert_eq!(gf.as_slice(), exp_alleles.as_slice());
                                    assert_eq!(gf.is_phased(), genotype_is_phased(mg));
                                }
                                for fk in ["GT", "DP", "AD", "MISSING"] {
                                    assert_eq!(
                                        v.get_sample_field(&rh, si, fk),
                                        sample_get(&mat, si, fk).map(|o| o.cloned())
                                    );
                                }
                            }
                        }
                    }
                }
                assert_eq!(count, 3);
            }
        }
        Ok(())
    }

    #[test]
    fn huge_header_idx_rejected_without_allocating() {
        for line in [
            "##contig=<ID=chrX,length=100,IDX=2000000000>\n",
            "##INFO=<ID=SP,Number=1,Type=Integer,Description=\"d\",IDX=2000000000>\n",
            "##FORMAT=<ID=SP,Number=1,Type=Integer,Description=\"d\",IDX=2000000000>\n",
            "##FILTER=<ID=SP,Description=\"d\",IDX=2000000000>\n",
            "##contig=<ID=chrY,length=100,IDX=18446744073709551615>\n",
        ] {
            let hdr = format!(
                "##fileformat=VCFv4.2\n{line}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            );
            let err = parse_header_str(&hdr).expect_err("expected huge IDX rejection");
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert!(
                err.to_string().contains("exceeds safety limit"),
                "unexpected error for {line}: {err}"
            );
        }
    }
}
