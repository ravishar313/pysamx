//! Additive Rust fast paths: Arrow C Data Interface, NumPy matrices, pushed-down filters,
//! and sorted multi-region BED queries (Phase 2B).
//!
//! All `#[pyclass]` types are `Send + Sync` (compiled under `#[pymodule(gil_used = false)]`).

use std::collections::VecDeque;
use std::io::{self, BufRead, BufReader, Read, Seek};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use noodles::sam::alignment::RecordBuf;
use noodles::{bgzf, cram, sam};
use pyo3::exceptions::{PyMemoryError, PyNotImplementedError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAnyMethods, PyBytes, PyCapsule, PyDict, PyList, PyTuple};

use pysamx_core::arrow::{
    ArrowArrayStream, ArrowBatch, ArrowColumn, BatchProducer, RecordBatchBuilder,
    build_arrow_stream, resolve_columns,
};
use pysamx_core::io_bridge::{StreamFormat, sniff_reader};
use pysamx_core::numpy::{CoverageAccumulator, PileupMatrixAccumulator, U32Matrix};
use samx_core::filter::RecordFilter;
use samx_core::header::Header;
use samx_core::io::{ByteStream, ReaderOptions};
use samx_core::pileup::bam::Bam;
use samx_core::raw::cram::CramRaw;
use samx_core::rawbam::{
    RawBamQuery, RawBamReader, RawRecord, load_index as load_bam_index, query_chunks,
};
use samx_core::region::{IndexedReader, Region, find_index, parse as parse_region};
use samx_core::remote::is_url;

use crate::segment::PyAlignedSegment;
use crate::shared::{catch_index, io_err, record_buf_to_bam};

const DEFAULT_FLAG_FILTER: u16 = 0x704;
const DEFAULT_BATCH_SIZE: usize = 65_536;
const POS_MAX_U64: u64 = i64::MAX as u64;

// ---------------------------------------------------------------------------
// Send wrappers for samx-core readers containing raw libdeflate handles
// ---------------------------------------------------------------------------

struct SendRawBamReader(RawBamReader<BufReader<ByteStream>>);
// SAFETY: `RawBamReader` only embeds a non-`Sync` `libdeflate_decompressor` pointer with no
// global/thread-local state; exclusive access guarantees thread safety.
unsafe impl Send for SendRawBamReader {}

struct SendRawBamQuery(RawBamQuery);
// SAFETY: Same as `SendRawBamReader`.
unsafe impl Send for SendRawBamQuery {}

struct SendCramStream {
    reader: cram::io::Reader<ByteStream>,
    prefix: Vec<u8>,
    header: Arc<Header>,
    container: cram::io::reader::Container,
    pending: VecDeque<Bam>,
    eof: bool,
}

impl SendCramStream {
    fn next_bam(&mut self) -> io::Result<Option<Bam>> {
        loop {
            if let Some(b) = self.pending.pop_front() {
                return Ok(Some(b));
            }
            if self.eof {
                return Ok(None);
            }
            if self.reader.read_container(&mut self.container)? == 0 {
                self.eof = true;
                return Ok(None);
            }
            let repo = self.reader.reference_sequence_repository().clone();
            let mut conv = CramRaw::new(self.header.parsed(), false, &self.prefix);
            let mut batch: VecDeque<Bam> = VecDeque::new();
            let mut first_err: Option<io::Error> = None;
            cram::io::reader::visit_container_with(
                self.header.parsed(),
                &self.container,
                &repo,
                false,
                &mut |rec| match conv.encode(rec) {
                    Ok(raw) => {
                        let mut bam = Bam::default();
                        match bam.load(raw.to_vec()) {
                            Ok(()) => {
                                batch.push_back(bam);
                                Ok(true)
                            }
                            Err(e) => {
                                first_err = Some(e);
                                Ok(false)
                            }
                        }
                    }
                    Err(e) => {
                        first_err = Some(e);
                        Ok(false)
                    }
                },
            )?;
            if let Some(e) = first_err {
                return Err(e);
            }
            self.pending = batch;
        }
    }
}

// ---------------------------------------------------------------------------
// Common helpers (path extraction, threads, region resolution, predicates)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default)]
struct RawPredicate {
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
}

impl RawPredicate {
    #[inline]
    fn matches_fields(self, mapq: u8, flag: u16) -> bool {
        mapq >= self.min_mapq
            && (flag & self.exclude_flags) == 0
            && (flag & self.require_flags) == self.require_flags
    }

    #[inline]
    fn matches_raw(self, raw: &[u8]) -> bool {
        let r = RawRecord(raw);
        self.matches_fields(r.mapq(), r.flag())
    }

    #[inline]
    fn matches_bam(self, bam: &Bam) -> bool {
        self.matches_fields(bam.mapq(), bam.flag())
    }
}

fn default_threads(explicit: Option<usize>) -> usize {
    match explicit {
        Some(t) => t.max(1),
        None => std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
            .min(4),
    }
}

#[inline]
fn extra_threads(user_threads: usize) -> usize {
    user_threads.saturating_sub(1)
}

fn split_idx_suffix(path: &str) -> (String, Option<String>) {
    match path.split_once("##idx##") {
        Some((p, i)) => (p.to_string(), Some(i.to_string())),
        None => (path.to_string(), None),
    }
}

pub(crate) fn extract_path(obj: &Bound<'_, PyAny>) -> PyResult<String> {
    if let Ok(s) = obj.extract::<String>() {
        return Ok(s);
    }
    if let Ok(b) = obj.cast::<PyBytes>() {
        return String::from_utf8(b.as_bytes().to_vec())
            .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
    }
    if obj.hasattr("__fspath__")? {
        let p = obj.call_method0("__fspath__")?;
        if let Ok(s) = p.extract::<String>() {
            return Ok(s);
        }
        if let Ok(b) = p.cast::<PyBytes>() {
            return String::from_utf8(b.as_bytes().to_vec())
                .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
        }
    }
    Err(PyTypeError::new_err("expected str, bytes, or os.PathLike"))
}

fn extract_opt_path(obj: Option<&Bound<'_, PyAny>>) -> PyResult<Option<String>> {
    let Some(obj) = obj else {
        return Ok(None);
    };
    if obj.is_none() {
        return Ok(None);
    }
    extract_path(obj).map(Some)
}

fn header_from_parsed_and_text(
    text: Vec<u8>,
    refs: Vec<samx_core::rawbam::RefSeq>,
) -> io::Result<Header> {
    use sam::header::record::value::{Map, map::ReferenceSequence};
    let mut parsed_refs = sam::header::ReferenceSequences::new();
    for r in refs {
        let len = std::num::NonZero::new(r.len.max(1) as usize)
            .unwrap_or(std::num::NonZero::<usize>::MIN);
        parsed_refs.insert(r.name.into(), Map::<ReferenceSequence>::new(len));
    }
    Header::from_bam(text, parsed_refs)
}

fn read_cram_header<R: Read>(r: &mut cram::io::Reader<R>) -> io::Result<Header> {
    let mut text = Vec::new();
    let mut hr = r.header_reader();
    hr.read_magic_number()?;
    hr.read_format_version()?;
    hr.read_file_id()?;
    let mut cr = hr.container_reader()?;
    {
        let mut raw = cr.raw_sam_header_reader()?;
        raw.read_to_end(&mut text)?;
    }
    cr.discard_to_end()?;
    Header::from_text(text)
}

fn ref_names_vec(header: &Header) -> Vec<Vec<u8>> {
    header
        .parsed()
        .reference_sequences()
        .keys()
        .map(|k| k.to_vec())
        .collect()
}

fn sniff_file_format(path: &str) -> io::Result<StreamFormat> {
    let mut f = samx_core::io::open_stream(path)?;
    let fmt = sniff_reader(&mut f)?;
    Ok(fmt)
}

fn read_file_header(
    path: &str,
    fmt: StreamFormat,
    reference_filename: Option<&str>,
    extra_t: usize,
) -> io::Result<Arc<Header>> {
    match fmt {
        StreamFormat::Bam => {
            let f = samx_core::io::open_stream(path)?;
            let mut r = RawBamReader::new(BufReader::new(f), extra_t);
            let (text, refs) = r.read_header()?;
            Ok(Arc::new(header_from_parsed_and_text(text, refs)?))
        }
        StreamFormat::SamGz => {
            let f = samx_core::io::open_stream(path)?;
            let bgzf_r = bgzf::io::Reader::new(BufReader::new(f));
            let mut r = sam::io::Reader::new(bgzf_r);
            let mut text = Vec::new();
            r.header_reader().read_to_end(&mut text)?;
            Ok(Arc::new(Header::from_text(text)?))
        }
        StreamFormat::Cram => {
            let mut f = samx_core::io::open_stream(path)?;
            let mut tmp = cram::io::Reader::new(&mut f);
            let _ = reference_filename;
            Ok(Arc::new(read_cram_header(&mut tmp)?))
        }
        StreamFormat::PlainGzip => {
            let file = samx_core::io::open_stream(path)?;
            let mut reader =
                sam::io::Reader::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)));
            let mut text = Vec::new();
            reader.header_reader().read_to_end(&mut text)?;
            Ok(Arc::new(Header::from_text(text)?))
        }
        StreamFormat::Sam | StreamFormat::Empty => {
            let f = samx_core::io::open_stream(path)?;
            let mut r = sam::io::Reader::new(BufReader::new(f));
            let mut text = Vec::new();
            r.header_reader().read_to_end(&mut text)?;
            Ok(Arc::new(Header::from_text(text)?))
        }
    }
}

fn effective_index(path: &str, fmt: StreamFormat, explicit: Option<&str>) -> Option<PathBuf> {
    if is_url(path) {
        if let Some(p) = explicit {
            return Some(PathBuf::from(p));
        }
        return match fmt {
            StreamFormat::Bam | StreamFormat::SamGz | StreamFormat::Cram => {
                Some(PathBuf::from(path))
            }
            _ => None,
        };
    }
    if let Some(p) = explicit {
        let pb = PathBuf::from(p);
        return Some(pb);
    }
    match fmt {
        StreamFormat::Bam | StreamFormat::SamGz => find_index(path, ".bai"),
        StreamFormat::Cram => find_index(path, ".crai"),
        _ => None,
    }
}

#[derive(Clone, Debug)]
enum ResolvedSpan {
    All,
    Unmapped,
    Span { tid: i32, beg: i64, end: i64 },
    Empty,
}

fn resolve_span(
    header: &Header,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
) -> PyResult<ResolvedSpan> {
    if let Some(reg_str) = region {
        if contig.is_some() || start.is_some() || stop.is_some() {
            return Err(PyValueError::new_err(
                "cannot specify region together with contig/start/stop",
            ));
        }
        return match parse_region(reg_str, header) {
            Ok(Region::All) => Ok(ResolvedSpan::All),
            Ok(Region::Unmapped) => Ok(ResolvedSpan::Unmapped),
            Ok(Region::Ref { name, start, end }) => {
                let tid = header
                    .parsed()
                    .reference_sequences()
                    .get_index_of(name.as_slice())
                    .ok_or_else(|| {
                        PyValueError::new_err(format!(
                            "invalid contig `{}`",
                            String::from_utf8_lossy(&name)
                        ))
                    })? as i32;
                let beg = (start.saturating_sub(1)) as i64;
                let end0 = end.unwrap_or(POS_MAX_U64) as i64;
                if beg >= end0 {
                    Ok(ResolvedSpan::Empty)
                } else {
                    Ok(ResolvedSpan::Span {
                        tid,
                        beg,
                        end: end0,
                    })
                }
            }
            Err(e) => Err(PyValueError::new_err(e.to_string())),
        };
    }

    let Some(c) = contig else {
        if start.is_some() || stop.is_some() {
            return Err(PyValueError::new_err(
                "cannot specify start/stop without contig",
            ));
        }
        return Ok(ResolvedSpan::All);
    };
    if c == "." {
        return Ok(ResolvedSpan::All);
    }
    if c == "*" {
        return Ok(ResolvedSpan::Unmapped);
    }
    let tid = header
        .parsed()
        .reference_sequences()
        .get_index_of(c.as_bytes())
        .ok_or_else(|| PyValueError::new_err(format!("invalid contig `{c}`")))?
        as i32;
    let beg = start.unwrap_or(0);
    if beg < 0 {
        return Err(PyValueError::new_err("start cannot be negative"));
    }
    let end0 = match stop {
        Some(s) if s < 0 => return Err(PyValueError::new_err("stop cannot be negative")),
        Some(s) => s,
        None => i64::MAX,
    };
    if beg >= end0 {
        Ok(ResolvedSpan::Empty)
    } else {
        Ok(ResolvedSpan::Span {
            tid,
            beg,
            end: end0,
        })
    }
}

fn span_to_region(header: &Header, tid: i32, beg: i64, end: i64) -> PyResult<Region> {
    let name = header
        .parsed()
        .reference_sequences()
        .get_index(tid as usize)
        .map(|(n, _)| n.to_vec())
        .ok_or_else(|| PyValueError::new_err("invalid reference id"))?;
    Ok(Region::Ref {
        name,
        start: (beg.max(0) as u64) + 1,
        end: if end == i64::MAX {
            None
        } else {
            Some(end.max(0) as u64)
        },
    })
}

fn open_cram_stream(
    path: &str,
    header: Arc<Header>,
    reference_filename: Option<&str>,
) -> io::Result<SendCramStream> {
    let mut f = samx_core::io::open_stream(path)?;
    let mut tmp = cram::io::Reader::new(&mut f);
    let _ = read_cram_header(&mut tmp)?;
    let _ = f.stream_position()?;
    let ref_path = reference_filename.map(Path::new);
    let repo = samx_core::cram_repository(ref_path, header.parsed())?;
    let reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(repo)
        .build_from_reader(f);
    let prefix = samx_core::raw::cram::name_prefix(path);
    Ok(SendCramStream {
        reader,
        prefix,
        header,
        container: cram::io::reader::Container::default(),
        pending: VecDeque::new(),
        eof: false,
    })
}

enum VisitedRecord<'a> {
    Raw(&'a [u8]),
    Bam(&'a Bam),
}

/// Unified visitor over records matching `resolved` (raw BAM bytes when available, else `Bam`).
#[allow(clippy::too_many_arguments)]
fn visit_records<F>(
    path: &str,
    fmt: StreamFormat,
    header: &Arc<Header>,
    index_path: Option<&str>,
    reference_filename: Option<&str>,
    extra_t: usize,
    resolved: &ResolvedSpan,
    pred: RawPredicate,
    filter: Option<&RecordFilter>,
    mut on_record: F,
) -> io::Result<()>
where
    F: FnMut(VisitedRecord<'_>) -> io::Result<()>,
{
    if matches!(resolved, ResolvedSpan::Empty) {
        return Ok(());
    }

    match (fmt, resolved) {
        (StreamFormat::Bam, ResolvedSpan::Span { tid, beg, end }) => {
            let can_try_raw = if is_url(path) {
                !path.starts_with("htsget://")
            } else {
                effective_index(path, fmt, index_path).is_some()
            };
            if can_try_raw {
                let index = catch_index(|| load_bam_index(path, index_path))?;
                let chunks = catch_index(|| {
                    query_chunks(index.as_ref(), *tid as usize, *beg as u64, *end as u64)
                })?;
                let mut query = RawBamQuery::new(path, extra_t, chunks, *tid, *beg, *end)?;
                if let Some(f) = filter {
                    query.set_filter(Some(f.clone()));
                }
                let mut buf = Vec::new();
                while query.read_record(&mut buf)? {
                    if pred.matches_raw(&buf) {
                        on_record(VisitedRecord::Raw(&buf))?;
                    }
                }
                return Ok(());
            }
            // Unindexed BAM fallback: sequential scan with span filter.
            let f = samx_core::io::open_stream(path)?;
            let mut r = RawBamReader::new(BufReader::new(f), extra_t);
            let _ = r.read_header()?;
            let mut buf = Vec::new();
            while r.read_record(&mut buf)? {
                if let Some(flt) = filter
                    && !flt.keep_raw(&buf)?
                {
                    continue;
                }
                let rr = RawRecord(&buf);
                if rr.tid() != *tid {
                    continue;
                }
                let pos = rr.pos();
                if pos < 0 || pos >= *end {
                    continue;
                }
                if pos < *beg {
                    let cig = rr.cigar()?;
                    let ep = samx_core::rawbam::endpos(pos, rr.flag(), cig);
                    if ep <= *beg {
                        continue;
                    }
                }
                if pred.matches_raw(&buf) {
                    on_record(VisitedRecord::Raw(&buf))?;
                }
            }
            Ok(())
        }
        (StreamFormat::Bam, ResolvedSpan::All) => {
            let f = samx_core::io::open_stream(path)?;
            let mut r = RawBamReader::new(BufReader::new(f), extra_t);
            let _ = r.read_header()?;
            let mut buf = Vec::new();
            while r.read_record(&mut buf)? {
                if let Some(flt) = filter
                    && !flt.keep_raw(&buf)?
                {
                    continue;
                }
                if pred.matches_raw(&buf) {
                    on_record(VisitedRecord::Raw(&buf))?;
                }
            }
            Ok(())
        }
        (StreamFormat::Bam, ResolvedSpan::Unmapped) => {
            if effective_index(path, fmt, index_path).is_some() {
                let opts = ReaderOptions {
                    reference: reference_filename.map(PathBuf::from),
                    threads: extra_t,
                    ..Default::default()
                };
                let mut reader = catch_index(|| {
                    IndexedReader::open_with_header(path, index_path, &opts, Some(header))
                })?;
                reader.set_filter(filter.cloned());
                let mut cb_err: Option<io::Error> = None;
                catch_index(|| {
                    reader.query_raw(header, &Region::Unmapped, |raw| {
                        if pred.matches_raw(raw)
                            && let Err(e) = on_record(VisitedRecord::Raw(raw))
                        {
                            cb_err = Some(e);
                            return Ok(false);
                        }
                        Ok(true)
                    })
                })?;
                if let Some(e) = cb_err {
                    return Err(e);
                }
                return Ok(());
            }
            let f = samx_core::io::open_stream(path)?;
            let mut r = RawBamReader::new(BufReader::new(f), extra_t);
            let _ = r.read_header()?;
            let mut buf = Vec::new();
            while r.read_record(&mut buf)? {
                if let Some(flt) = filter
                    && !flt.keep_raw(&buf)?
                {
                    continue;
                }
                if RawRecord(&buf).tid() < 0 && pred.matches_raw(&buf) {
                    on_record(VisitedRecord::Raw(&buf))?;
                }
            }
            Ok(())
        }
        (StreamFormat::Cram, target @ (ResolvedSpan::Span { .. } | ResolvedSpan::Unmapped))
            if effective_index(path, fmt, index_path).is_some() =>
        {
            let opts = ReaderOptions {
                reference: reference_filename.map(PathBuf::from),
                threads: extra_t,
                ..Default::default()
            };
            let mut reader = catch_index(|| {
                IndexedReader::open_with_header(path, index_path, &opts, Some(header))
            })?;
            reader.set_filter(filter.cloned());
            let region = match target {
                ResolvedSpan::Unmapped => Region::Unmapped,
                ResolvedSpan::Span { tid, beg, end } => {
                    let name = header
                        .parsed()
                        .reference_sequences()
                        .get_index(*tid as usize)
                        .map(|(n, _)| n.to_vec())
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "invalid tid")
                        })?;
                    Region::Ref {
                        name,
                        start: (*beg as u64) + 1,
                        end: if *end == i64::MAX {
                            None
                        } else {
                            Some(*end as u64)
                        },
                    }
                }
                _ => unreachable!(),
            };
            let mut cb_err: Option<io::Error> = None;
            let used_raw = catch_index(|| {
                reader.query_raw(header, &region, |raw| {
                    if pred.matches_raw(raw)
                        && let Err(e) = on_record(VisitedRecord::Raw(raw))
                    {
                        cb_err = Some(e);
                        return Ok(false);
                    }
                    Ok(true)
                })
            })?;
            if let Some(e) = cb_err {
                return Err(e);
            }
            if !used_raw {
                catch_index(|| {
                    reader.query(header, &region, |rec| {
                        let b = record_buf_to_bam(header, rec)?;
                        if pred.matches_bam(&b)
                            && let Err(e) = on_record(VisitedRecord::Bam(&b))
                        {
                            cb_err = Some(e);
                            return Ok(false);
                        }
                        Ok(true)
                    })
                })?;
                if let Some(e) = cb_err {
                    return Err(e);
                }
            }
            Ok(())
        }
        (StreamFormat::Cram, target) => {
            let mut stream = open_cram_stream(path, Arc::clone(header), reference_filename)?;
            while let Some(b) = stream.next_bam()? {
                if !matches_span(&b, target) {
                    continue;
                }
                if let Some(flt) = filter {
                    let raw = b.data.as_slice();
                    if !flt.keep_raw(raw)? {
                        continue;
                    }
                }
                if pred.matches_bam(&b) {
                    on_record(VisitedRecord::Bam(&b))?;
                }
            }
            Ok(())
        }
        (StreamFormat::SamGz, target @ (ResolvedSpan::Span { .. } | ResolvedSpan::Unmapped))
            if effective_index(path, fmt, index_path).is_some() =>
        {
            let opts = ReaderOptions {
                reference: reference_filename.map(PathBuf::from),
                threads: extra_t,
                ..Default::default()
            };
            let mut reader = catch_index(|| {
                IndexedReader::open_with_header(path, index_path, &opts, Some(header))
            })?;
            reader.set_filter(filter.cloned());
            let region = match target {
                ResolvedSpan::Unmapped => Region::Unmapped,
                ResolvedSpan::Span { tid, beg, end } => {
                    let name = header
                        .parsed()
                        .reference_sequences()
                        .get_index(*tid as usize)
                        .map(|(n, _)| n.to_vec())
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "invalid tid")
                        })?;
                    Region::Ref {
                        name,
                        start: (*beg as u64) + 1,
                        end: if *end == i64::MAX {
                            None
                        } else {
                            Some(*end as u64)
                        },
                    }
                }
                _ => unreachable!(),
            };
            let mut cb_err: Option<io::Error> = None;
            catch_index(|| {
                reader.query(header, &region, |rec| {
                    let b = record_buf_to_bam(header, rec)?;
                    if pred.matches_bam(&b)
                        && let Err(e) = on_record(VisitedRecord::Bam(&b))
                    {
                        cb_err = Some(e);
                        return Ok(false);
                    }
                    Ok(true)
                })
            })?;
            if let Some(e) = cb_err {
                return Err(e);
            }
            Ok(())
        }
        (StreamFormat::SamGz, target) => {
            let f = samx_core::io::open_stream(path)?;
            let bgzf_r = bgzf::io::Reader::new(BufReader::new(f));
            let mut r = sam::io::Reader::new(bgzf_r);
            let mut discard = Vec::new();
            r.header_reader().read_to_end(&mut discard)?;
            let mut rec = RecordBuf::default();
            while r.read_record_buf(header.parsed(), &mut rec)? != 0 {
                if let Some(flt) = filter
                    && !flt.keep_buf(&rec)?
                {
                    continue;
                }
                let b = record_buf_to_bam(header, &rec)?;
                if matches_span(&b, target) && pred.matches_bam(&b) {
                    on_record(VisitedRecord::Bam(&b))?;
                }
            }
            Ok(())
        }
        (_, target) => {
            let f = samx_core::io::open_stream(path)?;
            let mut r = sam::io::Reader::new(BufReader::new(f));
            let mut discard = Vec::new();
            r.header_reader().read_to_end(&mut discard)?;
            let mut rec = RecordBuf::default();
            while r.read_record_buf(header.parsed(), &mut rec)? != 0 {
                if let Some(flt) = filter
                    && !flt.keep_buf(&rec)?
                {
                    continue;
                }
                let b = record_buf_to_bam(header, &rec)?;
                if matches_span(&b, target) && pred.matches_bam(&b) {
                    on_record(VisitedRecord::Bam(&b))?;
                }
            }
            Ok(())
        }
    }
}

#[inline]
fn matches_span(bam: &Bam, resolved: &ResolvedSpan) -> bool {
    match resolved {
        ResolvedSpan::All => true,
        ResolvedSpan::Unmapped => bam.tid() < 0,
        ResolvedSpan::Empty => false,
        ResolvedSpan::Span { tid, beg, end } => {
            if bam.tid() != *tid {
                return false;
            }
            let pos = bam.pos();
            pos >= 0 && pos < *end && bam.endpos() > *beg
        }
    }
}

// ---------------------------------------------------------------------------
// 1. Zero-copy Arrow C Data Interface (`ArrowBatchStream`)
// ---------------------------------------------------------------------------

enum DecodedArrowReader {
    Cram(SendCramStream),
    Sam {
        reader: sam::io::Reader<Box<dyn BufRead + Send>>,
        header: Arc<Header>,
        record: RecordBuf,
    },
}

impl DecodedArrowReader {
    fn next_bam(&mut self) -> io::Result<Option<Bam>> {
        match self {
            Self::Cram(reader) => reader.next_bam(),
            Self::Sam {
                reader,
                header,
                record,
            } => {
                if reader.read_record_buf(header.parsed(), record)? == 0 {
                    return Ok(None);
                }
                record_buf_to_bam(header, record).map(Some)
            }
        }
    }
}

enum ArrowSource {
    BamQuery {
        query: SendRawBamQuery,
        buf: Vec<u8>,
    },
    BamSeq {
        reader: SendRawBamReader,
        buf: Vec<u8>,
        resolved: ResolvedSpan,
    },
    Decoded {
        reader: Box<DecodedArrowReader>,
        resolved: ResolvedSpan,
        pending: Option<Bam>,
    },
    Done,
}

struct StreamingBatchProducer {
    source: ArrowSource,
    builder: RecordBatchBuilder,
    pending_raw: bool,
    pred: RawPredicate,
    filter: Option<RecordFilter>,
}

impl BatchProducer for StreamingBatchProducer {
    fn next_batch(&mut self) -> io::Result<Option<ArrowBatch>> {
        match &mut self.source {
            ArrowSource::Done => Ok(None),
            ArrowSource::Decoded {
                reader,
                resolved,
                pending,
            } => {
                while !self.builder.is_full() {
                    let Some(bam) = pending
                        .take()
                        .map(|b| Ok(Some(b)))
                        .unwrap_or_else(|| reader.next_bam())?
                    else {
                        self.source = ArrowSource::Done;
                        return Ok((!self.builder.is_empty()).then(|| self.builder.flush()));
                    };
                    if !matches_span(&bam, resolved) || !self.pred.matches_bam(&bam) {
                        continue;
                    }
                    if let Some(flt) = &self.filter
                        && !flt.keep_raw(&bam.data)?
                    {
                        continue;
                    }
                    if self.builder.would_overflow_bam(&bam) && !self.builder.is_empty() {
                        *pending = Some(bam);
                        return Ok(Some(self.builder.flush()));
                    }
                    self.builder.push_bam(&bam)?;
                }
                Ok(Some(self.builder.flush()))
            }
            ArrowSource::BamQuery { query, buf } => {
                while !self.builder.is_full() {
                    if !self.pending_raw && !query.0.read_record(buf)? {
                        self.source = ArrowSource::Done;
                        if self.builder.is_empty() {
                            return Ok(None);
                        }
                        return Ok(Some(self.builder.flush()));
                    }
                    self.pending_raw = false;
                    if self.pred.matches_raw(buf) {
                        if self.builder.would_overflow_raw(buf) && !self.builder.is_empty() {
                            self.pending_raw = true;
                            return Ok(Some(self.builder.flush()));
                        }
                        self.builder.push_raw(buf)?;
                    }
                }
                Ok(Some(self.builder.flush()))
            }
            ArrowSource::BamSeq {
                reader,
                buf,
                resolved,
            } => {
                while !self.builder.is_full() {
                    if !self.pending_raw && !reader.0.read_record(buf)? {
                        self.source = ArrowSource::Done;
                        if self.builder.is_empty() {
                            return Ok(None);
                        }
                        return Ok(Some(self.builder.flush()));
                    }
                    self.pending_raw = false;
                    if let Some(flt) = &self.filter
                        && !flt.keep_raw(buf)?
                    {
                        continue;
                    }
                    let rr = RawRecord(buf);
                    match resolved {
                        ResolvedSpan::All => {}
                        ResolvedSpan::Unmapped => {
                            if rr.tid() >= 0 {
                                continue;
                            }
                        }
                        ResolvedSpan::Span { tid, beg, end } => {
                            if rr.tid() != *tid {
                                continue;
                            }
                            let pos = rr.pos();
                            if pos < 0 || pos >= *end {
                                continue;
                            }
                            if pos < *beg {
                                let cig = rr.cigar()?;
                                if samx_core::rawbam::endpos(pos, rr.flag(), cig) <= *beg {
                                    continue;
                                }
                            }
                        }
                        ResolvedSpan::Empty => {
                            self.source = ArrowSource::Done;
                            return Ok(None);
                        }
                    }
                    if self.pred.matches_raw(buf) {
                        if self.builder.would_overflow_raw(buf) && !self.builder.is_empty() {
                            self.pending_raw = true;
                            return Ok(Some(self.builder.flush()));
                        }
                        self.builder.push_raw(buf)?;
                    }
                }
                Ok(Some(self.builder.flush()))
            }
        }
    }
}

struct ArrowStreamState {
    columns: Vec<ArrowColumn>,
    producer: Box<dyn BatchProducer>,
}

/// Zero-copy Apache Arrow C Data Interface stream (`__arrow_c_stream__`).
#[pyclass(name = "ArrowBatchStream", module = "pysamx")]
pub struct PyArrowBatchStream {
    state: Mutex<Option<ArrowStreamState>>,
    column_names: Vec<String>,
}

#[pymethods]
impl PyArrowBatchStream {
    #[getter]
    fn columns(&self) -> Vec<String> {
        self.column_names.clone()
    }

    #[pyo3(signature = (requested_schema = None))]
    fn __arrow_c_stream__<'py>(
        &self,
        py: Python<'py>,
        requested_schema: Option<&Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyCapsule>> {
        if let Some(req) = requested_schema
            && !req.is_none()
        {
            return Err(PyNotImplementedError::new_err(
                "requested_schema conversion is not supported",
            ));
        }
        let state = self
            .state
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take()
            .ok_or_else(|| PyValueError::new_err("ArrowBatchStream has already been consumed"))?;
        let stream: ArrowArrayStream = build_arrow_stream(state.columns, state.producer);
        PyCapsule::new_with_value_and_destructor(
            py,
            stream,
            c"arrow_array_stream",
            |mut s, _ctx| {
                if let Some(rel) = s.release {
                    // SAFETY: `s` is owned by the capsule and has not been moved out by a consumer.
                    unsafe {
                        rel(&mut s);
                    }
                }
            },
        )
    }

    fn __repr__(&self) -> String {
        let consumed = self
            .state
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .is_none();
        format!(
            "ArrowBatchStream(columns={:?}, consumed={})",
            self.column_names, consumed
        )
    }
}

#[allow(clippy::too_many_arguments, dead_code)]
pub(crate) fn fetch_arrow_impl(
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
    columns: Option<&[String]>,
    batch_size: usize,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
) -> PyResult<PyArrowBatchStream> {
    fetch_arrow_with_expr_impl(
        filename,
        contig,
        start,
        stop,
        region,
        index_filename,
        reference_filename,
        threads,
        columns,
        batch_size,
        min_mapq,
        exclude_flags,
        require_flags,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn fetch_arrow_with_expr_impl(
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
    columns: Option<&[String]>,
    batch_size: usize,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    expr: Option<&str>,
) -> PyResult<PyArrowBatchStream> {
    // Validate before opening the source; initial column allocations are bounded
    // independently of this user-selected limit by RecordBatchBuilder.
    if batch_size == 0 {
        return Err(PyValueError::new_err("batch_size must be >= 1"));
    }
    let cols = resolve_columns(columns).map_err(PyValueError::new_err)?;
    let col_names: Vec<String> = cols.iter().map(|c| c.name().to_string()).collect();

    let (clean_path, suffix_idx) = split_idx_suffix(filename);
    let idx_path = index_filename.map(str::to_owned).or(suffix_idx);
    let extra_t = extra_threads(default_threads(threads));
    let fmt = sniff_file_format(&clean_path).map_err(io_err)?;
    let header = read_file_header(&clean_path, fmt, reference_filename, extra_t).map_err(io_err)?;
    let resolved = resolve_span(&header, contig, start, stop, region)?;
    let pred = RawPredicate {
        min_mapq,
        exclude_flags,
        require_flags,
    };
    let filter = expr.map(|e| RecordFilter::new(e, &header));
    let ref_names = ref_names_vec(&header);

    let source = match (fmt, &resolved) {
        (_, ResolvedSpan::Empty) => ArrowSource::Done,
        (StreamFormat::Bam, ResolvedSpan::Span { tid, beg, end })
            if (!is_url(&clean_path)
                && effective_index(&clean_path, fmt, idx_path.as_deref()).is_some())
                || (is_url(&clean_path) && !clean_path.starts_with("htsget://")) =>
        {
            match catch_index(|| load_bam_index(&clean_path, idx_path.as_deref())) {
                Ok(index) => {
                    let chunks = catch_index(|| {
                        query_chunks(index.as_ref(), *tid as usize, *beg as u64, *end as u64)
                    })
                    .map_err(io_err)?;
                    let mut query =
                        RawBamQuery::new(&clean_path, extra_t, chunks, *tid, *beg, *end)
                            .map_err(io_err)?;
                    if let Some(f) = &filter {
                        query.set_filter(Some(f.clone()));
                    }
                    ArrowSource::BamQuery {
                        query: SendRawBamQuery(query),
                        buf: Vec::new(),
                    }
                }
                Err(e) => return Err(io_err(e)),
            }
        }
        (StreamFormat::Bam, _) => {
            let f = samx_core::io::open_stream(&clean_path).map_err(io_err)?;
            let mut reader = RawBamReader::new(BufReader::new(f), extra_t);
            let _ = reader.read_header().map_err(io_err)?;
            ArrowSource::BamSeq {
                reader: SendRawBamReader(reader),
                buf: Vec::new(),
                resolved,
            }
        }
        _ => {
            // Validate an existing index even though decoded streaming uses a sequential reader.
            // A corrupt explicit or discovered index must never be silently ignored.
            if let Some(index) = effective_index(&clean_path, fmt, idx_path.as_deref()) {
                let opts = ReaderOptions {
                    reference: reference_filename.map(PathBuf::from),
                    threads: extra_t,
                    ..Default::default()
                };
                let _ = catch_index(|| {
                    IndexedReader::open_with_header(
                        &clean_path,
                        index.to_str(),
                        &opts,
                        Some(&header),
                    )
                })
                .map_err(io_err)?;
            }
            let reader = if fmt == StreamFormat::Cram {
                DecodedArrowReader::Cram(
                    open_cram_stream(&clean_path, Arc::clone(&header), reference_filename)
                        .map_err(io_err)?,
                )
            } else {
                let file = samx_core::io::open_stream(&clean_path).map_err(io_err)?;
                let input: Box<dyn BufRead + Send> = if fmt == StreamFormat::SamGz {
                    Box::new(bgzf::io::Reader::new(BufReader::new(file)))
                } else if fmt == StreamFormat::PlainGzip {
                    Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
                } else {
                    Box::new(BufReader::new(file))
                };
                let mut reader = sam::io::Reader::new(input);
                reader
                    .header_reader()
                    .read_to_end(&mut Vec::new())
                    .map_err(io_err)?;
                DecodedArrowReader::Sam {
                    reader,
                    header: Arc::clone(&header),
                    record: RecordBuf::default(),
                }
            };
            ArrowSource::Decoded {
                reader: Box::new(reader),
                resolved,
                pending: None,
            }
        }
    };

    let producer = Box::new(StreamingBatchProducer {
        source,
        builder: RecordBatchBuilder::new(cols.clone(), ref_names, batch_size),
        pending_raw: false,
        pred,
        filter,
    });

    Ok(PyArrowBatchStream {
        state: Mutex::new(Some(ArrowStreamState {
            columns: cols,
            producer,
        })),
        column_names: col_names,
    })
}

#[pyfunction]
#[pyo3(signature = (
    filename,
    contig = None,
    start = None,
    stop = None,
    region = None,
    index_filename = None,
    reference_filename = None,
    threads = None,
    columns = None,
    batch_size = DEFAULT_BATCH_SIZE,
    min_mapq = 0,
    exclude_flags = 0,
    require_flags = 0,
    expr = None,
))]
#[allow(clippy::too_many_arguments)]
fn fetch_arrow_file(
    py: Python<'_>,
    filename: &Bound<'_, PyAny>,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    index_filename: Option<&Bound<'_, PyAny>>,
    reference_filename: Option<&Bound<'_, PyAny>>,
    threads: Option<usize>,
    columns: Option<Vec<String>>,
    batch_size: usize,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    expr: Option<&str>,
) -> PyResult<PyArrowBatchStream> {
    let fname = extract_path(filename)?;
    let idx = extract_opt_path(index_filename)?;
    let rfn = extract_opt_path(reference_filename)?;
    py.detach(|| {
        fetch_arrow_with_expr_impl(
            &fname,
            contig,
            start,
            stop,
            region,
            idx.as_deref(),
            rfn.as_deref(),
            threads,
            columns.as_deref(),
            batch_size,
            min_mapq,
            exclude_flags,
            require_flags,
            expr,
        )
    })
}

// ---------------------------------------------------------------------------
// 2. Zero-copy NumPy coverage & pileup matrices
// ---------------------------------------------------------------------------

/// Immutable contiguous `(rows, cols)` `uint32` buffer exported zero-copy via `__array_interface__`.
#[pyclass(name = "U32MatrixBuffer", module = "pysamx")]
pub struct PyU32MatrixBuffer {
    inner: Arc<U32Matrix>,
}

impl PyU32MatrixBuffer {
    fn from_matrix(matrix: U32Matrix) -> Self {
        Self {
            inner: Arc::new(matrix),
        }
    }

    fn as_ndarray(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let np = py.import("numpy")?;
        let obj = Py::new(
            py,
            PyU32MatrixBuffer {
                inner: Arc::clone(&self.inner),
            },
        )?;
        Ok(np.call_method1("asarray", (obj,))?.unbind())
    }
}

#[pymethods]
impl PyU32MatrixBuffer {
    #[getter]
    fn shape(&self) -> (usize, usize) {
        (self.inner.rows(), self.inner.cols())
    }

    #[getter]
    fn dtype(&self) -> &'static str {
        "uint32"
    }

    #[getter]
    fn __array_interface__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        let rows = self.inner.rows();
        let cols = self.inner.cols();
        let typestr = if cfg!(target_endian = "little") {
            "<u4"
        } else {
            ">u4"
        };
        d.set_item("shape", (rows, cols))?;
        d.set_item("typestr", typestr)?;
        d.set_item("data", (self.inner.as_ptr() as usize, true))?;
        d.set_item(
            "strides",
            (
                cols * std::mem::size_of::<u32>(),
                std::mem::size_of::<u32>(),
            ),
        )?;
        d.set_item("version", 3)?;
        Ok(d)
    }

    fn to_numpy(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.as_ndarray(py)
    }

    fn __repr__(&self) -> String {
        format!(
            "U32MatrixBuffer(shape=({}, {}), dtype=uint32)",
            self.inner.rows(),
            self.inner.cols()
        )
    }
}

fn clamp_region_bounds(
    header: &Header,
    resolved: &ResolvedSpan,
    op_name: &str,
) -> PyResult<(i32, i64, i64)> {
    match resolved {
        ResolvedSpan::Span { tid, beg, end } => {
            let ref_len = header
                .parsed()
                .reference_sequences()
                .get_index(*tid as usize)
                .map(|(_, m)| usize::from(m.length()) as i64)
                .unwrap_or(0);
            let clamped_end = (*end).min(ref_len);
            Ok((*tid, *beg, clamped_end))
        }
        ResolvedSpan::Empty => Ok((0, 0, 0)),
        _ => Err(PyValueError::new_err(format!(
            "{op_name} requires a valid contig or region"
        ))),
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn count_coverage_numpy_impl(
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    quality_threshold: u8,
    flag_filter: u16,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
) -> PyResult<Py<PyAny>> {
    let (clean_path, suffix_idx) = split_idx_suffix(filename);
    let idx_path = index_filename.map(str::to_owned).or(suffix_idx);
    let extra_t = extra_threads(default_threads(threads));

    let matrix = Python::attach(|py| -> PyResult<U32Matrix> {
        py.detach(|| -> PyResult<U32Matrix> {
            let fmt = sniff_file_format(&clean_path).map_err(io_err)?;
            let header =
                read_file_header(&clean_path, fmt, reference_filename, extra_t).map_err(io_err)?;
            let resolved = resolve_span(&header, contig, start, stop, region)?;
            let (tid, beg, end0) = clamp_region_bounds(&header, &resolved, "count_coverage_numpy")?;
            let clamped = if beg >= end0 {
                ResolvedSpan::Empty
            } else {
                ResolvedSpan::Span {
                    tid,
                    beg,
                    end: end0,
                }
            };
            let mut acc = CoverageAccumulator::try_new(beg, end0, quality_threshold, flag_filter)
                .map_err(|e| PyMemoryError::new_err(e.to_string()))?;
            visit_records(
                &clean_path,
                fmt,
                &header,
                idx_path.as_deref(),
                reference_filename,
                extra_t,
                &clamped,
                RawPredicate::default(),
                None,
                |rec| match rec {
                    VisitedRecord::Raw(raw) => acc.push_raw(raw),
                    VisitedRecord::Bam(bam) => {
                        acc.push_bam(bam);
                        Ok(())
                    }
                },
            )
            .map_err(io_err)?;
            Ok(acc.finish())
        })
    })?;

    Python::attach(|py| PyU32MatrixBuffer::from_matrix(matrix).as_ndarray(py))
}

#[pyfunction]
#[pyo3(signature = (
    filename,
    contig = None,
    start = None,
    stop = None,
    region = None,
    quality_threshold = 15,
    flag_filter = DEFAULT_FLAG_FILTER,
    index_filename = None,
    reference_filename = None,
    threads = None,
))]
#[allow(clippy::too_many_arguments)]
fn count_coverage_numpy_file(
    filename: &Bound<'_, PyAny>,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    quality_threshold: u8,
    flag_filter: u16,
    index_filename: Option<&Bound<'_, PyAny>>,
    reference_filename: Option<&Bound<'_, PyAny>>,
    threads: Option<usize>,
) -> PyResult<Py<PyAny>> {
    let fname = extract_path(filename)?;
    let idx = extract_opt_path(index_filename)?;
    let rfn = extract_opt_path(reference_filename)?;
    count_coverage_numpy_impl(
        &fname,
        contig,
        start,
        stop,
        region,
        quality_threshold,
        flag_filter,
        idx.as_deref(),
        rfn.as_deref(),
        threads,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn pileup_numpy_impl(
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    min_base_quality: u8,
    min_mapping_quality: u8,
    flag_filter: u16,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
) -> PyResult<Py<PyAny>> {
    let (clean_path, suffix_idx) = split_idx_suffix(filename);
    let idx_path = index_filename.map(str::to_owned).or(suffix_idx);
    let extra_t = extra_threads(default_threads(threads));

    let matrix = Python::attach(|py| -> PyResult<U32Matrix> {
        py.detach(|| -> PyResult<U32Matrix> {
            let fmt = sniff_file_format(&clean_path).map_err(io_err)?;
            let header =
                read_file_header(&clean_path, fmt, reference_filename, extra_t).map_err(io_err)?;
            let resolved = resolve_span(&header, contig, start, stop, region)?;
            let (tid, beg, end0) = clamp_region_bounds(&header, &resolved, "pileup_numpy")?;
            let clamped = if beg >= end0 {
                ResolvedSpan::Empty
            } else {
                ResolvedSpan::Span {
                    tid,
                    beg,
                    end: end0,
                }
            };
            let mut acc = PileupMatrixAccumulator::try_new(
                beg,
                end0,
                min_base_quality,
                min_mapping_quality,
                flag_filter,
            )
            .map_err(|e| PyMemoryError::new_err(e.to_string()))?;
            visit_records(
                &clean_path,
                fmt,
                &header,
                idx_path.as_deref(),
                reference_filename,
                extra_t,
                &clamped,
                RawPredicate::default(),
                None,
                |rec| match rec {
                    VisitedRecord::Raw(raw) => acc.push_raw(raw),
                    VisitedRecord::Bam(bam) => {
                        acc.push_bam(bam);
                        Ok(())
                    }
                },
            )
            .map_err(io_err)?;
            Ok(acc.finish())
        })
    })?;

    Python::attach(|py| PyU32MatrixBuffer::from_matrix(matrix).as_ndarray(py))
}

#[pyfunction]
#[pyo3(signature = (
    filename,
    contig = None,
    start = None,
    stop = None,
    region = None,
    min_base_quality = 0,
    min_mapping_quality = 0,
    flag_filter = DEFAULT_FLAG_FILTER,
    index_filename = None,
    reference_filename = None,
    threads = None,
))]
#[allow(clippy::too_many_arguments)]
fn pileup_numpy_file(
    filename: &Bound<'_, PyAny>,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    min_base_quality: u8,
    min_mapping_quality: u8,
    flag_filter: u16,
    index_filename: Option<&Bound<'_, PyAny>>,
    reference_filename: Option<&Bound<'_, PyAny>>,
    threads: Option<usize>,
) -> PyResult<Py<PyAny>> {
    let fname = extract_path(filename)?;
    let idx = extract_opt_path(index_filename)?;
    let rfn = extract_opt_path(reference_filename)?;
    pileup_numpy_impl(
        &fname,
        contig,
        start,
        stop,
        region,
        min_base_quality,
        min_mapping_quality,
        flag_filter,
        idx.as_deref(),
        rfn.as_deref(),
        threads,
    )
}

// ---------------------------------------------------------------------------
// 3. Pushed-down Rust filtered fetch
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments, dead_code)]
pub(crate) fn fetch_filtered_impl(
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
) -> PyResult<Vec<PyAlignedSegment>> {
    fetch_filtered_with_expr_impl(
        filename,
        contig,
        start,
        stop,
        region,
        min_mapq,
        exclude_flags,
        require_flags,
        index_filename,
        reference_filename,
        threads,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn fetch_filtered_bams_impl(
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
    expr: Option<&str>,
) -> PyResult<(Arc<Header>, Vec<Bam>)> {
    let (clean_path, suffix_idx) = split_idx_suffix(filename);
    let idx_path = index_filename.map(str::to_owned).or(suffix_idx);
    let extra_t = extra_threads(default_threads(threads));
    let pred = RawPredicate {
        min_mapq,
        exclude_flags,
        require_flags,
    };

    Python::attach(|py| -> PyResult<(Arc<Header>, Vec<Bam>)> {
        py.detach(|| -> PyResult<(Arc<Header>, Vec<Bam>)> {
            let fmt = sniff_file_format(&clean_path).map_err(io_err)?;
            let header =
                read_file_header(&clean_path, fmt, reference_filename, extra_t).map_err(io_err)?;
            let resolved = resolve_span(&header, contig, start, stop, region)?;
            let filter = expr.map(|e| RecordFilter::new(e, &header));
            let mut out = Vec::new();
            visit_records(
                &clean_path,
                fmt,
                &header,
                idx_path.as_deref(),
                reference_filename,
                extra_t,
                &resolved,
                pred,
                filter.as_ref(),
                |rec| {
                    match rec {
                        VisitedRecord::Raw(raw) => {
                            let mut b = Bam::default();
                            b.load(raw.to_vec())?;
                            out.push(b);
                        }
                        VisitedRecord::Bam(bam) => {
                            out.push(bam.clone());
                        }
                    }
                    Ok(())
                },
            )
            .map_err(io_err)?;
            Ok((header, out))
        })
    })
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn fetch_filtered_with_expr_impl(
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
    expr: Option<&str>,
) -> PyResult<Vec<PyAlignedSegment>> {
    let (header, bams) = fetch_filtered_bams_impl(
        filename,
        contig,
        start,
        stop,
        region,
        min_mapq,
        exclude_flags,
        require_flags,
        index_filename,
        reference_filename,
        threads,
        expr,
    )?;
    Ok(bams
        .into_iter()
        .map(|b| PyAlignedSegment::from_bam(b, Some(Arc::clone(&header))))
        .collect())
}

#[pyfunction]
#[pyo3(signature = (
    filename,
    contig = None,
    start = None,
    stop = None,
    region = None,
    min_mapq = 0,
    exclude_flags = 0,
    require_flags = 0,
    index_filename = None,
    reference_filename = None,
    threads = None,
    expr = None,
))]
#[allow(clippy::too_many_arguments)]
fn fetch_filtered_file(
    py: Python<'_>,
    filename: &Bound<'_, PyAny>,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    index_filename: Option<&Bound<'_, PyAny>>,
    reference_filename: Option<&Bound<'_, PyAny>>,
    threads: Option<usize>,
    expr: Option<&str>,
) -> PyResult<Py<PyList>> {
    let fname = extract_path(filename)?;
    let idx = extract_opt_path(index_filename)?;
    let rfn = extract_opt_path(reference_filename)?;
    let segs = fetch_filtered_with_expr_impl(
        &fname,
        contig,
        start,
        stop,
        region,
        min_mapq,
        exclude_flags,
        require_flags,
        idx.as_deref(),
        rfn.as_deref(),
        threads,
        expr,
    )?;
    Ok(PyList::new(py, segs)?.unbind())
}

// ---------------------------------------------------------------------------
// 4. Sorted multi-region / BED fetch (overlap-deduplicated)
// ---------------------------------------------------------------------------

fn parse_bed_file(path: &str, header: &Header) -> PyResult<Vec<Region>> {
    let file = samx_core::io::open_file(path).map_err(io_err)?;
    let reader = BufReader::new(file);
    let refs = header.parsed().reference_sequences();
    let mut regions = Vec::new();
    for (lineno, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(io_err)?;
        let trimmed = line.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || trimmed.starts_with("track ")
            || trimmed.starts_with("browser ")
        {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let Some(chrom) = parts.next() else { continue };
        let (Some(start_s), Some(end_s)) = (parts.next(), parts.next()) else {
            return Err(PyValueError::new_err(format!(
                "invalid BED line {}: expected at least 3 columns",
                lineno + 1
            )));
        };
        let start: u64 = start_s.parse().map_err(|_| {
            PyValueError::new_err(format!(
                "invalid BED start coordinate {start_s:?} on line {}",
                lineno + 1
            ))
        })?;
        let end: u64 = end_s.parse().map_err(|_| {
            PyValueError::new_err(format!(
                "invalid BED end coordinate {end_s:?} on line {}",
                lineno + 1
            ))
        })?;
        if start >= end {
            continue;
        }
        if !refs.contains_key(chrom.as_bytes()) {
            continue;
        }
        regions.push(Region::Ref {
            name: chrom.as_bytes().to_vec(),
            start: start + 1,
            end: Some(end),
        });
    }
    Ok(regions)
}

fn parse_regions_input(obj: &Bound<'_, PyAny>, header: &Header) -> PyResult<Vec<Region>> {
    if let Ok(p) = extract_path(obj) {
        if !Path::new(&p).exists() && obj.extract::<String>().is_ok() && p.contains(':') {
            return parse_region(&p, header)
                .map(|r| vec![r])
                .map_err(|e| PyValueError::new_err(e.to_string()));
        }
        return parse_bed_file(&p, header);
    }

    let mut regions = Vec::new();
    for item in obj.try_iter()? {
        let item = item?;
        if let Ok(s) = item.extract::<String>() {
            let r = parse_region(&s, header).map_err(|e| PyValueError::new_err(e.to_string()))?;
            regions.push(r);
        } else if let Ok(tup) = item.cast::<PyTuple>() {
            if tup.len() < 1 || tup.len() > 3 {
                return Err(PyValueError::new_err(
                    "region tuple must be (contig,), (contig, start), or (contig, start, stop)",
                ));
            }
            let contig: String = tup.get_item(0)?.extract()?;
            let start: Option<i64> = if tup.len() >= 2 {
                tup.get_item(1)?.extract()?
            } else {
                None
            };
            let stop: Option<i64> = if tup.len() >= 3 {
                tup.get_item(2)?.extract()?
            } else {
                None
            };
            match resolve_span(header, Some(&contig), start, stop, None)? {
                ResolvedSpan::All => regions.push(Region::All),
                ResolvedSpan::Unmapped => regions.push(Region::Unmapped),
                ResolvedSpan::Empty => {}
                ResolvedSpan::Span { tid, beg, end } => {
                    regions.push(span_to_region(header, tid, beg, end)?);
                }
            }
        } else {
            return Err(PyTypeError::new_err(
                "regions must be a BED path, region strings, or (contig, start, stop) tuples",
            ));
        }
    }
    Ok(regions)
}

/// Merge overlapping intervals per tid for sequential fallback deduplication.
fn merged_spans_for_header(
    header: &Header,
    regions: &[Region],
) -> (bool, bool, Vec<(i32, i64, i64)>) {
    let mut want_all = false;
    let mut want_unmapped = false;
    let mut spans: Vec<(i32, i64, i64)> = Vec::new();
    let refs = header.parsed().reference_sequences();
    for r in regions {
        match r {
            Region::All => want_all = true,
            Region::Unmapped => want_unmapped = true,
            Region::Ref { name, start, end } => {
                if let Some(tid) = refs.get_index_of(name.as_slice()) {
                    let beg = start.saturating_sub(1) as i64;
                    let end0 = end.unwrap_or(POS_MAX_U64) as i64;
                    if beg < end0 {
                        spans.push((tid as i32, beg, end0));
                    }
                }
            }
        }
    }
    spans.sort_unstable();
    let mut merged: Vec<(i32, i64, i64)> = Vec::new();
    for s in spans {
        match merged.last_mut() {
            Some(m) if m.0 == s.0 && s.1 <= m.2 => m.2 = m.2.max(s.2),
            _ => merged.push(s),
        }
    }
    (want_all, want_unmapped, merged)
}

fn bam_overlaps_any(
    bam: &Bam,
    want_all: bool,
    want_unmapped: bool,
    spans: &[(i32, i64, i64)],
) -> bool {
    if want_all {
        return true;
    }
    let tid = bam.tid();
    if tid < 0 {
        return want_unmapped;
    }
    let pos = bam.pos();
    let end = bam.endpos();
    spans
        .iter()
        .any(|&(stid, beg, send)| stid == tid && pos < send && end > beg)
}

#[allow(clippy::too_many_arguments, dead_code)]
pub(crate) fn fetch_regions_impl(
    filename: &str,
    regions_or_bed: &Bound<'_, PyAny>,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
) -> PyResult<Vec<PyAlignedSegment>> {
    fetch_regions_with_expr_impl(
        filename,
        regions_or_bed,
        min_mapq,
        exclude_flags,
        require_flags,
        index_filename,
        reference_filename,
        threads,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn fetch_regions_with_expr_impl(
    filename: &str,
    regions_or_bed: &Bound<'_, PyAny>,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: Option<usize>,
    expr: Option<&str>,
) -> PyResult<Vec<PyAlignedSegment>> {
    let (clean_path, suffix_idx) = split_idx_suffix(filename);
    let idx_path = index_filename.map(str::to_owned).or(suffix_idx);
    let extra_t = extra_threads(default_threads(threads));
    let pred = RawPredicate {
        min_mapq,
        exclude_flags,
        require_flags,
    };

    let fmt = sniff_file_format(&clean_path).map_err(io_err)?;
    let header = read_file_header(&clean_path, fmt, reference_filename, extra_t).map_err(io_err)?;
    let regions = parse_regions_input(regions_or_bed, &header)?;
    if regions.is_empty() {
        return Ok(Vec::new());
    }

    let has_index = effective_index(&clean_path, fmt, idx_path.as_deref()).is_some();
    let py = regions_or_bed.py();
    let bams = py.detach(|| -> PyResult<Vec<Bam>> {
        let filter = expr.map(|e| RecordFilter::new(e, &header));
        let mut out = Vec::new();
        if has_index && !matches!(fmt, StreamFormat::Sam | StreamFormat::Empty) {
            let opts = ReaderOptions {
                reference: reference_filename.map(PathBuf::from),
                threads: extra_t,
                ..Default::default()
            };
            let mut reader = catch_index(|| {
                IndexedReader::open_with_header(
                    &clean_path,
                    idx_path.as_deref(),
                    &opts,
                    Some(&header),
                )
            })
            .map_err(io_err)?;
            reader.set_filter(filter);
            let mut cb_err: Option<io::Error> = None;
            let used_raw = catch_index(|| {
                reader.query_multi_raw(&header, &regions, |raw| {
                    if pred.matches_raw(raw) {
                        let mut b = Bam::default();
                        match b.load(raw.to_vec()) {
                            Ok(()) => out.push(b),
                            Err(e) => {
                                cb_err = Some(e);
                                return Ok(false);
                            }
                        }
                    }
                    Ok(true)
                })
            })
            .map_err(io_err)?;
            if let Some(e) = cb_err {
                return Err(io_err(e));
            }
            if !used_raw {
                catch_index(|| {
                    reader.query_multi(&header, &regions, |rec| {
                        match record_buf_to_bam(&header, rec) {
                            Ok(b) => {
                                if pred.matches_bam(&b) {
                                    out.push(b);
                                }
                                Ok(true)
                            }
                            Err(e) => {
                                cb_err = Some(e);
                                Ok(false)
                            }
                        }
                    })
                })
                .map_err(io_err)?;
                if let Some(e) = cb_err {
                    return Err(io_err(e));
                }
            }
            return Ok(out);
        }

        // Unindexed sequential fallback with merged spans (still deduplicated!).
        let (want_all, want_unmapped, merged) = merged_spans_for_header(&header, &regions);
        visit_records(
            &clean_path,
            fmt,
            &header,
            idx_path.as_deref(),
            reference_filename,
            extra_t,
            &ResolvedSpan::All,
            pred,
            filter.as_ref(),
            |rec| {
                match rec {
                    VisitedRecord::Raw(raw) => {
                        let mut b = Bam::default();
                        b.load(raw.to_vec())?;
                        if bam_overlaps_any(&b, want_all, want_unmapped, &merged) {
                            out.push(b);
                        }
                    }
                    VisitedRecord::Bam(bam) => {
                        if bam_overlaps_any(bam, want_all, want_unmapped, &merged) {
                            out.push(bam.clone());
                        }
                    }
                }
                Ok(())
            },
        )
        .map_err(io_err)?;
        Ok(out)
    })?;

    Ok(bams
        .into_iter()
        .map(|b| PyAlignedSegment::from_bam(b, Some(Arc::clone(&header))))
        .collect())
}

#[pyfunction]
#[pyo3(signature = (
    filename,
    regions_or_bed,
    min_mapq = 0,
    exclude_flags = 0,
    require_flags = 0,
    index_filename = None,
    reference_filename = None,
    threads = None,
    expr = None,
))]
#[allow(clippy::too_many_arguments)]
fn fetch_regions_file(
    py: Python<'_>,
    filename: &Bound<'_, PyAny>,
    regions_or_bed: &Bound<'_, PyAny>,
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    index_filename: Option<&Bound<'_, PyAny>>,
    reference_filename: Option<&Bound<'_, PyAny>>,
    threads: Option<usize>,
    expr: Option<&str>,
) -> PyResult<Py<PyList>> {
    let fname = extract_path(filename)?;
    let idx = extract_opt_path(index_filename)?;
    let rfn = extract_opt_path(reference_filename)?;
    let segs = fetch_regions_with_expr_impl(
        &fname,
        regions_or_bed,
        min_mapq,
        exclude_flags,
        require_flags,
        idx.as_deref(),
        rfn.as_deref(),
        threads,
        expr,
    )?;
    Ok(PyList::new(py, segs)?.unbind())
}

// ---------------------------------------------------------------------------
// Module registration
// ---------------------------------------------------------------------------

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyArrowBatchStream>()?;
    m.add_class::<PyU32MatrixBuffer>()?;
    m.add_function(wrap_pyfunction!(fetch_arrow_file, m)?)?;
    m.add_function(wrap_pyfunction!(count_coverage_numpy_file, m)?)?;
    m.add_function(wrap_pyfunction!(pileup_numpy_file, m)?)?;
    m.add_function(wrap_pyfunction!(fetch_filtered_file, m)?)?;
    m.add_function(wrap_pyfunction!(fetch_regions_file, m)?)?;
    Ok(())
}
