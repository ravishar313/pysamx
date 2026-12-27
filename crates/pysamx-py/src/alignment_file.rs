//! `AlignmentFile` & alignment iterators PyO3 binding (Phase 1B).
//!
//! All `#[pyclass]` types are `Send + Sync` (compiled under `#[pymodule(gil_used = false)]`)
//! and guard mutable handle state behind `Mutex<Option<...>>`, raising clean
//! `ValueError("I/O operation on closed file")` on closed handles instead of panicking.

use std::collections::{HashMap, VecDeque};
use std::io::{self, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, Weak};

use noodles::csi::BinningIndex;
use noodles::sam::alignment::RecordBuf;
use noodles::{bgzf, cram, sam};
use pyo3::class::gc::{PyTraverseError, PyVisit};
use pyo3::exceptions::{
    PyAttributeError, PyFileNotFoundError, PyIndexError, PyKeyError, PyNotImplementedError,
    PyOSError, PyTypeError, PyUserWarning, PyValueError,
};
use pyo3::prelude::*;
use pyo3::sync::MutexExt;
use pyo3::types::{PyAnyMethods, PyBytes, PyCFunction, PyDict, PyList, PyTuple};

use pysamx_core::io_bridge::{SeekableInput, SharedBuffer, SharedBytes, StreamFormat};
use samx_core::cram_write::CramOptions;
use samx_core::header::Header;
use samx_core::io::{AlignmentWriter, OutFormat, ReaderOptions, WriterOptions};
use samx_core::pileup::bam::{BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CMATCH, BAM_CREF_SKIP, Bam};
use samx_core::raw::cram::CramRaw;
use samx_core::rawbam::{RawBamQuery, RawBamReader, query_chunks};
use samx_core::region::{IndexedReader, Region, find_index, parse as parse_region};

use crate::header::PyAlignmentHeader;
use crate::segment::PyAlignedSegment;
use crate::shared::{
    PyCallableBool, PyHTSFile, PyStreamOwner, bam_to_disk_bytes, bam_to_record_buf, catch_index,
    io_err, is_remote_url, load_bam_index, lock_no_reenter, lock_no_reenter_detached,
    record_buf_to_bam, register_open_writer, remote_io_err, resolve_remote_url,
    sam_record_buf_to_bam, unregister_open_writer,
};

const CLOSED_ERR: &str = "I/O operation on closed file";
/// Flags filtered by `read_callback="all"` in pysam (`FUNMAP | FSECONDARY | FQCFAIL | FDUP`).
const PYSAM_ALL_FILTER_MASK: u16 = 0x704;
const POS_MAX_U64: u64 = i64::MAX as u64;
const MAX_REMOTE_BAM_BYTES: u64 = 256 << 20;

fn closed_err() -> PyErr {
    PyValueError::new_err(CLOSED_ERR)
}

/// Map mid-stream BAM/CRAM/SAM read errors to `OSError` (`IOError`), matching pysam's
/// `TestTruncatedBAM` and `TestCorruptBAM` expectations.
fn stream_io_err(e: io::Error) -> PyErr {
    match e.kind() {
        io::ErrorKind::NotFound => PyFileNotFoundError::new_err(e.to_string()),
        _ => PyOSError::new_err(e.to_string()),
    }
}

fn is_non_seekable_remote_err(e: &io::Error) -> bool {
    e.kind() == io::ErrorKind::Unsupported
        || e.to_string().contains("not seekable")
        || e.to_string().contains("Range")
}

fn extract_coord(obj: Option<&Bound<'_, PyAny>>, name: &str) -> PyResult<Option<i64>> {
    let Some(obj) = obj else {
        return Ok(None);
    };
    if obj.is_none() {
        return Ok(None);
    }
    let val: i128 = if let Ok(v) = obj.extract::<i128>() {
        v
    } else if obj.is_instance_of::<pyo3::types::PyInt>() {
        return Err(PyValueError::new_err(format!("{name} out of range")));
    } else if let Ok(f) = obj.extract::<f64>() {
        if f.is_nan() {
            return Err(PyValueError::new_err("cannot convert float NaN to integer"));
        }
        if !f.is_finite() {
            return Err(pyo3::exceptions::PyOverflowError::new_err(
                "cannot convert float infinity to integer",
            ));
        }
        if f < f64::from(i32::MIN) || f > f64::from(i32::MAX) {
            return Err(PyValueError::new_err(format!("{name} ({f}) out of range")));
        }
        f.trunc() as i128
    } else {
        return Err(PyTypeError::new_err("an integer is required"));
    };
    if val < i64::from(i32::MIN) as i128 || val > i64::from(i32::MAX) as i128 {
        return Err(PyValueError::new_err(format!(
            "{name} ({val}) out of range"
        )));
    }
    Ok(Some(val as i64))
}

fn has_bgzf_eof_block(path: &str) -> io::Result<bool> {
    let mut f = std::fs::File::open(path)?;
    let len = f.metadata()?.len();
    if len < samx_core::faidx::bgzf::EOF_BLOCK.len() as u64 {
        return Ok(false);
    }
    f.seek(SeekFrom::End(
        -(samx_core::faidx::bgzf::EOF_BLOCK.len() as i64),
    ))?;
    let mut tail = [0u8; 28];
    f.read_exact(&mut tail)?;
    Ok(tail == samx_core::faidx::bgzf::EOF_BLOCK)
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

/// Convert `user_threads` (1 = single-threaded) to `samx_core`'s extra worker thread count.
#[inline]
fn extra_threads(user_threads: usize) -> usize {
    user_threads.saturating_sub(1)
}

// ---------------------------------------------------------------------------
// Python file-like stream adapters (`Send`)
// ---------------------------------------------------------------------------

fn stream_object(obj: &Weak<Py<PyAny>>) -> io::Result<Arc<Py<PyAny>>> {
    obj.upgrade()
        .ok_or_else(|| io::Error::other("Python stream has been cleared"))
}

struct PyFileReader {
    obj: Weak<Py<PyAny>>,
    pending: VecDeque<u8>,
}

impl Read for PyFileReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if !self.pending.is_empty() {
            let n = buf.len().min(self.pending.len());
            for byte in &mut buf[..n] {
                *byte = self.pending.pop_front().expect("pending byte");
            }
            return Ok(n);
        }
        Python::try_attach(|py| {
            let obj = stream_object(&self.obj)?;
            let res = obj
                .bind(py)
                .call_method1("read", (buf.len(),))
                .map_err(|e| io::Error::other(e.to_string()))?;
            let data: Vec<u8> = res
                .extract()
                .map_err(|e: PyErr| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?;
            let n = data.len().min(buf.len());
            buf[..n].copy_from_slice(&data[..n]);
            self.pending.extend(&data[n..]);
            Ok(n)
        })
        .unwrap_or_else(|| Err(io::Error::other("Python interpreter unavailable")))
    }
}

impl Seek for PyFileReader {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let (offset, whence): (i64, i32) = match pos {
            SeekFrom::Start(n) => (n as i64, 0),
            SeekFrom::Current(n) => (
                n.checked_sub(self.pending.len() as i64)
                    .ok_or_else(|| io::Error::other("seek offset overflow"))?,
                1,
            ),
            SeekFrom::End(n) => (n, 2),
        };
        Python::try_attach(|py| {
            let obj = stream_object(&self.obj)?;
            let res = obj
                .bind(py)
                .call_method1("seek", (offset, whence))
                .map_err(|e| io::Error::new(io::ErrorKind::Unsupported, e.to_string()))?;
            let new_pos: i64 = res
                .extract()
                .map_err(|e: PyErr| io::Error::other(e.to_string()))?;
            if new_pos < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "negative seek position",
                ));
            }
            self.pending.clear();
            Ok(new_pos as u64)
        })
        .unwrap_or_else(|| Err(io::Error::other("Python interpreter unavailable")))
    }
}

struct PyFileWriter {
    obj: Weak<Py<PyAny>>,
}

impl Write for PyFileWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        Python::try_attach(|py| {
            let obj = stream_object(&self.obj)?;
            let py_bytes = PyBytes::new(py, buf);
            let res = obj
                .bind(py)
                .call_method1("write", (py_bytes,))
                .map_err(|e| io::Error::other(e.to_string()))?;
            match res.extract::<usize>() {
                Ok(n) => Ok(n.min(buf.len())),
                Err(_) => Ok(buf.len()),
            }
        })
        .unwrap_or_else(|| Err(io::Error::other("Python interpreter unavailable")))
    }

    fn flush(&mut self) -> io::Result<()> {
        Python::try_attach(|py| {
            let obj = stream_object(&self.obj)?;
            let bound = obj.bind(py);
            if bound.hasattr("flush").unwrap_or(false) {
                bound
                    .call_method0("flush")
                    .map_err(|e| io::Error::other(e.to_string()))?;
            }
            Ok(())
        })
        .unwrap_or_else(|| Err(io::Error::other("Python interpreter unavailable")))
    }
}

/// Wrapper that forwards writes into an `Arc<Mutex<PyFileWriter>>` so `flush()` can flush the
/// underlying Python stream even while `AlignmentWriter` owns the `Box<dyn Write + Send>`.
struct SharedPyWriter {
    inner: Arc<Mutex<PyFileWriter>>,
}

impl SharedPyWriter {
    fn new(obj: Weak<Py<PyAny>>) -> (Self, Arc<Mutex<PyFileWriter>>) {
        let pyw = Arc::new(Mutex::new(PyFileWriter { obj }));
        (
            Self {
                inner: Arc::clone(&pyw),
            },
            pyw,
        )
    }
}

impl Write for SharedPyWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut w = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        w.write(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        let mut w = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        w.flush()
    }
}

/// `samx_core::index::deflate::Decompressor` holds a raw `*mut libdeflate_decompressor` without
/// implementing `Send`. libdeflate decompressors have no thread-local or shared global state and
/// are safe to move across threads when guarded by exclusive access (`&mut` / `Mutex`).
struct SendRawBamReader(RawBamReader<BufReader<SeekableInput>>);
// SAFETY: `RawBamReader` only adds a non-`Sync` `libdeflate_decompressor` pointer; it is safe
// to send to another thread as long as concurrent calls are prevented (enforced by `Mutex`).
unsafe impl Send for SendRawBamReader {}

struct SendRawBamQuery(RawBamQuery);
// SAFETY: Same as `SendRawBamReader`; exclusively accessed under `Mutex` in `PyAlignmentIterator`.
unsafe impl Send for SendRawBamQuery {}

// ---------------------------------------------------------------------------
// Path / object extraction & mode parsing
// ---------------------------------------------------------------------------

enum Target {
    Path(String),
    #[cfg(unix)]
    Fd(std::fs::File, Option<String>),
    BytesIO(SharedBuffer),
    FileLike(Py<PyAny>, Option<String>),
}

fn extract_fileobj_path(obj: &Bound<'_, PyAny>) -> Option<String> {
    let name_obj = obj.getattr("name").ok()?;
    let path = if let Ok(s) = name_obj.extract::<String>() {
        s
    } else if let Ok(b) = name_obj.cast::<PyBytes>() {
        std::str::from_utf8(b.as_bytes()).ok()?.to_owned()
    } else {
        return None;
    };
    if !path.is_empty() && Path::new(&path).is_file() {
        Some(path)
    } else {
        None
    }
}

#[cfg(unix)]
fn dup_fd_to_file(py: Python<'_>, fd: i32) -> PyResult<std::fs::File> {
    use std::os::unix::io::{FromRawFd, RawFd};
    if fd < 0 {
        return Err(PyValueError::new_err(format!(
            "invalid file descriptor: {fd}"
        )));
    }
    let dup_fd: RawFd = py.import("os")?.call_method1("dup", (fd,))?.extract()?;
    // SAFETY: `os.dup` returned a newly allocated, owned file descriptor.
    Ok(unsafe { std::fs::File::from_raw_fd(dup_fd) })
}

fn split_idx_suffix(path: &str) -> (String, Option<String>) {
    match path.split_once("##idx##") {
        Some((p, i)) => (p.to_string(), Some(i.to_string())),
        None => (path.to_string(), None),
    }
}

fn extract_target(py: Python<'_>, obj: &Bound<'_, PyAny>, is_write: bool) -> PyResult<Target> {
    if let Ok(s) = obj.extract::<String>() {
        return Ok(Target::Path(s));
    }
    if let Ok(b) = obj.cast::<PyBytes>() {
        let s = String::from_utf8(b.as_bytes().to_vec())
            .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")))?;
        return Ok(Target::Path(s));
    }
    // Check os.PathLike (`pathlib.Path`) directly without importing `os` on every call.
    if obj.hasattr("__fspath__")? {
        let fspath = obj.call_method0("__fspath__")?;
        if let Ok(s) = fspath.extract::<String>() {
            return Ok(Target::Path(s));
        }
        if let Ok(b) = fspath.cast::<PyBytes>() {
            let s = String::from_utf8(b.as_bytes().to_vec())
                .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")))?;
            return Ok(Target::Path(s));
        }
    }
    // Integer OS file descriptor (e.g. `os.open(...)` or `fh.fileno()`).
    #[cfg(unix)]
    if !obj.is_instance_of::<pyo3::types::PyBool>()
        && let Ok(fd) = obj.extract::<i32>()
    {
        return Ok(Target::Fd(dup_fd_to_file(py, fd)?, None));
    }
    // In-memory `io.BytesIO` fast path for reads.
    if !is_write {
        let io_mod = py.import("io")?;
        let bytes_io_cls = io_mod.getattr("BytesIO")?;
        if obj.is_instance(&bytes_io_cls)? {
            let pos: u64 = obj.call_method0("tell")?.extract().unwrap_or(0);
            let raw_bytes: Vec<u8> = obj.call_method0("getvalue")?.extract()?;
            return Ok(Target::BytesIO(SharedBuffer::from_vec_at(raw_bytes, pos)));
        }
    }
    let fileobj_path = extract_fileobj_path(obj);
    // Real OS-backed Python file objects (including text-mode `open(bam, "r")` passed to `mode="rb"`).
    #[cfg(unix)]
    if let Ok(fd_obj) = obj.call_method0("fileno")
        && let Ok(fd) = fd_obj.extract::<i32>()
        && fd >= 0
    {
        if is_write {
            let _ = obj.call_method0("flush");
        }
        if let Ok(file) = dup_fd_to_file(py, fd) {
            return Ok(Target::Fd(file, fileobj_path));
        }
    }
    // Text streams without a backing OS descriptor (e.g. `io.StringIO`) match pysam's
    // `NotImplementedError` rather than failing on byte extraction.
    if let Ok(io_mod) = py.import("io")
        && let Ok(text_io_cls) = io_mod.getattr("TextIOBase")
        && obj.is_instance(&text_io_cls).unwrap_or(false)
    {
        return Err(PyNotImplementedError::new_err(
            "access from StringIO objects not supported",
        ));
    }
    let required_attr = if is_write { "write" } else { "read" };
    if obj.hasattr(required_attr)? {
        return Ok(Target::FileLike(obj.clone().unbind(), fileobj_path));
    }
    Err(PyTypeError::new_err(
        "expected str, bytes, os.PathLike, file descriptor, or file-like object",
    ))
}

#[derive(Clone, Copy, Debug)]
struct ParsedMode {
    is_write: bool,
    explicit_format: Option<StreamFormat>,
    level: Option<u8>,
    #[allow(dead_code)]
    write_header: bool,
}

fn parse_mode(mode: &str, compression_level: Option<i32>) -> PyResult<ParsedMode> {
    if mode.is_empty() {
        return Err(PyValueError::new_err("mode must not be empty"));
    }
    let mut chars = mode.chars();
    let is_write = match chars.next() {
        Some('r') => false,
        Some('w') => true,
        _ => {
            return Err(PyValueError::new_err(format!(
                "invalid mode: {mode:?} (expected 'r...' or 'w...')"
            )));
        }
    };
    let mut explicit_format = None;
    let mut level: Option<u8> = None;
    let mut write_header = true;
    for ch in chars {
        match ch {
            'b' => explicit_format = Some(StreamFormat::Bam),
            'c' => explicit_format = Some(StreamFormat::Cram),
            'h' => write_header = true,
            'u' => level = Some(0),
            '0'..='9' => level = Some((ch as u8) - b'0'),
            'U' | 't' => {}
            other => {
                return Err(PyValueError::new_err(format!(
                    "unsupported mode character {other:?} in mode {mode:?}"
                )));
            }
        }
    }
    if let Some(cl) = compression_level {
        if !(0..=9).contains(&cl) {
            return Err(PyValueError::new_err(
                "compression_level must be between 0 and 9",
            ));
        }
        level = Some(cl as u8);
    }
    Ok(ParsedMode {
        is_write,
        explicit_format,
        level,
        write_header,
    })
}

// ---------------------------------------------------------------------------
// Header helpers
// ---------------------------------------------------------------------------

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

fn header_dict_to_sam_text(py: Python<'_>, dict: &Bound<'_, PyDict>) -> PyResult<Vec<u8>> {
    let mut out = String::new();
    if let Some(hd) = dict.get_item("HD")?
        && let Ok(hd_map) = hd.cast::<PyDict>()
    {
        out.push_str("@HD");
        for (k, v) in hd_map.iter() {
            let ks: String = k.extract()?;
            let vs: String = v.str()?.extract()?;
            out.push('\t');
            out.push_str(&ks);
            out.push(':');
            out.push_str(&vs);
        }
        out.push('\n');
    }
    for section in ["SQ", "RG", "PG"] {
        if let Some(items) = dict.get_item(section)? {
            for item in items.try_iter()? {
                let item = item?;
                let rec = item.cast::<PyDict>()?;
                out.push('@');
                out.push_str(section);
                let mut command_line = None;
                for (k, v) in rec.iter() {
                    let ks: String = k.extract()?;
                    let vs: String = v.str()?.extract()?;
                    if section == "PG" && ks == "CL" {
                        command_line = Some(vs);
                        continue;
                    }
                    out.push('\t');
                    out.push_str(&ks);
                    out.push(':');
                    out.push_str(&vs);
                }
                if let Some(value) = command_line {
                    out.push_str("\tCL:");
                    out.push_str(&value);
                }
                out.push('\n');
            }
        }
    }
    if let Some(comments) = dict.get_item("CO")? {
        for c in comments.try_iter()? {
            let cs: String = c?.str()?.extract()?;
            out.push_str("@CO\t");
            out.push_str(&cs);
            out.push('\n');
        }
    }
    let _ = py;
    Ok(out.into_bytes())
}

#[allow(clippy::too_many_arguments)]
fn build_write_header(
    py: Python<'_>,
    template: Option<&PyAlignmentFile>,
    header: Option<&Bound<'_, PyAny>>,
    text: Option<&Bound<'_, PyAny>>,
    reference_names: Option<&Bound<'_, PyAny>>,
    reference_lengths: Option<&Bound<'_, PyAny>>,
    add_sq_text: bool,
) -> PyResult<Arc<Header>> {
    let mut base_text: Option<Vec<u8>> = None;
    let mut from_existing: Option<Arc<Header>> = None;

    if let Some(h) = header {
        if !h.is_none() {
            if let Ok(ah) = h.extract::<PyRef<'_, PyAlignmentHeader>>() {
                from_existing = Some(ah.arc());
            } else if let Ok(d) = h.cast::<PyDict>() {
                base_text = Some(header_dict_to_sam_text(py, d)?);
            } else if let Ok(s) = h.extract::<String>() {
                base_text = Some(s.into_bytes());
            } else if let Ok(b) = h.cast::<PyBytes>() {
                base_text = Some(b.as_bytes().to_vec());
            } else {
                return Err(PyTypeError::new_err(
                    "header must be an AlignmentHeader, dict, str, or bytes",
                ));
            }
        }
    } else if let Some(t) = text {
        if !t.is_none() {
            if let Ok(s) = t.extract::<String>() {
                base_text = Some(s.into_bytes());
            } else if let Ok(b) = t.cast::<PyBytes>() {
                base_text = Some(b.as_bytes().to_vec());
            } else {
                return Err(PyTypeError::new_err("text must be str or bytes"));
            }
        }
    } else if let Some(tpl) = template {
        from_existing = Some(tpl.header_arc());
    }

    if let (Some(names_obj), Some(lens_obj)) = (reference_names, reference_lengths) {
        if !names_obj.is_none() && !lens_obj.is_none() {
            let names: Vec<String> = names_obj.extract()?;
            let lens: Vec<u64> = lens_obj.extract()?;
            if names.len() != lens.len() {
                return Err(PyValueError::new_err(
                    "reference_names and reference_lengths must have the same length",
                ));
            }
            if add_sq_text || (base_text.is_none() && from_existing.is_none()) {
                let mut combined = match (base_text, &from_existing) {
                    (Some(b), _) => b,
                    (None, Some(existing)) => existing.text().to_vec(),
                    (None, None) => Vec::new(),
                };
                if !combined.is_empty() && !combined.ends_with(b"\n") {
                    combined.push(b'\n');
                }
                for (name, len) in names.iter().zip(lens.iter()) {
                    let needle = format!("\tSN:{name}\t");
                    let needle_end = format!("\tSN:{name}\n");
                    let text_str = String::from_utf8_lossy(&combined);
                    if !text_str.contains(&needle) && !text_str.contains(&needle_end) {
                        combined
                            .extend_from_slice(format!("@SQ\tSN:{name}\tLN:{len}\n").as_bytes());
                    }
                }
                return Header::from_text(combined).map(Arc::new).map_err(io_err);
            }
        }
    } else if reference_names.is_some_and(|x| !x.is_none())
        != reference_lengths.is_some_and(|x| !x.is_none())
    {
        return Err(PyValueError::new_err(
            "both reference_names and reference_lengths must be provided together",
        ));
    }

    if let Some(existing) = from_existing {
        Ok(existing)
    } else if let Some(b) = base_text {
        Header::from_text(b).map(Arc::new).map_err(io_err)
    } else {
        Err(PyValueError::new_err(
            "cannot create file for writing without header, template, text, or reference_names/reference_lengths",
        ))
    }
}

fn sam_version_from_header(header: &Header) -> String {
    for line in header.text().split(|&b| b == b'\n') {
        if line.starts_with(b"@HD\t")
            && let Some(vn) = samx_core::header::line_tag(line, b"VN")
        {
            return String::from_utf8_lossy(vn).into_owned();
        }
    }
    "1.6".to_string()
}

fn bam_to_raw_vec(bam: &Bam) -> Vec<u8> {
    bam_to_disk_bytes(bam)
}

// ---------------------------------------------------------------------------
// Readers (all `Send`)
// ---------------------------------------------------------------------------

struct CramSeqState {
    reader: cram::io::Reader<SeekableInput>,
    prefix: Vec<u8>,
    buffer: VecDeque<Bam>,
    eof: bool,
    container: cram::io::reader::Container,
    data_start: u64,
}

impl CramSeqState {
    fn next_bam(&mut self, header: &Header) -> io::Result<Option<Bam>> {
        loop {
            if let Some(b) = self.buffer.pop_front() {
                return Ok(Some(b));
            }
            if self.eof {
                return Ok(None);
            }
            self.buffer = self.read_batch(header)?.unwrap_or_default();
        }
    }

    fn read_batch(&mut self, header: &Header) -> io::Result<Option<VecDeque<Bam>>> {
        if self.reader.read_container(&mut self.container)? == 0 {
            self.eof = true;
            return Ok(None);
        }
        let repo = self.reader.reference_sequence_repository().clone();
        let mut conv = CramRaw::new(header.parsed(), false, &self.prefix);
        let mut batch: VecDeque<Bam> = VecDeque::new();
        let mut first_err: Option<io::Error> = None;
        cram::io::reader::visit_container_with(
            header.parsed(),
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
        Ok(Some(batch))
    }

    fn reset(&mut self) -> io::Result<()> {
        self.reader.seek(SeekFrom::Start(self.data_start))?;
        self.buffer.clear();
        self.eof = false;
        Ok(())
    }
}

enum SeqReader {
    Bam {
        reader: SendRawBamReader,
        buf: Vec<u8>,
        data_start: u64,
    },
    Sam {
        reader: sam::io::Reader<BufReader<SeekableInput>>,
        rec: RecordBuf,
        data_start: u64,
    },
    SamGz {
        reader: sam::io::Reader<bgzf::io::Reader<BufReader<SeekableInput>>>,
        rec: RecordBuf,
        data_start: u64,
    },
    Cram(Box<CramSeqState>),
}

fn validate_bam_ids(raw: &[u8], header: &Header) -> io::Result<()> {
    if raw.len() < 32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM record",
        ));
    }
    let nref = header.parsed().reference_sequences().len() as i64;
    for offset in [0, 20] {
        let tid = i32::from_le_bytes(raw[offset..offset + 4].try_into().expect("BAM core"));
        if tid < -1 || i64::from(tid) >= nref {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM reference id out of range",
            ));
        }
    }
    Ok(())
}

impl SeqReader {
    fn next_bam(&mut self, header: &Header) -> io::Result<Option<Bam>> {
        match self {
            Self::Bam { reader, buf, .. } => {
                if !reader.0.read_record(buf)? {
                    return Ok(None);
                }
                validate_bam_ids(buf, header)?;
                let mut bam = Bam::default();
                bam.load(std::mem::take(buf))?;
                Ok(Some(bam))
            }
            Self::Sam { reader, rec, .. } => {
                let n = reader.read_record_buf(header.parsed(), rec)?;
                if n == 0 {
                    return Ok(None);
                }
                Ok(Some(sam_record_buf_to_bam(header, rec)?))
            }
            Self::SamGz { reader, rec, .. } => {
                let n = reader.read_record_buf(header.parsed(), rec)?;
                if n == 0 {
                    return Ok(None);
                }
                Ok(Some(sam_record_buf_to_bam(header, rec)?))
            }
            Self::Cram(state) => state.next_bam(header),
        }
    }

    fn next_bam_filtered(
        &mut self,
        header: &Header,
        filter: Option<&IterFilter>,
    ) -> io::Result<Option<Bam>> {
        let Some(flt) = filter else {
            return self.next_bam(header);
        };
        match self {
            Self::Bam { reader, buf, .. } => loop {
                if !reader.0.read_record(buf)? {
                    return Ok(None);
                }
                validate_bam_ids(buf, header)?;
                if !flt.matches_raw(buf)? {
                    continue;
                }
                validate_bam_ids(buf, header)?;
                let mut bam = Bam::default();
                bam.load(std::mem::take(buf))?;
                return Ok(Some(bam));
            },
            _ => loop {
                let Some(bam) = self.next_bam(header)? else {
                    return Ok(None);
                };
                if !flt.matches_bam(&bam)? {
                    continue;
                }
                return Ok(Some(bam));
            },
        }
    }

    fn tell(&mut self) -> io::Result<i64> {
        match self {
            Self::Bam { reader, .. } => Ok(reader.0.tell() as i64),
            Self::SamGz { reader, .. } => Ok(u64::from(reader.get_ref().virtual_position()) as i64),
            Self::Sam { reader, .. } => reader.get_mut().stream_position().map(|p| p as i64),
            Self::Cram(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "tell() is not supported on CRAM streams",
            )),
        }
    }

    fn seek(&mut self, offset: i64) -> io::Result<i64> {
        if offset < 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "seek offset must be non-negative",
            ));
        }
        match self {
            Self::Bam { reader, .. } => {
                reader.0.seek(offset as u64)?;
                Ok(offset)
            }
            Self::SamGz { reader, .. } => {
                reader
                    .get_mut()
                    .seek(bgzf::VirtualPosition::from(offset as u64))?;
                Ok(offset)
            }
            Self::Sam { reader, .. } => {
                let p = reader.get_mut().seek(SeekFrom::Start(offset as u64))?;
                Ok(p as i64)
            }
            Self::Cram(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "seek() is not supported on CRAM streams",
            )),
        }
    }

    fn reset(&mut self) -> io::Result<()> {
        match self {
            Self::Bam {
                reader, data_start, ..
            } => reader.0.seek(*data_start),
            Self::SamGz {
                reader, data_start, ..
            } => reader
                .get_mut()
                .seek(bgzf::VirtualPosition::from(*data_start))
                .map(|_| ()),
            Self::Sam {
                reader, data_start, ..
            } => reader
                .get_mut()
                .seek(SeekFrom::Start(*data_start))
                .map(|_| ()),
            Self::Cram(state) => state.reset(),
        }
    }
}

fn open_seq_reader(
    input: SeekableInput,
    hint: Option<StreamFormat>,
    reference_filename: Option<&str>,
    name_hint: &str,
    extra_t: usize,
) -> io::Result<(SeqReader, Header, StreamFormat)> {
    let (detected, mut input) = input.sniff_and_rewind()?;
    let fmt = match (hint, detected) {
        (Some(StreamFormat::Bam), StreamFormat::Empty) => StreamFormat::Bam,
        (Some(StreamFormat::Cram), StreamFormat::Empty) => StreamFormat::Cram,
        (Some(StreamFormat::Bam), StreamFormat::Bam) => StreamFormat::Bam,
        // Match htslib/pysam: `mode="rb"` auto-detects SAM files.
        (Some(StreamFormat::Bam), StreamFormat::Sam) => StreamFormat::Sam,
        (Some(StreamFormat::Bam), StreamFormat::SamGz) => StreamFormat::SamGz,
        (Some(StreamFormat::Cram), StreamFormat::Cram) => StreamFormat::Cram,
        (Some(StreamFormat::Bam), other) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected BAM input, detected {other:?}"),
            ));
        }
        (Some(StreamFormat::Cram), other) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected CRAM input, detected {other:?}"),
            ));
        }
        (_, StreamFormat::Empty) => StreamFormat::Sam,
        (_, StreamFormat::PlainGzip) => {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "plain (non-BGZF) gzip alignment files are not supported",
            ));
        }
        (_, d) => d,
    };

    match fmt {
        StreamFormat::Bam => {
            let mut reader = RawBamReader::new(BufReader::new(input), extra_t);
            let (text, refs) = reader.read_header()?;
            let data_start = reader.tell();
            let header = header_from_parsed_and_text(text, refs)?;
            Ok((
                SeqReader::Bam {
                    reader: SendRawBamReader(reader),
                    buf: Vec::new(),
                    data_start,
                },
                header,
                StreamFormat::Bam,
            ))
        }
        StreamFormat::SamGz => {
            let bgzf_reader = bgzf::io::Reader::new(BufReader::new(input));
            let mut reader = sam::io::Reader::new(bgzf_reader);
            let mut text = Vec::new();
            reader.header_reader().read_to_end(&mut text)?;
            let header = Header::from_text(text)?;
            let data_start = u64::from(reader.get_ref().virtual_position());
            Ok((
                SeqReader::SamGz {
                    reader,
                    rec: RecordBuf::default(),
                    data_start,
                },
                header,
                StreamFormat::SamGz,
            ))
        }
        StreamFormat::Sam | StreamFormat::Empty | StreamFormat::PlainGzip => {
            let mut reader = sam::io::Reader::new(BufReader::new(input));
            let mut text = Vec::new();
            reader.header_reader().read_to_end(&mut text)?;
            let header = Header::from_text(text)?;
            let data_start = reader.get_mut().stream_position().unwrap_or(0);
            Ok((
                SeqReader::Sam {
                    reader,
                    rec: RecordBuf::default(),
                    data_start,
                },
                header,
                StreamFormat::Sam,
            ))
        }
        StreamFormat::Cram => {
            let mut tmp_reader = cram::io::Reader::new(&mut input);
            let header = read_cram_header(&mut tmp_reader)?;
            let data_start = input.stream_position().unwrap_or(0);
            let ref_path = reference_filename.map(Path::new);
            let repo = samx_core::cram_repository(ref_path, header.parsed())?;
            let reader = cram::io::reader::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_reader(input);
            let prefix = samx_core::raw::cram::name_prefix(name_hint);
            Ok((
                SeqReader::Cram(Box::new(CramSeqState {
                    reader,
                    prefix,
                    buffer: VecDeque::new(),
                    eof: false,
                    container: cram::io::reader::Container::default(),
                    data_start,
                })),
                header,
                StreamFormat::Cram,
            ))
        }
    }
}

fn open_input_from_source(
    path: Option<&str>,
    bytes_buf: Option<&SharedBuffer>,
    py_file: Option<&Py<PyStreamOwner>>,
) -> io::Result<SeekableInput> {
    if let Some(p) = path {
        Ok(SeekableInput::Stream(samx_core::io::open_stream(p)?))
    } else if let Some(buf) = bytes_buf {
        Ok(SeekableInput::Custom(Box::new(buf.shared_cursor(0))))
    } else if let Some(owner) = py_file {
        Python::attach(|py| {
            let obj = owner
                .borrow(py)
                .downgrade()
                .and_then(|obj| obj.upgrade())
                .ok_or_else(|| io::Error::other("Python stream has been cleared"))?;
            let obj = obj.bind(py);
            let saved = obj
                .call_method0("tell")
                .map_err(|e| io::Error::other(e.to_string()))?;
            obj.call_method1("seek", (0,))
                .map_err(|e| io::Error::other(e.to_string()))?;
            let snapshot = (|| {
                let mut bytes = Vec::new();
                loop {
                    let chunk: Vec<u8> = obj
                        .call_method1("read", (1 << 20,))
                        .and_then(|r| r.extract())
                        .map_err(|e| io::Error::other(e.to_string()))?;
                    if chunk.is_empty() {
                        break;
                    }
                    bytes.extend_from_slice(&chunk);
                }
                Ok(SeekableInput::Buffer(std::io::Cursor::new(bytes)))
            })();
            let restored = obj
                .call_method1("seek", (saved,))
                .map_err(|e| io::Error::other(e.to_string()));
            restored?;
            snapshot
        })
    } else {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "input source cannot be reopened",
        ))
    }
}

// ---------------------------------------------------------------------------
// Writer state (all `Send`)
// ---------------------------------------------------------------------------

struct WriterState {
    writer: AlignmentWriter,
    py_writer: Option<Arc<Mutex<PyFileWriter>>>,
}

enum HandleState {
    Reader(SeqReader),
    Writer(WriterState),
}

// ---------------------------------------------------------------------------
// `IndexStats` helper (genuine `collections.namedtuple` matching pysam)
// ---------------------------------------------------------------------------

fn make_index_stats(
    py: Python<'_>,
    contig: &str,
    mapped: u64,
    unmapped: u64,
) -> PyResult<Py<PyAny>> {
    let collections = py.import("collections")?;
    let nt = collections.getattr("namedtuple")?;
    // Cache the namedtuple class on the module dict to keep type identity consistent.
    let cls_name = "IndexStats";
    let globals = py.import("pysamx._pysamx")?;
    let cls = match globals.getattr(cls_name) {
        Ok(c) => c,
        Err(_) => {
            let fields = PyList::new(py, ["contig", "mapped", "unmapped", "total"])?;
            let c = nt.call1((cls_name, fields))?;
            globals.setattr(cls_name, &c)?;
            c
        }
    };
    let total = mapped + unmapped;
    Ok(cls.call1((contig, mapped, unmapped, total))?.unbind())
}

// ---------------------------------------------------------------------------
// `AlignmentIterator`
// ---------------------------------------------------------------------------

enum IterSource {
    /// Iterates sequentially using the parent `AlignmentFile`'s shared handle.
    SharedParent {
        state: Arc<Mutex<Option<HandleState>>>,
        header: Arc<Header>,
        remaining: Option<usize>,
        skip_unplaced: bool,
    },
    /// Independent sequential reader (used for `multiple_iterators=True` or `head`).
    OwnedSeq {
        reader: SeqReader,
        header: Arc<Header>,
        remaining: Option<usize>,
        filter_unmapped: bool,
        filter_span: Option<(i32, i64, i64)>,
    },
    /// Fast streaming indexed BAM query (`RawBamQuery`).
    BamQuery {
        query: SendRawBamQuery,
        buf: Vec<u8>,
        pending: Option<Bam>,
        header: Arc<Header>,
    },
    /// Pre-collected batch of `Bam` records (CRAM / SAM.gz / unmapped indexed queries).
    Buffered {
        items: VecDeque<Bam>,
        header: Arc<Header>,
    },
    /// Bounded producer for callback-based indexed readers. Dropping the receiver cancels it.
    Streaming {
        receiver: std::sync::mpsc::Receiver<io::Result<Bam>>,
        header: Arc<Header>,
    },
    /// Virtual offsets for a name-index lookup, read on demand.
    Offsets {
        reader: SeqReader,
        offsets: VecDeque<u64>,
        header: Arc<Header>,
    },
    /// Seekable descriptors and Python streams share the parent's reader.
    ParentOffsets {
        state: Arc<Mutex<Option<HandleState>>>,
        offsets: VecDeque<(u64, Option<u32>)>,
        cached_offset: Option<u64>,
        cached_records: Vec<Bam>,
        header: Arc<Header>,
    },
    /// CRAM name lookup keeps at most one decoded container in memory.
    CramOffsets {
        reader: Box<CramSeqState>,
        offsets: VecDeque<(u64, u32)>,
        cached_offset: Option<u64>,
        cached_records: Vec<Bam>,
        header: Arc<Header>,
    },
    /// Immediately exhausted iterator.
    Empty,
}

struct IterFilter {
    min_mapq: u8,
    exclude_flags: u16,
    require_flags: u16,
    expr: Option<samx_core::filter::RecordFilter>,
}

impl IterFilter {
    #[inline]
    fn matches_raw(&self, raw: &[u8]) -> io::Result<bool> {
        let rr = samx_core::rawbam::RawRecord(raw);
        let flag = rr.flag();
        if rr.mapq() < self.min_mapq
            || (flag & self.exclude_flags) != 0
            || (flag & self.require_flags) != self.require_flags
        {
            return Ok(false);
        }
        match &self.expr {
            Some(f) => f.keep_raw(raw),
            None => Ok(true),
        }
    }

    #[inline]
    fn matches_bam(&self, bam: &Bam) -> io::Result<bool> {
        let flag = bam.flag();
        if bam.mapq() < self.min_mapq
            || (flag & self.exclude_flags) != 0
            || (flag & self.require_flags) != self.require_flags
        {
            return Ok(false);
        }
        match &self.expr {
            Some(f) => f.keep_raw(bam.data.as_slice()),
            None => Ok(true),
        }
    }
}

#[pyclass(name = "AlignmentIterator", module = "pysamx")]
pub struct PyAlignmentIterator {
    source: Mutex<IterSource>,
    parent_state: Option<Arc<Mutex<Option<HandleState>>>>,
    filter: Option<IterFilter>,
    py_file: Option<Py<PyStreamOwner>>,
    owner: Option<Py<PyAlignmentFile>>,
    lock_owner_tid: Arc<AtomicU64>,
}

impl PyAlignmentIterator {
    fn from_source(
        source: IterSource,
        parent_state: Option<Arc<Mutex<Option<HandleState>>>>,
    ) -> Self {
        Self {
            source: Mutex::new(source),
            parent_state,
            filter: None,
            py_file: None,
            owner: None,
            lock_owner_tid: Arc::new(AtomicU64::new(0)),
        }
    }

    fn with_parent(mut self, slf: &Bound<'_, PyAlignmentFile>) -> Self {
        self.lock_owner_tid = Arc::clone(&slf.borrow().lock_owner_tid);
        self.owner = Some(slf.clone().unbind());
        self
    }

    fn with_owner(mut self, owner: Option<&Py<PyStreamOwner>>) -> Self {
        self.py_file = owner.map(|o| Python::attach(|py| o.clone_ref(py)));
        self
    }

    fn with_filter(mut self, filter: Option<IterFilter>) -> Self {
        self.filter = filter;
        self
    }

    fn next_bam_internal(&self) -> PyResult<Option<Bam>> {
        // If tied to a parent handle (non-multiple_iterators), verify parent is still open.
        if let Some(parent) = &self.parent_state {
            let guard = lock_no_reenter_detached(parent, &self.lock_owner_tid, "AlignmentFile")?;
            if guard.is_none() {
                return Err(closed_err());
            }
        }
        let flt = self.filter.as_ref();
        let mut guard = self.source.lock().unwrap_or_else(|e| e.into_inner());
        match &mut *guard {
            IterSource::Empty => Ok(None),
            IterSource::Streaming { receiver, .. } => loop {
                let bam = match receiver.recv() {
                    Ok(result) => result.map_err(stream_io_err)?,
                    Err(_) => return Ok(None),
                };
                if let Some(filter) = flt
                    && !filter.matches_bam(&bam).map_err(stream_io_err)?
                {
                    continue;
                }
                return Ok(Some(bam));
            },
            IterSource::ParentOffsets {
                state,
                offsets,
                cached_offset,
                cached_records,
                header,
            } => {
                let Some((offset, ordinal)) = offsets.pop_front() else {
                    return Ok(None);
                };
                let mut parent =
                    lock_no_reenter_detached(state, &self.lock_owner_tid, "AlignmentFile")?;
                let Some(HandleState::Reader(reader)) = parent.as_mut() else {
                    return Err(closed_err());
                };
                if let Some(ordinal) = ordinal {
                    if *cached_offset != Some(offset) {
                        let SeqReader::Cram(reader) = reader else {
                            unreachable!("CRAM name offsets");
                        };
                        let saved = reader
                            .reader
                            .seek(SeekFrom::Current(0))
                            .map_err(stream_io_err)?;
                        reader
                            .reader
                            .seek(SeekFrom::Start(offset))
                            .map_err(stream_io_err)?;
                        let batch = reader.read_batch(header).map_err(stream_io_err);
                        let restored = reader
                            .reader
                            .seek(SeekFrom::Start(saved))
                            .map_err(stream_io_err);
                        *cached_records = batch?.unwrap_or_default().into();
                        restored?;
                        *cached_offset = Some(offset);
                    }
                    cached_records
                        .get(ordinal as usize)
                        .cloned()
                        .map(Some)
                        .ok_or_else(|| PyOSError::new_err("CRAM name index record out of range"))
                } else {
                    let saved = reader.tell().map_err(stream_io_err)?;
                    reader.seek(offset as i64).map_err(stream_io_err)?;
                    let bam = reader.next_bam(header).map_err(stream_io_err);
                    let restored = reader.seek(saved).map_err(stream_io_err);
                    let bam = bam?;
                    restored?;
                    Ok(bam)
                }
            }
            IterSource::CramOffsets {
                reader,
                offsets,
                cached_offset,
                cached_records,
                header,
            } => {
                let Some((offset, ordinal)) = offsets.pop_front() else {
                    return Ok(None);
                };
                if *cached_offset != Some(offset) {
                    reader
                        .reader
                        .seek(SeekFrom::Start(offset))
                        .map_err(stream_io_err)?;
                    *cached_records = reader
                        .read_batch(header)
                        .map_err(stream_io_err)?
                        .unwrap_or_default()
                        .into();
                    *cached_offset = Some(offset);
                }
                cached_records
                    .get(ordinal as usize)
                    .cloned()
                    .map(Some)
                    .ok_or_else(|| PyOSError::new_err("CRAM name index record out of range"))
            }
            IterSource::Offsets {
                reader,
                offsets,
                header,
            } => loop {
                let Some(offset) = offsets.pop_front() else {
                    return Ok(None);
                };
                reader.seek(offset as i64).map_err(stream_io_err)?;
                let Some(bam) = reader.next_bam(header).map_err(stream_io_err)? else {
                    return Ok(None);
                };
                if let Some(filter) = flt
                    && !filter.matches_bam(&bam).map_err(stream_io_err)?
                {
                    continue;
                }
                return Ok(Some(bam));
            },
            IterSource::Buffered { items, .. } => loop {
                let Some(bam) = items.pop_front() else {
                    return Ok(None);
                };
                if let Some(f) = flt
                    && !f.matches_bam(&bam).map_err(io_err)?
                {
                    continue;
                }
                return Ok(Some(bam));
            },
            IterSource::BamQuery {
                query,
                buf,
                pending,
                header,
            } => loop {
                if let Some(bam) = pending.take() {
                    if let Some(f) = flt
                        && !f.matches_bam(&bam).map_err(stream_io_err)?
                    {
                        continue;
                    }
                    return Ok(Some(bam));
                }
                if !query.0.read_record(buf).map_err(stream_io_err)? {
                    return Ok(None);
                }
                validate_bam_ids(buf, header).map_err(stream_io_err)?;
                if let Some(f) = flt
                    && !f.matches_raw(buf).map_err(stream_io_err)?
                {
                    continue;
                }
                let mut bam = Bam::default();
                bam.load(std::mem::take(buf)).map_err(stream_io_err)?;
                return Ok(Some(bam));
            },
            IterSource::OwnedSeq {
                reader,
                header,
                remaining,
                filter_unmapped,
                filter_span,
            } => {
                if remaining == &Some(0) {
                    return Ok(None);
                }
                loop {
                    let Some(bam) = reader
                        .next_bam_filtered(header, flt)
                        .map_err(stream_io_err)?
                    else {
                        return Ok(None);
                    };
                    if *filter_unmapped && bam.tid() >= 0 {
                        continue;
                    }
                    if let Some((tid, beg, end)) = *filter_span {
                        if bam.tid() != tid {
                            continue;
                        }
                        let pos = bam.pos();
                        if pos < 0 || pos >= end || bam.endpos() <= beg {
                            continue;
                        }
                    }
                    if let Some(r) = remaining.as_mut() {
                        *r = r.saturating_sub(1);
                    }
                    return Ok(Some(bam));
                }
            }
            IterSource::SharedParent {
                state,
                header,
                remaining,
                skip_unplaced,
            } => {
                if remaining == &Some(0) {
                    return Ok(None);
                }
                let mut pguard =
                    lock_no_reenter_detached(state, &self.lock_owner_tid, "AlignmentFile")?;
                let Some(HandleState::Reader(reader)) = pguard.as_mut() else {
                    return Err(closed_err());
                };
                loop {
                    let next = reader
                        .next_bam_filtered(header, flt)
                        .map_err(stream_io_err)?;
                    let Some(bam) = next else {
                        return Ok(None);
                    };
                    if *skip_unplaced && bam.tid() < 0 {
                        continue;
                    }
                    if let Some(r) = remaining.as_mut() {
                        *r = r.saturating_sub(1);
                    }
                    return Ok(Some(bam));
                }
            }
        }
    }

    fn header_arc(&self) -> Option<Arc<Header>> {
        let guard = self.source.lock().unwrap_or_else(|e| e.into_inner());
        match &*guard {
            IterSource::SharedParent { header, .. }
            | IterSource::OwnedSeq { header, .. }
            | IterSource::BamQuery { header, .. }
            | IterSource::Buffered { header, .. }
            | IterSource::Streaming { header, .. }
            | IterSource::Offsets { header, .. }
            | IterSource::CramOffsets { header, .. }
            | IterSource::ParentOffsets { header, .. } => Some(Arc::clone(header)),
            IterSource::Empty => None,
        }
    }
}

#[pymethods]
impl PyAlignmentIterator {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(owner) = &self.owner {
            visit.call(owner)?;
        }
        if let Some(owner) = &self.py_file {
            visit.call(owner)?;
        }
        Ok(())
    }

    fn __clear__(&mut self) {
        *self.source.get_mut().unwrap_or_else(|e| e.into_inner()) = IterSource::Empty;
        self.parent_state = None;
        self.owner = None;
        self.py_file = None;
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<PyAlignedSegment>> {
        if self
            .owner
            .as_ref()
            .is_some_and(|owner| owner.borrow(py).is_closed())
        {
            return Err(closed_err());
        }
        let (next, header) =
            py.detach(|| -> PyResult<_> { Ok((self.next_bam_internal()?, self.header_arc())) })?;
        Ok(next.map(|bam| PyAlignedSegment::from_bam(bam, header)))
    }
}

// ---------------------------------------------------------------------------
// Region / filter helpers
// ---------------------------------------------------------------------------

enum ResolvedFetch {
    All,
    Unmapped,
    Span { tid: i32, beg: i64, end: i64 },
    Empty,
}

#[allow(clippy::too_many_arguments)]
fn resolve_fetch(
    header: &Header,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    tid: Option<i32>,
    reference: Option<&str>,
    end: Option<i64>,
) -> PyResult<ResolvedFetch> {
    let contig = contig.or(reference);
    let stop = stop.or(end);

    if let Some(reg_str) = region {
        if contig.is_some() || tid.is_some() || start.is_some() || stop.is_some() {
            return Err(PyValueError::new_err(
                "cannot specify region together with contig/tid/start/stop",
            ));
        }
        return match parse_region(reg_str, header) {
            Ok(Region::All) => Ok(ResolvedFetch::All),
            Ok(Region::Unmapped) => Ok(ResolvedFetch::Unmapped),
            Ok(Region::Ref { name, start, end }) => {
                let ref_tid = header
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
                    Ok(ResolvedFetch::Empty)
                } else {
                    Ok(ResolvedFetch::Span {
                        tid: ref_tid,
                        beg,
                        end: end0,
                    })
                }
            }
            Err(e) => Err(PyValueError::new_err(e.to_string())),
        };
    }

    let resolved_tid = if let Some(c) = contig {
        if c == "." {
            return Ok(ResolvedFetch::All);
        }
        if c == "*" {
            return Ok(ResolvedFetch::Unmapped);
        }
        match header
            .parsed()
            .reference_sequences()
            .get_index_of(c.as_bytes())
        {
            Some(i) => i as i32,
            None => {
                return Err(PyValueError::new_err(format!("invalid contig `{c}`")));
            }
        }
    } else if let Some(t) = tid {
        let n_refs = header.parsed().reference_sequences().len() as i32;
        if t < 0 || t >= n_refs {
            return Err(PyIndexError::new_err(format!(
                "reference_id {t} out of range 0<=tid<{n_refs}"
            )));
        }
        t
    } else {
        return Ok(ResolvedFetch::All);
    };

    let beg = start.unwrap_or(0);
    if beg < 0 {
        return Err(PyValueError::new_err("start cannot be negative"));
    }
    let end0 = match stop {
        Some(s) if s < 0 => return Err(PyValueError::new_err("stop cannot be negative")),
        Some(s) => s,
        None => i64::MAX,
    };
    if beg > end0 {
        return Err(PyValueError::new_err(format!(
            "invalid coordinates: start ({beg}) > stop ({end0})"
        )));
    }
    if beg == end0 {
        return Ok(ResolvedFetch::Empty);
    }
    Ok(ResolvedFetch::Span {
        tid: resolved_tid,
        beg,
        end: end0,
    })
}

enum ReadCallback {
    All,      // skip flag & 0x704
    NoFilter, // keep everything
    PyFn(Py<PyAny>),
}

fn parse_read_callback(cb: Option<&Bound<'_, PyAny>>) -> PyResult<ReadCallback> {
    let Some(cb) = cb else {
        return Ok(ReadCallback::All);
    };
    if cb.is_none() {
        return Ok(ReadCallback::All);
    }
    if let Ok(s) = cb.extract::<String>() {
        return match s.as_str() {
            "all" => Ok(ReadCallback::All),
            "nofilter" => Ok(ReadCallback::NoFilter),
            other => Err(PyValueError::new_err(format!(
                "invalid read_callback {other:?}: expected 'all', 'nofilter', or a callable"
            ))),
        };
    }
    if cb.is_callable() {
        return Ok(ReadCallback::PyFn(cb.clone().unbind()));
    }
    Err(PyTypeError::new_err(
        "read_callback must be 'all', 'nofilter', or a callable",
    ))
}

fn callback_accepts(
    py: Python<'_>,
    cb: &ReadCallback,
    bam: &Bam,
    header: &Arc<Header>,
) -> PyResult<bool> {
    match cb {
        ReadCallback::All => Ok((bam.flag() & PYSAM_ALL_FILTER_MASK) == 0),
        ReadCallback::NoFilter => Ok(true),
        ReadCallback::PyFn(func) => {
            let seg = PyAlignedSegment::from_bam(bam.clone(), Some(Arc::clone(header)));
            let res = func.bind(py).call1((seg,))?;
            res.is_truthy()
        }
    }
}

// ---------------------------------------------------------------------------
// `AlignmentFile`
// ---------------------------------------------------------------------------

// Weakref callbacks run before cyclic GC clears any Python instance dict.
// This token makes writer finalization independent of wrapper/owner clear order.
#[pyclass(weakref)]
struct AlignmentWriterFinalizer {
    owner: Option<Py<PyStreamOwner>>,
}

#[pymethods]
impl AlignmentWriterFinalizer {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(owner) = &self.owner {
            visit.call(owner)?;
        }
        Ok(())
    }

    fn __clear__(&mut self) {
        self.owner = None;
    }
}

#[pyclass(subclass, name = "AlignmentFile", module = "pysamx", extends = PyHTSFile)]
pub struct PyAlignmentFile {
    filename: Option<String>,
    backing_path: Option<String>,
    mode: String,
    is_write: bool,
    format: StreamFormat,
    header: Arc<Header>,
    index_path: Option<String>,
    reference_filename: Option<String>,
    threads: usize,
    bytes_buf: Option<SharedBuffer>,
    seekable: bool,
    remote_cache: Mutex<Option<SharedBuffer>>,
    py_file: Option<Py<PyStreamOwner>>,
    state: Arc<Mutex<Option<HandleState>>>,
    closed: Arc<AtomicBool>,
    lock_owner_tid: Arc<AtomicU64>,
    writer_reg_id: AtomicU64,
    writer_finalizer: Option<Py<AlignmentWriterFinalizer>>,
}

impl PyAlignmentFile {
    fn check_reentrant(&self) -> PyResult<()> {
        if self.lock_owner_tid.load(Ordering::Acquire) == crate::shared::current_thread_id() {
            return Err(pyo3::exceptions::PyRuntimeError::new_err(
                "reentrant call inside AlignmentFile",
            ));
        }
        Ok(())
    }

    fn register_writer(&mut self, py: Python<'_>) -> PyResult<()> {
        let flusher = || {
            let state = Arc::downgrade(&self.state);
            let closed = Arc::clone(&self.closed);
            let tid = Arc::clone(&self.lock_owner_tid);
            Box::new(move |py: Python<'_>| {
                if let Some(state) = state.upgrade() {
                    let _ = finish_handle(py, &state, &closed, &tid);
                }
            }) as Box<dyn FnOnce(Python<'_>) + Send>
        };
        if let Some(owner) = &self.py_file {
            owner.bind(py).borrow().set_on_clear(flusher());
        }
        self.writer_reg_id
            .store(register_open_writer(flusher()), Ordering::Release);
        if let Some(owner) = &self.py_file {
            let token = Py::new(
                py,
                AlignmentWriterFinalizer {
                    owner: Some(owner.clone_ref(py)),
                },
            )?;
            let callback = flusher();
            let callback = Mutex::new(Some(callback));
            let callback = PyCFunction::new_closure(
                py,
                None,
                None,
                move |args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>| {
                    if let Some(callback) =
                        callback.lock().unwrap_or_else(|e| e.into_inner()).take()
                    {
                        callback(args.py());
                    }
                    Ok::<_, PyErr>(())
                },
            )?;
            py.import("weakref")?
                .call_method1("finalize", (token.bind(py), callback))?;
            self.writer_finalizer = Some(token);
        }
        Ok(())
    }

    /// Internal helper used by `pileup.rs` to wire `AlignmentFile.pileup()` cleanly.
    #[allow(clippy::type_complexity)]
    pub(crate) fn pileup_source(
        &self,
    ) -> PyResult<(
        Option<String>,
        Option<String>,
        Option<String>,
        Arc<Header>,
        usize,
    )> {
        if self.is_closed() {
            return Err(closed_err());
        }
        Ok((
            self.backing_path.clone(),
            self.index_path.clone(),
            self.reference_filename.clone(),
            Arc::clone(&self.header),
            self.threads,
        ))
    }

    pub(crate) fn header_arc(&self) -> Arc<Header> {
        Arc::clone(&self.header)
    }

    pub(crate) fn is_closed(&self) -> bool {
        self.closed.load(Ordering::Acquire)
    }

    fn indexable_path(&self) -> Option<&str> {
        self.backing_path.as_deref()
    }

    fn is_remote(&self) -> bool {
        self.backing_path.as_deref().is_some_and(is_remote_url)
    }

    fn effective_index_path(&self) -> Option<PathBuf> {
        if self.is_remote() {
            let path = self.indexable_path()?;
            if path.starts_with("htsget://") {
                return None;
            }
            if let Some(p) = &self.index_path {
                return Some(PathBuf::from(p));
            }
            return match self.format {
                StreamFormat::Bam | StreamFormat::SamGz | StreamFormat::Cram => {
                    let opts = ReaderOptions {
                        reference: self.reference_filename.as_ref().map(PathBuf::from),
                        threads: 0,
                        ..Default::default()
                    };
                    catch_index(|| {
                        IndexedReader::open_with_header(path, None, &opts, Some(&self.header))
                    })
                    .ok()
                    .map(|_| PathBuf::from(path))
                }
                _ => None,
            };
        }
        if let Some(p) = &self.index_path {
            let pb = PathBuf::from(p);
            return pb.exists().then_some(pb);
        }
        let path = self.indexable_path()?;
        match self.format {
            StreamFormat::Bam | StreamFormat::SamGz => find_index(path, ".bai"),
            StreamFormat::Cram => find_index(path, ".crai"),
            _ => None,
        }
    }

    #[allow(clippy::type_complexity)]
    fn load_bam_stats(&self) -> PyResult<(Vec<(String, u64, u64)>, u64)> {
        let ref_names: Vec<String> = self
            .header
            .parsed()
            .reference_sequences()
            .keys()
            .map(|k| String::from_utf8_lossy(k).into_owned())
            .collect();
        match self.format {
            StreamFormat::Bam | StreamFormat::SamGz => {
                let path = self.indexable_path().ok_or_else(|| {
                    PyValueError::new_err("index statistics require a file with an index")
                })?;
                let idx = catch_index(|| load_bam_index(path, self.index_path.as_deref()))
                    .map_err(|e| {
                        if e.kind() == io::ErrorKind::InvalidData {
                            io_err(e)
                        } else {
                            PyValueError::new_err("no index available")
                        }
                    })?;
                let mut rows = Vec::with_capacity(ref_names.len());
                let idx_refs: Vec<_> = idx.reference_sequences().collect();
                for (i, name) in ref_names.iter().enumerate() {
                    let (m, u) = idx_refs
                        .get(i)
                        .and_then(|r| r.metadata())
                        .map(|md| (md.mapped_record_count(), md.unmapped_record_count()))
                        .unwrap_or((0, 0));
                    rows.push((name.clone(), m, u));
                }
                let nocoord = idx.unplaced_unmapped_record_count().unwrap_or(0);
                Ok((rows, nocoord))
            }
            StreamFormat::Cram => {
                if self.effective_index_path().is_none() {
                    return Err(PyValueError::new_err("no index available"));
                }
                let rows = ref_names.into_iter().map(|n| (n, 0u64, 0u64)).collect();
                Ok((rows, 0))
            }
            _ => Err(PyAttributeError::new_err(
                "AlignmentFile.mapped only available in bam files",
            )),
        }
    }

    fn get_or_download_http_buffer(&self, url: &str) -> PyResult<SharedBuffer> {
        let mut cache = self.remote_cache.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(ref data) = *cache {
            return Ok(data.clone());
        }
        let data = samx_core::io::read_bytes(url, MAX_REMOTE_BAM_BYTES).map_err(io_err)?;
        let buf = SharedBuffer::from_vec(data);
        *cache = Some(buf.clone());
        Ok(buf)
    }

    fn build_http_fallback_iterator(
        &self,
        url: &str,
        resolved: ResolvedFetch,
    ) -> PyResult<PyAlignmentIterator> {
        let buf = self.get_or_download_http_buffer(url)?;
        let (reader, _, _) = open_seq_reader(
            SeekableInput::Custom(Box::new(buf.shared_cursor(0))),
            Some(self.format),
            self.reference_filename.as_deref(),
            url,
            extra_threads(self.threads),
        )
        .map_err(stream_io_err)?;
        let (filter_unmapped, filter_span) = match resolved {
            ResolvedFetch::All => (false, None),
            ResolvedFetch::Unmapped => (true, None),
            ResolvedFetch::Span { tid, beg, end } => (false, Some((tid, beg, end))),
            ResolvedFetch::Empty => unreachable!(),
        };
        Ok(PyAlignmentIterator::from_source(
            IterSource::OwnedSeq {
                reader,
                header: Arc::clone(&self.header),
                remaining: None,
                filter_unmapped,
                filter_span,
            },
            None,
        ))
    }

    fn build_fetch_iterator(
        &self,
        resolved: ResolvedFetch,
        until_eof: bool,
        multiple_iterators: bool,
    ) -> PyResult<PyAlignmentIterator> {
        self.check_reentrant()?;
        let mut iter = self.build_fetch_iterator_impl(resolved, until_eof, multiple_iterators)?;
        iter.lock_owner_tid = Arc::clone(&self.lock_owner_tid);
        Ok(iter)
    }

    fn build_fetch_iterator_impl(
        &self,
        resolved: ResolvedFetch,
        until_eof: bool,
        multiple_iterators: bool,
    ) -> PyResult<PyAlignmentIterator> {
        if self.is_closed() {
            return Err(closed_err());
        }
        if self.is_write {
            return Err(PyValueError::new_err("file is not open for reading"));
        }
        if matches!(resolved, ResolvedFetch::Empty) {
            return Ok(PyAlignmentIterator::from_source(IterSource::Empty, None));
        }

        let parent_guard = (!multiple_iterators).then(|| Arc::clone(&self.state));
        let extra_t = extra_threads(self.threads);

        if until_eof {
            if multiple_iterators {
                let _snapshot_guard = self
                    .py_file
                    .as_ref()
                    .map(|_| {
                        lock_no_reenter_detached(&self.state, &self.lock_owner_tid, "AlignmentFile")
                    })
                    .transpose()?;
                let input = open_input_from_source(
                    self.indexable_path(),
                    self.bytes_buf.as_ref(),
                    self.py_file.as_ref(),
                )
                .map_err(io_err)?;
                let name_hint = self.indexable_path().unwrap_or("-");
                let (reader, _, _) = open_seq_reader(
                    input,
                    Some(self.format),
                    self.reference_filename.as_deref(),
                    name_hint,
                    extra_t,
                )
                .map_err(io_err)?;
                let (filter_unmapped, filter_span) = match resolved {
                    ResolvedFetch::All => (false, None),
                    ResolvedFetch::Unmapped => (true, None),
                    ResolvedFetch::Span { tid, beg, end } => (false, Some((tid, beg, end))),
                    ResolvedFetch::Empty => unreachable!(),
                };
                return Ok(PyAlignmentIterator::from_source(
                    IterSource::OwnedSeq {
                        reader,
                        header: Arc::clone(&self.header),
                        remaining: None,
                        filter_unmapped,
                        filter_span,
                    },
                    None,
                ));
            }
            if !matches!(resolved, ResolvedFetch::All) {
                return Err(PyValueError::new_err(
                    "fetching a region with until_eof=True requires multiple_iterators=True or no contig filter",
                ));
            }
            return Ok(PyAlignmentIterator::from_source(
                IterSource::SharedParent {
                    state: Arc::clone(&self.state),
                    header: Arc::clone(&self.header),
                    remaining: None,
                    skip_unplaced: false,
                },
                parent_guard,
            )
            .with_owner(self.py_file.as_ref()));
        }

        // If `All` and no index is requested, stream sequentially.
        if matches!(resolved, ResolvedFetch::All) {
            if multiple_iterators {
                let _snapshot_guard = self
                    .py_file
                    .as_ref()
                    .map(|_| {
                        lock_no_reenter_detached(&self.state, &self.lock_owner_tid, "AlignmentFile")
                    })
                    .transpose()?;
                let input = open_input_from_source(
                    self.indexable_path(),
                    self.bytes_buf.as_ref(),
                    self.py_file.as_ref(),
                )
                .map_err(io_err)?;
                let name_hint = self.indexable_path().unwrap_or("-");
                let (reader, _, _) = open_seq_reader(
                    input,
                    Some(self.format),
                    self.reference_filename.as_deref(),
                    name_hint,
                    extra_t,
                )
                .map_err(io_err)?;
                return Ok(PyAlignmentIterator::from_source(
                    IterSource::OwnedSeq {
                        reader,
                        header: Arc::clone(&self.header),
                        remaining: None,
                        filter_unmapped: false,
                        filter_span: None,
                    },
                    None,
                ));
            }
            // If file has no index, `pysam` raises ValueError on `fetch()` without `until_eof=True`.
            let has_idx = self.effective_index_path().is_some();
            if !has_idx && self.format != StreamFormat::Sam {
                return Err(PyValueError::new_err(
                    "fetch called on bamfile without index",
                ));
            }
            // On local indexed BAM/CRAM files, `fetch()` without contig seeks to `HTS_IDX_START`
            // (resetting to start of data) and skips unplaced unmapped reads (`tid < 0`).
            // Do not call `reset()` on remote streams: non-Range HTTP streams cannot rewind.
            let skip_unplaced = has_idx && self.format != StreamFormat::Sam;
            if skip_unplaced && !self.is_remote() {
                let mut guard =
                    lock_no_reenter_detached(&self.state, &self.lock_owner_tid, "AlignmentFile")?;
                if let Some(HandleState::Reader(reader)) = guard.as_mut() {
                    let _ = reader.reset();
                }
            }
            return Ok(PyAlignmentIterator::from_source(
                IterSource::SharedParent {
                    state: Arc::clone(&self.state),
                    header: Arc::clone(&self.header),
                    remaining: None,
                    skip_unplaced,
                },
                parent_guard,
            )
            .with_owner(self.py_file.as_ref()));
        }

        // Indexed region / unmapped fetch requires a filesystem/URL path + index.
        let Some(path) = self.indexable_path() else {
            return Err(PyValueError::new_err(
                "random access fetch is only supported on indexed files",
            ));
        };
        let is_remote = is_remote_url(path);
        let is_http = path.starts_with("http://") || path.starts_with("https://");
        if !is_remote && self.effective_index_path().is_none() {
            return Err(PyValueError::new_err(
                "fetch called on bamfile without index",
            ));
        }

        match (self.format, resolved) {
            (StreamFormat::Bam, ResolvedFetch::Span { tid, beg, end })
                if !path.starts_with("htsget://") =>
            {
                let index = match catch_index(|| load_bam_index(path, self.index_path.as_deref())) {
                    Ok(idx) => idx,
                    Err(e) if is_http && is_non_seekable_remote_err(&e) => {
                        return self.build_http_fallback_iterator(
                            path,
                            ResolvedFetch::Span { tid, beg, end },
                        );
                    }
                    Err(e) => {
                        return Err(if is_remote && e.kind() == io::ErrorKind::NotFound {
                            PyValueError::new_err("fetch called on bamfile without index")
                        } else {
                            io_err(e)
                        });
                    }
                };
                let chunks = catch_index(|| {
                    query_chunks(index.as_ref(), tid as usize, beg as u64, end as u64)
                })
                .map_err(io_err)?;
                let mut query = match RawBamQuery::new(path, extra_t, chunks, tid, beg, end) {
                    Ok(q) => q,
                    Err(e) if is_http && is_non_seekable_remote_err(&e) => {
                        return self.build_http_fallback_iterator(
                            path,
                            ResolvedFetch::Span { tid, beg, end },
                        );
                    }
                    Err(e) => return Err(io_err(e)),
                };
                // For HTTP(S) URLs, `RemoteReader` defers the seek error until the first record
                // read when the server ignores `Range` headers; probe one record so we can fall
                // back seamlessly to buffered reads without losing the first record.
                let mut buf = Vec::new();
                let pending = if is_http {
                    match query.read_record(&mut buf) {
                        Ok(true) => {
                            let mut bam = Bam::default();
                            validate_bam_ids(&buf, &self.header).map_err(stream_io_err)?;
                            bam.load(std::mem::take(&mut buf)).map_err(stream_io_err)?;
                            Some(bam)
                        }
                        Ok(false) => {
                            return Ok(PyAlignmentIterator::from_source(
                                IterSource::Empty,
                                parent_guard,
                            ));
                        }
                        Err(e) if is_non_seekable_remote_err(&e) => {
                            return self.build_http_fallback_iterator(
                                path,
                                ResolvedFetch::Span { tid, beg, end },
                            );
                        }
                        Err(e) => return Err(stream_io_err(e)),
                    }
                } else {
                    None
                };
                Ok(PyAlignmentIterator::from_source(
                    IterSource::BamQuery {
                        query: SendRawBamQuery(query),
                        buf,
                        pending,
                        header: Arc::clone(&self.header),
                    },
                    parent_guard,
                ))
            }
            (_, target) => {
                // BAM '*' can stream with a predicate; never retain all unplaced reads.
                if self.format == StreamFormat::Bam && matches!(target, ResolvedFetch::Unmapped) {
                    let input = open_input_from_source(Some(path), None, None).map_err(io_err)?;
                    let (reader, _, _) = open_seq_reader(
                        input,
                        Some(self.format),
                        self.reference_filename.as_deref(),
                        path,
                        extra_t,
                    )
                    .map_err(stream_io_err)?;
                    return Ok(PyAlignmentIterator::from_source(
                        IterSource::OwnedSeq {
                            reader,
                            header: Arc::clone(&self.header),
                            remaining: None,
                            filter_unmapped: true,
                            filter_span: None,
                        },
                        parent_guard,
                    ));
                }
                let opts = ReaderOptions {
                    reference: self.reference_filename.as_ref().map(PathBuf::from),
                    threads: extra_t,
                    ..Default::default()
                };
                let reader = match catch_index(|| {
                    IndexedReader::open_with_header(
                        path,
                        self.index_path.as_deref(),
                        &opts,
                        Some(&self.header),
                    )
                }) {
                    Ok(reader) => reader,
                    Err(e) if is_http && is_non_seekable_remote_err(&e) => {
                        return self.build_http_fallback_iterator(path, target);
                    }
                    Err(e) => {
                        return Err(if is_remote && e.kind() == io::ErrorKind::NotFound {
                            PyValueError::new_err("fetch called on bamfile without index")
                        } else {
                            io_err(e)
                        });
                    }
                };
                let region = match target {
                    ResolvedFetch::All => Region::All,
                    ResolvedFetch::Unmapped => Region::Unmapped,
                    ResolvedFetch::Span { tid, beg, end } => {
                        let name = self
                            .header
                            .parsed()
                            .reference_sequences()
                            .get_index(tid as usize)
                            .map(|(n, _)| n.to_vec())
                            .ok_or_else(|| PyValueError::new_err("invalid reference id"))?;
                        Region::Ref {
                            name,
                            start: beg as u64 + 1,
                            end: if end == i64::MAX {
                                None
                            } else {
                                Some(end as u64)
                            },
                        }
                    }
                    ResolvedFetch::Empty => unreachable!(),
                };
                let header = Arc::clone(&self.header);
                let (sender, receiver) = std::sync::mpsc::sync_channel(16);
                // IndexedReader can include !Send decompressor pointers. Construct it on the
                // producer, after the synchronous open above has validated the source/index.
                drop(reader);
                let path = path.to_owned();
                let index = self.index_path.clone();
                let format = self.format;
                let worker_header = Arc::clone(&header);
                std::thread::Builder::new()
                    .name("pysamx-query".into())
                    .spawn(move || {
                        let result = catch_index(|| -> io::Result<()> {
                            let mut reader = IndexedReader::open_with_header(
                                &path,
                                index.as_deref(),
                                &opts,
                                Some(&worker_header),
                            )?;
                            if format == StreamFormat::SamGz {
                                reader.query(&worker_header, &region, |rec| {
                                    let bam = record_buf_to_bam(&worker_header, rec)?;
                                    Ok(sender.send(Ok(bam)).is_ok())
                                })?;
                            } else {
                                let used_raw =
                                    reader.query_raw(&worker_header, &region, |raw| {
                                        validate_bam_ids(raw, &worker_header)?;
                                        let mut bam = Bam::default();
                                        bam.load(raw.to_vec())?;
                                        Ok(sender.send(Ok(bam)).is_ok())
                                    })?;
                                if !used_raw {
                                    reader.query(&worker_header, &region, |rec| {
                                        let bam = record_buf_to_bam(&worker_header, rec)?;
                                        Ok(sender.send(Ok(bam)).is_ok())
                                    })?;
                                }
                            }
                            Ok(())
                        });
                        if let Err(error) = result {
                            let _ = sender.send(Err(error));
                        }
                    })
                    .map_err(io_err)?;
                Ok(PyAlignmentIterator::from_source(
                    IterSource::Streaming { receiver, header },
                    parent_guard,
                ))
            }
        }
    }
}

fn finish_handle(
    py: Python<'_>,
    state: &Mutex<Option<HandleState>>,
    closed: &AtomicBool,
    tid: &AtomicU64,
) -> PyResult<()> {
    py.detach(|| {
        let mut guard = lock_no_reenter_detached(state, tid, "AlignmentFile")?;
        closed.store(true, Ordering::Release);
        if let Some(HandleState::Writer(ws)) = guard.take() {
            let result = ws.writer.finish().map_err(io_err);
            let flush_result = if let Some(writer) = ws.py_writer {
                writer
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .flush()
                    .map_err(io_err)
            } else {
                Ok(())
            };
            result?;
            flush_result?;
        }
        Ok(())
    })
}

impl Drop for PyAlignmentFile {
    fn drop(&mut self) {
        unregister_open_writer(self.writer_reg_id.swap(0, Ordering::AcqRel));
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _ = Python::try_attach(|py| {
                finish_handle(py, &self.state, &self.closed, &self.lock_owner_tid)
            });
        }));
    }
}

fn extract_opt_path(obj: Option<&Bound<'_, PyAny>>) -> PyResult<Option<String>> {
    let Some(obj) = obj else {
        return Ok(None);
    };
    if obj.is_none() {
        return Ok(None);
    }
    if let Ok(s) = obj.extract::<String>() {
        return Ok(Some(s));
    }
    if let Ok(b) = obj.extract::<Vec<u8>>() {
        return Ok(Some(String::from_utf8_lossy(&b).into_owned()));
    }
    if let Ok(p) = obj.call_method0("__fspath__") {
        if let Ok(s) = p.extract::<String>() {
            return Ok(Some(s));
        }
        if let Ok(b) = p.extract::<Vec<u8>>() {
            return Ok(Some(String::from_utf8_lossy(&b).into_owned()));
        }
    }
    Err(PyTypeError::new_err(
        "expected str, bytes, os.PathLike, or None",
    ))
}

#[pymethods]
impl PyAlignmentFile {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(token) = &self.writer_finalizer {
            visit.call(token)?;
        }
        if let Some(owner) = &self.py_file {
            visit.call(owner)?;
        }
        Ok(())
    }

    fn __clear__(&mut self, py: Python<'_>) {
        let _ = self.close(py);
        self.py_file = None;
        self.writer_finalizer = None;
    }

    #[new]
    #[pyo3(signature = (
        filepath_or_object = None,
        mode = "r",
        template = None,
        reference_names = None,
        reference_lengths = None,
        reference_filename = None,
        text = None,
        header = None,
        add_sq_text = true,
        add_sam_header = true,
        check_header = true,
        check_sq = true,
        index_filename = None,
        filepath_index = None,
        require_index = false,
        referencenames = None,
        referencelengths = None,
        threads = None,
        duplicate_filehandle = true,
        ignore_truncation = false,
        compression_level = None,
        filename = None,
        format_options = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        filepath_or_object: Option<&Bound<'_, PyAny>>,
        mode: &str,
        template: Option<PyRef<'_, PyAlignmentFile>>,
        reference_names: Option<&Bound<'_, PyAny>>,
        reference_lengths: Option<&Bound<'_, PyAny>>,
        reference_filename: Option<&Bound<'_, PyAny>>,
        text: Option<&Bound<'_, PyAny>>,
        header: Option<&Bound<'_, PyAny>>,
        add_sq_text: bool,
        add_sam_header: bool,
        check_header: bool,
        check_sq: bool,
        index_filename: Option<&Bound<'_, PyAny>>,
        filepath_index: Option<&Bound<'_, PyAny>>,
        require_index: bool,
        referencenames: Option<&Bound<'_, PyAny>>,
        referencelengths: Option<&Bound<'_, PyAny>>,
        threads: Option<usize>,
        duplicate_filehandle: bool,
        ignore_truncation: bool,
        compression_level: Option<i32>,
        filename: Option<&Bound<'_, PyAny>>,
        format_options: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyClassInitializer<Self>> {
        let _ = duplicate_filehandle;
        if let Some(opts) = format_options.filter(|o| !o.is_none()) {
            for item in opts.try_iter()? {
                let item = item?;
                if !item.is_instance_of::<pyo3::types::PyString>()
                    && !item.is_instance_of::<PyBytes>()
                {
                    return Err(PyTypeError::new_err(
                        "format_options items must be str or bytes",
                    ));
                }
            }
        }
        let reference_names = reference_names
            .filter(|o| !o.is_none())
            .or_else(|| referencenames.filter(|o| !o.is_none()));
        let reference_lengths = reference_lengths
            .filter(|o| !o.is_none())
            .or_else(|| referencelengths.filter(|o| !o.is_none()));
        let target_obj = filepath_or_object
            .filter(|o| !o.is_none())
            .or_else(|| filename.filter(|o| !o.is_none()))
            .ok_or_else(|| {
                PyTypeError::new_err("AlignmentFile requires a filepath_or_object or filename")
            })?;
        let reference_filename = extract_opt_path(reference_filename)?;
        let index_filename = extract_opt_path(index_filename)?;
        let filepath_index = extract_opt_path(filepath_index)?;
        let parsed_mode = parse_mode(mode, compression_level)?;
        let user_threads = default_threads(threads);
        let extra_t = extra_threads(user_threads);
        let target = extract_target(py, target_obj, parsed_mode.is_write)?;
        let explicit_idx = index_filename.or(filepath_index);

        if parsed_mode.is_write {
            let hdr = build_write_header(
                py,
                template.as_deref(),
                header,
                text,
                reference_names,
                reference_lengths,
                add_sq_text,
            )?;
            let out_fmt = parsed_mode.explicit_format.unwrap_or(StreamFormat::Sam);
            let mut py_file = None;
            #[allow(clippy::type_complexity)]
            let (filename, sink, py_writer, writer_extra_t): (
                Option<String>,
                Box<dyn Write + Send>,
                Option<Arc<Mutex<PyFileWriter>>>,
                usize,
            ) = match target {
                Target::Path(raw_path) => {
                    let (p, _) = split_idx_suffix(&raw_path);
                    let out = samx_core::io::open_output(&p).map_err(io_err)?;
                    (Some(p), out, None, extra_t)
                }
                #[cfg(unix)]
                Target::Fd(file, _) => (None, Box::new(file), None, extra_t),
                Target::FileLike(obj, _) => {
                    let obj = Arc::new(obj);
                    let (sw, pyw) = SharedPyWriter::new(Arc::downgrade(&obj));
                    py_file = Some(Py::new(py, PyStreamOwner::new(obj))?);
                    // Avoid spawning BGZF compression worker threads over a Python stream so
                    // there is zero risk of deadlock under GIL Python.
                    (None, Box::new(sw), Some(pyw), 0)
                }
                Target::BytesIO(_) => unreachable!("write target uses Target::FileLike"),
            };

            let mut writer = match out_fmt {
                StreamFormat::Bam => AlignmentWriter::new(
                    sink,
                    WriterOptions {
                        format: OutFormat::Bam,
                        level: parsed_mode.level,
                        threads: writer_extra_t,
                        bgzf: true,
                    },
                )
                .map_err(io_err)?,
                StreamFormat::Cram => {
                    let mut opts = CramOptions::new(parsed_mode.level.map(i32::from));
                    if let Some(ref rf) = reference_filename {
                        opts.set_reference(rf);
                    }
                    let fname = filename.as_deref().unwrap_or("-");
                    let crai = explicit_idx.as_ref().map(PathBuf::from);
                    AlignmentWriter::cram(sink, fname, opts, writer_extra_t, crai)
                }
                _ => AlignmentWriter::new(
                    sink,
                    WriterOptions {
                        format: OutFormat::Sam,
                        level: parsed_mode.level,
                        threads: writer_extra_t,
                        bgzf: false,
                    },
                )
                .map_err(io_err)?,
            };

            if out_fmt != StreamFormat::Sam || add_sam_header {
                writer.write_header(&hdr).map_err(io_err)?;
            }

            let mut af = Self {
                backing_path: filename.clone(),
                filename,
                mode: mode.to_string(),
                is_write: true,
                format: out_fmt,
                header: hdr,
                index_path: explicit_idx,
                reference_filename,
                threads: user_threads,
                bytes_buf: None,
                seekable: false,
                remote_cache: Mutex::new(None),
                py_file,
                closed: Arc::new(AtomicBool::new(false)),
                lock_owner_tid: Arc::new(AtomicU64::new(0)),
                writer_reg_id: AtomicU64::new(0),
                writer_finalizer: None,
                state: Arc::new(Mutex::new(Some(HandleState::Writer(WriterState {
                    writer,
                    py_writer,
                })))),
            };
            af.register_writer(py)?;
            return Ok(PyClassInitializer::from(PyHTSFile::base()).add_subclass(af));
        }

        // Read mode
        #[allow(clippy::type_complexity)]
        let (filename, backing_path, idx_path, mut input, bytes_buf, py_file): (
            Option<String>,
            Option<String>,
            Option<String>,
            SeekableInput,
            Option<SharedBuffer>,
            Option<Py<PyStreamOwner>>,
        ) = match target {
            Target::Path(raw_path) => {
                let (raw_p, suffix_idx) = split_idx_suffix(&raw_path);
                let p = resolve_remote_url(&raw_p);
                let idx = explicit_idx.or(suffix_idx).map(|i| resolve_remote_url(&i));
                let s = py
                    .detach(|| samx_core::io::open_stream(&p))
                    .map_err(|e| remote_io_err(&raw_p, e))?;
                (
                    Some(p.clone()),
                    Some(p),
                    idx,
                    SeekableInput::Stream(s),
                    None,
                    None,
                )
            }
            #[cfg(unix)]
            Target::Fd(file, fileobj_path) => (
                None,
                fileobj_path,
                explicit_idx,
                SeekableInput::File(file),
                None,
                None,
            ),
            Target::BytesIO(buf) => {
                let cur = buf.shared_cursor(buf.position());
                (
                    None,
                    None,
                    explicit_idx,
                    SeekableInput::Custom(Box::new(cur)),
                    Some(buf),
                    None,
                )
            }
            Target::FileLike(obj, fileobj_path) => {
                let obj = Arc::new(obj);
                let r = PyFileReader {
                    obj: Arc::downgrade(&obj),
                    pending: VecDeque::new(),
                };
                let owner = Py::new(py, PyStreamOwner::new(obj))?;
                (
                    None,
                    fileobj_path,
                    explicit_idx,
                    SeekableInput::Custom(Box::new(r)),
                    None,
                    Some(owner),
                )
            }
        };

        let seekable = input.stream_position().is_ok();
        let name_hint = backing_path.as_deref().unwrap_or("-");
        let ref_clone = reference_filename.clone();
        let (seq_reader, mut hdr, fmt) = py
            .detach(|| {
                open_seq_reader(
                    input,
                    parsed_mode.explicit_format,
                    ref_clone.as_deref(),
                    name_hint,
                    extra_t,
                )
            })
            .map_err(|e| remote_io_err(name_hint, e))?;

        let has_user_refs = reference_names.is_some() && reference_lengths.is_some();
        if matches!(fmt, StreamFormat::Sam | StreamFormat::SamGz) && has_user_refs {
            hdr = (*build_write_header(
                py,
                None,
                None,
                text,
                reference_names,
                reference_lengths,
                add_sq_text,
            )?)
            .clone();
        } else if matches!(fmt, StreamFormat::Sam | StreamFormat::SamGz)
            && check_header
            && hdr.text().is_empty()
        {
            return Err(PyValueError::new_err(format!(
                "file does not have a valid header (mode='{mode}'), please provide reference_names and reference_lengths"
            )));
        }

        if check_sq && hdr.parsed().reference_sequences().is_empty() {
            return Err(PyValueError::new_err(format!(
                "file has no sequences defined (mode='{mode}') - is it SAM/BAM format? Consider opening with check_sq=False"
            )));
        }

        if !ignore_truncation
            && fmt == StreamFormat::Bam
            && let Some(ref p) = filename
            && !samx_core::remote::is_url(p)
            && p != "-"
            && Path::new(p).is_file()
            && let Ok(has_eof) = py.detach(|| has_bgzf_eof_block(p))
            && !has_eof
        {
            return Err(PyOSError::new_err(format!(
                "truncated file '{p}': missing BGZF EOF block"
            )));
        }

        let af = Self {
            filename,
            backing_path,
            mode: mode.to_string(),
            is_write: false,
            format: fmt,
            header: Arc::new(hdr),
            index_path: idx_path,
            reference_filename,
            threads: user_threads,
            bytes_buf,
            seekable,
            remote_cache: Mutex::new(None),
            py_file,
            closed: Arc::new(AtomicBool::new(false)),
            lock_owner_tid: Arc::new(AtomicU64::new(0)),
            writer_reg_id: AtomicU64::new(0),
            writer_finalizer: None,
            state: Arc::new(Mutex::new(Some(HandleState::Reader(seq_reader)))),
        };

        if require_index && py.detach(|| af.effective_index_path().is_none()) {
            return Err(PyFileNotFoundError::new_err(
                "index file not found and require_index=True",
            ));
        }
        Ok(PyClassInitializer::from(PyHTSFile::base()).add_subclass(af))
    }

    // --- Properties ---

    #[getter]
    fn filename<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.filename
            .as_ref()
            .map(|s| PyBytes::new(py, s.as_bytes()))
    }

    #[getter]
    fn mode<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.mode.as_bytes())
    }

    #[getter]
    fn header(&self) -> Option<PyAlignmentHeader> {
        if self.is_closed() {
            None
        } else {
            Some(PyAlignmentHeader::from_arc(Arc::clone(&self.header)))
        }
    }

    #[getter]
    fn text(&self) -> String {
        String::from_utf8_lossy(self.header.text()).into_owned()
    }

    #[getter(is_remote)]
    fn is_remote_prop(&self) -> bool {
        self.is_remote()
    }

    #[getter]
    fn references<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        if self.is_closed() {
            return Err(closed_err());
        }
        let names: Vec<String> = self
            .header
            .parsed()
            .reference_sequences()
            .keys()
            .map(|k| String::from_utf8_lossy(k).into_owned())
            .collect();
        PyTuple::new(py, names)
    }

    #[getter]
    fn lengths<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        if self.is_closed() {
            return Err(closed_err());
        }
        let lens: Vec<usize> = self
            .header
            .parsed()
            .reference_sequences()
            .values()
            .map(|m| usize::from(m.length()))
            .collect();
        PyTuple::new(py, lens)
    }

    #[getter]
    fn nreferences(&self) -> PyResult<usize> {
        if self.is_closed() {
            return Err(closed_err());
        }
        Ok(self.header.parsed().reference_sequences().len())
    }

    #[getter]
    fn is_open(&self) -> PyCallableBool {
        PyCallableBool::new(!self.is_closed())
    }

    #[getter]
    fn closed(&self) -> bool {
        self.is_closed()
    }

    #[getter]
    fn is_bam(&self) -> bool {
        !self.is_closed() && self.format == StreamFormat::Bam
    }

    #[getter]
    fn is_cram(&self) -> bool {
        !self.is_closed() && self.format == StreamFormat::Cram
    }

    #[getter]
    fn is_sam(&self) -> bool {
        !self.is_closed() && matches!(self.format, StreamFormat::Sam | StreamFormat::SamGz)
    }

    #[getter]
    fn is_read(&self) -> bool {
        !self.is_write
    }

    #[getter]
    fn is_write(&self) -> bool {
        self.is_write
    }

    #[getter]
    fn mapped(&self, py: Python<'_>) -> PyResult<u64> {
        let (rows, _) = py.detach(|| self.load_bam_stats())?;
        Ok(rows.iter().map(|(_, m, _)| *m).sum())
    }

    #[getter]
    fn unmapped(&self, py: Python<'_>) -> PyResult<u64> {
        let (rows, nocoord) = py.detach(|| self.load_bam_stats())?;
        Ok(rows.iter().map(|(_, _, u)| *u).sum::<u64>() + nocoord)
    }

    #[getter]
    fn nocoordinate(&self, py: Python<'_>) -> PyResult<u64> {
        let (_, nocoord) = py.detach(|| self.load_bam_stats())?;
        Ok(nocoord)
    }

    #[getter]
    fn category(&self) -> &'static str {
        "ALIGNMENTS"
    }

    #[getter]
    fn format(&self) -> &'static str {
        match self.format {
            StreamFormat::Bam => "BAM",
            StreamFormat::Cram => "CRAM",
            StreamFormat::Sam
            | StreamFormat::SamGz
            | StreamFormat::Empty
            | StreamFormat::PlainGzip => "SAM",
        }
    }

    #[getter]
    fn compression(&self) -> &'static str {
        match self.format {
            StreamFormat::Bam | StreamFormat::SamGz => "BGZF",
            StreamFormat::Cram => "CUSTOM",
            StreamFormat::Sam | StreamFormat::Empty | StreamFormat::PlainGzip => "NONE",
        }
    }

    #[getter]
    fn description(&self) -> String {
        match self.format {
            StreamFormat::Bam => "BAM version 1 compressed sequence data".to_string(),
            StreamFormat::Cram => "CRAM version 3.1 compressed sequence data".to_string(),
            StreamFormat::SamGz => {
                format!(
                    "SAM version {} compressed sequence text",
                    sam_version_from_header(&self.header)
                )
            }
            StreamFormat::Sam | StreamFormat::Empty | StreamFormat::PlainGzip => {
                format!(
                    "SAM version {} sequence text",
                    sam_version_from_header(&self.header)
                )
            }
        }
    }

    #[getter(is_closed)]
    fn is_closed_prop(&self) -> bool {
        self.is_closed()
    }

    #[getter]
    fn threads(&self) -> usize {
        self.threads
    }

    #[getter]
    fn is_stream(&self) -> bool {
        self.filename.as_deref() == Some("-")
    }

    #[getter]
    fn is_vcf(&self) -> bool {
        false
    }

    #[getter]
    fn is_bcf(&self) -> bool {
        false
    }

    #[getter(index_filename)]
    fn index_filename_prop(&self) -> Option<String> {
        self.index_path.clone()
    }

    #[getter(reference_filename)]
    fn reference_filename_prop(&self) -> Option<String> {
        self.reference_filename.clone()
    }

    #[pyo3(signature = (ignore_truncation = false))]
    fn check_truncation(&self, py: Python<'_>, ignore_truncation: bool) -> PyResult<()> {
        if self.is_closed() {
            return Err(closed_err());
        }
        if self.format == StreamFormat::Bam
            && let Some(path) = self.indexable_path()
            && path != "-"
            && !self.is_remote()
            && !has_bgzf_eof_block(path).map_err(io_err)?
        {
            if ignore_truncation {
                let warnings = py.import("warnings")?;
                let user_warning = py.get_type::<PyUserWarning>();
                warnings.call_method1(
                    "warn",
                    ("no BGZF EOF marker; file may be truncated", user_warning),
                )?;
                return Ok(());
            }
            return Err(PyOSError::new_err(
                "no BGZF EOF marker; file may be truncated",
            ));
        }
        Ok(())
    }

    #[getter]
    fn version(&self) -> (i32, i32) {
        if self.is_closed() {
            return (-1, -1);
        }
        match self.format {
            StreamFormat::Bam => (1, -1),
            StreamFormat::Cram => (3, 1),
            _ => {
                let version = sam_version_from_header(&self.header);
                let mut parts = version.split('.');
                (
                    parts.next().and_then(|s| s.parse().ok()).unwrap_or(1),
                    parts.next().and_then(|s| s.parse().ok()).unwrap_or(-1),
                )
            }
        }
    }

    fn is_valid_tid(&self, tid: i32) -> PyResult<bool> {
        let nreferences = self.nreferences()?;
        Ok(tid >= 0 && (tid as usize) < nreferences)
    }

    #[pyo3(signature = (contig=None, start=None, stop=None, region=None, tid=None, reference=None, end=None))]
    #[allow(clippy::too_many_arguments)]
    fn parse_region(
        &self,
        contig: Option<&str>,
        start: Option<i64>,
        stop: Option<i64>,
        region: Option<&str>,
        tid: Option<i32>,
        reference: Option<&str>,
        end: Option<i64>,
    ) -> PyResult<(i32, i32, i64, i64)> {
        if self.is_closed() {
            return Err(closed_err());
        }
        let mut contig = contig.or(reference).map(str::to_owned);
        let mut start = start.unwrap_or(0);
        let mut stop = stop.or(end).unwrap_or(i64::from(i32::MAX));
        if let Some(region) = region {
            let parsed = parse_region(region, &self.header)
                .or_else(|error| {
                    // HTS coordinates permit an empty half-open interval, including
                    // region strings such as chr1:11-10 (start == stop == 10).
                    let empty = region.rsplit_once(':').and_then(|(name, span)| {
                        let (beg, end) = span.split_once('-')?;
                        let beg = beg.replace(',', "").parse::<u64>().ok()?;
                        let end = end.replace(',', "").parse::<u64>().ok()?;
                        (end.checked_add(1) == Some(beg)).then(|| Region::Ref {
                            name: name.as_bytes().to_vec(),
                            start: beg,
                            end: Some(end),
                        })
                    });
                    empty.ok_or(error)
                })
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
            match parsed {
                Region::All => contig = Some(".".to_owned()),
                Region::Unmapped => contig = Some("*".to_owned()),
                Region::Ref {
                    name,
                    start: beg,
                    end,
                } => {
                    contig = Some(String::from_utf8_lossy(&name).into_owned());
                    start = beg.saturating_sub(1) as i64;
                    stop = end.unwrap_or(i32::MAX as u64) as i64;
                }
            }
        }
        if contig.is_none() && tid.is_none() {
            return Ok((0, 0, 0, i64::from(i32::MAX)));
        }
        let tid = match contig.as_deref() {
            Some("*") => -2,
            Some(".") => -3,
            Some(name) => {
                let tid = self.get_tid(name)?;
                if tid < 0 {
                    return Err(PyValueError::new_err(format!("invalid contig `{name}`")));
                }
                tid
            }
            None => {
                let tid = tid.expect("tid or contig supplied");
                if !self.is_valid_tid(tid)? {
                    return Err(PyIndexError::new_err("invalid tid"));
                }
                tid
            }
        };
        if start < 0 || stop < start || start > i64::from(i32::MAX) || stop > i64::from(i32::MAX) {
            return Err(PyValueError::new_err("invalid coordinates"));
        }
        Ok((1, tid, start, stop))
    }

    // --- Reference & index helpers ---

    fn get_tid(&self, reference: &str) -> PyResult<i32> {
        if self.is_closed() {
            return Err(closed_err());
        }
        Ok(self
            .header
            .parsed()
            .reference_sequences()
            .get_index_of(reference.as_bytes())
            .map_or(-1, |i| i as i32))
    }

    fn gettid(&self, reference: &str) -> PyResult<i32> {
        self.get_tid(reference)
    }

    fn get_reference_name(&self, tid: i32) -> PyResult<Option<String>> {
        if self.is_closed() {
            return Err(closed_err());
        }
        let refs = self.header.parsed().reference_sequences();
        if tid == -1 {
            return Ok(None);
        }
        if tid < 0 || tid as usize >= refs.len() {
            return Err(PyValueError::new_err(format!(
                "reference_id {tid} out of range 0<=tid<{}",
                refs.len()
            )));
        }
        let (name, _) = refs.get_index(tid as usize).expect("bounds checked");
        Ok(Some(String::from_utf8_lossy(name).into_owned()))
    }

    fn getrname(&self, tid: i32) -> PyResult<Option<String>> {
        self.get_reference_name(tid)
    }

    fn get_reference_length(&self, reference: &str) -> PyResult<usize> {
        if self.is_closed() {
            return Err(closed_err());
        }
        self.header
            .parsed()
            .reference_sequences()
            .get(reference.as_bytes())
            .map(|m| usize::from(m.length()))
            .ok_or_else(|| PyKeyError::new_err(format!("unknown reference {reference}")))
    }

    fn is_valid_reference_name(&self, contig: &str) -> bool {
        self.header
            .parsed()
            .reference_sequences()
            .contains_key(contig.as_bytes())
    }

    fn has_index(&self, py: Python<'_>) -> bool {
        py.detach(|| self.effective_index_path().is_some())
    }

    fn check_index(&self, py: Python<'_>) -> PyResult<bool> {
        if py.detach(|| self.effective_index_path().is_some()) {
            Ok(true)
        } else {
            Err(PyValueError::new_err("no index available"))
        }
    }

    fn get_index_statistics<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let (rows, _) = py.detach(|| self.load_bam_stats())?;
        let out = PyList::empty(py);
        for (contig, mapped, unmapped) in rows {
            out.append(make_index_stats(py, &contig, mapped, unmapped)?)?;
        }
        Ok(out)
    }

    // --- Reading & iteration ---

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        if slf.is_closed() {
            return Err(closed_err());
        }
        if slf.is_write {
            return Err(PyValueError::new_err("file is not open for reading"));
        }
        Ok(slf)
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<PyAlignedSegment>> {
        let next = py.detach(|| {
            let mut guard =
                lock_no_reenter_detached(&self.state, &self.lock_owner_tid, "AlignmentFile")?;
            let Some(HandleState::Reader(reader)) = guard.as_mut() else {
                return Err(closed_err());
            };
            reader.next_bam(&self.header).map_err(stream_io_err)
        })?;
        Ok(next.map(|b| PyAlignedSegment::from_bam(b, Some(Arc::clone(&self.header)))))
    }

    #[pyo3(signature = (
        contig = None,
        start = None,
        stop = None,
        region = None,
        tid = None,
        until_eof = false,
        multiple_iterators = false,
        reference = None,
        end = None,
        min_mapq = None,
        exclude_flags = None,
        require_flags = None,
        expr = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn fetch(
        slf: &Bound<'_, Self>,
        py: Python<'_>,
        contig: Option<&str>,
        start: Option<&Bound<'_, PyAny>>,
        stop: Option<&Bound<'_, PyAny>>,
        region: Option<&str>,
        tid: Option<i32>,
        until_eof: bool,
        multiple_iterators: bool,
        reference: Option<&str>,
        end: Option<&Bound<'_, PyAny>>,
        min_mapq: Option<u8>,
        exclude_flags: Option<u16>,
        require_flags: Option<u16>,
        expr: Option<&str>,
    ) -> PyResult<PyAlignmentIterator> {
        let this = slf.borrow();
        let self_ = &*this;
        let start = extract_coord(start, "start")?;
        let stop = extract_coord(stop, "stop")?;
        let end = extract_coord(end, "end")?;
        let iter_filter = if min_mapq.is_some()
            || exclude_flags.is_some()
            || require_flags.is_some()
            || expr.is_some()
        {
            Some(IterFilter {
                min_mapq: min_mapq.unwrap_or(0),
                exclude_flags: exclude_flags.unwrap_or(0),
                require_flags: require_flags.unwrap_or(0),
                expr: expr.map(|e| samx_core::filter::RecordFilter::new(e, &self_.header)),
            })
        } else {
            None
        };
        let resolved = resolve_fetch(
            &self_.header,
            contig,
            start,
            stop,
            region,
            tid,
            reference,
            end,
        )?;
        let iter =
            py.detach(|| self_.build_fetch_iterator(resolved, until_eof, multiple_iterators))?;
        Ok(iter.with_filter(iter_filter).with_parent(slf))
    }

    /// Zero-copy Apache Arrow C Data Interface batch stream (`__arrow_c_stream__`).
    #[pyo3(signature = (
        contig = None,
        start = None,
        stop = None,
        region = None,
        columns = None,
        batch_size = 65536,
        min_mapq = 0,
        exclude_flags = 0,
        require_flags = 0,
        expr = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn fetch_arrow(
        &self,
        py: Python<'_>,
        contig: Option<&str>,
        start: Option<i64>,
        stop: Option<i64>,
        region: Option<&str>,
        columns: Option<Vec<String>>,
        batch_size: usize,
        min_mapq: u8,
        exclude_flags: u16,
        require_flags: u16,
        expr: Option<&str>,
    ) -> PyResult<crate::fastpaths::PyArrowBatchStream> {
        if self.is_closed() {
            return Err(closed_err());
        }
        if self.is_write {
            return Err(PyValueError::new_err("file is not open for reading"));
        }
        let Some(path) = self.indexable_path() else {
            return Err(PyValueError::new_err(
                "fetch_arrow requires a path-backed AlignmentFile",
            ));
        };
        let idx = self.index_path.as_deref();
        let rfn = self.reference_filename.as_deref();
        let threads = Some(self.threads);
        py.detach(|| {
            crate::fastpaths::fetch_arrow_with_expr_impl(
                path,
                contig,
                start,
                stop,
                region,
                idx,
                rfn,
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

    /// Overlap-deduplicated multi-region / BED query backed by `samx_core::region::IndexedReader::query_multi_raw`.
    #[pyo3(signature = (
        regions_or_bed,
        min_mapq = 0,
        exclude_flags = 0,
        require_flags = 0,
        expr = None,
    ))]
    fn fetch_regions(
        &self,
        py: Python<'_>,
        regions_or_bed: &Bound<'_, PyAny>,
        min_mapq: u8,
        exclude_flags: u16,
        require_flags: u16,
        expr: Option<&str>,
    ) -> PyResult<Py<PyList>> {
        if self.is_closed() {
            return Err(closed_err());
        }
        if self.is_write {
            return Err(PyValueError::new_err("file is not open for reading"));
        }
        let Some(path) = self.indexable_path() else {
            return Err(PyValueError::new_err(
                "fetch_regions requires a path-backed AlignmentFile",
            ));
        };
        let segs = crate::fastpaths::fetch_regions_with_expr_impl(
            path,
            regions_or_bed,
            min_mapq,
            exclude_flags,
            require_flags,
            self.index_path.as_deref(),
            self.reference_filename.as_deref(),
            Some(self.threads),
            expr,
        )?;
        Ok(PyList::new(py, segs)?.unbind())
    }

    /// Direct `(6, length)` `np.uint32` pileup matrix (rows: A, C, G, T, N, DEL) scanned in Rust.
    ///
    /// Uses a direct CIGAR walk (matching `count_coverage` semantics plus `N` and `DEL` rows):
    /// overlapping read pairs are not deduplicated and `min_base_quality` filters aligned bases
    /// only (deletions have no base quality and are not filtered by neighboring base qualities).
    #[pyo3(signature = (
        contig = None,
        start = None,
        stop = None,
        region = None,
        min_base_quality = 0,
        min_mapping_quality = 0,
        flag_filter = 0x704,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn pileup_numpy(
        &self,
        contig: Option<&str>,
        start: Option<i64>,
        stop: Option<i64>,
        region: Option<&str>,
        min_base_quality: u8,
        min_mapping_quality: u8,
        flag_filter: u16,
    ) -> PyResult<Py<PyAny>> {
        if self.is_closed() {
            return Err(closed_err());
        }
        if self.is_write {
            return Err(PyValueError::new_err("file is not open for reading"));
        }
        let Some(path) = self.indexable_path() else {
            return Err(PyValueError::new_err(
                "pileup_numpy requires a path-backed AlignmentFile",
            ));
        };
        crate::fastpaths::pileup_numpy_impl(
            path,
            contig,
            start,
            stop,
            region,
            min_base_quality,
            min_mapping_quality,
            flag_filter,
            self.index_path.as_deref(),
            self.reference_filename.as_deref(),
            Some(self.threads),
        )
    }

    #[pyo3(signature = (n, multiple_iterators = true))]
    fn head(
        slf: &Bound<'_, Self>,
        py: Python<'_>,
        n: usize,
        multiple_iterators: bool,
    ) -> PyResult<PyAlignmentIterator> {
        let this = slf.borrow();
        let self_ = &*this;
        self_.check_reentrant()?;
        if self_.is_closed() {
            return Err(closed_err());
        }
        if self_.is_write {
            return Err(PyValueError::new_err("file is not open for reading"));
        }
        if n == 0 {
            return Ok::<_, PyErr>(
                PyAlignmentIterator::from_source(IterSource::Empty, None).with_parent(slf),
            );
        }
        let iter = if multiple_iterators {
            let _parent =
                lock_no_reenter(&self_.state, &self_.lock_owner_tid, py, "AlignmentFile")?;
            let input = open_input_from_source(
                self_.indexable_path(),
                self_.bytes_buf.as_ref(),
                self_.py_file.as_ref(),
            )
            .map_err(io_err)?;
            let name_hint = self_.indexable_path().unwrap_or("-");
            let (reader, _, _) = open_seq_reader(
                input,
                Some(self_.format),
                self_.reference_filename.as_deref(),
                name_hint,
                extra_threads(self_.threads),
            )
            .map_err(io_err)?;
            Ok::<_, PyErr>(PyAlignmentIterator::from_source(
                IterSource::OwnedSeq {
                    reader,
                    header: Arc::clone(&self_.header),
                    remaining: Some(n),
                    filter_unmapped: false,
                    filter_span: None,
                },
                None,
            ))
        } else {
            Ok::<_, PyErr>(
                PyAlignmentIterator::from_source(
                    IterSource::SharedParent {
                        state: Arc::clone(&self_.state),
                        header: Arc::clone(&self_.header),
                        remaining: Some(n),
                        skip_unplaced: false,
                    },
                    Some(Arc::clone(&self_.state)),
                )
                .with_owner(self_.py_file.as_ref()),
            )
        }?;
        Ok(iter.with_parent(slf))
    }

    #[pyo3(signature = (
        contig = None,
        start = None,
        stop = None,
        region = None,
        until_eof = false,
        read_callback = None,
        reference = None,
        end = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn count(
        &self,
        py: Python<'_>,
        contig: Option<&str>,
        start: Option<&Bound<'_, PyAny>>,
        stop: Option<&Bound<'_, PyAny>>,
        region: Option<&str>,
        until_eof: bool,
        read_callback: Option<&Bound<'_, PyAny>>,
        reference: Option<&str>,
        end: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<u64> {
        let start = extract_coord(start, "start")?;
        let stop = extract_coord(stop, "stop")?;
        let end = extract_coord(end, "end")?;
        let cb = match read_callback {
            None => ReadCallback::NoFilter,
            Some(c) if c.is_none() => ReadCallback::NoFilter,
            other => parse_read_callback(other)?,
        };
        let resolved = resolve_fetch(
            &self.header,
            contig,
            start,
            stop,
            region,
            None,
            reference,
            end,
        )?;
        let iter = py.detach(|| self.build_fetch_iterator(resolved, until_eof, false))?;
        let mut total = 0u64;
        match cb {
            ReadCallback::All => {
                py.detach(|| -> PyResult<()> {
                    while let Some(bam) = iter.next_bam_internal()? {
                        if (bam.flag() & PYSAM_ALL_FILTER_MASK) == 0 {
                            total += 1;
                        }
                    }
                    Ok(())
                })?;
            }
            ReadCallback::NoFilter => {
                py.detach(|| -> PyResult<()> {
                    while iter.next_bam_internal()?.is_some() {
                        total += 1;
                    }
                    Ok(())
                })?;
            }
            ref py_cb @ ReadCallback::PyFn(_) => {
                while let Some(bam) = py.detach(|| iter.next_bam_internal())? {
                    if callback_accepts(py, py_cb, &bam, &self.header)? {
                        total += 1;
                    }
                }
            }
        }
        Ok(total)
    }

    fn mate(&self, py: Python<'_>, read: &PyAlignedSegment) -> PyResult<PyAlignedSegment> {
        if self.is_closed() {
            return Err(closed_err());
        }
        let bam = read.bam();
        let flag = bam.flag();
        let qname = bam.qname().to_vec();
        if (flag & 0x1) == 0 {
            return Err(PyValueError::new_err(format!(
                "read {}: is unpaired",
                String::from_utf8_lossy(&qname)
            )));
        }
        if (flag & 0x8) != 0 || bam.mtid() < 0 || bam.mpos() < 0 {
            return Err(PyValueError::new_err(format!(
                "mate {}: is unmapped",
                String::from_utf8_lossy(&qname)
            )));
        }
        let want_r1r2 = (flag ^ 0xc0) & 0xc0;
        let mtid = bam.mtid();
        let mpos = bam.mpos();
        let iter = py.detach(|| {
            self.build_fetch_iterator(
                ResolvedFetch::Span {
                    tid: mtid,
                    beg: mpos,
                    end: mpos + 1,
                },
                false,
                true,
            )
        })?;
        let found = py.detach(|| -> PyResult<Option<Bam>> {
            while let Some(cand) = iter.next_bam_internal()? {
                if (cand.flag() & want_r1r2) != 0 && cand.qname() == qname.as_slice() {
                    return Ok(Some(cand));
                }
            }
            Ok(None)
        })?;
        match found {
            Some(m) => Ok(PyAlignedSegment::from_bam(
                m,
                Some(Arc::clone(&self.header)),
            )),
            None => Err(PyValueError::new_err("mate not found")),
        }
    }

    #[pyo3(signature = (
        contig = None,
        start = None,
        stop = None,
        region = None,
        quality_threshold = 15,
        read_callback = None,
        reference = None,
        end = None,
        as_numpy = false,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn count_coverage(
        &self,
        py: Python<'_>,
        contig: Option<&str>,
        start: Option<&Bound<'_, PyAny>>,
        stop: Option<&Bound<'_, PyAny>>,
        region: Option<&str>,
        quality_threshold: u8,
        read_callback: Option<&Bound<'_, PyAny>>,
        reference: Option<&str>,
        end: Option<&Bound<'_, PyAny>>,
        as_numpy: bool,
    ) -> PyResult<Py<PyAny>> {
        if contig.is_none() && reference.is_none() && region.is_none() {
            return Err(PyTypeError::new_err(
                "count_coverage() missing required argument: 'contig'",
            ));
        }
        let start = extract_coord(start, "start")?;
        let stop = extract_coord(stop, "stop")?;
        let end = extract_coord(end, "end")?;
        let cb = parse_read_callback(read_callback)?;
        if let Some(c) = contig.or(reference)
            && !self
                .header
                .parsed()
                .reference_sequences()
                .contains_key(c.as_bytes())
        {
            return Err(PyKeyError::new_err(format!("unknown reference {c}")));
        }
        if as_numpy {
            if self.is_closed() {
                return Err(closed_err());
            }
            if self.is_write {
                return Err(PyValueError::new_err("file is not open for reading"));
            }
            if let Some(path) = self.indexable_path() {
                match cb {
                    ReadCallback::All => {
                        return crate::fastpaths::count_coverage_numpy_impl(
                            path,
                            contig.or(reference),
                            start,
                            stop.or(end),
                            region,
                            quality_threshold,
                            PYSAM_ALL_FILTER_MASK,
                            self.index_path.as_deref(),
                            self.reference_filename.as_deref(),
                            Some(self.threads),
                        );
                    }
                    ReadCallback::NoFilter => {
                        return crate::fastpaths::count_coverage_numpy_impl(
                            path,
                            contig.or(reference),
                            start,
                            stop.or(end),
                            region,
                            quality_threshold,
                            0,
                            self.index_path.as_deref(),
                            self.reference_filename.as_deref(),
                            Some(self.threads),
                        );
                    }
                    ReadCallback::PyFn(_) => {}
                }
            }
        }
        let resolved = resolve_fetch(
            &self.header,
            contig,
            start,
            stop,
            region,
            None,
            reference,
            end,
        )?;
        let (tid, beg, end0) = match resolved {
            ResolvedFetch::Span { tid, beg, end } => {
                let ref_len = self
                    .header
                    .parsed()
                    .reference_sequences()
                    .get_index(tid as usize)
                    .map(|(_, m)| usize::from(m.length()) as i64)
                    .unwrap_or(0);
                let clamped_end = end.min(ref_len);
                (tid, beg, clamped_end)
            }
            ResolvedFetch::Empty => (0, 0, 0),
            _ => {
                return Err(PyValueError::new_err(
                    "count_coverage requires a valid contig or region",
                ));
            }
        };
        let win_len = (end0 - beg).max(0) as usize;
        let mut a = vec![0u64; win_len];
        let mut c = vec![0u64; win_len];
        let mut g = vec![0u64; win_len];
        let mut t = vec![0u64; win_len];

        if win_len > 0 {
            let iter = py.detach(|| {
                self.build_fetch_iterator(
                    ResolvedFetch::Span {
                        tid,
                        beg,
                        end: end0,
                    },
                    false,
                    true,
                )
            })?;
            let mut tally = |bam: &Bam| {
                let mut rpos = bam.pos();
                let mut qpos = 0usize;
                let quals = bam.qual();
                for &cw in &bam.cigar {
                    let op = cw & 0xf;
                    let len = (cw >> 4) as usize;
                    match op {
                        BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                            for k in 0..len {
                                let rp = rpos + k as i64;
                                if rp >= beg && rp < end0 {
                                    let qp = qpos + k;
                                    let q_ok = if quality_threshold == 0 {
                                        true
                                    } else {
                                        match quals.get(qp) {
                                            Some(&qv) => qv >= quality_threshold,
                                            None => false,
                                        }
                                    };
                                    if q_ok {
                                        let idx = (rp - beg) as usize;
                                        match bam.seqi(qp) {
                                            1 => a[idx] += 1,
                                            2 => c[idx] += 1,
                                            4 => g[idx] += 1,
                                            8 => t[idx] += 1,
                                            _ => {}
                                        }
                                    }
                                }
                            }
                            rpos += len as i64;
                            qpos += len;
                        }
                        1 | 4 => qpos += len, // I, S
                        BAM_CDEL | BAM_CREF_SKIP => rpos += len as i64,
                        _ => {} // H, P
                    }
                }
            };

            match cb {
                ReadCallback::All => {
                    py.detach(|| -> PyResult<()> {
                        while let Some(bam) = iter.next_bam_internal()? {
                            if (bam.flag() & PYSAM_ALL_FILTER_MASK) == 0 {
                                tally(&bam);
                            }
                        }
                        Ok(())
                    })?;
                }
                ReadCallback::NoFilter => {
                    py.detach(|| -> PyResult<()> {
                        while let Some(bam) = iter.next_bam_internal()? {
                            tally(&bam);
                        }
                        Ok(())
                    })?;
                }
                ref py_cb @ ReadCallback::PyFn(_) => {
                    while let Some(bam) = py.detach(|| iter.next_bam_internal())? {
                        if callback_accepts(py, py_cb, &bam, &self.header)? {
                            tally(&bam);
                        }
                    }
                }
            }
        }

        if as_numpy {
            let np = py.import("numpy")?;
            let rows = PyList::new(py, [a, c, g, t])?;
            let dtype = np.getattr("uint32")?;
            let kw = PyDict::new(py);
            kw.set_item("dtype", dtype)?;
            return Ok(np.call_method("asarray", (rows,), Some(&kw))?.unbind());
        }

        let array_mod = py.import("array")?;
        let array_cls = array_mod.getattr("array")?;
        let arr_a = array_cls.call1(("L", a))?;
        let arr_c = array_cls.call1(("L", c))?;
        let arr_g = array_cls.call1(("L", g))?;
        let arr_t = array_cls.call1(("L", t))?;
        Ok(PyTuple::new(py, [arr_a, arr_c, arr_g, arr_t])?
            .into_any()
            .unbind())
    }

    fn find_introns_slow<'py>(
        &self,
        py: Python<'py>,
        read_iterator: &Bound<'_, PyAny>,
    ) -> PyResult<Bound<'py, PyDict>> {
        self.find_introns(py, read_iterator)
    }

    fn find_introns<'py>(
        &self,
        py: Python<'py>,
        read_iterator: &Bound<'_, PyAny>,
    ) -> PyResult<Bound<'py, PyDict>> {
        use std::collections::HashMap;
        let mut counts: HashMap<(i64, i64), u64> = HashMap::new();
        for item in read_iterator.try_iter()? {
            let item = item?;
            let seg: PyRef<'_, PyAlignedSegment> = item.extract()?;
            let bam = seg.bam();
            let mut rpos = bam.pos();
            if rpos < 0 {
                continue;
            }
            for &cw in &bam.cigar {
                let op = cw & 0xf;
                let len = (cw >> 4) as i64;
                match op {
                    BAM_CREF_SKIP => {
                        *counts.entry((rpos, rpos + len)).or_insert(0) += 1;
                        rpos += len;
                    }
                    BAM_CMATCH | BAM_CDEL | BAM_CEQUAL | BAM_CDIFF => {
                        rpos += len;
                    }
                    _ => {}
                }
            }
        }
        let dict = PyDict::new(py);
        for ((s, e), cnt) in counts {
            dict.set_item((s, e), cnt)?;
        }
        py.import("collections")?
            .getattr("Counter")?
            .call1((dict,))?
            .cast_into::<PyDict>()
            .map_err(Into::into)
    }

    fn tell(&self, py: Python<'_>) -> PyResult<i64> {
        let mut guard = lock_no_reenter(&self.state, &self.lock_owner_tid, py, "AlignmentFile")?;
        let Some(state) = guard.as_mut() else {
            return Err(closed_err());
        };
        match state {
            HandleState::Reader(r) => r.tell().map_err(io_err),
            HandleState::Writer(_) => Err(PyValueError::new_err(
                "tell() is not supported on write handles",
            )),
        }
    }

    #[pyo3(signature = (offset, whence = 0))]
    fn seek(&self, py: Python<'_>, offset: i64, whence: i32) -> PyResult<i64> {
        if whence != 0 {
            return Err(PyValueError::new_err("only whence=0 is supported"));
        }
        let mut guard = lock_no_reenter(&self.state, &self.lock_owner_tid, py, "AlignmentFile")?;
        let Some(state) = guard.as_mut() else {
            return Err(closed_err());
        };
        match state {
            HandleState::Reader(r) => r.seek(offset).map_err(io_err),
            HandleState::Writer(_) => Err(PyValueError::new_err(
                "seek() is not supported on write handles",
            )),
        }
    }

    fn reset(&self, py: Python<'_>) -> PyResult<()> {
        let mut guard = lock_no_reenter(&self.state, &self.lock_owner_tid, py, "AlignmentFile")?;
        let Some(state) = guard.as_mut() else {
            return Err(closed_err());
        };
        match state {
            HandleState::Reader(r) => r.reset().map_err(io_err),
            HandleState::Writer(_) => Err(PyValueError::new_err(
                "reset() is not supported on write handles",
            )),
        }
    }

    // --- Writing & lifecycle ---

    #[pyo3(signature = (read = None))]
    fn write(&self, py: Python<'_>, read: Option<&PyAlignedSegment>) -> PyResult<usize> {
        self.check_reentrant()?;
        if self.is_closed() {
            return Ok(0);
        }
        if !self.is_write {
            return Err(PyValueError::new_err("file not open for writing"));
        }
        let Some(read) = read else {
            return Ok(0);
        };
        let bam = read.bam().clone();
        let n_refs = self.header.parsed().reference_sequences().len() as i32;
        if bam.tid() >= n_refs || (bam.mtid() >= 0 && bam.mtid() >= n_refs) {
            return Err(PyValueError::new_err(format!(
                "reference_id {} out of range for header with {n_refs} references",
                bam.tid()
            )));
        }
        let header = Arc::clone(&self.header);
        let format = self.format;
        py.detach(|| {
            let mut guard =
                lock_no_reenter_detached(&self.state, &self.lock_owner_tid, "AlignmentFile")?;
            let Some(HandleState::Writer(ws)) = guard.as_mut() else {
                return Err(closed_err());
            };
            match format {
                StreamFormat::Bam => {
                    let raw = bam_to_raw_vec(&bam);
                    let names = samx_core::raw::ref_names(&header);
                    ws.writer.write_raw(&header, &names, &raw).map_err(io_err)?;
                    Ok(raw.len() + 4)
                }
                StreamFormat::Cram => {
                    let raw = bam_to_raw_vec(&bam);
                    let names = samx_core::raw::ref_names(&header);
                    ws.writer.write_raw(&header, &names, &raw).map_err(io_err)?;
                    Ok(raw.len() + 4)
                }
                _ => {
                    let rec = bam_to_record_buf(&header, &bam).map_err(io_err)?;
                    let mut line = Vec::new();
                    samx_core::format::format_record(&header, &rec, &mut line).map_err(io_err)?;
                    let len = line.len();
                    ws.writer.write_record(&header, &rec).map_err(io_err)?;
                    Ok(len)
                }
            }
        })
    }

    fn flush(&self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| {
            let mut guard =
                lock_no_reenter_detached(&self.state, &self.lock_owner_tid, "AlignmentFile")?;
            let Some(state) = guard.as_mut() else {
                return Err(closed_err());
            };
            if let HandleState::Writer(ws) = state {
                if let Some(w) = ws.writer.plain_sam_mut() {
                    w.flush().map_err(io_err)?;
                }
                if let Some(pyw) = &ws.py_writer {
                    pyw.lock()
                        .unwrap_or_else(|e| e.into_inner())
                        .flush()
                        .map_err(io_err)?;
                }
            }
            Ok(())
        })
    }

    fn close(&self, py: Python<'_>) -> PyResult<()> {
        self.check_reentrant()?;
        unregister_open_writer(self.writer_reg_id.swap(0, Ordering::AcqRel));
        if let Some(owner) = &self.py_file {
            owner.bind(py).borrow().clear_on_clear();
        }
        finish_handle(py, &self.state, &self.closed, &self.lock_owner_tid)
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        if slf.is_closed() {
            return Err(closed_err());
        }
        Ok(slf)
    }

    #[pyo3(signature = (_exc_type = None, _exc_value = None, _traceback = None))]
    fn __exit__(
        &self,
        py: Python<'_>,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_value: Option<&Bound<'_, PyAny>>,
        _traceback: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<bool> {
        self.close(py)?;
        Ok(false)
    }

    #[pyo3(signature = (
        contig = None,
        start = None,
        stop = None,
        region = None,
        reference = None,
        end = None,
        truncate = false,
        max_depth = 8000,
        stepper = "samtools",
        fastafile = None,
        ignore_overlaps = true,
        flag_filter = 0x704,
        flag_require = 0,
        ignore_orphans = true,
        min_base_quality = 13,
        adjust_capq_threshold = 0,
        min_mapping_quality = 0,
        compute_baq = true,
        redo_baq = false,
        mask = None,
        **kwargs,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn pileup(
        slf: &Bound<'_, Self>,
        py: Python<'_>,
        contig: Option<&str>,
        start: Option<i64>,
        stop: Option<i64>,
        region: Option<&str>,
        reference: Option<&str>,
        end: Option<i64>,
        truncate: bool,
        max_depth: i32,
        stepper: &str,
        fastafile: Option<&Bound<'_, PyAny>>,
        ignore_overlaps: bool,
        flag_filter: i32,
        flag_require: i32,
        ignore_orphans: bool,
        min_base_quality: u8,
        adjust_capq_threshold: i32,
        min_mapping_quality: i32,
        compute_baq: bool,
        redo_baq: bool,
        mask: Option<i32>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<crate::pileup::PyIteratorColumn> {
        let _ = (mask, kwargs);
        let this = slf.borrow();
        let self_ = &*this;
        if self_.is_write {
            return Err(PyValueError::new_err(
                "cannot pileup on a write-mode AlignmentFile",
            ));
        }
        let (path, idx_path, ref_path, hdr, threads) = self_.pileup_source()?;
        let Some(filename) = path else {
            return Err(PyValueError::new_err(
                "pileup requires a filesystem-backed AlignmentFile",
            ));
        };
        let mut iter = crate::pileup::open_pileup_with_header(
            py,
            &filename,
            hdr,
            None,
            matches!(self_.format, StreamFormat::Bam),
            contig,
            start,
            stop,
            region,
            reference,
            end,
            truncate,
            max_depth,
            stepper,
            fastafile,
            ignore_overlaps,
            flag_filter,
            flag_require,
            ignore_orphans,
            min_base_quality,
            adjust_capq_threshold,
            min_mapping_quality,
            compute_baq,
            redo_baq,
            idx_path.as_deref(),
            ref_path.as_deref(),
            threads,
        )?;
        iter.owner = Some(slf.clone().unbind());
        Ok(iter)
    }

    fn __repr__(&self) -> String {
        let name = self.filename.as_deref().unwrap_or("<stream>");
        let state = if self.is_closed() { "closed" } else { "open" };
        format!(
            "<pysamx.AlignmentFile {name:?} mode={:?} ({state})>",
            self.mode
        )
    }
}

// ---------------------------------------------------------------------------
// `IndexedReads` (index reads by query name in memory)
// ---------------------------------------------------------------------------

enum NameIndex {
    Records(HashMap<Vec<u8>, Vec<Bam>>),
    Offsets(HashMap<Vec<u8>, Vec<u64>>),
    CramOffsets(HashMap<Vec<u8>, Vec<(u64, u32)>>),
}

#[pyclass(name = "IndexedReads", module = "pysamx")]
pub struct PyIndexedReads {
    filename: Option<String>,
    reference_filename: Option<String>,
    format: StreamFormat,
    header: Arc<Header>,
    threads: usize,
    bytes_cursor: Option<std::io::Cursor<SharedBytes>>,
    seekable: bool,
    owner: Option<Py<PyAlignmentFile>>,
    lock_owner_tid: Arc<AtomicU64>,
    py_file: Option<Py<PyStreamOwner>>,
    parent_state: Arc<Mutex<Option<HandleState>>>,
    multiple_iterators: bool,
    index: Mutex<Option<NameIndex>>,
}

#[pymethods]
impl PyIndexedReads {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(owner) = &self.owner {
            visit.call(owner)?;
        }
        if let Some(owner) = &self.py_file {
            visit.call(owner)?;
        }
        Ok(())
    }

    fn __clear__(&mut self) {
        self.py_file = None;
        self.owner = None;
    }

    #[new]
    #[pyo3(signature = (samfile, multiple_iterators = true))]
    fn new(
        py: Python<'_>,
        samfile: &Bound<'_, PyAlignmentFile>,
        multiple_iterators: bool,
    ) -> PyResult<Self> {
        let owner = samfile.clone().unbind();
        let samfile = samfile.borrow();
        if samfile.is_closed() {
            return Err(closed_err());
        }
        Ok(Self {
            owner: Some(owner),
            lock_owner_tid: Arc::clone(&samfile.lock_owner_tid),
            filename: samfile.backing_path.clone(),
            reference_filename: samfile.reference_filename.clone(),
            format: samfile.format,
            header: Arc::clone(&samfile.header),
            threads: samfile.threads,
            bytes_cursor: samfile.bytes_buf.as_ref().map(|b| b.shared_cursor(0)),
            seekable: samfile.seekable,
            py_file: samfile.py_file.as_ref().map(|o| o.clone_ref(py)),
            parent_state: Arc::clone(&samfile.state),
            multiple_iterators,
            index: Mutex::new(None),
        })
    }

    fn build(&self, py: Python<'_>) -> PyResult<()> {
        let index = py.detach(|| -> PyResult<NameIndex> {
            let mut parent = lock_no_reenter_detached(
                &self.parent_state,
                &self.lock_owner_tid,
                "AlignmentFile",
            )?;
            let Some(HandleState::Reader(parent_reader)) = parent.as_mut() else {
                return Err(closed_err());
            };
            let reopenable = self.bytes_cursor.is_some()
                || self.filename.as_deref().is_some_and(|p| {
                    p != "-" && !samx_core::remote::is_url(p) && Path::new(p).is_file()
                });
            if reopenable {
                let input = if let Some(cursor) = &self.bytes_cursor {
                    SeekableInput::Custom(Box::new(cursor.clone()))
                } else {
                    open_input_from_source(self.filename.as_deref(), None, None).map_err(io_err)?
                };
                let (mut reader, _, _) = open_seq_reader(
                    input,
                    Some(self.format),
                    self.reference_filename.as_deref(),
                    self.filename.as_deref().unwrap_or("-"),
                    extra_threads(self.threads),
                )
                .map_err(io_err)?;
                let index = build_name_offsets(&mut reader, &self.header)?;
                if !self.multiple_iterators {
                    parent_reader.reset().map_err(io_err)?;
                }
                return Ok(index);
            }
            // A seekable Python stream can use offsets too; its live reader
            // is serialized with the parent rather than snapshotting all reads.
            // Probe the underlying input before any decoder is opened: probing
            // RawBamReader::seek here would discard its buffered records even
            // when a nonseekable Python stream rejects that seek.
            if self.seekable {
                parent_reader.reset().map_err(io_err)?;
                let result = build_name_offsets(parent_reader, &self.header);
                let reset = parent_reader.reset().map_err(io_err);
                let index = result?;
                reset?;
                return Ok(index);
            }
            let mut map: HashMap<Vec<u8>, Vec<Bam>> = HashMap::new();
            while let Some(bam) = parent_reader
                .next_bam(&self.header)
                .map_err(stream_io_err)?
            {
                map.entry(bam.qname().to_vec()).or_default().push(bam);
            }
            Ok(NameIndex::Records(map))
        })?;
        *self
            .index
            .lock_py_attached(py)
            .unwrap_or_else(|e| e.into_inner()) = Some(index);
        Ok(())
    }

    fn find(&self, py: Python<'_>, query_name: &str) -> PyResult<PyAlignmentIterator> {
        let source = py.detach(|| {
            let _parent = lock_no_reenter_detached(
                &self.parent_state,
                &self.lock_owner_tid,
                "AlignmentFile",
            )?;
            if _parent.is_none() {
                return Err(closed_err());
            }
            let guard = self.index.lock().unwrap_or_else(|e| e.into_inner());
            let map = guard
                .as_ref()
                .ok_or_else(|| PyValueError::new_err("index has not been built yet"))?;
            let missing =
                || PyKeyError::new_err(format!("query_name '{query_name}' not found in index"));
            let open = || -> PyResult<SeqReader> {
                let input = if let Some(cursor) = &self.bytes_cursor {
                    SeekableInput::Custom(Box::new(cursor.clone()))
                } else {
                    open_input_from_source(self.filename.as_deref(), None, self.py_file.as_ref())
                        .map_err(io_err)?
                };
                Ok(open_seq_reader(
                    input,
                    Some(self.format),
                    self.reference_filename.as_deref(),
                    self.filename.as_deref().unwrap_or("-"),
                    extra_threads(self.threads),
                )
                .map_err(io_err)?
                .0)
            };
            let reopenable = self.bytes_cursor.is_some()
                || self.filename.as_deref().is_some_and(|p| {
                    p != "-" && !samx_core::remote::is_url(p) && Path::new(p).is_file()
                });
            if !reopenable {
                let offsets = match map {
                    NameIndex::Offsets(map) => Some(
                        map.get(query_name.as_bytes())
                            .ok_or_else(missing)?
                            .iter()
                            .map(|&offset| (offset, None))
                            .collect(),
                    ),
                    NameIndex::CramOffsets(map) => Some(
                        map.get(query_name.as_bytes())
                            .ok_or_else(missing)?
                            .iter()
                            .map(|&(offset, ordinal)| (offset, Some(ordinal)))
                            .collect(),
                    ),
                    NameIndex::Records(_) => None,
                };
                if let Some(offsets) = offsets {
                    return Ok(IterSource::ParentOffsets {
                        state: Arc::clone(&self.parent_state),
                        offsets,
                        cached_offset: None,
                        cached_records: Vec::new(),
                        header: Arc::clone(&self.header),
                    });
                }
            }
            Ok(match map {
                NameIndex::Records(map) => IterSource::Buffered {
                    items: map
                        .get(query_name.as_bytes())
                        .ok_or_else(missing)?
                        .iter()
                        .cloned()
                        .collect(),
                    header: Arc::clone(&self.header),
                },
                NameIndex::Offsets(map) => IterSource::Offsets {
                    offsets: map
                        .get(query_name.as_bytes())
                        .ok_or_else(missing)?
                        .iter()
                        .copied()
                        .collect(),
                    reader: open()?,
                    header: Arc::clone(&self.header),
                },
                NameIndex::CramOffsets(map) => {
                    let offsets = map
                        .get(query_name.as_bytes())
                        .ok_or_else(missing)?
                        .iter()
                        .copied()
                        .collect();
                    let SeqReader::Cram(reader) = open()? else {
                        unreachable!("CRAM offsets require CRAM reader");
                    };
                    IterSource::CramOffsets {
                        reader,
                        offsets,
                        cached_offset: None,
                        cached_records: Vec::new(),
                        header: Arc::clone(&self.header),
                    }
                }
            })
        })?;
        let mut iter =
            PyAlignmentIterator::from_source(source, Some(Arc::clone(&self.parent_state)));
        iter.lock_owner_tid = Arc::clone(&self.lock_owner_tid);
        iter.owner = self.owner.as_ref().map(|o| o.clone_ref(py));
        Ok(iter)
    }
}

fn build_name_offsets(reader: &mut SeqReader, header: &Header) -> PyResult<NameIndex> {
    if let SeqReader::Cram(state) = reader {
        let mut map: HashMap<Vec<u8>, Vec<(u64, u32)>> = HashMap::new();
        loop {
            let offset = state.reader.seek(SeekFrom::Current(0)).map_err(io_err)?;
            let Some(batch) = state.read_batch(header).map_err(stream_io_err)? else {
                break;
            };
            for (ordinal, bam) in batch.into_iter().enumerate() {
                let ordinal = u32::try_from(ordinal)
                    .map_err(|_| PyOSError::new_err("CRAM container has too many records"))?;
                map.entry(bam.qname().to_vec())
                    .or_default()
                    .push((offset, ordinal));
            }
        }
        Ok(NameIndex::CramOffsets(map))
    } else {
        let mut map: HashMap<Vec<u8>, Vec<u64>> = HashMap::new();
        loop {
            let offset = reader.tell().map_err(io_err)? as u64;
            let Some(bam) = reader.next_bam(header).map_err(stream_io_err)? else {
                break;
            };
            map.entry(bam.qname().to_vec()).or_default().push(offset);
        }
        Ok(NameIndex::Offsets(map))
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.py()
        .import("atexit")?
        .call_method1("register", (m.getattr("_flush_open_writers")?,))?;
    m.add_class::<PyAlignmentFile>()?;
    m.add_class::<PyAlignmentIterator>()?;
    m.add_class::<PyIndexedReads>()?;
    Ok(())
}
