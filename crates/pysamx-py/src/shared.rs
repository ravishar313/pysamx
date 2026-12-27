//! Lead-owned shared helpers across `pysamx-py` modules:
//! - `io::Error` -> Python exception mapping
//! - `Bam` construction, serialization, and `RecordBuf` conversion

use std::collections::HashMap;
use std::io;
use std::ops::{Deref, DerefMut};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, LazyLock, Mutex, MutexGuard, Weak};

use noodles::bam;
use noodles::sam::alignment::RecordBuf;
use pyo3::exceptions::{
    PyFileNotFoundError, PyOSError, PyPermissionError, PyRuntimeError, PyValueError,
};
use pyo3::prelude::*;
use pyo3::sync::MutexExt;
use pyo3::{PyTraverseError, PyVisit};
use samx_core::header::Header;
use samx_core::pileup::bam::Bam;

/// Common base class for `AlignmentFile`, `VariantFile`, and `TabixFile`,
/// matching `pysam.HTSFile`.
#[pyclass(name = "HTSFile", module = "pysamx", subclass)]
pub struct PyHTSFile;

impl PyHTSFile {
    #[inline]
    pub fn base() -> Self {
        Self
    }
}

#[pymethods]
impl PyHTSFile {
    #[new]
    fn new() -> Self {
        Self
    }
}

/// Dual boolean/callable matching `pysam.libchtslib.CallableValue`:
/// works both as a truthy/falsy attribute (`if f.is_open:`, `f.is_open == True`)
/// and as a zero-argument callable (`f.is_open()`).
#[pyclass(name = "_CallableBool", module = "pysamx", frozen)]
#[derive(Clone, Copy)]
pub struct PyCallableBool {
    value: bool,
}

impl PyCallableBool {
    #[inline]
    pub fn new(value: bool) -> Self {
        Self { value }
    }
}

#[pymethods]
impl PyCallableBool {
    fn __bool__(&self) -> bool {
        self.value
    }

    fn __call__(&self) -> bool {
        self.value
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> PyResult<bool> {
        if let Ok(cb) = other.extract::<PyRef<'_, PyCallableBool>>() {
            return Ok(self.value == cb.value);
        }
        other.eq(self.value)
    }

    fn __repr__(&self) -> &'static str {
        if self.value { "True" } else { "False" }
    }
}

/// Contain panics inside third-party index decoders/queries (e.g. corrupt
/// `.bai`/`.csi`/`.tbi` files in `noodles-csi`) as `io::ErrorKind::InvalidData`.
pub fn catch_index<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    pysamx_core::tabix::catch_index_silent(f)
}

/// Pre-validate local `.bai`/`.csi` counts against remaining bytes before
/// delegating to `samx_core::rawbam::load_index`, preventing inflated `n_bin`
/// allocations on corrupt index files.
pub fn load_bam_index(
    path: &str,
    explicit: Option<&str>,
) -> io::Result<Box<dyn noodles::csi::BinningIndex>> {
    if !samx_core::remote::is_url(path) && !explicit.is_some_and(samx_core::remote::is_url) {
        let idx_path = match explicit {
            Some(e) => Some(std::path::PathBuf::from(e)),
            None => samx_core::region::find_index(path, ".bai"),
        };
        if let Some(p) = idx_path {
            let bytes = std::fs::read(&p)?;
            pysamx_core::tabix::validate_tbi_csi_bytes(&bytes)?;
        }
    }
    catch_index(|| samx_core::rawbam::load_index(path, explicit))
}

type WriterFlusher = Box<dyn FnOnce(Python<'_>) + Send>;

/// GC-visible owner for Python file-like stream adapters.
///
/// Rust I/O adapters keep only `Weak<Py<PyAny>>` so reference cycles can be
/// collected by Python's cyclic GC. An optional `on_clear` callback flushes
/// any open writer BEFORE `self.obj` is dropped if GC breaks the cycle through
/// `PyStreamOwner` first.
#[pyclass(name = "_StreamOwner", module = "pysamx")]
pub struct PyStreamOwner {
    obj: Option<Arc<Py<PyAny>>>,
    on_clear: Mutex<Option<WriterFlusher>>,
}

impl PyStreamOwner {
    pub fn new(obj: Arc<Py<PyAny>>) -> Self {
        Self {
            obj: Some(obj),
            on_clear: Mutex::new(None),
        }
    }

    pub fn downgrade(&self) -> Option<Weak<Py<PyAny>>> {
        self.obj.as_ref().map(Arc::downgrade)
    }

    pub fn set_on_clear(&self, cb: WriterFlusher) {
        *self.on_clear.lock().unwrap_or_else(|e| e.into_inner()) = Some(cb);
    }

    pub fn clear_on_clear(&self) {
        let _ = self
            .on_clear
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take();
    }
}

#[pymethods]
impl PyStreamOwner {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(obj) = &self.obj {
            visit.call(obj.as_ref())?;
        }
        Ok(())
    }

    fn __clear__(&mut self, py: Python<'_>) {
        if let Some(cb) = self
            .on_clear
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take()
        {
            let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| cb(py)));
        }
        self.obj = None;
    }
}

static NEXT_WRITER_ID: AtomicU64 = AtomicU64::new(1);
static OPEN_WRITERS: LazyLock<Mutex<HashMap<u64, WriterFlusher>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

/// Register an atexit flusher for an open write-mode handle. The closure must
/// only hold weak references so normal GC and `Drop` are never prevented.
pub fn register_open_writer(cb: WriterFlusher) -> u64 {
    let id = NEXT_WRITER_ID.fetch_add(1, Ordering::Relaxed);
    OPEN_WRITERS
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .insert(id, cb);
    id
}

/// Remove a previously registered writer flusher on explicit `close()` or `Drop`.
pub fn unregister_open_writer(id: u64) {
    if id != 0 {
        OPEN_WRITERS
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .remove(&id);
    }
}

/// Flush all still-open registered writers during Python `atexit` while Python
/// file-like objects are still alive.
pub fn flush_all_open_writers(py: Python<'_>) {
    let flushers: Vec<WriterFlusher> = {
        let mut map = OPEN_WRITERS.lock().unwrap_or_else(|e| e.into_inner());
        map.drain().map(|(_, cb)| cb).collect()
    };
    for cb in flushers {
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| cb(py)));
    }
}

static NEXT_THREAD_ID: AtomicU64 = AtomicU64::new(1);
thread_local! {
    static LOCAL_THREAD_ID: u64 = NEXT_THREAD_ID.fetch_add(1, Ordering::Relaxed);
}

#[inline]
pub fn current_thread_id() -> u64 {
    LOCAL_THREAD_ID.with(|id| *id)
}

/// RAII guard for a `Mutex` that tracks its owning thread ID to prevent
/// single-thread re-entrant hangs inside Python file-like I/O callbacks.
pub struct TrackedGuard<'a, T> {
    guard: MutexGuard<'a, T>,
    owner_tid: &'a AtomicU64,
}

impl<T> Deref for TrackedGuard<'_, T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.guard
    }
}

impl<T> DerefMut for TrackedGuard<'_, T> {
    fn deref_mut(&mut self) -> &mut T {
        &mut self.guard
    }
}

impl<T> Drop for TrackedGuard<'_, T> {
    fn drop(&mut self) {
        self.owner_tid.store(0, Ordering::Release);
    }
}

/// Acquire `mutex` while attached to Python, failing fast with `RuntimeError`
/// if the current thread already holds it (re-entrant file-like callback).
pub fn lock_no_reenter<'a, T>(
    mutex: &'a Mutex<T>,
    owner_tid: &'a AtomicU64,
    py: Python<'_>,
    class_name: &str,
) -> PyResult<TrackedGuard<'a, T>> {
    let me = current_thread_id();
    if owner_tid.load(Ordering::Acquire) == me {
        return Err(PyRuntimeError::new_err(format!(
            "reentrant call inside {class_name}"
        )));
    }
    let guard = mutex
        .lock_py_attached(py)
        .unwrap_or_else(|e| e.into_inner());
    owner_tid.store(me, Ordering::Release);
    Ok(TrackedGuard { guard, owner_tid })
}

/// Acquire `mutex` while detached from Python, failing fast with `RuntimeError`
/// if the current thread already holds it.
pub fn lock_no_reenter_detached<'a, T>(
    mutex: &'a Mutex<T>,
    owner_tid: &'a AtomicU64,
    class_name: &str,
) -> PyResult<TrackedGuard<'a, T>> {
    let me = current_thread_id();
    if owner_tid.load(Ordering::Acquire) == me {
        return Err(PyRuntimeError::new_err(format!(
            "reentrant call inside {class_name}"
        )));
    }
    let guard = mutex.lock().unwrap_or_else(|e| e.into_inner());
    owner_tid.store(me, Ordering::Release);
    Ok(TrackedGuard { guard, owner_tid })
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyHTSFile>()?;
    m.add_class::<PyCallableBool>()?;
    m.add_class::<PyStreamOwner>()?;
    Ok(())
}

/// Return whether `path` is a remote URL, including htslib's `s3+http://` / `s3+https://` aliases.
pub fn is_remote_url(path: &str) -> bool {
    samx_core::remote::is_url(path)
        || path.starts_with("s3+http://")
        || path.starts_with("s3+https://")
}

/// Normalize htslib-style `s3+http://` / `s3+https://` URLs (and `HTS_S3_HOST` /
/// `HTS_S3_ADDRESS_STYLE` overrides) into URLs accepted by `samx_core::remote`.
pub fn resolve_remote_url(raw: &str) -> String {
    let (scheme, rest) = if let Some(r) = raw.strip_prefix("s3+http://") {
        ("http", r)
    } else if let Some(r) = raw.strip_prefix("s3+https://") {
        ("https", r)
    } else {
        return raw.to_owned();
    };
    let rest = match rest.split_once('@') {
        Some((creds, after)) if !creds.contains('/') => after,
        _ => rest,
    };
    let host = std::env::var("HTS_S3_HOST").ok().filter(|v| !v.is_empty());
    let path_style = std::env::var("HTS_S3_ADDRESS_STYLE")
        .ok()
        .is_some_and(|v| v.eq_ignore_ascii_case("path"));
    if let Some(host) = host {
        let host = host.trim_end_matches('/');
        if path_style {
            return format!("{scheme}://{host}/{rest}");
        }
        if let Some((bucket, key)) = rest.split_once('/') {
            return format!("{scheme}://{bucket}.{host}/{key}");
        }
        return format!("{scheme}://{host}/{rest}");
    }
    if scheme == "https" {
        return format!("s3://{rest}");
    }
    if path_style {
        format!("http://s3.amazonaws.com/{rest}")
    } else if let Some((bucket, key)) = rest.split_once('/') {
        format!("http://{bucket}.s3.amazonaws.com/{key}")
    } else {
        format!("http://s3.amazonaws.com/{rest}")
    }
}

/// Map Rust `io::Error` to idiomatic Python exceptions matching `pysam`.
pub fn io_err(e: io::Error) -> PyErr {
    match e.kind() {
        io::ErrorKind::NotFound => PyFileNotFoundError::new_err(e.to_string()),
        io::ErrorKind::PermissionDenied => PyPermissionError::new_err(e.to_string()),
        io::ErrorKind::InvalidInput | io::ErrorKind::InvalidData => {
            PyValueError::new_err(e.to_string())
        }
        _ => PyOSError::new_err(e.to_string()),
    }
}

/// Map remote URL open errors to `OSError(errno.EINVAL, ...)` for malformed URLs
/// (matching `htslib` / `pysam`'s `test_remote_GCS` contract).
pub fn remote_io_err(path: &str, e: io::Error) -> PyErr {
    if is_remote_url(path) && e.kind() == io::ErrorKind::InvalidInput {
        // EINVAL is 22 on Linux, macOS, and Windows MSVCRT.
        return PyOSError::new_err((22i32, e.to_string()));
    }
    io_err(e)
}

/// Construct an empty valid `Bam` matching `pysam.AlignedSegment()` defaults
/// (`tid=-1, pos=-1, mapq=0, flag=0, mtid=-1, mpos=-1, tlen=0, qname=""`).
pub fn empty_bam() -> Bam {
    let mut data = vec![0u8; 33]; // 32-byte core + 1-byte NUL qname
    data[0..4].copy_from_slice(&(-1i32).to_le_bytes()); // tid
    data[4..8].copy_from_slice(&(-1i32).to_le_bytes()); // pos
    data[8] = 1; // l_read_name (includes trailing NUL)
    data[9] = 0; // mapq
    // bin = 4680 (unmapped at pos -1), n_cigar = 0, flag = 0, l_seq = 0
    data[10..12].copy_from_slice(&4680u16.to_le_bytes());
    data[20..24].copy_from_slice(&(-1i32).to_le_bytes()); // mtid
    data[24..28].copy_from_slice(&(-1i32).to_le_bytes()); // mpos
    data[28..32].copy_from_slice(&0i32.to_le_bytes()); // tlen
    data[32] = 0; // NUL terminator
    let mut b = Bam::default();
    b.load(data).expect("empty BAM is always valid");
    b
}

/// Compute htslib `bam_reg2bin(beg, end)` for writing BAM records.
pub fn reg2bin(beg: i64, end: i64) -> u16 {
    if beg < 0 {
        return 4680;
    }
    let end = (end - 1).max(beg);
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if beg >> 26 == end >> 26 {
        return (1 + (beg >> 26)) as u16;
    }
    0
}

/// Build a valid raw BAM record (without leading `block_size`) from explicit components,
/// then load it into a `Bam`.
#[allow(clippy::too_many_arguments)]
pub fn build_bam(
    tid: i32,
    pos: i64,
    mapq: u8,
    flag: u16,
    mtid: i32,
    mpos: i64,
    tlen: i64,
    qname: &[u8],
    cigar: &[u32],
    seq_packed: &[u8],
    l_seq: usize,
    qual: &[u8],
    aux: &[u8],
) -> io::Result<Bam> {
    if qname.len() > 254 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "query_name exceeds 254 bytes",
        ));
    }
    let l_read_name = qname.len() + 1;
    let needs_cg = cigar.len() > u16::MAX as usize;
    let rlen: i64 = if flag & 0x4 != 0 {
        0
    } else {
        cigar
            .iter()
            .filter(|&&c| samx_core::pileup::bam::cigar_type(c & 0xf) & 2 != 0)
            .map(|&c| i64::from(c >> 4))
            .sum()
    };
    let end = pos + if rlen == 0 { 1 } else { rlen };
    let bin = if pos < 0 { 4680 } else { reg2bin(pos, end) };

    let written_cigar: Vec<u32> = if needs_cg {
        vec![((l_seq as u32) << 4) | 4, ((rlen as u32) << 4) | 3]
    } else {
        cigar.to_vec()
    };
    let n_cigar = written_cigar.len() as u16;

    let mut data = Vec::with_capacity(
        32 + l_read_name + written_cigar.len() * 4 + seq_packed.len() + l_seq + aux.len() + 16,
    );
    data.extend_from_slice(&tid.to_le_bytes());
    data.extend_from_slice(
        &(pos.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32).to_le_bytes(),
    );
    data.push(l_read_name as u8);
    data.push(mapq);
    data.extend_from_slice(&bin.to_le_bytes());
    data.extend_from_slice(&n_cigar.to_le_bytes());
    data.extend_from_slice(&flag.to_le_bytes());
    data.extend_from_slice(&(l_seq as i32).to_le_bytes());
    data.extend_from_slice(&mtid.to_le_bytes());
    data.extend_from_slice(
        &(mpos.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32).to_le_bytes(),
    );
    data.extend_from_slice(
        &(tlen.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32).to_le_bytes(),
    );
    data.extend_from_slice(qname);
    data.push(0);
    for c in &written_cigar {
        data.extend_from_slice(&c.to_le_bytes());
    }
    data.extend_from_slice(seq_packed);
    if qual.len() == l_seq {
        data.extend_from_slice(qual);
    } else {
        data.resize(data.len() + l_seq, 0xff);
    }
    data.extend_from_slice(aux);
    if needs_cg {
        data.extend_from_slice(b"CGBI");
        data.extend_from_slice(&(cigar.len() as u32).to_le_bytes());
        for c in cigar {
            data.extend_from_slice(&c.to_le_bytes());
        }
    }
    let mut bam = Bam::default();
    bam.load(data)?;
    if pos > i64::from(i32::MAX) || mpos > i64::from(i32::MAX) || tlen.abs() > i64::from(i32::MAX) {
        bam.set_wide(pos, mpos, tlen);
    }
    Ok(bam)
}

/// Convert `Bam` back to on-disk BAM bytes (re-emitting `CG` tag if `cigar.len() > 65535`).
pub fn bam_to_disk_bytes(bam: &Bam) -> Vec<u8> {
    if bam.cigar.len() <= u16::MAX as usize {
        let mut out = bam.data.clone();
        // Refresh bin field in case pos/cigar/flag changed.
        let bin = if bam.pos() < 0 {
            4680u16
        } else {
            reg2bin(bam.pos(), bam.endpos())
        };
        out[10..12].copy_from_slice(&bin.to_le_bytes());
        out[12..14].copy_from_slice(&(bam.cigar.len() as u16).to_le_bytes());
        return out;
    }
    let rebuilt = build_bam(
        bam.tid(),
        bam.pos(),
        bam.mapq(),
        bam.flag(),
        bam.mtid(),
        bam.mpos(),
        bam.isize(),
        bam.qname(),
        &bam.cigar,
        bam.seq(),
        bam.l_qseq(),
        bam.qual(),
        bam.aux(),
    )
    .expect("valid Bam always serializes");
    // For needs_cg, Bam::load moved CG inline again, so serialize directly:
    let l_read_name = bam.qname().len() + 1;
    let l_seq = bam.l_qseq();
    let rlen = bam.rlen();
    let bin = if bam.pos() < 0 {
        4680u16
    } else {
        reg2bin(bam.pos(), bam.endpos())
    };
    let mut out = Vec::with_capacity(rebuilt.data.len() + 16);
    out.extend_from_slice(&bam.tid().to_le_bytes());
    out.extend_from_slice(&(bam.pos() as i32).to_le_bytes());
    out.push(l_read_name as u8);
    out.push(bam.mapq());
    out.extend_from_slice(&bin.to_le_bytes());
    out.extend_from_slice(&2u16.to_le_bytes());
    out.extend_from_slice(&bam.flag().to_le_bytes());
    out.extend_from_slice(&(l_seq as i32).to_le_bytes());
    out.extend_from_slice(&bam.mtid().to_le_bytes());
    out.extend_from_slice(&(bam.mpos() as i32).to_le_bytes());
    out.extend_from_slice(&(bam.isize() as i32).to_le_bytes());
    out.extend_from_slice(bam.qname());
    out.push(0);
    out.extend_from_slice(&(((l_seq as u32) << 4) | 4).to_le_bytes());
    out.extend_from_slice(&(((rlen as u32) << 4) | 3).to_le_bytes());
    out.extend_from_slice(bam.seq());
    out.extend_from_slice(bam.qual());
    out.extend_from_slice(bam.aux());
    out.extend_from_slice(b"CGBI");
    out.extend_from_slice(&(bam.cigar.len() as u32).to_le_bytes());
    for c in &bam.cigar {
        out.extend_from_slice(&c.to_le_bytes());
    }
    out
}

/// Convert a `noodles::sam::alignment::RecordBuf` (from CRAM/SAM readers) into a `Bam`.
pub fn record_buf_to_bam(header: &Header, rec: &RecordBuf) -> io::Result<Bam> {
    use noodles::sam::alignment::io::Write as _;
    let mut encoded = Vec::new();
    let mut writer = bam::io::Writer::from(&mut encoded);
    writer.write_alignment_record(header.parsed(), rec)?;
    if encoded.len() < 4 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "encoded BAM record shorter than block_size",
        ));
    }
    let mut raw = encoded.split_off(4);
    if rec.reference_sequence_id().is_none() {
        let flags = u16::from_le_bytes([raw[14], raw[15]]) | 4;
        raw[14..16].copy_from_slice(&flags.to_le_bytes());
    }
    let mut b = Bam::default();
    b.load(raw)?;
    Ok(b)
}

/// htslib discards RNAME for a SAM record with POS=0 and marks it unmapped.
/// Keep this normalization at the SAM parse boundary: BAM can retain a placed
/// unmapped record's reference id even when its position is absent.
pub(crate) fn sam_record_buf_to_bam(header: &Header, rec: &RecordBuf) -> io::Result<Bam> {
    let mut bam = record_buf_to_bam(header, rec)?;
    if rec.alignment_start().is_none() {
        bam.data[..4].copy_from_slice(&(-1i32).to_le_bytes());
        let flags = bam.flag() | 4;
        bam.data[14..16].copy_from_slice(&flags.to_le_bytes());
    }
    Ok(bam)
}

/// Convert a `Bam` into a `noodles::sam::alignment::RecordBuf` (for CRAM/SAM writers).
pub fn bam_to_record_buf(header: &Header, bam: &Bam) -> io::Result<RecordBuf> {
    let disk = bam_to_disk_bytes(bam);
    let mut framed = Vec::with_capacity(4 + disk.len());
    framed.extend_from_slice(&(disk.len() as u32).to_le_bytes());
    framed.extend_from_slice(&disk);
    let mut cursor = io::Cursor::new(&framed);
    let mut reader = bam::io::Reader::from(&mut cursor);
    let mut rec = RecordBuf::default();
    let n = reader.read_record_buf(header.parsed(), &mut rec)?;
    if n == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to decode BAM record",
        ));
    }
    Ok(rec)
}
