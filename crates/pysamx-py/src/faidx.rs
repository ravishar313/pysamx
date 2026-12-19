//! `FastaFile` PyO3 binding backed by `samx_core::faidx` (Phase 1D).

use std::path::Path;
use std::sync::Mutex;

use pyo3::exceptions::{PyFileNotFoundError, PyKeyError, PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes};
use samx_core::faidx::index::{Format, Index, read_fai};
use samx_core::faidx::{Faidx, FetchError};

const MAX_REMOTE_INDEX_BYTES: u64 = 256 << 20;
const MAX_REMOTE_FASTA_BYTES: u64 = 256 << 20;

fn extract_path(obj: &Bound<'_, PyAny>) -> PyResult<String> {
    if let Ok(s) = obj.extract::<String>() {
        return Ok(s);
    }
    if let Ok(b) = obj.cast::<PyBytes>() {
        return String::from_utf8(b.as_bytes().to_vec())
            .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
    }
    if let Ok(fspath) = obj.call_method0("__fspath__") {
        if let Ok(s) = fspath.extract::<String>() {
            return Ok(s);
        }
        if let Ok(b) = fspath.cast::<PyBytes>() {
            return String::from_utf8(b.as_bytes().to_vec())
                .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
        }
    }
    Err(PyValueError::new_err(
        "path must be str, bytes, or os.PathLike",
    ))
}

fn closed_err() -> PyErr {
    PyValueError::new_err("I/O operation on closed file")
}

fn append_url_ext(url: &str, ext: &str) -> String {
    match url.split_once('?') {
        Some((base, q)) => format!("{base}{ext}?{q}"),
        None => format!("{url}{ext}"),
    }
}

pub(crate) enum FastaBackend {
    Indexed(Faidx),
    /// Fallback for HTTP(S) servers that ignore `Range` headers (e.g. Python's
    /// `SimpleHTTPRequestHandler`). Only plain (uncompressed) FASTA is buffered in memory.
    Buffered {
        index: Index,
        data: Vec<u8>,
    },
}

impl FastaBackend {
    fn index(&self) -> &Index {
        match self {
            Self::Indexed(f) => &f.index,
            Self::Buffered { index, .. } => index,
        }
    }

    fn fetch_seq(&mut self, id: usize, beg: i64, stop: i64, filename: &str) -> PyResult<Vec<u8>> {
        match self {
            Self::Indexed(faidx) => {
                let name = faidx.index.name(id).to_vec();
                faidx
                    .fetch_seq64(&name, beg, stop - 1)
                    .map_err(|err| match err {
                        FetchError::NotFound => PyKeyError::new_err(format!(
                            "sequence '{}' not present",
                            String::from_utf8_lossy(&name)
                        )),
                        FetchError::Failed => {
                            PyOSError::new_err(format!("error fetching sequence from '{filename}'"))
                        }
                    })
            }
            Self::Buffered { index, data } => {
                let entry = &index.entries[id];
                let line_blen = entry.line_blen;
                if line_blen == 0 {
                    return Ok(Vec::new());
                }
                let line_len = line_blen.saturating_add(u64::from(entry.line_extra));
                let mut pos = beg.max(0) as u64;
                let end = (stop.max(0) as u64).min(entry.len);
                let mut out = Vec::with_capacity(end.saturating_sub(pos) as usize);
                while pos < end {
                    let line_idx = pos / line_blen;
                    let col = pos % line_blen;
                    let take = (line_blen - col).min(end - pos) as usize;
                    let byte_off = entry
                        .seq_offset
                        .saturating_add(line_idx.saturating_mul(line_len))
                        .saturating_add(col) as usize;
                    let slice = data.get(byte_off..byte_off + take).ok_or_else(|| {
                        PyOSError::new_err(format!("error fetching sequence from '{filename}'"))
                    })?;
                    out.extend_from_slice(slice);
                    pos += take as u64;
                }
                Ok(out)
            }
        }
    }

    fn parse_region(&self, reg: &[u8]) -> Option<(usize, i64, i64)> {
        match self {
            Self::Indexed(faidx) => faidx.parse_region(reg),
            Self::Buffered { index, .. } => {
                // Support `name`, `name:start-end`, `name:start`, and `{name}:start-end`.
                let s = std::str::from_utf8(reg).ok()?;
                let (name, rest) = if let Some(after_brace) = s.strip_prefix('{') {
                    let (n, r) = after_brace.split_once('}')?;
                    (n, r.strip_prefix(':'))
                } else if let Some((n, r)) = s.rsplit_once(':') {
                    if index.id(s.as_bytes()).is_some() {
                        (s, None)
                    } else {
                        (n, Some(r))
                    }
                } else {
                    (s, None)
                };
                let id = index.id(name.as_bytes())?;
                let len = index.entries[id].len as i64;
                let Some(range) = rest else {
                    return Some((id, 0, len));
                };
                if range.is_empty() {
                    return Some((id, 0, len));
                }
                if let Some((a, b)) = range.split_once('-') {
                    let beg1: i64 = a.replace(',', "").parse().ok()?;
                    if beg1 < 1 {
                        return None;
                    }
                    let end1: i64 = if b.is_empty() {
                        len
                    } else {
                        b.replace(',', "").parse().ok()?
                    };
                    if end1 < beg1 {
                        return None;
                    }
                    Some((id, beg1 - 1, end1))
                } else {
                    let beg1: i64 = range.replace(',', "").parse().ok()?;
                    if beg1 < 1 {
                        return None;
                    }
                    Some((id, beg1 - 1, len))
                }
            }
        }
    }
}

fn try_load_buffered_http(url: &str, fai: Option<&str>) -> Option<FastaBackend> {
    if !url.starts_with("http://") && !url.starts_with("https://") {
        return None;
    }
    let fai_url = match fai {
        Some(p) => p.to_string(),
        None => append_url_ext(url, ".fai"),
    };
    let fai_bytes = samx_core::io::read_bytes(&fai_url, MAX_REMOTE_INDEX_BYTES).ok()?;
    let index = read_fai(&fai_bytes, &fai_url, Format::Fasta).ok()?;
    let data = samx_core::io::read_bytes(url, MAX_REMOTE_FASTA_BYTES).ok()?;
    if data.starts_with(&[0x1f, 0x8b]) {
        return None;
    }
    Some(FastaBackend::Buffered { index, data })
}

#[pyclass(name = "FastaFile", module = "pysamx", subclass)]
pub struct PyFastaFile {
    pub(crate) filename: String,
    pub(crate) inner: Mutex<Option<FastaBackend>>,
}

impl PyFastaFile {
    pub(crate) fn filename_str(&self) -> &str {
        &self.filename
    }

    fn with_backend<T>(&self, f: impl FnOnce(&mut FastaBackend) -> PyResult<T>) -> PyResult<T> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let backend = guard.as_mut().ok_or_else(closed_err)?;
        f(backend)
    }
}

#[pymethods]
impl PyFastaFile {
    #[new]
    #[pyo3(signature = (filename, filepath_index=None, filepath_index_compressed=None))]
    fn new(
        py: Python<'_>,
        filename: &Bound<'_, PyAny>,
        filepath_index: Option<&Bound<'_, PyAny>>,
        filepath_index_compressed: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Self> {
        let path = extract_path(filename)?;
        let fai = filepath_index.map(extract_path).transpose()?;
        let gzi = filepath_index_compressed.map(extract_path).transpose()?;

        if !path.contains("://") && !Path::new(&path).exists() {
            return Err(PyFileNotFoundError::new_err(format!(
                "file `{path}` not found"
            )));
        }

        // Match upstream pysam (libcfaidx.pyx): explicit index paths must exist rather than
        // being auto-created.
        if let Some(ref fai_path) = fai
            && !fai_path.contains("://")
            && !Path::new(fai_path).exists()
        {
            return Err(PyOSError::new_err(format!(
                "filename {fai_path} does not exist"
            )));
        }
        if let Some(ref gzi_path) = gzi
            && !gzi_path.contains("://")
            && !Path::new(gzi_path).exists()
        {
            return Err(PyOSError::new_err(format!(
                "filename {gzi_path} does not exist"
            )));
        }

        let backend = py
            .detach(|| -> Result<FastaBackend, ()> {
                match Faidx::load3(&path, fai.as_deref(), gzi.as_deref(), Format::Fasta) {
                    Ok(faidx) => Ok(FastaBackend::Indexed(faidx)),
                    Err(()) => try_load_buffered_http(&path, fai.as_deref()).ok_or(()),
                }
            })
            .map_err(|()| PyOSError::new_err(format!("could not open `{path}`")))?;

        Ok(Self {
            filename: path,
            inner: Mutex::new(Some(backend)),
        })
    }

    #[getter]
    fn filename<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.filename.as_bytes())
    }

    #[getter]
    fn references(&self) -> PyResult<Vec<String>> {
        self.with_backend(|backend| {
            let idx = backend.index();
            let n = idx.entries.len();
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                out.push(String::from_utf8_lossy(idx.name(i)).into_owned());
            }
            Ok(out)
        })
    }

    #[getter]
    fn lengths(&self) -> PyResult<Vec<u64>> {
        self.with_backend(|backend| Ok(backend.index().entries.iter().map(|e| e.len).collect()))
    }

    #[getter]
    fn nreferences(&self) -> PyResult<usize> {
        self.with_backend(|backend| Ok(backend.index().entries.len()))
    }

    fn __len__(&self) -> PyResult<usize> {
        self.nreferences()
    }

    #[getter]
    fn closed(&self) -> bool {
        self.inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .is_none()
    }

    fn is_open(&self) -> bool {
        !self.closed()
    }

    fn close(&self) {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        *guard = None;
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __exit__(
        &self,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_val: Option<&Bound<'_, PyAny>>,
        _exc_tb: Option<&Bound<'_, PyAny>>,
    ) -> bool {
        self.close();
        false
    }

    fn __contains__(&self, reference: &str) -> PyResult<bool> {
        self.with_backend(|backend| Ok(backend.index().id(reference.as_bytes()).is_some()))
    }

    fn __getitem__(&self, py: Python<'_>, reference: &str) -> PyResult<String> {
        self.fetch(py, Some(reference), None, None, None)
    }

    fn get_reference_length(&self, reference: &str) -> PyResult<u64> {
        self.with_backend(|backend| {
            backend
                .index()
                .get(reference.as_bytes())
                .map(|e| e.len)
                .ok_or_else(|| PyKeyError::new_err(reference.to_string()))
        })
    }

    #[pyo3(signature = (reference=None, start=None, end=None, region=None))]
    fn fetch(
        &self,
        py: Python<'_>,
        reference: Option<&str>,
        start: Option<i64>,
        end: Option<i64>,
        region: Option<&str>,
    ) -> PyResult<String> {
        if reference.is_none() && region.is_none() {
            return Err(PyValueError::new_err("neither contig nor region are given"));
        }
        if region.is_some() && (reference.is_some() || start.is_some() || end.is_some()) {
            return Err(PyValueError::new_err(
                "cannot specify both contig/reference and region",
            ));
        }

        py.detach(|| {
            self.with_backend(|backend| {
                let (id, beg, stop) = if let Some(reg) = region {
                    let idx = backend.index();
                    if let Some(id) = idx.id(reg.as_bytes()) {
                        let len = (idx.entries[id].len as i64).max(0);
                        (id, 0, len)
                    } else if let Some((id, b, e)) = backend.parse_region(reg.as_bytes()) {
                        let len = (backend.index().entries[id].len as i64).max(0);
                        let b = b.clamp(0, len);
                        let e = e.clamp(0, len);
                        (id, b, e)
                    } else {
                        // Distinguish missing sequence (KeyError) from invalid coordinates (ValueError).
                        let name_part = if let Some(rest) = reg.strip_prefix('{') {
                            rest.split_once('}').map(|(n, _)| n).unwrap_or(reg)
                        } else if let Some((n, _)) = reg.rsplit_once(':') {
                            n
                        } else {
                            reg
                        };
                        if backend.index().id(name_part.as_bytes()).is_some() {
                            return Err(PyValueError::new_err(format!("invalid region '{reg}'")));
                        }
                        return Err(PyKeyError::new_err(format!(
                            "sequence '{name_part}' not present"
                        )));
                    }
                } else {
                    let ref_name = reference.expect("checked above");
                    if let Some(s) = start
                        && s < 0
                    {
                        return Err(PyValueError::new_err(format!("start out of range ({s})")));
                    }
                    if let (Some(s), Some(e)) = (start, end)
                        && e < s
                    {
                        return Err(PyValueError::new_err(format!(
                            "invalid coordinates: start ({s}) > stop ({e})"
                        )));
                    }
                    if start.is_none()
                        && let Some(e) = end
                        && e < 0
                    {
                        return Err(PyValueError::new_err(format!(
                            "invalid coordinates: start (0) > stop ({e})"
                        )));
                    }
                    let idx = backend.index();
                    let Some(id) = idx.id(ref_name.as_bytes()) else {
                        return Err(PyKeyError::new_err(format!(
                            "sequence '{ref_name}' not present"
                        )));
                    };
                    let len = (idx.entries[id].len as i64).max(0);
                    let b = start.unwrap_or(0).clamp(0, len);
                    let e = end.unwrap_or(len).clamp(0, len);
                    (id, b, e)
                };

                if beg >= stop {
                    return Ok(String::new());
                }

                let bytes = backend.fetch_seq(id, beg, stop, &self.filename)?;
                Ok(String::from_utf8_lossy(&bytes).into_owned())
            })
        })
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyFastaFile>()?;
    Ok(())
}
