//! `FastxFile` & `FastqProxy` PyO3 bindings (Phase 1D).
//!
//! Reads plain, BGZF (via `samx_core::index::bgzf::Reader`), and plain gzip
//! (via `flate2::read::MultiGzDecoder`) FASTA and FASTQ files while preserving
//! read names, comments, sequences, and quality strings matching `pysam 0.24.1`.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::Mutex;

use flate2::read::MultiGzDecoder;
use pyo3::class::gc::{PyTraverseError, PyVisit};
use pyo3::exceptions::{PyFileNotFoundError, PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyAny, PyBytes, PyType};

static ARRAY_TYPE: PyOnceLock<Py<PyType>> = PyOnceLock::new();

fn py_uint8_array(py: Python<'_>, raw: &[u8]) -> PyResult<Py<PyAny>> {
    let cls = ARRAY_TYPE
        .get_or_try_init(py, || {
            let mod_ = py.import("array")?;
            let cls = mod_.getattr("array")?.cast_into::<PyType>()?;
            Ok::<_, PyErr>(cls.unbind())
        })?
        .bind(py);
    let arr = cls.call1(("B",))?;
    if !raw.is_empty() {
        arr.call_method1("frombytes", (PyBytes::new(py, raw),))?;
    }
    Ok(arr.unbind())
}

fn extract_path(obj: &Bound<'_, PyAny>) -> PyResult<String> {
    if let Ok(s) = obj.extract::<String>() {
        return Ok(s);
    }
    if let Ok(b) = obj.cast::<PyBytes>() {
        return String::from_utf8(b.as_bytes().to_vec())
            .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
    }
    let py = obj.py();
    let fspath = py.import("os")?.call_method1("fspath", (obj,))?;
    if let Ok(s) = fspath.extract::<String>() {
        return Ok(s);
    }
    if let Ok(b) = fspath.cast::<PyBytes>() {
        return String::from_utf8(b.as_bytes().to_vec())
            .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
    }
    Err(PyValueError::new_err(
        "path must be str, bytes, or os.PathLike",
    ))
}

fn closed_err() -> PyErr {
    PyValueError::new_err("I/O operation on closed file")
}

fn read_line_stripped(r: &mut (dyn BufRead + Send), buf: &mut Vec<u8>) -> io::Result<bool> {
    buf.clear();
    let n = r.read_until(b'\n', buf)?;
    if n == 0 {
        return Ok(false);
    }
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    if buf.last() == Some(&b'\r') {
        buf.pop();
    }
    Ok(true)
}

fn split_header(line: &[u8]) -> (String, Option<String>) {
    let mut i = 0;
    while i < line.len() && !line[i].is_ascii_whitespace() {
        i += 1;
    }
    let name = String::from_utf8_lossy(&line[..i]).into_owned();
    if i < line.len() {
        i += 1;
    }
    let comment = if i < line.len() {
        Some(String::from_utf8_lossy(&line[i..]).into_owned())
    } else {
        None
    };
    (name, comment)
}

fn open_fastx_stream(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    file.seek(SeekFrom::Start(0))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        // MultiGzDecoder transparently handles plain gzip, multi-member gzip, and BGZF.
        Ok(Box::new(BufReader::with_capacity(
            64 * 1024,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(64 * 1024, file)))
    }
}

struct FastxReader {
    reader: Box<dyn BufRead + Send>,
    pending: Option<Vec<u8>>,
    buf: Vec<u8>,
}

impl FastxReader {
    fn open(path: &str) -> io::Result<Self> {
        Ok(Self {
            reader: open_fastx_stream(path)?,
            pending: None,
            buf: Vec::with_capacity(1024),
        })
    }

    fn next_record(&mut self) -> PyResult<Option<FastqState>> {
        // Obtain header line (skipping leading empty lines).
        let header = loop {
            if let Some(p) = self.pending.take() {
                if !p.is_empty() {
                    break p;
                }
                continue;
            }
            if !read_line_stripped(&mut *self.reader, &mut self.buf)
                .map_err(|e| PyOSError::new_err(e.to_string()))?
            {
                return Ok(None);
            }
            if !self.buf.is_empty() {
                break self.buf.clone();
            }
        };

        let is_fastq = match header.first() {
            Some(b'>') => false,
            Some(b'@') => true,
            Some(c) => {
                return Err(PyValueError::new_err(format!(
                    "expected '>' or '@' at start of FASTX record, got {:?}",
                    *c as char
                )));
            }
            None => return Ok(None),
        };

        let (name, comment) = split_header(&header[1..]);
        let mut seq = Vec::new();

        if !is_fastq {
            loop {
                if !read_line_stripped(&mut *self.reader, &mut self.buf)
                    .map_err(|e| PyOSError::new_err(e.to_string()))?
                {
                    break;
                }
                if matches!(self.buf.first(), Some(b'>' | b'@')) {
                    self.pending = Some(self.buf.clone());
                    break;
                }
                if !self.buf.is_empty() {
                    seq.extend_from_slice(&self.buf);
                }
            }
            Ok(Some(FastqState {
                name,
                sequence: String::from_utf8_lossy(&seq).into_owned(),
                comment,
                quality: None,
                is_fastq: false,
            }))
        } else {
            let mut saw_plus = false;
            loop {
                if !read_line_stripped(&mut *self.reader, &mut self.buf)
                    .map_err(|e| PyOSError::new_err(e.to_string()))?
                {
                    break;
                }
                if self.buf.first() == Some(&b'+') {
                    saw_plus = true;
                    break;
                }
                seq.extend_from_slice(&self.buf);
            }
            if !saw_plus {
                return Err(PyValueError::new_err(format!(
                    "truncated FASTQ record '{name}': missing '+' line"
                )));
            }
            let mut qual = Vec::with_capacity(seq.len());
            while qual.len() < seq.len() {
                if !read_line_stripped(&mut *self.reader, &mut self.buf)
                    .map_err(|e| PyOSError::new_err(e.to_string()))?
                {
                    return Err(PyValueError::new_err(format!(
                        "truncated FASTQ record '{name}': quality shorter than sequence"
                    )));
                }
                qual.extend_from_slice(&self.buf);
            }
            if qual.len() != seq.len() {
                return Err(PyValueError::new_err(format!(
                    "malformed FASTQ record '{name}': quality length ({}) != sequence length ({})",
                    qual.len(),
                    seq.len()
                )));
            }
            Ok(Some(FastqState {
                name,
                sequence: String::from_utf8_lossy(&seq).into_owned(),
                comment,
                quality: Some(String::from_utf8_lossy(&qual).into_owned()),
                is_fastq: true,
            }))
        }
    }
}

fn format_fastx_record(
    name: &str,
    sequence: &str,
    comment: Option<&str>,
    quality: Option<&str>,
    is_fastq: bool,
) -> String {
    let prefix = if is_fastq { '@' } else { '>' };
    if is_fastq {
        let q = quality.unwrap_or("");
        match comment {
            Some(c) => format!("{prefix}{name} {c}\n{sequence}\n+\n{q}"),
            None => format!("{prefix}{name}\n{sequence}\n+\n{q}"),
        }
    } else {
        match comment {
            Some(c) => format!("{prefix}{name} {c}\n{sequence}"),
            None => format!("{prefix}{name}\n{sequence}"),
        }
    }
}

fn quality_array_from_opt(
    py: Python<'_>,
    quality: Option<&str>,
    offset: i32,
) -> PyResult<Option<Py<PyAny>>> {
    let Some(qual) = quality else {
        return Ok(None);
    };
    let mut out = Vec::with_capacity(qual.len());
    for &b in qual.as_bytes() {
        let v = i32::from(b) - offset;
        if !(0..=255).contains(&v) {
            return Err(PyValueError::new_err(format!(
                "quality value {v} out of range for unsigned byte array"
            )));
        }
        out.push(v as u8);
    }
    py_uint8_array(py, &out).map(Some)
}

fn validate_set_sequence(
    sequence: Option<String>,
    quality: Option<String>,
) -> PyResult<(String, Option<String>)> {
    let Some(seq) = sequence else {
        return Err(PyValueError::new_err("sequence cannot be None"));
    };
    if let Some(ref q) = quality
        && q.len() != seq.len()
    {
        return Err(PyValueError::new_err(format!(
            "quality length ({}) != sequence length ({})",
            q.len(),
            seq.len()
        )));
    }
    Ok((seq, quality))
}

#[derive(Clone, Debug)]
struct FastqState {
    name: String,
    sequence: String,
    comment: Option<String>,
    quality: Option<String>,
    is_fastq: bool,
}

#[pyclass(name = "FastqProxy", module = "pysamx", frozen)]
#[derive(Debug)]
pub struct PyFastqProxy {
    inner: Mutex<FastqState>,
}

impl Clone for PyFastqProxy {
    fn clone(&self) -> Self {
        Self {
            inner: Mutex::new(self.snapshot()),
        }
    }
}

impl PyFastqProxy {
    fn snapshot(&self) -> FastqState {
        self.inner.lock().unwrap_or_else(|p| p.into_inner()).clone()
    }
    fn overwrite_from(&self, other: FastqState) {
        *self.inner.lock().unwrap_or_else(|p| p.into_inner()) = other;
    }
}

#[pymethods]
impl PyFastqProxy {
    #[new]
    fn new() -> PyResult<Self> {
        Err(PyValueError::new_err(
            "FastqProxy cannot be instantiated directly; use FastxRecord",
        ))
    }

    #[staticmethod]
    fn _from_state(state: (String, String, Option<String>, Option<String>, bool)) -> Self {
        Self {
            inner: Mutex::new(FastqState {
                name: state.0,
                sequence: state.1,
                comment: state.2,
                quality: state.3,
                is_fastq: state.4,
            }),
        }
    }

    fn __copy__(&self) -> Self {
        self.clone()
    }

    fn __getstate__(&self) -> (String, String, Option<String>, Option<String>, bool) {
        let s = self.snapshot();
        (s.name, s.sequence, s.comment, s.quality, s.is_fastq)
    }

    fn __setstate__(&self, state: (String, String, Option<String>, Option<String>, bool)) {
        self.overwrite_from(FastqState {
            name: state.0,
            sequence: state.1,
            comment: state.2,
            quality: state.3,
            is_fastq: state.4,
        });
    }

    fn __reduce__(slf: Bound<'_, Self>, py: Python<'_>) -> PyResult<Py<pyo3::types::PyTuple>> {
        let state = slf.get().__getstate__();
        let ctor = slf.get_type().getattr("_from_state")?;
        Ok((ctor, (state,)).into_pyobject(py)?.unbind())
    }

    #[getter]
    fn name(&self) -> String {
        self.snapshot().name
    }
    #[getter]
    fn sequence(&self) -> String {
        self.snapshot().sequence
    }
    #[getter]
    fn comment(&self) -> Option<String> {
        self.snapshot().comment
    }
    #[getter]
    fn quality(&self) -> Option<String> {
        self.snapshot().quality
    }

    fn set_name(&self, name: Option<String>) -> PyResult<()> {
        let name = name.ok_or_else(|| PyValueError::new_err("name cannot be None"))?;
        self.inner.lock().unwrap_or_else(|p| p.into_inner()).name = name;
        Ok(())
    }

    #[pyo3(signature = (sequence, quality=None))]
    fn set_sequence(&self, sequence: Option<String>, quality: Option<String>) -> PyResult<()> {
        let (sequence, quality) = validate_set_sequence(sequence, quality)?;
        let mut s = self.inner.lock().unwrap_or_else(|p| p.into_inner());
        s.is_fastq = quality.is_some();
        s.sequence = sequence;
        s.quality = quality;
        Ok(())
    }

    fn set_comment(&self, comment: Option<String>) {
        self.inner.lock().unwrap_or_else(|p| p.into_inner()).comment = comment;
    }

    #[pyo3(signature = (offset=33))]
    fn get_quality_array(&self, py: Python<'_>, offset: i32) -> PyResult<Option<Py<PyAny>>> {
        quality_array_from_opt(py, self.snapshot().quality.as_deref(), offset)
    }

    fn __str__(&self) -> String {
        let s = self.snapshot();
        format_fastx_record(
            &s.name,
            &s.sequence,
            s.comment.as_deref(),
            s.quality.as_deref(),
            s.is_fastq,
        )
    }
    fn __repr__(&self) -> String {
        self.__str__()
    }
}

#[pyclass(name = "FastxRecord", module = "pysamx")]
#[derive(Clone, Debug, Default)]
pub struct PyFastxRecord {
    name: Option<String>,
    sequence: Option<String>,
    comment: Option<String>,
    quality: Option<String>,
}

#[pymethods]
impl PyFastxRecord {
    #[new]
    #[pyo3(signature = (name=None, sequence=None, comment=None, quality=None))]
    fn new(
        name: Option<String>,
        sequence: Option<String>,
        comment: Option<String>,
        quality: Option<String>,
    ) -> PyResult<Self> {
        if let (Some(s), Some(q)) = (&sequence, &quality)
            && q.len() != s.len()
        {
            return Err(PyValueError::new_err(format!(
                "quality length ({}) != sequence length ({})",
                q.len(),
                s.len()
            )));
        }
        Ok(Self {
            name,
            sequence,
            comment,
            quality,
        })
    }

    fn __copy__(&self) -> Self {
        self.clone()
    }

    fn __getstate__(
        &self,
    ) -> (
        Option<String>,
        Option<String>,
        Option<String>,
        Option<String>,
    ) {
        (
            self.name.clone(),
            self.sequence.clone(),
            self.comment.clone(),
            self.quality.clone(),
        )
    }

    fn __setstate__(
        &mut self,
        state: (
            Option<String>,
            Option<String>,
            Option<String>,
            Option<String>,
        ),
    ) {
        self.name = state.0;
        self.sequence = state.1;
        self.comment = state.2;
        self.quality = state.3;
    }

    fn __reduce__(slf: Bound<'_, Self>, py: Python<'_>) -> PyResult<Py<pyo3::types::PyTuple>> {
        let state = slf.borrow().__getstate__();
        let cls = slf.get_type();
        let empty = pyo3::types::PyTuple::empty(py);
        Ok((cls, empty, state).into_pyobject(py)?.unbind())
    }

    #[getter]
    fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    #[getter]
    fn sequence(&self) -> Option<&str> {
        self.sequence.as_deref()
    }

    #[getter]
    fn comment(&self) -> Option<&str> {
        self.comment.as_deref()
    }

    #[getter]
    fn quality(&self) -> Option<&str> {
        self.quality.as_deref()
    }

    fn set_name(&mut self, name: Option<String>) -> PyResult<()> {
        let Some(name) = name else {
            return Err(PyValueError::new_err("name cannot be None"));
        };
        self.name = Some(name);
        Ok(())
    }

    #[pyo3(signature = (sequence, quality=None))]
    fn set_sequence(&mut self, sequence: Option<String>, quality: Option<String>) -> PyResult<()> {
        let (seq, qual) = validate_set_sequence(sequence, quality)?;
        self.sequence = Some(seq);
        self.quality = qual;
        Ok(())
    }

    fn set_comment(&mut self, comment: Option<String>) {
        self.comment = comment;
    }

    #[pyo3(signature = (offset=33))]
    fn get_quality_array(&self, py: Python<'_>, offset: i32) -> PyResult<Option<Py<PyAny>>> {
        quality_array_from_opt(py, self.quality.as_deref(), offset)
    }

    fn __str__(&self) -> PyResult<String> {
        let Some(ref name) = self.name else {
            return Err(PyValueError::new_err("FastxRecord name is not set"));
        };
        let Some(ref seq) = self.sequence else {
            return Err(PyValueError::new_err("FastxRecord sequence is not set"));
        };
        Ok(format_fastx_record(
            name,
            seq,
            self.comment.as_deref(),
            self.quality.as_deref(),
            self.quality.is_some(),
        ))
    }

    fn __repr__(&self) -> PyResult<String> {
        self.__str__()
    }
}

#[pyclass(name = "FastxFile", module = "pysamx", subclass)]
pub struct PyFastxFile {
    filename: String,
    persist: bool,
    current_proxy: Mutex<Option<Py<PyFastqProxy>>>,
    inner: Mutex<Option<FastxReader>>,
}

#[pymethods]
impl PyFastxFile {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        let guard = self.current_proxy.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(proxy) = &*guard {
            visit.call(proxy)?;
        }
        Ok(())
    }
    fn __clear__(&self) {
        let old = {
            self.current_proxy
                .lock()
                .unwrap_or_else(|p| p.into_inner())
                .take()
        };
        drop(old);
    }

    #[new]
    #[pyo3(signature = (filename, persist=true))]
    fn new(filename: &Bound<'_, PyAny>, persist: bool) -> PyResult<Self> {
        let path = extract_path(filename)?;
        if !Path::new(&path).exists() {
            return Err(PyFileNotFoundError::new_err(format!(
                "file `{path}` not found"
            )));
        }
        let reader = FastxReader::open(&path)
            .map_err(|e| PyOSError::new_err(format!("could not open `{path}`: {e}")))?;
        Ok(Self {
            filename: path,
            persist,
            current_proxy: Mutex::new(None),
            inner: Mutex::new(Some(reader)),
        })
    }

    #[getter]
    fn filename(&self) -> &str {
        &self.filename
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
        drop(guard);
        let old = self
            .current_proxy
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .take();
        drop(old);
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

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<Py<PyFastqProxy>>> {
        let next = {
            let mut guard = self
                .inner
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            let reader = guard.as_mut().ok_or_else(closed_err)?;
            reader.next_record()?
        };
        let Some(rec) = next else {
            return Ok(None);
        };
        if self.persist {
            return Ok(Some(Py::new(
                py,
                PyFastqProxy {
                    inner: Mutex::new(rec),
                },
            )?));
        }
        // GC traverses current_proxy, so never allocate, detach, or decref
        // Python objects while holding it.
        {
            let guard = self.current_proxy.lock().unwrap_or_else(|p| p.into_inner());
            if let Some(existing) = &*guard {
                existing.get().overwrite_from(rec);
                return Ok(Some(existing.clone_ref(py)));
            }
        }
        let proxy = Py::new(
            py,
            PyFastqProxy {
                inner: Mutex::new(rec),
            },
        )?;
        let raced_record = proxy.get().snapshot();
        let result = {
            let mut guard = self.current_proxy.lock().unwrap_or_else(|p| p.into_inner());
            if let Some(existing) = &*guard {
                existing.get().overwrite_from(raced_record);
                existing.clone_ref(py)
            } else {
                *guard = Some(proxy.clone_ref(py));
                proxy.clone_ref(py)
            }
        };
        drop(proxy);
        Ok(Some(result))
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyFastxFile>()?;
    m.add_class::<PyFastqProxy>()?;
    m.add_class::<PyFastxRecord>()?;
    Ok(())
}
