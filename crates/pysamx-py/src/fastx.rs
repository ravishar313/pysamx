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
    while i < line.len() && line[i].is_ascii_whitespace() {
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

    fn next_record(&mut self) -> PyResult<Option<PyFastqProxy>> {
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
                if self.buf.first() == Some(&b'>') {
                    self.pending = Some(self.buf.clone());
                    break;
                }
                if !self.buf.is_empty() {
                    seq.extend_from_slice(&self.buf);
                }
            }
            Ok(Some(PyFastqProxy {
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
            Ok(Some(PyFastqProxy {
                name,
                sequence: String::from_utf8_lossy(&seq).into_owned(),
                comment,
                quality: Some(String::from_utf8_lossy(&qual).into_owned()),
                is_fastq: true,
            }))
        }
    }
}

#[pyclass(name = "FastqProxy", module = "pysamx")]
#[derive(Clone, Debug)]
pub struct PyFastqProxy {
    name: String,
    sequence: String,
    comment: Option<String>,
    quality: Option<String>,
    is_fastq: bool,
}

#[pymethods]
impl PyFastqProxy {
    #[new]
    #[pyo3(signature = (name="", sequence="", comment=None, quality=None))]
    fn new(
        name: &str,
        sequence: &str,
        comment: Option<String>,
        quality: Option<String>,
    ) -> Self {
        let is_fastq = quality.is_some();
        Self {
            name: name.to_owned(),
            sequence: sequence.to_owned(),
            comment,
            quality,
            is_fastq,
        }
    }

    fn __getstate__(
        &self,
    ) -> (String, String, Option<String>, Option<String>, bool) {
        (
            self.name.clone(),
            self.sequence.clone(),
            self.comment.clone(),
            self.quality.clone(),
            self.is_fastq,
        )
    }

    fn __setstate__(
        &mut self,
        state: (String, String, Option<String>, Option<String>, bool),
    ) {
        self.name = state.0;
        self.sequence = state.1;
        self.comment = state.2;
        self.quality = state.3;
        self.is_fastq = state.4;
    }

    fn __reduce__(
        slf: Bound<'_, Self>,
        py: Python<'_>,
    ) -> PyResult<Py<pyo3::types::PyTuple>> {
        let state = slf.borrow().__getstate__();
        let cls = slf.get_type();
        let empty = pyo3::types::PyTuple::empty(py);
        Ok((cls, empty, state).into_pyobject(py)?.unbind())
    }

    #[getter]
    fn name(&self) -> &str {
        &self.name
    }

    #[getter]
    fn sequence(&self) -> &str {
        &self.sequence
    }

    #[getter]
    fn comment(&self) -> Option<&str> {
        self.comment.as_deref()
    }

    #[getter]
    fn quality(&self) -> Option<&str> {
        self.quality.as_deref()
    }

    #[pyo3(signature = (offset=33))]
    fn get_quality_array(&self, py: Python<'_>, offset: i32) -> PyResult<Option<Py<PyAny>>> {
        let Some(ref qual) = self.quality else {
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

    fn __str__(&self) -> String {
        let prefix = if self.is_fastq { '@' } else { '>' };
        if self.is_fastq {
            let q = self.quality.as_deref().unwrap_or("");
            match &self.comment {
                Some(c) => format!("{prefix}{} {c}\n{}\n+\n{q}", self.name, self.sequence),
                None => format!("{prefix}{}\n{}\n+\n{q}", self.name, self.sequence),
            }
        } else {
            match &self.comment {
                Some(c) => format!("{prefix}{} {c}\n{}", self.name, self.sequence),
                None => format!("{prefix}{}\n{}", self.name, self.sequence),
            }
        }
    }

    fn __repr__(&self) -> String {
        self.__str__()
    }
}

#[pyclass(name = "FastxFile", module = "pysamx")]
pub struct PyFastxFile {
    filename: String,
    #[allow(dead_code)]
    persist: bool,
    inner: Mutex<Option<FastxReader>>,
}

#[pymethods]
impl PyFastxFile {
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

    fn __next__(&self) -> PyResult<Option<PyFastqProxy>> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let reader = guard.as_mut().ok_or_else(closed_err)?;
        reader.next_record()
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyFastxFile>()?;
    m.add_class::<PyFastqProxy>()?;
    Ok(())
}
