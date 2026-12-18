//! `FastaFile` PyO3 binding backed by `samx_core::faidx` (Phase 1D).

use std::path::Path;
use std::sync::Mutex;

use pyo3::exceptions::{PyFileNotFoundError, PyKeyError, PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes};
use samx_core::faidx::index::Format;
use samx_core::faidx::{Faidx, FetchError};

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

#[pyclass(name = "FastaFile", module = "pysamx")]
pub struct PyFastaFile {
    pub(crate) filename: String,
    pub(crate) inner: Mutex<Option<Faidx>>,
}

impl PyFastaFile {
    pub(crate) fn filename_str(&self) -> &str {
        &self.filename
    }

    fn with_faidx<T>(&self, f: impl FnOnce(&mut Faidx) -> PyResult<T>) -> PyResult<T> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let faidx = guard.as_mut().ok_or_else(closed_err)?;
        f(faidx)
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

        let faidx = py
            .detach(|| Faidx::load3(&path, fai.as_deref(), gzi.as_deref(), Format::Fasta))
            .map_err(|()| PyOSError::new_err(format!("could not open `{path}`")))?;

        Ok(Self {
            filename: path,
            inner: Mutex::new(Some(faidx)),
        })
    }

    #[getter]
    fn filename<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.filename.as_bytes())
    }

    #[getter]
    fn references(&self) -> PyResult<Vec<String>> {
        self.with_faidx(|faidx| {
            let n = faidx.index.entries.len();
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                out.push(String::from_utf8_lossy(faidx.index.name(i)).into_owned());
            }
            Ok(out)
        })
    }

    #[getter]
    fn lengths(&self) -> PyResult<Vec<u64>> {
        self.with_faidx(|faidx| Ok(faidx.index.entries.iter().map(|e| e.len).collect()))
    }

    #[getter]
    fn nreferences(&self) -> PyResult<usize> {
        self.with_faidx(|faidx| Ok(faidx.index.entries.len()))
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
        self.with_faidx(|faidx| Ok(faidx.index.id(reference.as_bytes()).is_some()))
    }

    fn __getitem__(&self, py: Python<'_>, reference: &str) -> PyResult<String> {
        self.fetch(py, Some(reference), None, None, None)
    }

    fn get_reference_length(&self, reference: &str) -> PyResult<u64> {
        self.with_faidx(|faidx| {
            faidx
                .index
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
            return Err(PyValueError::new_err(
                "neither contig nor region are given",
            ));
        }

        py.detach(|| {
            self.with_faidx(|faidx| {
                let (id, beg, stop) = if let Some(reg) = region {
                    if let Some(id) = faidx.index.id(reg.as_bytes()) {
                        let len = faidx.index.entries[id].len as i64;
                        (id, 0, len)
                    } else if let Some((id, b, e)) = faidx.parse_region(reg.as_bytes()) {
                        let len = faidx.index.entries[id].len as i64;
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
                        if faidx.index.id(name_part.as_bytes()).is_some() {
                            return Err(PyValueError::new_err(format!("invalid region '{reg}'")));
                        }
                        return Err(PyKeyError::new_err(format!(
                            "sequence '{name_part}' not present"
                        )));
                    }
                } else {
                    let ref_name = reference.expect("checked above");
                    if let Some(s) = start {
                        if s < 0 {
                            return Err(PyValueError::new_err(format!("start out of range ({s})")));
                        }
                    }
                    if let (Some(s), Some(e)) = (start, end) {
                        if e < s {
                            return Err(PyValueError::new_err(format!(
                                "invalid coordinates: start ({s}) > stop ({e})"
                            )));
                        }
                    }
                    if start.is_none() {
                        if let Some(e) = end {
                            if e < 0 {
                                return Err(PyValueError::new_err(format!(
                                    "invalid coordinates: start (0) > stop ({e})"
                                )));
                            }
                        }
                    }
                    let Some(id) = faidx.index.id(ref_name.as_bytes()) else {
                        return Err(PyKeyError::new_err(format!(
                            "sequence '{ref_name}' not present"
                        )));
                    };
                    let len = faidx.index.entries[id].len as i64;
                    let b = start.unwrap_or(0).clamp(0, len);
                    let e = end.unwrap_or(len).clamp(0, len);
                    (id, b, e)
                };

                if beg >= stop {
                    return Ok(String::new());
                }

                let name = faidx.index.name(id).to_vec();
                let bytes = faidx
                    .fetch_seq64(&name, beg, stop - 1)
                    .map_err(|err| match err {
                        FetchError::NotFound => PyKeyError::new_err(format!(
                            "sequence '{}' not present",
                            String::from_utf8_lossy(&name)
                        )),
                        FetchError::Failed => {
                            PyOSError::new_err(format!("error fetching sequence from '{}'", self.filename))
                        }
                    })?;

                Ok(String::from_utf8_lossy(&bytes).into_owned())
            })
        })
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyFastaFile>()?;
    Ok(())
}
