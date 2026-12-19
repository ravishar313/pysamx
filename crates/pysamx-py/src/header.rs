//! `AlignmentHeader` PyO3 binding (Phase 1A).

use std::num::NonZero;
use std::sync::Arc;

use noodles::sam;
use pyo3::exceptions::{PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes, PyDict, PyList, PyString, PyTuple, PyType};
use samx_core::header::Header;

use crate::shared::io_err;

#[pyclass(subclass, name = "AlignmentHeader", module = "pysamx")]
#[derive(Clone)]
pub struct PyAlignmentHeader {
    pub(crate) inner: Arc<Header>,
}

impl PyAlignmentHeader {
    pub(crate) fn from_core(header: Header) -> Self {
        Self {
            inner: Arc::new(header),
        }
    }

    pub(crate) fn from_arc(inner: Arc<Header>) -> Self {
        Self { inner }
    }

    #[allow(dead_code)]
    pub(crate) fn as_core(&self) -> &Header {
        &self.inner
    }

    pub(crate) fn arc(&self) -> Arc<Header> {
        Arc::clone(&self.inner)
    }
}

/// Convert a Python `header_dict` (matching `pysam.AlignmentHeader.from_dict`) into SAM text.
fn dict_to_sam_text(header_dict: &Bound<'_, PyDict>) -> PyResult<Vec<u8>> {
    let mut lines: Vec<String> = Vec::new();
    let emit_line =
        |kind: &str, mapping: &Bound<'_, PyDict>, out: &mut Vec<String>| -> PyResult<()> {
            let mut line = format!("@{kind}");
            let mut command_line = None;
            for (k, v) in mapping.iter() {
                let ks: String = k.extract()?;
                let vs: String = v.str()?.extract()?;
                if kind == "PG" && ks == "CL" {
                    command_line = Some(vs);
                    continue;
                }
                line.push('\t');
                line.push_str(&ks);
                line.push(':');
                line.push_str(&vs);
            }
            // pysam treats the complete tail after CL as its value, so emit it last.
            if let Some(value) = command_line {
                line.push_str("\tCL:");
                line.push_str(&value);
            }
            out.push(line);
            Ok(())
        };

    // Emit in standard SAM header order first (`HD`, `SQ`, `RG`, `PG`, `CO`), then any extra keys.
    let standard = ["HD", "SQ", "RG", "PG", "CO"];
    for key in &standard {
        let Some(val) = header_dict.get_item(*key)? else {
            continue;
        };
        if *key == "HD" {
            let d = val
                .cast::<PyDict>()
                .map_err(|_| PyTypeError::new_err("header['HD'] must be a dict"))?;
            emit_line("HD", d, &mut lines)?;
        } else if *key == "CO" {
            for item in val.try_iter()? {
                let s: String = item?.extract()?;
                lines.push(format!("@CO\t{s}"));
            }
        } else {
            for item in val.try_iter()? {
                let item = item?;
                let d = item.cast::<PyDict>().map_err(|_| {
                    PyTypeError::new_err(format!("header['{key}'] entries must be dicts"))
                })?;
                emit_line(key, d, &mut lines)?;
            }
        }
    }
    for (k, val) in header_dict.iter() {
        let ks: String = k.extract()?;
        if standard.contains(&ks.as_str()) {
            continue;
        }
        if let Ok(d) = val.cast::<PyDict>() {
            emit_line(&ks, d, &mut lines)?;
        } else {
            for item in val.try_iter()? {
                let item = item?;
                if let Ok(d) = item.cast::<PyDict>() {
                    emit_line(&ks, d, &mut lines)?;
                } else {
                    let s: String = item.str()?.extract()?;
                    lines.push(format!("@{ks}\t{s}"));
                }
            }
        }
    }

    let mut text = String::new();
    for line in lines {
        text.push_str(&line);
        text.push('\n');
    }
    Ok(text.into_bytes())
}

/// Convert raw SAM header text bytes into a Python `dict` matching `pysam.AlignmentHeader.to_dict()`.
fn sam_text_to_dict(py: Python<'_>, text: &[u8]) -> PyResult<Py<PyDict>> {
    let out = PyDict::new(py);
    for raw_line in text.split(|&b| b == b'\n') {
        let line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
        if line.is_empty() || line[0] != b'@' || line.len() < 3 {
            continue;
        }
        let kind = String::from_utf8_lossy(&line[1..3]).into_owned();
        if kind == "CO" {
            let rest = if line.len() > 4 && line[3] == b'\t' {
                String::from_utf8_lossy(&line[4..]).into_owned()
            } else {
                String::new()
            };
            let list = match out.get_item("CO")? {
                Some(existing) => existing.cast_into::<PyList>()?,
                None => {
                    let l = PyList::empty(py);
                    out.set_item("CO", &l)?;
                    l
                }
            };
            list.append(rest)?;
            continue;
        }
        let entry = PyDict::new(py);
        let mut fields = line[3..].split(|&b| b == b'\t');
        while let Some(field) = fields.next() {
            if field.is_empty() {
                continue;
            }
            if let Some(colon) = field.iter().position(|&b| b == b':') {
                let k = String::from_utf8_lossy(&field[..colon]);
                let mut value = field[colon + 1..].to_vec();
                if kind == "PG" && k == "CL" {
                    for rest in fields.by_ref() {
                        value.push(b'\t');
                        value.extend_from_slice(rest);
                    }
                }
                let v = String::from_utf8_lossy(&value);
                if kind == "SQ"
                    && k == "LN"
                    && let Ok(len) = v.parse::<i64>()
                {
                    entry.set_item(k.as_ref(), len)?;
                    continue;
                }
                entry.set_item(k.as_ref(), v.as_ref())?;
            }
        }
        if kind == "HD" {
            out.set_item("HD", entry)?;
        } else {
            let list = match out.get_item(&kind)? {
                Some(existing) => existing.cast_into::<PyList>()?,
                None => {
                    let l = PyList::empty(py);
                    out.set_item(&kind, &l)?;
                    l
                }
            };
            list.append(entry)?;
        }
    }
    if !out.contains("SQ")? {
        out.set_item("SQ", PyList::empty(py))?;
    }
    Ok(out.unbind())
}

/// Deserialize a `Header` from `Header::to_bam_bytes()` output (or fall back to SAM text).
pub(crate) fn header_from_state(bytes: &[u8]) -> PyResult<Header> {
    if bytes.starts_with(b"BAM\x01") && bytes.len() >= 12 {
        let l_text = u32::from_le_bytes([bytes[4], bytes[5], bytes[6], bytes[7]]) as usize;
        let text_end = 8usize
            .checked_add(l_text)
            .filter(|&e| e + 4 <= bytes.len())
            .ok_or_else(|| PyValueError::new_err("corrupted pickled AlignmentHeader"))?;
        let text = bytes[8..text_end].to_vec();
        let n_ref = u32::from_le_bytes([
            bytes[text_end],
            bytes[text_end + 1],
            bytes[text_end + 2],
            bytes[text_end + 3],
        ]) as usize;
        let mut pos = text_end + 4;
        let mut refs = sam::header::ReferenceSequences::new();
        for _ in 0..n_ref {
            if pos + 4 > bytes.len() {
                return Err(PyValueError::new_err("corrupted pickled AlignmentHeader"));
            }
            let l_name =
                u32::from_le_bytes([bytes[pos], bytes[pos + 1], bytes[pos + 2], bytes[pos + 3]])
                    as usize;
            pos += 4;
            if pos + l_name + 4 > bytes.len() || l_name == 0 {
                return Err(PyValueError::new_err("corrupted pickled AlignmentHeader"));
            }
            let name = bytes[pos..pos + l_name - 1].to_vec();
            pos += l_name;
            let l_ref =
                u32::from_le_bytes([bytes[pos], bytes[pos + 1], bytes[pos + 2], bytes[pos + 3]])
                    as usize;
            pos += 4;
            let nz = NonZero::new(l_ref)
                .ok_or_else(|| PyValueError::new_err("reference length must be positive"))?;
            refs.insert(
                name.into(),
                sam::header::record::value::Map::<
                    sam::header::record::value::map::ReferenceSequence,
                >::new(nz),
            );
        }
        if refs.is_empty() {
            Header::from_text(text).map_err(io_err)
        } else {
            Header::from_text_and_refs(text, refs).map_err(io_err)
        }
    } else {
        Header::from_text(bytes.to_vec()).map_err(io_err)
    }
}

fn ensure_trailing_newline(mut text: Vec<u8>) -> Vec<u8> {
    if !text.is_empty() && !text.ends_with(b"\n") {
        text.push(b'\n');
    }
    text
}

#[pymethods]
impl PyAlignmentHeader {
    #[new]
    fn new() -> PyResult<Self> {
        Ok(Self::from_core(
            Header::from_text(Vec::new()).map_err(io_err)?,
        ))
    }

    #[classmethod]
    fn from_text(_cls: &Bound<'_, PyType>, text: &Bound<'_, PyAny>) -> PyResult<Self> {
        let bytes = if let Ok(s) = text.cast::<PyString>() {
            s.to_str()?.as_bytes().to_vec()
        } else if let Ok(b) = text.cast::<PyBytes>() {
            b.as_bytes().to_vec()
        } else {
            return Err(PyTypeError::new_err("text must be str or bytes"));
        };
        let bytes = ensure_trailing_newline(bytes);
        Ok(Self::from_core(Header::from_text(bytes).map_err(io_err)?))
    }

    #[classmethod]
    fn from_dict(_cls: &Bound<'_, PyType>, header_dict: &Bound<'_, PyDict>) -> PyResult<Self> {
        let bytes = dict_to_sam_text(header_dict)?;
        Ok(Self::from_core(Header::from_text(bytes).map_err(io_err)?))
    }

    #[classmethod]
    #[pyo3(signature = (reference_names, reference_lengths, text=None, add_sq_text=true))]
    fn from_references(
        _cls: &Bound<'_, PyType>,
        reference_names: Vec<String>,
        reference_lengths: Vec<i64>,
        text: Option<&str>,
        add_sq_text: bool,
    ) -> PyResult<Self> {
        if reference_names.len() != reference_lengths.len() {
            return Err(PyValueError::new_err(
                "same number of reference names and lengths required",
            ));
        }
        let mut refs = sam::header::ReferenceSequences::new();
        for (name, len) in reference_names.iter().zip(reference_lengths.iter()) {
            if *len <= 0 {
                return Err(PyValueError::new_err(format!(
                    "reference length for {name:?} must be positive, got {len}"
                )));
            }
            let nz = NonZero::new(*len as usize).unwrap();
            refs.insert(
                name.as_bytes().to_vec().into(),
                sam::header::record::value::Map::<
                    sam::header::record::value::map::ReferenceSequence,
                >::new(nz),
            );
        }
        let base_text = ensure_trailing_newline(text.unwrap_or("").as_bytes().to_vec());
        let header = if add_sq_text {
            let mut txt = base_text;
            let has_sq =
                txt.starts_with(b"@SQ\t") || memchr::memmem::find(&txt, b"\n@SQ\t").is_some();
            if !has_sq {
                for (name, len) in reference_names.iter().zip(reference_lengths.iter()) {
                    txt.extend_from_slice(format!("@SQ\tSN:{name}\tLN:{len}\n").as_bytes());
                }
            }
            Header::from_text_and_refs(txt, refs).map_err(io_err)?
        } else {
            Header::from_text_and_refs(base_text, refs).map_err(io_err)?
        };
        Ok(Self::from_core(header))
    }

    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        sam_text_to_dict(py, self.inner.text())
    }

    fn copy(&self) -> Self {
        Self::from_arc(Arc::clone(&self.inner))
    }

    fn __copy__(&self) -> Self {
        self.copy()
    }

    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.copy()
    }

    #[getter]
    fn references(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let refs = self.inner.parsed().reference_sequences();
        let names: Vec<String> = refs
            .keys()
            .map(|k| String::from_utf8_lossy(k.as_ref()).into_owned())
            .collect();
        Ok(PyTuple::new(py, names)?.unbind())
    }

    #[getter]
    fn lengths(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let refs = self.inner.parsed().reference_sequences();
        let lens: Vec<usize> = refs.values().map(|v| usize::from(v.length())).collect();
        Ok(PyTuple::new(py, lens)?.unbind())
    }

    #[getter]
    fn nreferences(&self) -> usize {
        self.inner.parsed().reference_sequences().len()
    }

    fn is_valid_tid(&self, tid: i32) -> bool {
        tid >= 0 && (tid as usize) < self.inner.parsed().reference_sequences().len()
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(self
            .to_dict(py)?
            .bind(py)
            .call_method0("items")?
            .call_method0("__iter__")?
            .unbind())
    }

    fn get_tid(&self, reference: &str) -> i64 {
        match self
            .inner
            .parsed()
            .reference_sequences()
            .get_index_of(reference.as_bytes())
        {
            Some(idx) => idx as i64,
            None => -1,
        }
    }

    fn get_reference_name(&self, tid: i64) -> PyResult<Option<String>> {
        let refs = self.inner.parsed().reference_sequences();
        if tid == -1 {
            return Ok(None);
        }
        if tid < 0 || (tid as usize) >= refs.len() {
            return Err(PyValueError::new_err(format!(
                "reference_id {tid} out of range 0<=tid<{}",
                refs.len()
            )));
        }
        let (name, _) = refs.get_index(tid as usize).unwrap();
        Ok(Some(String::from_utf8_lossy(name.as_ref()).into_owned()))
    }

    fn get_reference_length(&self, reference: &str) -> PyResult<usize> {
        let refs = self.inner.parsed().reference_sequences();
        match refs.get(reference.as_bytes()) {
            Some(entry) => Ok(usize::from(entry.length())),
            None => Err(PyKeyError::new_err(format!(
                "invalid reference name '{reference}'"
            ))),
        }
    }

    fn is_valid_reference_name(&self, reference: &str) -> bool {
        self.get_tid(reference) >= 0
    }

    fn as_dict(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        self.to_dict(py)
    }

    fn keys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let d = self.to_dict(py)?;
        Ok(d.bind(py).call_method0("keys")?.unbind())
    }

    fn values(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let d = self.to_dict(py)?;
        Ok(d.bind(py).call_method0("values")?.unbind())
    }

    fn items(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let d = self.to_dict(py)?;
        Ok(d.bind(py).call_method0("items")?.unbind())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        let d = self.to_dict(py)?;
        match d.bind(py).get_item(key)? {
            Some(v) => Ok(v.unbind()),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    fn __contains__(&self, py: Python<'_>, item: &Bound<'_, PyAny>) -> PyResult<bool> {
        let d = self.to_dict(py)?;
        d.bind(py).contains(item)
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        let d = self.to_dict(py)?;
        d.bind(py)
            .get_item(key)?
            .ok_or_else(|| {
                PyKeyError::new_err(key.repr().map(|r| r.to_string()).unwrap_or_default())
            })
            .map(|v| v.unbind())
    }

    fn __setitem__(&self, _key: &Bound<'_, PyAny>, _value: &Bound<'_, PyAny>) -> PyResult<()> {
        Err(PyTypeError::new_err(
            "AlignmentHeader does not support item assignment (use header.to_dict())",
        ))
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        let d = self.to_dict(py)?;
        Ok(d.bind(py).len())
    }

    fn __str__(&self) -> String {
        String::from_utf8_lossy(self.inner.text()).into_owned()
    }

    fn __repr__(&self) -> String {
        format!("AlignmentHeader(nreferences={})", self.nreferences())
    }

    fn __eq__(&self, py: Python<'_>, other: &Bound<'_, PyAny>) -> PyResult<bool> {
        let Ok(other_hdr) = other.cast::<PyAlignmentHeader>() else {
            return Ok(false);
        };
        let o = other_hdr.borrow();
        if self.inner.text() == o.inner.text()
            && self.inner.parsed().reference_sequences().len()
                == o.inner.parsed().reference_sequences().len()
            && self
                .inner
                .parsed()
                .reference_sequences()
                .iter()
                .zip(o.inner.parsed().reference_sequences().iter())
                .all(|((n1, v1), (n2, v2))| n1 == n2 && v1.length() == v2.length())
        {
            return Ok(true);
        }
        let d1 = self.to_dict(py)?;
        let d2 = o.to_dict(py)?;
        d1.bind(py).eq(d2.bind(py))
    }

    fn __getstate__(&self, py: Python<'_>) -> Py<PyBytes> {
        PyBytes::new(py, &self.inner.to_bam_bytes()).unbind()
    }

    fn __setstate__(&mut self, state: &Bound<'_, PyAny>) -> PyResult<()> {
        let bytes: Vec<u8> = if let Ok(b) = state.cast::<PyBytes>() {
            b.as_bytes().to_vec()
        } else if let Ok(s) = state.cast::<PyString>() {
            s.to_str()?.as_bytes().to_vec()
        } else {
            return Err(PyTypeError::new_err("state must be bytes or str"));
        };
        self.inner = Arc::new(header_from_state(&bytes)?);
        Ok(())
    }

    fn __reduce__(slf: Bound<'_, Self>, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let state = slf.borrow().__getstate__(py);
        let cls = slf.get_type();
        let empty = PyTuple::empty(py);
        Ok((cls, empty, state).into_pyobject(py)?.unbind())
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyAlignmentHeader>()?;
    Ok(())
}
