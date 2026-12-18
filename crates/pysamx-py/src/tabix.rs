//! `TabixFile`, `tabix_index`, `tabix_compress`, and row parsers (`asTuple`, `asBed`,
//! `asGTF`, `asGFF3`, `asVCF`) backed by `pysamx_core::tabix` (Phase 2A).

use std::path::Path;
use std::sync::{Arc, Mutex};

use pyo3::exceptions::{PyAttributeError, PyIndexError, PyKeyError, PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes, PyDict, PyList, PySlice};
use pysamx_core::tabix::{
    self, TabixHandle, TabixIndexOptions, TabixRecordIter, parse_gff3_attributes,
    parse_gtf_attributes,
};

use crate::shared::io_err;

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

fn decode_line(bytes: &[u8], encoding: &str, py: Python<'_>) -> PyResult<String> {
    let enc_lower = encoding.to_ascii_lowercase();
    if enc_lower == "utf-8" || enc_lower == "utf8" {
        return std::str::from_utf8(bytes)
            .map(str::to_owned)
            .map_err(|e| PyValueError::new_err(format!("utf-8 decode error: {e}")));
    }
    if enc_lower == "ascii" {
        if bytes.is_ascii() {
            // SAFETY: validated ASCII is valid UTF-8.
            return Ok(unsafe { std::str::from_utf8_unchecked(bytes) }.to_owned());
        }
        return PyBytes::new(py, bytes)
            .call_method1("decode", (encoding,))?
            .extract::<String>();
    }
    PyBytes::new(py, bytes)
        .call_method1("decode", (encoding,))?
        .extract::<String>()
}

fn norm_index(idx: isize, len: usize) -> PyResult<usize> {
    let resolved = if idx < 0 { idx + len as isize } else { idx };
    if resolved < 0 || resolved as usize >= len {
        return Err(PyIndexError::new_err("index out of range"));
    }
    Ok(resolved as usize)
}

fn slice_strings<'py>(
    py: Python<'py>,
    items: &[String],
    index: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(slice) = index.cast::<PySlice>() {
        let indices = slice.indices(items.len() as isize)?;
        let out = PyList::empty(py);
        let mut i = indices.start;
        while (indices.step > 0 && i < indices.stop) || (indices.step < 0 && i > indices.stop) {
            out.append(&items[i as usize])?;
            i += indices.step;
        }
        return Ok(out.into_any());
    }
    let idx = index.extract::<isize>()?;
    let i = norm_index(idx, items.len())?;
    Ok(items[i].as_str().into_pyobject(py)?.into_any())
}

// ---------------------------------------------------------------------------
// Parser kinds & factory classes matching `pysam`
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ParserKind {
    Raw,
    Tuple,
    Bed,
    Gtf,
    Gff3,
    Vcf,
}

fn extract_parser_kind(parser: Option<&Bound<'_, PyAny>>) -> PyResult<ParserKind> {
    let Some(obj) = parser else {
        return Ok(ParserKind::Raw);
    };
    if obj.is_none() {
        return Ok(ParserKind::Raw);
    }
    if obj.is_instance_of::<PyAsTuple>() {
        return Ok(ParserKind::Tuple);
    }
    if obj.is_instance_of::<PyAsBed>() {
        return Ok(ParserKind::Bed);
    }
    if obj.is_instance_of::<PyAsGTF>() {
        return Ok(ParserKind::Gtf);
    }
    if obj.is_instance_of::<PyAsGFF3>() {
        return Ok(ParserKind::Gff3);
    }
    if obj.is_instance_of::<PyAsVCF>() {
        return Ok(ParserKind::Vcf);
    }
    Err(PyValueError::new_err(format!(
        "unsupported parser: {}",
        obj.repr()?
    )))
}

#[pyclass(name = "asTuple", module = "pysamx")]
pub struct PyAsTuple;

#[pymethods]
impl PyAsTuple {
    #[new]
    #[pyo3(signature = ())]
    fn new() -> Self {
        Self
    }
    fn __repr__(&self) -> &'static str {
        "<pysamx.asTuple>"
    }
}

#[pyclass(name = "asBed", module = "pysamx")]
pub struct PyAsBed;

#[pymethods]
impl PyAsBed {
    #[new]
    #[pyo3(signature = ())]
    fn new() -> Self {
        Self
    }
    fn __repr__(&self) -> &'static str {
        "<pysamx.asBed>"
    }
}

#[pyclass(name = "asGTF", module = "pysamx")]
pub struct PyAsGTF;

#[pymethods]
impl PyAsGTF {
    #[new]
    #[pyo3(signature = ())]
    fn new() -> Self {
        Self
    }
    fn __repr__(&self) -> &'static str {
        "<pysamx.asGTF>"
    }
}

#[pyclass(name = "asGFF3", module = "pysamx")]
pub struct PyAsGFF3;

#[pymethods]
impl PyAsGFF3 {
    #[new]
    #[pyo3(signature = ())]
    fn new() -> Self {
        Self
    }
    fn __repr__(&self) -> &'static str {
        "<pysamx.asGFF3>"
    }
}

#[pyclass(name = "asVCF", module = "pysamx")]
pub struct PyAsVCF;

#[pymethods]
impl PyAsVCF {
    #[new]
    #[pyo3(signature = ())]
    fn new() -> Self {
        Self
    }
    fn __repr__(&self) -> &'static str {
        "<pysamx.asVCF>"
    }
}

// ---------------------------------------------------------------------------
// Row proxy classes
// ---------------------------------------------------------------------------

#[pyclass(name = "TupleProxy", module = "pysamx", sequence)]
pub struct PyTupleProxy {
    raw: String,
    fields: Vec<String>,
}

impl PyTupleProxy {
    fn from_line(line: String) -> Self {
        let fields = line.split('\t').map(str::to_owned).collect();
        Self { raw: line, fields }
    }
}

#[pymethods]
impl PyTupleProxy {
    fn __len__(&self) -> usize {
        self.fields.len()
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        index: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        slice_strings(py, &self.fields, index)
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let list = PyList::new(py, &self.fields)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __str__(&self) -> &str {
        &self.raw
    }

    fn __repr__(&self) -> String {
        format!("{:?}", self.fields)
    }
}

#[pyclass(name = "BedProxy", module = "pysamx", sequence)]
pub struct PyBedProxy {
    raw: String,
    fields: Vec<String>,
}

impl PyBedProxy {
    fn from_line(line: String) -> Self {
        let fields = line.split('\t').map(str::to_owned).collect();
        Self { raw: line, fields }
    }

    fn opt_str(&self, i: usize) -> Option<String> {
        self.fields.get(i).cloned()
    }

    fn opt_int(&self, i: usize) -> PyResult<Option<i64>> {
        let Some(s) = self.fields.get(i) else {
            return Ok(None);
        };
        if s.is_empty() || s == "." {
            return Ok(None);
        }
        s.parse::<i64>()
            .map(Some)
            .map_err(|e| PyValueError::new_err(format!("invalid integer {s:?}: {e}")))
    }
}

#[pymethods]
impl PyBedProxy {
    #[getter]
    fn contig(&self) -> PyResult<String> {
        self.fields
            .first()
            .cloned()
            .ok_or_else(|| PyValueError::new_err("BED record missing contig"))
    }

    #[getter]
    fn start(&self) -> PyResult<i64> {
        let s = self
            .fields
            .get(1)
            .ok_or_else(|| PyValueError::new_err("BED record missing start"))?;
        s.parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid BED start {s:?}: {e}")))
    }

    #[getter]
    fn end(&self) -> PyResult<i64> {
        let s = self
            .fields
            .get(2)
            .ok_or_else(|| PyValueError::new_err("BED record missing end"))?;
        s.parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid BED end {s:?}: {e}")))
    }

    #[getter]
    fn name(&self) -> Option<String> {
        self.opt_str(3)
    }

    #[getter]
    fn score(&self) -> PyResult<Option<f64>> {
        let Some(s) = self.fields.get(4) else {
            return Ok(None);
        };
        s.parse::<f64>()
            .map(Some)
            .map_err(|e| PyValueError::new_err(format!("could not convert string to float: {s:?}: {e}")))
    }

    #[getter]
    fn strand(&self) -> Option<String> {
        self.opt_str(5)
    }

    #[getter(thickStart)]
    fn thick_start(&self) -> PyResult<Option<i64>> {
        self.opt_int(6)
    }

    #[getter(thickEnd)]
    fn thick_end(&self) -> PyResult<Option<i64>> {
        self.opt_int(7)
    }

    #[getter(itemRGB)]
    fn item_rgb(&self) -> Option<String> {
        self.opt_str(8)
    }

    #[getter(blockCount)]
    fn block_count(&self) -> PyResult<Option<i64>> {
        self.opt_int(9)
    }

    #[getter(blockSizes)]
    fn block_sizes(&self) -> Option<String> {
        self.opt_str(10)
    }

    #[getter(blockStarts)]
    fn block_starts(&self) -> Option<String> {
        self.opt_str(11)
    }

    fn __len__(&self) -> usize {
        self.fields.len()
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        index: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        slice_strings(py, &self.fields, index)
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let list = PyList::new(py, &self.fields)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __str__(&self) -> &str {
        &self.raw
    }

    fn __repr__(&self) -> String {
        format!("BedProxy({:?})", self.raw)
    }
}

#[pyclass(name = "GTFProxy", module = "pysamx")]
pub struct PyGTFProxy {
    raw: String,
    fields: Vec<String>,
}

impl PyGTFProxy {
    fn from_line(line: String) -> PyResult<Self> {
        let fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
        if fields.len() < 8 {
            return Err(PyValueError::new_err(format!(
                "GTF record has fewer than 8 columns ({}): {:?}",
                fields.len(),
                line
            )));
        }
        Ok(Self { raw: line, fields })
    }

    fn attrs_vec(&self) -> Vec<(String, String)> {
        self.fields
            .get(8)
            .map(|s| parse_gtf_attributes(s))
            .unwrap_or_default()
    }

    fn attr_lookup(&self, key: &str) -> Option<String> {
        self.attrs_vec()
            .into_iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v)
    }
}

#[pymethods]
impl PyGTFProxy {
    #[getter]
    fn contig(&self) -> &str {
        &self.fields[0]
    }

    #[getter]
    fn source(&self) -> &str {
        &self.fields[1]
    }

    #[getter]
    fn feature(&self) -> &str {
        &self.fields[2]
    }

    #[getter]
    fn start(&self) -> PyResult<i64> {
        let s = &self.fields[3];
        let v = s
            .parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid GTF start {s:?}: {e}")))?;
        Ok(v - 1)
    }

    #[getter]
    fn end(&self) -> PyResult<i64> {
        let s = &self.fields[4];
        s.parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid GTF end {s:?}: {e}")))
    }

    #[getter]
    fn score<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let s = &self.fields[5];
        if s == "." {
            return Ok(py.None().into_bound(py));
        }
        if let Ok(v) = s.parse::<f64>() {
            return Ok(v.into_pyobject(py)?.into_any());
        }
        Ok(s.as_str().into_pyobject(py)?.into_any())
    }

    #[getter]
    fn strand(&self) -> &str {
        &self.fields[6]
    }

    #[getter]
    fn frame<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let s = &self.fields[7];
        if s == "." {
            return Ok(py.None().into_bound(py));
        }
        if let Ok(v) = s.parse::<i64>() {
            return Ok(v.into_pyobject(py)?.into_any());
        }
        Ok(s.as_str().into_pyobject(py)?.into_any())
    }

    #[getter]
    fn attributes(&self) -> &str {
        self.fields.get(8).map(String::as_str).unwrap_or("")
    }

    #[getter]
    fn gene_id(&self) -> PyResult<String> {
        self.attr_lookup("gene_id")
            .ok_or_else(|| PyAttributeError::new_err("GTF record has no 'gene_id' attribute"))
    }

    #[getter]
    fn transcript_id(&self) -> PyResult<String> {
        self.attr_lookup("transcript_id")
            .ok_or_else(|| PyAttributeError::new_err("GTF record has no 'transcript_id' attribute"))
    }

    #[pyo3(name = "asDict")]
    fn as_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (k, v) in self.attrs_vec() {
            d.set_item(k, v)?;
        }
        Ok(d)
    }

    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.as_dict(py)
    }

    fn __getitem__(&self, key: &str) -> PyResult<String> {
        self.attr_lookup(key)
            .ok_or_else(|| PyKeyError::new_err(key.to_string()))
    }

    fn __contains__(&self, key: &str) -> bool {
        self.attr_lookup(key).is_some()
    }

    fn __str__(&self) -> &str {
        &self.raw
    }

    fn __repr__(&self) -> String {
        format!("GTFProxy({:?})", self.raw)
    }
}

#[pyclass(name = "GFF3Proxy", module = "pysamx")]
pub struct PyGFF3Proxy {
    raw: String,
    fields: Vec<String>,
}

impl PyGFF3Proxy {
    fn from_line(line: String) -> PyResult<Self> {
        let fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
        if fields.len() < 8 {
            return Err(PyValueError::new_err(format!(
                "GFF3 record has fewer than 8 columns ({}): {:?}",
                fields.len(),
                line
            )));
        }
        Ok(Self { raw: line, fields })
    }

    fn attrs_vec(&self) -> Vec<(String, String)> {
        self.fields
            .get(8)
            .map(|s| parse_gff3_attributes(s))
            .unwrap_or_default()
    }

    fn attr_lookup(&self, key: &str) -> Option<String> {
        self.attrs_vec()
            .into_iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v)
    }
}

#[pymethods]
impl PyGFF3Proxy {
    #[getter]
    fn contig(&self) -> &str {
        &self.fields[0]
    }

    #[getter]
    fn source(&self) -> &str {
        &self.fields[1]
    }

    #[getter]
    fn feature(&self) -> &str {
        &self.fields[2]
    }

    #[getter]
    fn start(&self) -> PyResult<i64> {
        let s = &self.fields[3];
        let v = s
            .parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid GFF3 start {s:?}: {e}")))?;
        Ok(v - 1)
    }

    #[getter]
    fn end(&self) -> PyResult<i64> {
        let s = &self.fields[4];
        s.parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid GFF3 end {s:?}: {e}")))
    }

    #[getter]
    fn score<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let s = &self.fields[5];
        if s == "." {
            return Ok(py.None().into_bound(py));
        }
        if let Ok(v) = s.parse::<f64>() {
            return Ok(v.into_pyobject(py)?.into_any());
        }
        Ok(s.as_str().into_pyobject(py)?.into_any())
    }

    #[getter]
    fn strand(&self) -> &str {
        &self.fields[6]
    }

    #[getter]
    fn frame<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let s = &self.fields[7];
        if s == "." {
            return Ok(py.None().into_bound(py));
        }
        if let Ok(v) = s.parse::<i64>() {
            return Ok(v.into_pyobject(py)?.into_any());
        }
        Ok(s.as_str().into_pyobject(py)?.into_any())
    }

    #[getter]
    fn attributes(&self) -> &str {
        self.fields.get(8).map(String::as_str).unwrap_or("")
    }

    #[pyo3(name = "asDict")]
    fn as_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        for (k, v) in self.attrs_vec() {
            d.set_item(k, v)?;
        }
        Ok(d)
    }

    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.as_dict(py)
    }

    fn __getitem__(&self, key: &str) -> PyResult<String> {
        self.attr_lookup(key)
            .ok_or_else(|| PyKeyError::new_err(key.to_string()))
    }

    fn __contains__(&self, key: &str) -> bool {
        self.attr_lookup(key).is_some()
    }

    fn __str__(&self) -> &str {
        &self.raw
    }

    fn __repr__(&self) -> String {
        format!("GFF3Proxy({:?})", self.raw)
    }
}

#[pyclass(name = "VCFProxy", module = "pysamx", sequence)]
pub struct PyVCFProxy {
    raw: String,
    fields: Vec<String>,
}

impl PyVCFProxy {
    fn from_line(line: String) -> PyResult<Self> {
        let fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
        if fields.len() < 8 {
            return Err(PyValueError::new_err(format!(
                "VCF record has fewer than 8 columns ({}): {:?}",
                fields.len(),
                line
            )));
        }
        Ok(Self { raw: line, fields })
    }

    fn samples(&self) -> &[String] {
        if self.fields.len() > 9 {
            &self.fields[9..]
        } else {
            &[]
        }
    }
}

#[pymethods]
impl PyVCFProxy {
    #[getter]
    fn contig(&self) -> &str {
        &self.fields[0]
    }

    #[getter]
    fn pos(&self) -> PyResult<i64> {
        let s = &self.fields[1];
        let v = s
            .parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid VCF pos {s:?}: {e}")))?;
        Ok(v - 1)
    }

    #[getter]
    fn id(&self) -> &str {
        &self.fields[2]
    }

    #[getter(r#ref)]
    fn reference(&self) -> &str {
        &self.fields[3]
    }

    #[getter]
    fn alt(&self) -> &str {
        &self.fields[4]
    }

    #[getter]
    fn qual(&self) -> &str {
        &self.fields[5]
    }

    #[getter]
    fn filter(&self) -> &str {
        &self.fields[6]
    }

    #[getter]
    fn info(&self) -> &str {
        &self.fields[7]
    }

    #[getter]
    fn format(&self) -> Option<&str> {
        self.fields.get(8).map(String::as_str)
    }

    fn __len__(&self) -> usize {
        self.samples().len()
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        index: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        slice_strings(py, self.samples(), index)
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let list = PyList::new(py, self.samples())?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __str__(&self) -> &str {
        &self.raw
    }

    fn __repr__(&self) -> String {
        format!("VCFProxy({:?})", self.raw)
    }
}

fn wrap_row(py: Python<'_>, line: String, kind: ParserKind) -> PyResult<Py<PyAny>> {
    match kind {
        ParserKind::Raw => Ok(line.into_pyobject(py)?.into_any().unbind()),
        ParserKind::Tuple => Ok(Py::new(py, PyTupleProxy::from_line(line))?.into_any()),
        ParserKind::Bed => Ok(Py::new(py, PyBedProxy::from_line(line))?.into_any()),
        ParserKind::Gtf => Ok(Py::new(py, PyGTFProxy::from_line(line)?)?.into_any()),
        ParserKind::Gff3 => Ok(Py::new(py, PyGFF3Proxy::from_line(line)?)?.into_any()),
        ParserKind::Vcf => Ok(Py::new(py, PyVCFProxy::from_line(line)?)?.into_any()),
    }
}

// ---------------------------------------------------------------------------
// TabixIterator & TabixFile
// ---------------------------------------------------------------------------

#[pyclass(name = "TabixIterator", module = "pysamx")]
pub struct PyTabixIterator {
    iter: Mutex<Option<TabixRecordIter>>,
    encoding: String,
    parser: ParserKind,
}

#[pymethods]
impl PyTabixIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        let mut guard = self
            .iter
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let Some(it) = guard.as_mut() else {
            return Ok(None);
        };
        let next = it.next_line().map_err(io_err)?;
        let Some(raw) = next else {
            *guard = None;
            return Ok(None);
        };
        let s = decode_line(&raw, &self.encoding, py)?;
        wrap_row(py, s, self.parser).map(Some)
    }
}

#[pyclass(name = "TabixFile", module = "pysamx")]
pub struct PyTabixFile {
    filename: String,
    encoding: String,
    default_parser: ParserKind,
    inner: Mutex<Option<Arc<TabixHandle>>>,
}

impl PyTabixFile {
    fn handle(&self) -> PyResult<Arc<TabixHandle>> {
        let guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        guard.as_ref().cloned().ok_or_else(closed_err)
    }
}

#[pymethods]
impl PyTabixFile {
    #[new]
    #[pyo3(signature = (filename, index=None, mode="r", encoding="ascii", parser=None, threads=1))]
    fn new(
        filename: &Bound<'_, PyAny>,
        index: Option<&Bound<'_, PyAny>>,
        mode: &str,
        encoding: &str,
        parser: Option<&Bound<'_, PyAny>>,
        threads: i32,
    ) -> PyResult<Self> {
        let _ = threads;
        if mode != "r" && mode != "rb" {
            return Err(PyValueError::new_err(format!(
                "invalid TabixFile mode: {mode:?}"
            )));
        }
        let path_str = extract_path(filename)?;
        let index_str = index
            .filter(|o| !o.is_none())
            .map(extract_path)
            .transpose()?;
        let default_parser = extract_parser_kind(parser)?;
        let handle = TabixHandle::open(
            Path::new(&path_str),
            index_str.as_deref().map(Path::new),
        )
        .map_err(io_err)?;

        Ok(Self {
            filename: path_str,
            encoding: encoding.to_string(),
            default_parser,
            inner: Mutex::new(Some(Arc::new(handle))),
        })
    }

    #[getter]
    fn filename<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.filename.as_bytes())
    }

    #[getter]
    fn contigs(&self) -> PyResult<Vec<String>> {
        let h = self.handle()?;
        Ok(h.contigs().to_vec())
    }

    #[getter]
    fn header(&self, py: Python<'_>) -> PyResult<Vec<String>> {
        let h = self.handle()?;
        let lines = h.read_header_lines().map_err(io_err)?;
        let mut out = Vec::with_capacity(lines.len());
        for raw in lines {
            out.push(decode_line(&raw, &self.encoding, py)?);
        }
        Ok(out)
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

    #[pyo3(signature = (reference=None, start=None, end=None, region=None, parser=None, multiple_iterators=false, contig=None, stop=None))]
    #[allow(clippy::too_many_arguments)]
    fn fetch(
        &self,
        reference: Option<&str>,
        start: Option<i64>,
        end: Option<i64>,
        region: Option<&str>,
        parser: Option<&Bound<'_, PyAny>>,
        multiple_iterators: bool,
        contig: Option<&str>,
        stop: Option<i64>,
    ) -> PyResult<PyTabixIterator> {
        let _ = multiple_iterators;
        let h = self.handle()?;
        let parser_kind = if let Some(p) = parser {
            if p.is_none() {
                self.default_parser
            } else {
                extract_parser_kind(Some(p))?
            }
        } else {
            self.default_parser
        };

        let ref_arg = reference.or(contig);
        let end_arg = end.or(stop);

        let (q_ref, q_start, q_end) = if let Some(reg) = region {
            let (name, s, e) = h
                .parse_region(reg)
                .map_err(|err| PyValueError::new_err(err.to_string()))?;
            (Some(name), Some(s), e)
        } else {
            (ref_arg.map(str::to_owned), start, end_arg)
        };

        let it = h
            .iter_records(q_ref.as_deref(), q_start, q_end)
            .map_err(|err| match err.kind() {
                std::io::ErrorKind::InvalidInput => PyValueError::new_err(err.to_string()),
                _ => io_err(err),
            })?;

        Ok(PyTabixIterator {
            iter: Mutex::new(Some(it)),
            encoding: self.encoding.clone(),
            parser: parser_kind,
        })
    }
}

// ---------------------------------------------------------------------------
// Module-level functions: tabix_compress, tabix_index
// ---------------------------------------------------------------------------

#[pyfunction]
#[pyo3(signature = (filename_in, filename_out, force=false))]
fn tabix_compress(
    filename_in: &Bound<'_, PyAny>,
    filename_out: &Bound<'_, PyAny>,
    force: bool,
) -> PyResult<()> {
    let in_path = extract_path(filename_in)?;
    let out_path = extract_path(filename_out)?;
    tabix::tabix_compress(Path::new(&in_path), Path::new(&out_path), force).map_err(|e| {
        if e.kind() == std::io::ErrorKind::AlreadyExists {
            PyOSError::new_err(e.to_string())
        } else {
            io_err(e)
        }
    })
}

#[pyfunction]
#[pyo3(signature = (
    filename,
    force=false,
    seq_col=None,
    start_col=None,
    end_col=None,
    preset=None,
    meta_char="#",
    line_skip=0,
    zerobased=false,
    min_shift=-1,
    index=None,
    keep_original=false,
    csi=false,
))]
#[allow(clippy::too_many_arguments)]
fn tabix_index(
    filename: &Bound<'_, PyAny>,
    force: bool,
    seq_col: Option<usize>,
    start_col: Option<usize>,
    end_col: Option<usize>,
    preset: Option<&str>,
    meta_char: &str,
    line_skip: u32,
    zerobased: bool,
    min_shift: i32,
    index: Option<&Bound<'_, PyAny>>,
    keep_original: bool,
    csi: bool,
) -> PyResult<String> {
    let path_str = extract_path(filename)?;
    let index_path = index
        .filter(|o| !o.is_none())
        .map(extract_path)
        .transpose()?;
    let meta_byte = meta_char.as_bytes().first().copied().unwrap_or(0);
    let opts = TabixIndexOptions {
        force,
        seq_col,
        start_col,
        end_col,
        preset: preset.map(str::to_owned),
        meta_char: meta_byte,
        line_skip,
        zerobased,
        min_shift,
        index_path,
        keep_original,
        csi,
    };
    tabix::tabix_index(Path::new(&path_str), &opts).map_err(|e| match e.kind() {
        std::io::ErrorKind::AlreadyExists => PyOSError::new_err(e.to_string()),
        std::io::ErrorKind::InvalidInput => PyValueError::new_err(e.to_string()),
        _ => io_err(e),
    })
}

#[pyfunction]
#[pyo3(signature = (line, parser=None))]
fn parse_tabix_line(
    py: Python<'_>,
    line: &str,
    parser: Option<&Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    let kind = extract_parser_kind(parser)?;
    wrap_row(py, line.to_owned(), kind)
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyTabixFile>()?;
    m.add_class::<PyTabixIterator>()?;
    m.add_class::<PyTupleProxy>()?;
    m.add_class::<PyBedProxy>()?;
    m.add_class::<PyGTFProxy>()?;
    m.add_class::<PyGFF3Proxy>()?;
    m.add_class::<PyVCFProxy>()?;
    m.add_class::<PyAsTuple>()?;
    m.add_class::<PyAsBed>()?;
    m.add_class::<PyAsGTF>()?;
    m.add_class::<PyAsGFF3>()?;
    m.add_class::<PyAsVCF>()?;
    m.add_function(wrap_pyfunction!(tabix_compress, m)?)?;
    m.add_function(wrap_pyfunction!(tabix_index, m)?)?;
    m.add_function(wrap_pyfunction!(parse_tabix_line, m)?)?;
    Ok(())
}
