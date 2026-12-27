//! `TabixFile`, `tabix_index`, `tabix_compress`, and row parsers (`asTuple`, `asBed`,
//! `asGTF`, `asGFF3`, `asVCF`) backed by `pysamx_core::tabix` (Phase 2A).

use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use noodles::csi::binning_index::index::header::Format as IndexFormat;
use noodles::csi::binning_index::index::header::format::CoordinateSystem;
use pyo3::basic::CompareOp;
use pyo3::class::gc::{PyTraverseError, PyVisit};
use pyo3::exceptions::{
    PyAttributeError, PyIndexError, PyKeyError, PyNotImplementedError, PyOSError, PyTypeError,
    PyUserWarning, PyValueError,
};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes, PyDict, PyList, PySlice, PyString, PyTuple};
use pysamx_core::tabix::{self, TabixHandle, TabixIndexOptions, TabixRecordIter};

use crate::shared::{PyCallableBool, io_err};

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

fn decode_bytes(bytes: &[u8], encoding: &str, py: Python<'_>) -> PyResult<String> {
    if encoding.eq_ignore_ascii_case("utf-8") || encoding.eq_ignore_ascii_case("utf8") {
        if let Ok(s) = std::str::from_utf8(bytes) {
            return Ok(s.to_owned());
        }
        return PyBytes::new(py, bytes)
            .call_method1("decode", (encoding,))?
            .extract::<String>();
    }
    if encoding.eq_ignore_ascii_case("ascii") && bytes.is_ascii() {
        // SAFETY: validated ASCII is valid UTF-8.
        return Ok(unsafe { std::str::from_utf8_unchecked(bytes) }.to_owned());
    }
    PyBytes::new(py, bytes)
        .call_method1("decode", (encoding,))?
        .extract::<String>()
}

fn decode_bytes_pystr<'py>(
    bytes: &[u8],
    encoding: &str,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyString>> {
    if encoding.eq_ignore_ascii_case("ascii") && bytes.is_ascii() {
        // SAFETY: validated ASCII is valid UTF-8.
        let s = unsafe { std::str::from_utf8_unchecked(bytes) };
        return Ok(PyString::new(py, s));
    }
    if (encoding.eq_ignore_ascii_case("utf-8") || encoding.eq_ignore_ascii_case("utf8"))
        && let Ok(s) = std::str::from_utf8(bytes)
    {
        return Ok(PyString::new(py, s));
    }
    Ok(PyBytes::new(py, bytes)
        .call_method1("decode", (encoding,))?
        .cast_into::<PyString>()?)
}

fn encode_value(obj: &Bound<'_, PyAny>, encoding: &str) -> PyResult<Option<Vec<u8>>> {
    if obj.is_none() {
        return Ok(None);
    }
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(Some(b.as_bytes().to_vec()));
    }
    let s_obj = if obj.is_instance_of::<PyString>() {
        obj.clone()
    } else {
        obj.str()?.into_any()
    };
    if let Ok(s) = s_obj.extract::<String>() {
        let enc_lower = encoding.to_ascii_lowercase();
        if enc_lower == "utf-8" || enc_lower == "utf8" || (enc_lower == "ascii" && s.is_ascii()) {
            return Ok(Some(s.into_bytes()));
        }
    }
    let enc = s_obj.call_method1("encode", (encoding,))?;
    Ok(Some(enc.cast::<PyBytes>()?.as_bytes().to_vec()))
}

fn encode_dot_or_value(obj: &Bound<'_, PyAny>, encoding: &str) -> PyResult<Vec<u8>> {
    Ok(encode_value(obj, encoding)?.unwrap_or_else(|| b".".to_vec()))
}

fn encode_opt_field(obj: &Bound<'_, PyAny>, encoding: &str) -> PyResult<Vec<u8>> {
    Ok(encode_value(obj, encoding)?.unwrap_or_default())
}

fn split_raw_fields(raw: &[u8]) -> Vec<Option<Vec<u8>>> {
    raw.split(|&b| b == b'\t')
        .map(|f| Some(f.to_vec()))
        .collect()
}

fn join_raw_fields(fields: &[Option<Vec<u8>>]) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, f) in fields.iter().enumerate() {
        if i > 0 {
            out.push(b'\t');
        }
        if let Some(b) = f {
            out.extend_from_slice(b);
        }
    }
    out
}

fn norm_index(idx: isize, len: usize) -> PyResult<usize> {
    let resolved = if idx < 0 { idx + len as isize } else { idx };
    if resolved < 0 || resolved as usize >= len {
        return Err(PyIndexError::new_err("list index out of range"));
    }
    Ok(resolved as usize)
}

fn opt_field_to_py<'py>(
    py: Python<'py>,
    field: &Option<Vec<u8>>,
    encoding: &str,
) -> PyResult<Bound<'py, PyAny>> {
    match field {
        Some(b) => Ok(decode_bytes(b, encoding, py)?.into_pyobject(py)?.into_any()),
        None => Ok(py.None().into_bound(py)),
    }
}

fn slice_raw_fields<'py>(
    py: Python<'py>,
    items: &[Option<Vec<u8>>],
    encoding: &str,
    index: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(slice) = index.cast::<PySlice>() {
        let indices = slice.indices(items.len() as isize)?;
        let out = PyList::empty(py);
        let mut i = indices.start;
        while (indices.step > 0 && i < indices.stop) || (indices.step < 0 && i > indices.stop) {
            out.append(opt_field_to_py(py, &items[i as usize], encoding)?)?;
            i += indices.step;
        }
        return Ok(out.into_any());
    }
    let idx = index.extract::<isize>()?;
    let i = norm_index(idx, items.len())?;
    opt_field_to_py(py, &items[i], encoding)
}

fn fields_to_iter(
    py: Python<'_>,
    items: &[Option<Vec<u8>>],
    encoding: &str,
) -> PyResult<Py<PyAny>> {
    let list = PyList::empty(py);
    for f in items {
        list.append(opt_field_to_py(py, f, encoding)?)?;
    }
    Ok(list.call_method0("__iter__")?.unbind())
}

fn compare_bytes(a: &[u8], b: &[u8], op: CompareOp) -> PyResult<bool> {
    match op {
        CompareOp::Eq => Ok(a == b),
        CompareOp::Ne => Ok(a != b),
        _ => Err(PyNotImplementedError::new_err(
            "comparison operator isn't implemented yet",
        )),
    }
}

fn extract_restore_fields(obj: &Bound<'_, PyAny>) -> PyResult<Vec<Option<Vec<u8>>>> {
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(split_raw_fields(b.as_bytes()));
    }
    if let Ok(s) = obj.extract::<String>() {
        return Ok(split_raw_fields(s.as_bytes()));
    }
    if let Ok(list) = obj.cast::<PyList>() {
        let mut out = Vec::with_capacity(list.len());
        for item in list.iter() {
            if item.is_none() {
                out.push(None);
            } else if let Ok(b) = item.cast::<PyBytes>() {
                out.push(Some(b.as_bytes().to_vec()));
            } else {
                out.push(Some(item.extract::<String>()?.into_bytes()));
            }
        }
        return Ok(out);
    }
    Err(PyTypeError::new_err("expected bytes, str, or list"))
}

fn fields_to_state_list<'py>(
    py: Python<'py>,
    fields: &[Option<Vec<u8>>],
) -> PyResult<Bound<'py, PyList>> {
    let list = PyList::empty(py);
    for f in fields {
        match f {
            Some(b) => list.append(PyBytes::new(py, b))?,
            None => list.append(py.None())?,
        }
    }
    Ok(list)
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
// TupleProxy
// ---------------------------------------------------------------------------

#[pyclass(name = "TupleProxy", module = "pysamx", sequence, frozen)]
pub struct PyTupleProxy {
    encoding: String,
    fields: Mutex<Vec<Option<Vec<u8>>>>,
}

impl PyTupleProxy {
    fn from_raw(raw: &[u8], encoding: &str) -> Self {
        Self {
            encoding: encoding.to_owned(),
            fields: Mutex::new(split_raw_fields(raw)),
        }
    }

    fn lock_fields(&self) -> std::sync::MutexGuard<'_, Vec<Option<Vec<u8>>>> {
        self.fields
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }
}

#[pymethods]
impl PyTupleProxy {
    #[new]
    #[pyo3(signature = (data=None, encoding="ascii"))]
    fn new(data: Option<&Bound<'_, PyAny>>, encoding: &str) -> PyResult<Self> {
        let fields = match data {
            Some(obj) if !obj.is_none() => extract_restore_fields(obj)?,
            _ => Vec::new(),
        };
        Ok(Self {
            encoding: encoding.to_owned(),
            fields: Mutex::new(fields),
        })
    }

    fn __len__(&self) -> usize {
        self.lock_fields().len()
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        index: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let fields = self.lock_fields().clone();
        slice_raw_fields(py, &fields, &self.encoding, index)
    }

    fn __setitem__(&self, index: isize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let val = encode_value(value, &self.encoding)?;
        let mut fields = self.lock_fields();
        let i = norm_index(index, fields.len())?;
        fields[i] = val;
        Ok(())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let fields = self.lock_fields().clone();
        fields_to_iter(py, &fields, &self.encoding)
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let raw = join_raw_fields(&self.lock_fields());
        decode_bytes(&raw, &self.encoding, py)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        let fields = self.lock_fields().clone();
        let list = PyList::empty(py);
        for f in fields.iter() {
            list.append(opt_field_to_py(py, f, &self.encoding)?)?;
        }
        list.repr()?.extract::<String>()
    }

    fn __copy__(&self) -> Self {
        Self {
            encoding: self.encoding.clone(),
            fields: Mutex::new(self.lock_fields().clone()),
        }
    }

    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.__copy__()
    }

    fn __reduce__(&self, py: Python<'_>) -> PyResult<(Py<PyAny>, Py<PyTuple>)> {
        let fields = self.lock_fields().clone();
        let state = fields_to_state_list(py, &fields)?;
        let args = (state, self.encoding.as_str()).into_pyobject(py)?.unbind();
        Ok((py.get_type::<Self>().into_any().unbind(), args))
    }

    fn __richcmp__(&self, other: &Bound<'_, PyAny>, op: CompareOp) -> PyResult<bool> {
        let Ok(other_proxy) = other.cast::<PyTupleProxy>() else {
            return Ok(matches!(op, CompareOp::Ne));
        };
        if std::ptr::eq(self, other_proxy.get()) {
            return compare_bytes(b"", b"", op);
        }
        let a = join_raw_fields(&self.lock_fields());
        let b = join_raw_fields(&other_proxy.get().lock_fields());
        compare_bytes(&a, &b, op)
    }
}

// ---------------------------------------------------------------------------
// BedProxy
// ---------------------------------------------------------------------------

#[pyclass(name = "BedProxy", module = "pysamx", sequence, frozen)]
pub struct PyBedProxy {
    encoding: String,
    fields: Mutex<Vec<Option<Vec<u8>>>>,
}

impl PyBedProxy {
    fn from_raw(raw: &[u8], encoding: &str) -> PyResult<Self> {
        let fields = split_raw_fields(raw);
        if fields.len() < 3 {
            return Err(PyValueError::new_err(
                "bed format requires at least three columns",
            ));
        }
        Ok(Self {
            encoding: encoding.to_owned(),
            fields: Mutex::new(fields),
        })
    }

    fn lock_fields(&self) -> std::sync::MutexGuard<'_, Vec<Option<Vec<u8>>>> {
        self.fields
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    fn get_req_str(&self, py: Python<'_>, idx: usize, name: &str) -> PyResult<String> {
        let fields = self.lock_fields().clone();
        let Some(entry) = fields.get(idx) else {
            return Err(PyKeyError::new_err(name.to_owned()));
        };
        match entry {
            Some(b) => decode_bytes(b, &self.encoding, py),
            None => Ok(String::new()),
        }
    }

    fn get_req_int(&self, idx: usize, name: &str) -> PyResult<i64> {
        let fields = self.lock_fields().clone();
        let Some(entry) = fields.get(idx) else {
            return Err(PyKeyError::new_err(name.to_owned()));
        };
        let bytes = entry.as_deref().unwrap_or(b"");
        let s = std::str::from_utf8(bytes)
            .map_err(|e| PyValueError::new_err(format!("invalid BED {name}: {e}")))?;
        s.parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid BED {name} {s:?}: {e}")))
    }

    fn get_req_float(&self, idx: usize, name: &str) -> PyResult<f64> {
        let fields = self.lock_fields().clone();
        let Some(entry) = fields.get(idx) else {
            return Err(PyKeyError::new_err(name.to_owned()));
        };
        let bytes = entry.as_deref().unwrap_or(b"");
        let s = std::str::from_utf8(bytes)
            .map_err(|e| PyValueError::new_err(format!("invalid BED {name}: {e}")))?;
        s.parse::<f64>().map_err(|e| {
            PyValueError::new_err(format!("could not convert string to float: {s:?}: {e}"))
        })
    }

    fn set_req_field(&self, idx: usize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let val = encode_opt_field(value, &self.encoding)?;
        let mut fields = self.lock_fields();
        if idx >= fields.len() {
            return Err(PyIndexError::new_err("list index out of range"));
        }
        fields[idx] = Some(val);
        Ok(())
    }
}

#[pymethods]
impl PyBedProxy {
    #[new]
    #[pyo3(signature = (data=None, encoding="ascii"))]
    fn new(data: Option<&Bound<'_, PyAny>>, encoding: &str) -> PyResult<Self> {
        let fields = match data {
            Some(obj) if !obj.is_none() => extract_restore_fields(obj)?,
            _ => Vec::new(),
        };
        Ok(Self {
            encoding: encoding.to_owned(),
            fields: Mutex::new(fields),
        })
    }

    #[getter]
    fn contig(&self, py: Python<'_>) -> PyResult<String> {
        self.get_req_str(py, 0, "contig")
    }
    #[setter]
    fn set_contig(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(0, value)
    }

    #[getter]
    fn start(&self) -> PyResult<i64> {
        self.get_req_int(1, "start")
    }
    #[setter]
    fn set_start(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(1, value)
    }

    #[getter]
    fn end(&self) -> PyResult<i64> {
        self.get_req_int(2, "end")
    }
    #[setter]
    fn set_end(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(2, value)
    }

    #[getter]
    fn name(&self, py: Python<'_>) -> PyResult<String> {
        self.get_req_str(py, 3, "name")
    }
    #[setter]
    fn set_name(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(3, value)
    }

    #[getter]
    fn score(&self) -> PyResult<f64> {
        self.get_req_float(4, "score")
    }
    #[setter]
    fn set_score(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(4, value)
    }

    #[getter]
    fn strand(&self, py: Python<'_>) -> PyResult<String> {
        self.get_req_str(py, 5, "strand")
    }
    #[setter]
    fn set_strand(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(5, value)
    }

    #[getter(thickStart)]
    fn thick_start(&self) -> PyResult<i64> {
        self.get_req_int(6, "thickStart")
    }
    #[setter(thickStart)]
    fn set_thick_start(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(6, value)
    }

    #[getter(thickEnd)]
    fn thick_end(&self) -> PyResult<i64> {
        self.get_req_int(7, "thickEnd")
    }
    #[setter(thickEnd)]
    fn set_thick_end(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(7, value)
    }

    #[getter(itemRGB)]
    fn item_rgb(&self, py: Python<'_>) -> PyResult<String> {
        self.get_req_str(py, 8, "itemRGB")
    }
    #[setter(itemRGB)]
    fn set_item_rgb(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(8, value)
    }

    #[getter(blockCount)]
    fn block_count(&self) -> PyResult<i64> {
        self.get_req_int(9, "blockCount")
    }
    #[setter(blockCount)]
    fn set_block_count(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(9, value)
    }

    #[getter(blockSizes)]
    fn block_sizes(&self, py: Python<'_>) -> PyResult<String> {
        self.get_req_str(py, 10, "blockSizes")
    }
    #[setter(blockSizes)]
    fn set_block_sizes(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(10, value)
    }

    #[getter(blockStarts)]
    fn block_starts(&self, py: Python<'_>) -> PyResult<String> {
        self.get_req_str(py, 11, "blockStarts")
    }
    #[setter(blockStarts)]
    fn set_block_starts(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_req_field(11, value)
    }

    fn __len__(&self) -> usize {
        self.lock_fields().len()
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        index: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let fields = self.lock_fields().clone();
        slice_raw_fields(py, &fields, &self.encoding, index)
    }

    fn __setitem__(&self, index: isize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let val = encode_value(value, &self.encoding)?;
        let mut fields = self.lock_fields();
        let i = norm_index(index, fields.len())?;
        fields[i] = val;
        Ok(())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let fields = self.lock_fields().clone();
        fields_to_iter(py, &fields, &self.encoding)
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let raw = join_raw_fields(&self.lock_fields());
        decode_bytes(&raw, &self.encoding, py)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!("BedProxy({:?})", self.__str__(py)?))
    }

    fn __copy__(&self) -> Self {
        Self {
            encoding: self.encoding.clone(),
            fields: Mutex::new(self.lock_fields().clone()),
        }
    }

    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.__copy__()
    }

    fn __reduce__(&self, py: Python<'_>) -> PyResult<(Py<PyAny>, Py<PyTuple>)> {
        let fields = self.lock_fields().clone();
        let state = fields_to_state_list(py, &fields)?;
        let args = (state, self.encoding.as_str()).into_pyobject(py)?.unbind();
        Ok((py.get_type::<Self>().into_any().unbind(), args))
    }

    fn __richcmp__(&self, other: &Bound<'_, PyAny>, op: CompareOp) -> PyResult<bool> {
        let Ok(other_proxy) = other.cast::<PyBedProxy>() else {
            return Ok(matches!(op, CompareOp::Ne));
        };
        if std::ptr::eq(self, other_proxy.get()) {
            return compare_bytes(b"", b"", op);
        }
        let a = join_raw_fields(&self.lock_fields());
        let b = join_raw_fields(&other_proxy.get().lock_fields());
        compare_bytes(&a, &b, op)
    }
}

// ---------------------------------------------------------------------------
// Shared GTF / GFF3 state
// ---------------------------------------------------------------------------

fn parse_numeric_or_str<'py>(py: Python<'py>, v: &str) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(fv) = v.parse::<f64>() {
        if let Ok(iv) = v.parse::<i64>() {
            return Ok(iv.into_pyobject(py)?.into_any());
        }
        if fv.is_finite() && fv.fract() == 0.0 && fv >= i64::MIN as f64 && fv <= i64::MAX as f64 {
            return Ok((fv as i64).into_pyobject(py)?.into_any());
        }
        return Ok(fv.into_pyobject(py)?.into_any());
    }
    Ok(v.into_pyobject(py)?.into_any())
}

fn split_attributes(attrs: &str) -> Vec<&str> {
    let mut quoted = false;
    let mut escaped = false;
    attrs
        .split(|ch| {
            if escaped {
                escaped = false;
                return false;
            }
            if ch == '\\' && quoted {
                escaped = true;
                return false;
            }
            if ch == '"' {
                quoted = !quoted;
            }
            ch == ';' && !quoted
        })
        .collect()
}

fn parse_gtf_attr_dict<'py>(py: Python<'py>, attrs: &str) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    let trimmed = attrs.trim();
    if trimmed.is_empty() || trimmed == "." {
        return Ok(dict);
    }
    let chunks = split_attributes(trimmed);
    for raw in chunks {
        let mut entry = raw.trim();
        if entry.ends_with(';') {
            entry = entry[..entry.len() - 1].trim();
        }
        if entry.is_empty() {
            continue;
        }
        let Some((k, rest)) = entry.split_once(char::is_whitespace) else {
            continue;
        };
        let v = rest.trim();
        if v.len() >= 2 && v.starts_with('"') && v.ends_with('"') {
            dict.set_item(k, &v[1..v.len() - 1])?;
        } else {
            dict.set_item(k, parse_numeric_or_str(py, v)?)?;
        }
    }
    Ok(dict)
}

fn parse_gff3_attr_dict<'py>(py: Python<'py>, attrs: &str) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    let trimmed = attrs.trim();
    if trimmed.is_empty() || trimmed == "." {
        return Ok(dict);
    }
    for entry in split_attributes(trimmed) {
        let entry = entry.trim();
        if entry.is_empty() {
            continue;
        }
        if let Some((k, v)) = entry.split_once('=') {
            let v = v.trim();
            dict.set_item(k.trim(), parse_numeric_or_str(py, v)?)?;
        }
    }
    Ok(dict)
}

fn format_attr_dict(py: Python<'_>, dict: &Py<PyDict>, is_gff3: bool) -> PyResult<String> {
    let bound = dict.bind(py).copy()?;
    let mut parts = Vec::with_capacity(bound.len());
    for (k, v) in bound
        .iter()
        .map(|(k, v)| (k.unbind(), v.unbind()))
        .collect::<Vec<_>>()
    {
        let k = k.bind(py);
        let v = v.bind(py);
        let ks = k.str()?.extract::<String>()?;
        if is_gff3 {
            let vs = v.str()?.extract::<String>()?;
            parts.push(format!("{ks}={vs}"));
        } else if v.is_instance_of::<PyString>() {
            let vs = v.extract::<String>()?;
            parts.push(format!("{ks} \"{vs}\""));
        } else {
            let vs = v.str()?.extract::<String>()?;
            parts.push(format!("{ks} {vs}"));
        }
    }
    if is_gff3 {
        Ok(parts.join(";"))
    } else {
        Ok(format!("{};", parts.join("; ")))
    }
}

struct GffInner {
    fields: Vec<Option<Vec<u8>>>,
    attr_dict: Option<Py<PyDict>>,
    attr_dict_dirty: bool,
}

impl GffInner {
    fn from_raw(raw: &[u8], kind: &str) -> PyResult<Self> {
        let fields = split_raw_fields(raw);
        if fields.len() != 9 {
            return Err(PyValueError::new_err(format!(
                "parsing error: expected 9 {kind} fields, got {}",
                fields.len()
            )));
        }
        Ok(Self {
            fields,
            attr_dict: None,
            attr_dict_dirty: false,
        })
    }

    fn from_fields(fields: Vec<Option<Vec<u8>>>) -> Self {
        Self {
            fields,
            attr_dict: None,
            attr_dict_dirty: false,
        }
    }

    fn ensure_attr_dict(
        &mut self,
        py: Python<'_>,
        is_gff3: bool,
        encoding: &str,
    ) -> PyResult<Py<PyDict>> {
        if let Some(ref d) = self.attr_dict {
            return Ok(d.clone_ref(py));
        }
        let raw_attr = self.fields.get(8).and_then(|o| o.as_deref()).unwrap_or(b"");
        let attr_str = decode_bytes(raw_attr, encoding, py)?;
        let dict = if is_gff3 {
            parse_gff3_attr_dict(py, &attr_str)?
        } else {
            parse_gtf_attr_dict(py, &attr_str)?
        };
        let owned = dict.unbind();
        self.attr_dict = Some(owned.clone_ref(py));
        Ok(owned)
    }

    fn serialized_attributes(
        &self,
        py: Python<'_>,
        is_gff3: bool,
        encoding: &str,
    ) -> PyResult<String> {
        if self.attr_dict_dirty
            && let Some(ref d) = self.attr_dict
        {
            return format_attr_dict(py, d, is_gff3);
        }
        match self.fields.get(8) {
            Some(Some(b)) => decode_bytes(b, encoding, py),
            _ => Ok(String::new()),
        }
    }

    fn snapshot_fields(
        &self,
        py: Python<'_>,
        is_gff3: bool,
        encoding: &str,
    ) -> PyResult<Vec<Option<Vec<u8>>>> {
        let mut out = self.fields.clone();
        if self.attr_dict_dirty
            && let Some(ref d) = self.attr_dict
        {
            let s = format_attr_dict(py, d, is_gff3)?;
            let py_s = s.into_pyobject(py)?;
            if out.len() > 8 {
                out[8] = encode_value(py_s.as_any(), encoding)?;
            }
        }
        Ok(out)
    }

    fn to_raw_string(&self, py: Python<'_>, is_gff3: bool, encoding: &str) -> PyResult<String> {
        let mut parts = Vec::with_capacity(self.fields.len());
        for (i, f) in self.fields.iter().enumerate() {
            if i == 8
                && self.attr_dict_dirty
                && let Some(d) = self.attr_dict.as_ref()
            {
                parts.push(format_attr_dict(py, d, is_gff3)?);
            } else {
                match f {
                    Some(b) => parts.push(decode_bytes(b, encoding, py)?),
                    None => parts.push(String::new()),
                }
            }
        }
        Ok(parts.join("\t"))
    }

    fn get_str_field(&self, py: Python<'_>, idx: usize, encoding: &str) -> PyResult<String> {
        match self.fields.get(idx) {
            Some(Some(b)) => decode_bytes(b, encoding, py),
            _ => Ok(String::new()),
        }
    }

    fn get_dot_or_str<'py>(
        &self,
        py: Python<'py>,
        idx: usize,
        encoding: &str,
    ) -> PyResult<Bound<'py, PyAny>> {
        match self.fields.get(idx) {
            Some(Some(b)) if b == b"." => Ok(py.None().into_bound(py)),
            Some(Some(b)) => Ok(decode_bytes(b, encoding, py)?.into_pyobject(py)?.into_any()),
            _ => Ok(py.None().into_bound(py)),
        }
    }

    fn get_start(&self) -> PyResult<i64> {
        let b = self.fields.get(3).and_then(|o| o.as_deref()).unwrap_or(b"");
        let s = std::str::from_utf8(b)
            .map_err(|e| PyValueError::new_err(format!("invalid start: {e}")))?;
        let v = s
            .parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid start {s:?}: {e}")))?;
        Ok(v - 1)
    }

    fn get_end(&self) -> PyResult<i64> {
        let b = self.fields.get(4).and_then(|o| o.as_deref()).unwrap_or(b"");
        let s = std::str::from_utf8(b)
            .map_err(|e| PyValueError::new_err(format!("invalid end: {e}")))?;
        s.parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid end {s:?}: {e}")))
    }

    fn get_score<'py>(&self, py: Python<'py>, encoding: &str) -> PyResult<Bound<'py, PyAny>> {
        let b = self
            .fields
            .get(5)
            .and_then(|o| o.as_deref())
            .unwrap_or(b".");
        if b == b"." {
            return Ok(py.None().into_bound(py));
        }
        let s = decode_bytes(b, encoding, py)?;
        if let Ok(v) = s.parse::<f64>() {
            return Ok(v.into_pyobject(py)?.into_any());
        }
        Ok(s.into_pyobject(py)?.into_any())
    }

    fn get_frame<'py>(&self, py: Python<'py>, encoding: &str) -> PyResult<Bound<'py, PyAny>> {
        let b = self
            .fields
            .get(7)
            .and_then(|o| o.as_deref())
            .unwrap_or(b".");
        if b == b"." {
            return Ok(py.None().into_bound(py));
        }
        let s = decode_bytes(b, encoding, py)?;
        if let Ok(v) = s.parse::<i64>() {
            return Ok(v.into_pyobject(py)?.into_any());
        }
        Ok(s.into_pyobject(py)?.into_any())
    }

    fn setattr(
        &mut self,
        py: Python<'_>,
        key: &str,
        value: &Bound<'_, PyAny>,
        is_gff3: bool,
        encoding: &str,
    ) -> PyResult<()> {
        let idx = match key {
            "contig" => Some(0),
            "source" => Some(1),
            "feature" => Some(2),
            "start" => Some(3),
            "end" => Some(4),
            "score" => Some(5),
            "strand" => Some(6),
            "frame" => Some(7),
            "attributes" => Some(8),
            _ => None,
        };
        if idx.is_some_and(|i| i >= self.fields.len()) {
            return Err(PyIndexError::new_err("list index out of range"));
        }
        match key {
            "contig" => {
                self.fields[0] = Some(encode_dot_or_value(value, encoding)?);
            }
            "source" => {
                self.fields[1] = Some(encode_dot_or_value(value, encoding)?);
            }
            "feature" => {
                self.fields[2] = Some(encode_dot_or_value(value, encoding)?);
            }
            "start" => {
                if value.is_none() {
                    self.fields[3] = Some(b".".to_vec());
                } else {
                    let v = value.extract::<i64>()?;
                    self.fields[3] = Some(
                        v.checked_add(1)
                            .ok_or_else(|| PyValueError::new_err("coordinate overflow"))?
                            .to_string()
                            .into_bytes(),
                    );
                }
            }
            "end" => {
                self.fields[4] = Some(encode_dot_or_value(value, encoding)?);
            }
            "score" => {
                self.fields[5] = Some(encode_dot_or_value(value, encoding)?);
            }
            "strand" => {
                self.fields[6] = Some(encode_dot_or_value(value, encoding)?);
            }
            "frame" => {
                self.fields[7] = Some(encode_dot_or_value(value, encoding)?);
            }
            "attributes" => {
                self.fields[8] = Some(encode_dot_or_value(value, encoding)?);
                self.attr_dict = None;
                self.attr_dict_dirty = false;
            }
            other => {
                let d = self.ensure_attr_dict(py, is_gff3, encoding)?;
                d.bind(py).set_item(other, value)?;
                self.attr_dict_dirty = true;
            }
        }
        Ok(())
    }

    fn getitem<'py>(
        &mut self,
        py: Python<'py>,
        key: &Bound<'py, PyAny>,
        is_gff3: bool,
        encoding: &str,
    ) -> PyResult<Bound<'py, PyAny>> {
        if key.is_instance_of::<PyString>() {
            let k = key.extract::<String>()?;
            let d = self.ensure_attr_dict(py, is_gff3, encoding)?;
            let bound = d.bind(py);
            return bound.get_item(&k)?.ok_or_else(|| PyKeyError::new_err(k));
        }
        slice_raw_fields(py, &self.fields, encoding, key)
    }

    fn getattr<'py>(
        &mut self,
        py: Python<'py>,
        key: &str,
        is_gff3: bool,
        encoding: &str,
    ) -> PyResult<Bound<'py, PyAny>> {
        let d = self.ensure_attr_dict(py, is_gff3, encoding)?;
        let bound = d.bind(py);
        bound
            .get_item(key)?
            .ok_or_else(|| PyAttributeError::new_err(format!("no attribute {key:?}")))
    }

    fn compare_gff(
        &self,
        other: &GffInner,
        py: Python<'_>,
        is_gff3: bool,
        encoding_a: &str,
        encoding_b: &str,
        op: CompareOp,
    ) -> PyResult<bool> {
        match op {
            CompareOp::Eq => {
                let a = self.to_raw_string(py, is_gff3, encoding_a)?;
                let b = other.to_raw_string(py, is_gff3, encoding_b)?;
                Ok(a == b)
            }
            CompareOp::Ne => {
                let a = self.to_raw_string(py, is_gff3, encoding_a)?;
                let b = other.to_raw_string(py, is_gff3, encoding_b)?;
                Ok(a != b)
            }
            CompareOp::Lt | CompareOp::Le => {
                let ka = (
                    self.get_str_field(py, 0, encoding_a)?,
                    self.get_str_field(py, 6, encoding_a)?,
                    self.get_start()?,
                );
                let kb = (
                    other.get_str_field(py, 0, encoding_b)?,
                    other.get_str_field(py, 6, encoding_b)?,
                    other.get_start()?,
                );
                Ok(if matches!(op, CompareOp::Lt) {
                    ka < kb
                } else {
                    ka <= kb
                })
            }
            _ => Err(PyNotImplementedError::new_err(
                "comparison operator isn't implemented yet",
            )),
        }
    }
}

fn gff_snapshot(inner: &Mutex<GffInner>, py: Python<'_>) -> GffInner {
    // The GC traversal takes this mutex while the world is stopped. Keep every
    // critical section attached and free of Python allocation/callbacks.
    let guard = inner.lock().unwrap_or_else(|p| p.into_inner());
    GffInner {
        fields: guard.fields.clone(),
        attr_dict: guard.attr_dict.as_ref().map(|d| d.clone_ref(py)),
        attr_dict_dirty: guard.attr_dict_dirty,
    }
}

// Snapshot in address order and release each lock before Python comparison/formatting.
fn gff_pair(a: &Mutex<GffInner>, b: &Mutex<GffInner>, py: Python<'_>) -> (GffInner, GffInner) {
    if std::ptr::from_ref(a).addr() < std::ptr::from_ref(b).addr() {
        (gff_snapshot(a, py), gff_snapshot(b, py))
    } else {
        let second = gff_snapshot(b, py);
        (gff_snapshot(a, py), second)
    }
}

fn gff_dict(
    inner: &Mutex<GffInner>,
    py: Python<'_>,
    is_gff3: bool,
    encoding: &str,
) -> PyResult<Py<PyDict>> {
    // Cached dictionaries need only a refcount increment, not a field snapshot.
    let cached = {
        let guard = inner.lock().unwrap_or_else(|p| p.into_inner());
        guard.attr_dict.as_ref().map(|d| d.clone_ref(py))
    };
    if let Some(dict) = cached {
        return Ok(dict);
    }
    loop {
        let mut snapshot = gff_snapshot(inner, py);
        let dict = snapshot.ensure_attr_dict(py, is_gff3, encoding)?;
        let mut guard = inner.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(d) = &guard.attr_dict {
            return Ok(d.clone_ref(py));
        }
        if guard.fields != snapshot.fields {
            continue;
        }
        guard.attr_dict = Some(dict.clone_ref(py));
        return Ok(dict);
    }
}

fn gff_setattr(
    inner: &Mutex<GffInner>,
    py: Python<'_>,
    key: &str,
    value: &Bound<'_, PyAny>,
    is_gff3: bool,
    encoding: &str,
) -> PyResult<()> {
    let idx = [
        "contig",
        "source",
        "feature",
        "start",
        "end",
        "score",
        "strand",
        "frame",
        "attributes",
    ]
    .iter()
    .position(|k| *k == key);
    if let Some(idx) = idx {
        let mut snapshot = gff_snapshot(inner, py);
        snapshot.setattr(py, key, value, is_gff3, encoding)?;
        let old_dict = {
            let mut guard = inner.lock().unwrap_or_else(|p| p.into_inner());
            // snapshot.setattr already validated the index. Field count is
            // immutable, so indexing cannot fail inside the critical section.
            guard.fields[idx] = snapshot.fields[idx].take();
            if idx == 8 {
                guard.attr_dict_dirty = false;
                guard.attr_dict.take()
            } else {
                None
            }
        };
        drop(old_dict);
    } else {
        let dict = gff_dict(inner, py, is_gff3, encoding)?;
        dict.bind(py).set_item(key, value)?;
        inner
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .attr_dict_dirty = true;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// GTFProxy
// ---------------------------------------------------------------------------

#[pyclass(name = "GTFProxy", module = "pysamx", sequence, frozen)]
pub struct PyGTFProxy {
    encoding: String,
    inner: Mutex<GffInner>,
}

impl PyGTFProxy {
    fn from_raw(raw: &[u8], encoding: &str) -> PyResult<Self> {
        Ok(Self {
            encoding: encoding.to_owned(),
            inner: Mutex::new(GffInner::from_raw(raw, "GTF")?),
        })
    }

    fn lock_inner(&self) -> std::sync::MutexGuard<'_, GffInner> {
        self.inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }
}

#[pymethods]
impl PyGTFProxy {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        let guard = self.inner.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(d) = &guard.attr_dict {
            visit.call(d)?;
        }
        Ok(())
    }

    fn __clear__(&self) {
        let old = {
            self.inner
                .lock()
                .unwrap_or_else(|p| p.into_inner())
                .attr_dict
                .take()
        };
        drop(old);
    }

    #[new]
    #[pyo3(signature = (data=None, encoding="ascii"))]
    fn new(data: Option<&Bound<'_, PyAny>>, encoding: &str) -> PyResult<Self> {
        let fields = match data {
            Some(obj) if !obj.is_none() => extract_restore_fields(obj)?,
            _ => vec![Some(Vec::new()); 9],
        };
        Ok(Self {
            encoding: encoding.to_owned(),
            inner: Mutex::new(GffInner::from_fields(fields)),
        })
    }

    #[getter]
    fn contig(&self, py: Python<'_>) -> PyResult<String> {
        gff_snapshot(&self.inner, py).get_str_field(py, 0, &self.encoding)
    }
    #[getter]
    fn source<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_dot_or_str(py, 1, &self.encoding)
    }
    #[getter]
    fn feature<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_dot_or_str(py, 2, &self.encoding)
    }
    #[getter]
    fn start(&self, py: Python<'_>) -> PyResult<i64> {
        gff_snapshot(&self.inner, py).get_start()
    }
    #[getter]
    fn end(&self, py: Python<'_>) -> PyResult<i64> {
        gff_snapshot(&self.inner, py).get_end()
    }
    #[getter]
    fn score<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_score(py, &self.encoding)
    }
    #[getter]
    fn strand<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_dot_or_str(py, 6, &self.encoding)
    }
    #[getter]
    fn frame<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_frame(py, &self.encoding)
    }
    #[getter]
    fn attributes(&self, py: Python<'_>) -> PyResult<String> {
        gff_snapshot(&self.inner, py).serialized_attributes(py, false, &self.encoding)
    }

    fn __getattr__<'py>(&self, py: Python<'py>, key: &str) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).getattr(py, key, false, &self.encoding)
    }

    fn __setattr__(&self, py: Python<'_>, key: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        gff_setattr(&self.inner, py, key, value, false, &self.encoding)
    }

    #[pyo3(name = "setAttribute")]
    fn set_attribute(&self, py: Python<'_>, name: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let d = gff_dict(&self.inner, py, false, &self.encoding)?;
        d.bind(py).set_item(name, value)?;
        self.lock_inner().attr_dict_dirty = true;
        Ok(())
    }

    #[pyo3(name = "asDict")]
    fn as_dict(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        let d = gff_dict(&self.inner, py, false, &self.encoding)?;
        self.lock_inner().attr_dict_dirty = true;
        Ok(d)
    }

    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        self.as_dict(py)
    }

    #[pyo3(name = "as_dict")]
    fn as_dict_snake(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        self.as_dict(py)
    }

    #[pyo3(name = "from_dict")]
    #[allow(clippy::wrong_self_convention)]
    fn from_dict(&self, py: Python<'_>, d: &Bound<'_, PyDict>) -> PyResult<()> {
        let owned = d.copy()?.unbind();
        let s = format_attr_dict(py, &owned, false)?;
        let value = encode_value(s.into_pyobject(py)?.as_any(), &self.encoding)?;
        if self.lock_inner().fields.len() <= 8 {
            return Err(PyIndexError::new_err("list index out of range"));
        }
        let old = {
            let mut inner = self.lock_inner();
            inner.fields[8] = value;
            inner.attr_dict_dirty = false;
            inner.attr_dict.take()
        };
        drop(old);
        Ok(())
    }

    #[pyo3(name = "fromDict")]
    #[allow(clippy::wrong_self_convention)]
    fn from_dict_camel(&self, py: Python<'_>, d: &Bound<'_, PyDict>) -> PyResult<()> {
        self.from_dict(py, d)
    }

    fn keys<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let d = gff_dict(&self.inner, py, false, &self.encoding)?;
        let keys = d.bind(py).call_method0("keys")?;
        Ok(keys)
    }

    fn __len__(&self) -> usize {
        self.lock_inner().fields.len()
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).getitem(py, key, false, &self.encoding)
    }

    fn __setitem__(&self, index: isize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let value = encode_value(value, &self.encoding)?;
        let len = self.lock_inner().fields.len();
        let i = norm_index(index, len)?;
        let old = {
            let mut inner = self.lock_inner();
            inner.fields[i] = value;
            if i == 8 {
                inner.attr_dict_dirty = false;
                inner.attr_dict.take()
            } else {
                None
            }
        };
        drop(old);
        Ok(())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let inner = gff_snapshot(&self.inner, py);
        fields_to_iter(py, &inner.fields, &self.encoding)
    }

    fn __contains__(&self, py: Python<'_>, key: &str) -> PyResult<bool> {
        let d = gff_dict(&self.inner, py, false, &self.encoding)?;
        d.bind(py).contains(key)
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        gff_snapshot(&self.inner, py).to_raw_string(py, false, &self.encoding)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!("GTFProxy({:?})", self.__str__(py)?))
    }

    fn __copy__(&self, py: Python<'_>) -> PyResult<Self> {
        let fields = gff_snapshot(&self.inner, py).snapshot_fields(py, false, &self.encoding)?;
        Ok(Self {
            encoding: self.encoding.clone(),
            inner: Mutex::new(GffInner::from_fields(fields)),
        })
    }

    fn __deepcopy__(&self, py: Python<'_>, _memo: &Bound<'_, PyAny>) -> PyResult<Self> {
        self.__copy__(py)
    }

    fn __reduce__(&self, py: Python<'_>) -> PyResult<(Py<PyAny>, Py<PyTuple>)> {
        let fields = gff_snapshot(&self.inner, py).snapshot_fields(py, false, &self.encoding)?;
        let state = fields_to_state_list(py, &fields)?;
        let args = (state, self.encoding.as_str()).into_pyobject(py)?.unbind();
        Ok((py.get_type::<Self>().into_any().unbind(), args))
    }

    fn __richcmp__(
        &self,
        py: Python<'_>,
        other: &Bound<'_, PyAny>,
        op: CompareOp,
    ) -> PyResult<bool> {
        let Ok(other_proxy) = other.cast::<PyGTFProxy>() else {
            return Ok(matches!(op, CompareOp::Ne));
        };
        if std::ptr::eq(self, other_proxy.get()) {
            return match op {
                CompareOp::Eq | CompareOp::Le => Ok(true),
                CompareOp::Ne | CompareOp::Lt => Ok(false),
                _ => Err(PyNotImplementedError::new_err(
                    "comparison operator isn't implemented yet",
                )),
            };
        }
        let (a, b) = gff_pair(&self.inner, &other_proxy.get().inner, py);
        a.compare_gff(
            &b,
            py,
            false,
            &self.encoding,
            &other_proxy.get().encoding,
            op,
        )
    }
}

// ---------------------------------------------------------------------------
// GFF3Proxy
// ---------------------------------------------------------------------------

#[pyclass(name = "GFF3Proxy", module = "pysamx", sequence, frozen)]
pub struct PyGFF3Proxy {
    encoding: String,
    inner: Mutex<GffInner>,
}

impl PyGFF3Proxy {
    fn from_raw(raw: &[u8], encoding: &str) -> PyResult<Self> {
        Ok(Self {
            encoding: encoding.to_owned(),
            inner: Mutex::new(GffInner::from_raw(raw, "GFF3")?),
        })
    }

    fn lock_inner(&self) -> std::sync::MutexGuard<'_, GffInner> {
        self.inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }
}

#[pymethods]
impl PyGFF3Proxy {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        let guard = self.inner.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(d) = &guard.attr_dict {
            visit.call(d)?;
        }
        Ok(())
    }

    fn __clear__(&self) {
        let old = {
            self.inner
                .lock()
                .unwrap_or_else(|p| p.into_inner())
                .attr_dict
                .take()
        };
        drop(old);
    }

    #[new]
    #[pyo3(signature = (data=None, encoding="ascii"))]
    fn new(data: Option<&Bound<'_, PyAny>>, encoding: &str) -> PyResult<Self> {
        let fields = match data {
            Some(obj) if !obj.is_none() => extract_restore_fields(obj)?,
            _ => vec![Some(Vec::new()); 9],
        };
        Ok(Self {
            encoding: encoding.to_owned(),
            inner: Mutex::new(GffInner::from_fields(fields)),
        })
    }

    #[getter]
    fn contig(&self, py: Python<'_>) -> PyResult<String> {
        gff_snapshot(&self.inner, py).get_str_field(py, 0, &self.encoding)
    }
    #[getter]
    fn source<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_dot_or_str(py, 1, &self.encoding)
    }
    #[getter]
    fn feature<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_dot_or_str(py, 2, &self.encoding)
    }
    #[getter]
    fn start(&self, py: Python<'_>) -> PyResult<i64> {
        gff_snapshot(&self.inner, py).get_start()
    }
    #[getter]
    fn end(&self, py: Python<'_>) -> PyResult<i64> {
        gff_snapshot(&self.inner, py).get_end()
    }
    #[getter]
    fn score<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_score(py, &self.encoding)
    }
    #[getter]
    fn strand<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_dot_or_str(py, 6, &self.encoding)
    }
    #[getter]
    fn frame<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).get_frame(py, &self.encoding)
    }
    #[getter]
    fn attributes(&self, py: Python<'_>) -> PyResult<String> {
        gff_snapshot(&self.inner, py).serialized_attributes(py, true, &self.encoding)
    }

    fn __getattr__<'py>(&self, py: Python<'py>, key: &str) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).getattr(py, key, true, &self.encoding)
    }

    fn __setattr__(&self, py: Python<'_>, key: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        gff_setattr(&self.inner, py, key, value, true, &self.encoding)
    }

    #[pyo3(name = "setAttribute")]
    fn set_attribute(&self, py: Python<'_>, name: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let d = gff_dict(&self.inner, py, true, &self.encoding)?;
        d.bind(py).set_item(name, value)?;
        self.lock_inner().attr_dict_dirty = true;
        Ok(())
    }

    #[pyo3(name = "asDict")]
    fn as_dict(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        let d = gff_dict(&self.inner, py, true, &self.encoding)?;
        self.lock_inner().attr_dict_dirty = true;
        Ok(d)
    }

    #[pyo3(name = "as_dict")]
    fn as_dict_snake(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        self.as_dict(py)
    }

    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        self.as_dict(py)
    }

    #[pyo3(name = "from_dict")]
    #[allow(clippy::wrong_self_convention)]
    fn from_dict(&self, py: Python<'_>, d: &Bound<'_, PyDict>) -> PyResult<()> {
        let owned = d.copy()?.unbind();
        let s = format_attr_dict(py, &owned, true)?;
        let value = encode_value(s.into_pyobject(py)?.as_any(), &self.encoding)?;
        if self.lock_inner().fields.len() <= 8 {
            return Err(PyIndexError::new_err("list index out of range"));
        }
        let old = {
            let mut inner = self.lock_inner();
            inner.fields[8] = value;
            inner.attr_dict_dirty = false;
            inner.attr_dict.take()
        };
        drop(old);
        Ok(())
    }

    #[pyo3(name = "fromDict")]
    #[allow(clippy::wrong_self_convention)]
    fn from_dict_camel(&self, py: Python<'_>, d: &Bound<'_, PyDict>) -> PyResult<()> {
        self.from_dict(py, d)
    }

    fn keys<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let d = gff_dict(&self.inner, py, true, &self.encoding)?;
        let keys = d.bind(py).call_method0("keys")?;
        Ok(keys)
    }

    fn __len__(&self) -> usize {
        self.lock_inner().fields.len()
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        gff_snapshot(&self.inner, py).getitem(py, key, true, &self.encoding)
    }

    fn __setitem__(&self, index: isize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let value = encode_value(value, &self.encoding)?;
        let len = self.lock_inner().fields.len();
        let i = norm_index(index, len)?;
        let old = {
            let mut inner = self.lock_inner();
            inner.fields[i] = value;
            if i == 8 {
                inner.attr_dict_dirty = false;
                inner.attr_dict.take()
            } else {
                None
            }
        };
        drop(old);
        Ok(())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let inner = gff_snapshot(&self.inner, py);
        fields_to_iter(py, &inner.fields, &self.encoding)
    }

    fn __contains__(&self, py: Python<'_>, key: &str) -> PyResult<bool> {
        let d = gff_dict(&self.inner, py, true, &self.encoding)?;
        d.bind(py).contains(key)
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        gff_snapshot(&self.inner, py).to_raw_string(py, true, &self.encoding)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!("GFF3Proxy({:?})", self.__str__(py)?))
    }

    fn __copy__(&self, py: Python<'_>) -> PyResult<Self> {
        let fields = gff_snapshot(&self.inner, py).snapshot_fields(py, true, &self.encoding)?;
        Ok(Self {
            encoding: self.encoding.clone(),
            inner: Mutex::new(GffInner::from_fields(fields)),
        })
    }

    fn __deepcopy__(&self, py: Python<'_>, _memo: &Bound<'_, PyAny>) -> PyResult<Self> {
        self.__copy__(py)
    }

    fn __reduce__(&self, py: Python<'_>) -> PyResult<(Py<PyAny>, Py<PyTuple>)> {
        let fields = gff_snapshot(&self.inner, py).snapshot_fields(py, true, &self.encoding)?;
        let state = fields_to_state_list(py, &fields)?;
        let args = (state, self.encoding.as_str()).into_pyobject(py)?.unbind();
        Ok((py.get_type::<Self>().into_any().unbind(), args))
    }

    fn __richcmp__(
        &self,
        py: Python<'_>,
        other: &Bound<'_, PyAny>,
        op: CompareOp,
    ) -> PyResult<bool> {
        let Ok(other_proxy) = other.cast::<PyGFF3Proxy>() else {
            return Ok(matches!(op, CompareOp::Ne));
        };
        if std::ptr::eq(self, other_proxy.get()) {
            return match op {
                CompareOp::Eq | CompareOp::Le => Ok(true),
                CompareOp::Ne | CompareOp::Lt => Ok(false),
                _ => Err(PyNotImplementedError::new_err(
                    "comparison operator isn't implemented yet",
                )),
            };
        }
        let (a, b) = gff_pair(&self.inner, &other_proxy.get().inner, py);
        a.compare_gff(
            &b,
            py,
            true,
            &self.encoding,
            &other_proxy.get().encoding,
            op,
        )
    }
}

// ---------------------------------------------------------------------------
// VCFProxy
// ---------------------------------------------------------------------------

#[pyclass(name = "VCFProxy", module = "pysamx", sequence, frozen)]
pub struct PyVCFProxy {
    encoding: String,
    fields: Mutex<Vec<Option<Vec<u8>>>>,
}

impl PyVCFProxy {
    fn from_raw(raw: &[u8], encoding: &str) -> PyResult<Self> {
        let fields = split_raw_fields(raw);
        if fields.len() < 8 {
            return Err(PyValueError::new_err(format!(
                "VCF record has fewer than 8 columns ({})",
                fields.len()
            )));
        }
        Ok(Self {
            encoding: encoding.to_owned(),
            fields: Mutex::new(fields),
        })
    }

    fn lock_fields(&self) -> std::sync::MutexGuard<'_, Vec<Option<Vec<u8>>>> {
        self.fields
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    fn get_str_field(&self, py: Python<'_>, idx: usize) -> PyResult<String> {
        let fields = self.lock_fields().clone();
        match fields.get(idx) {
            Some(Some(b)) => decode_bytes(b, &self.encoding, py),
            _ => Ok(String::new()),
        }
    }

    fn set_str_field(&self, idx: usize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let val = encode_opt_field(value, &self.encoding)?;
        let mut fields = self.lock_fields();
        if idx >= fields.len() {
            return Err(PyIndexError::new_err("list index out of range"));
        }
        fields[idx] = Some(val);
        Ok(())
    }
}

#[pymethods]
impl PyVCFProxy {
    #[new]
    #[pyo3(signature = (data=None, encoding="ascii"))]
    fn new(data: Option<&Bound<'_, PyAny>>, encoding: &str) -> PyResult<Self> {
        let fields = match data {
            Some(obj) if !obj.is_none() => extract_restore_fields(obj)?,
            _ => Vec::new(),
        };
        Ok(Self {
            encoding: encoding.to_owned(),
            fields: Mutex::new(fields),
        })
    }

    #[getter]
    fn contig(&self, py: Python<'_>) -> PyResult<String> {
        self.get_str_field(py, 0)
    }
    #[setter]
    fn set_contig(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(0, value)
    }

    #[getter]
    fn pos(&self) -> PyResult<i64> {
        let fields = self.lock_fields().clone();
        let b = fields.get(1).and_then(|o| o.as_deref()).unwrap_or(b"");
        let s = std::str::from_utf8(b)
            .map_err(|e| PyValueError::new_err(format!("invalid VCF pos: {e}")))?;
        let v = s
            .parse::<i64>()
            .map_err(|e| PyValueError::new_err(format!("invalid VCF pos {s:?}: {e}")))?;
        Ok(v - 1)
    }
    #[setter]
    fn set_pos(&self, value: i64) -> PyResult<()> {
        let mut fields = self.lock_fields();
        if fields.len() <= 1 {
            return Err(PyIndexError::new_err("list index out of range"));
        }
        fields[1] = Some(
            value
                .checked_add(1)
                .ok_or_else(|| PyValueError::new_err("coordinate overflow"))?
                .to_string()
                .into_bytes(),
        );
        Ok(())
    }

    #[getter]
    fn id(&self, py: Python<'_>) -> PyResult<String> {
        self.get_str_field(py, 2)
    }
    #[setter]
    fn set_id(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(2, value)
    }

    #[getter(r#ref)]
    fn reference(&self, py: Python<'_>) -> PyResult<String> {
        self.get_str_field(py, 3)
    }
    #[setter(r#ref)]
    fn set_reference(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(3, value)
    }

    #[getter]
    fn alt(&self, py: Python<'_>) -> PyResult<String> {
        self.get_str_field(py, 4)
    }
    #[setter]
    fn set_alt(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(4, value)
    }

    #[getter]
    fn qual(&self, py: Python<'_>) -> PyResult<String> {
        self.get_str_field(py, 5)
    }
    #[setter]
    fn set_qual(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(5, value)
    }

    #[getter]
    fn filter(&self, py: Python<'_>) -> PyResult<String> {
        self.get_str_field(py, 6)
    }
    #[setter]
    fn set_filter(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(6, value)
    }

    #[getter]
    fn info(&self, py: Python<'_>) -> PyResult<String> {
        self.get_str_field(py, 7)
    }
    #[setter]
    fn set_info(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(7, value)
    }

    #[getter]
    fn format(&self, py: Python<'_>) -> PyResult<Option<String>> {
        let fields = self.lock_fields().clone();
        match fields.get(8) {
            Some(Some(b)) => Ok(Some(decode_bytes(b, &self.encoding, py)?)),
            Some(None) => Ok(Some(String::new())),
            None => Ok(None),
        }
    }
    #[setter]
    fn set_format(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.set_str_field(8, value)
    }

    fn __len__(&self) -> usize {
        self.lock_fields().len().saturating_sub(9)
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        index: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let fields = self.lock_fields().clone();
        let samples = if fields.len() > 9 { &fields[9..] } else { &[] };
        slice_raw_fields(py, samples, &self.encoding, index)
    }

    fn __setitem__(&self, index: isize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let val = encode_value(value, &self.encoding)?;
        let mut fields = self.lock_fields();
        let sample_len = fields.len().saturating_sub(9);
        let i = norm_index(index, sample_len)?;
        fields[9 + i] = val;
        Ok(())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let fields = self.lock_fields().clone();
        let samples = if fields.len() > 9 { &fields[9..] } else { &[] };
        fields_to_iter(py, samples, &self.encoding)
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let raw = join_raw_fields(&self.lock_fields());
        decode_bytes(&raw, &self.encoding, py)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!("VCFProxy({:?})", self.__str__(py)?))
    }

    fn __copy__(&self) -> Self {
        Self {
            encoding: self.encoding.clone(),
            fields: Mutex::new(self.lock_fields().clone()),
        }
    }

    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.__copy__()
    }

    fn __reduce__(&self, py: Python<'_>) -> PyResult<(Py<PyAny>, Py<PyTuple>)> {
        let fields = self.lock_fields().clone();
        let state = fields_to_state_list(py, &fields)?;
        let args = (state, self.encoding.as_str()).into_pyobject(py)?.unbind();
        Ok((py.get_type::<Self>().into_any().unbind(), args))
    }

    fn __richcmp__(&self, other: &Bound<'_, PyAny>, op: CompareOp) -> PyResult<bool> {
        let Ok(other_proxy) = other.cast::<PyVCFProxy>() else {
            return Ok(matches!(op, CompareOp::Ne));
        };
        if std::ptr::eq(self, other_proxy.get()) {
            return compare_bytes(b"", b"", op);
        }
        let a = join_raw_fields(&self.lock_fields());
        let b = join_raw_fields(&other_proxy.get().lock_fields());
        compare_bytes(&a, &b, op)
    }
}

fn wrap_raw_row(
    py: Python<'_>,
    raw: &[u8],
    encoding: &str,
    kind: ParserKind,
) -> PyResult<Py<PyAny>> {
    match kind {
        ParserKind::Raw => Ok(decode_bytes_pystr(raw, encoding, py)?.into_any().unbind()),
        ParserKind::Tuple => Ok(Py::new(py, PyTupleProxy::from_raw(raw, encoding))?.into_any()),
        ParserKind::Bed => Ok(Py::new(py, PyBedProxy::from_raw(raw, encoding)?)?.into_any()),
        ParserKind::Gtf => Ok(Py::new(py, PyGTFProxy::from_raw(raw, encoding)?)?.into_any()),
        ParserKind::Gff3 => Ok(Py::new(py, PyGFF3Proxy::from_raw(raw, encoding)?)?.into_any()),
        ParserKind::Vcf => Ok(Py::new(py, PyVCFProxy::from_raw(raw, encoding)?)?.into_any()),
    }
}

// ---------------------------------------------------------------------------
// TabixIterator & TabixFile
// ---------------------------------------------------------------------------

#[pyclass(name = "TabixIterator", module = "pysamx")]
pub struct PyTabixIterator {
    iter: Arc<Mutex<Option<TabixRecordIter>>>,
    parent_closed: Option<Arc<AtomicBool>>,
    encoding: String,
    parser: ParserKind,
}

#[pymethods]
impl PyTabixIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        if let Some(ref flag) = self.parent_closed
            && flag.load(Ordering::Acquire)
        {
            return Err(PyOSError::new_err("I/O operation on closed file"));
        }
        let mut guard = self
            .iter
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let Some(it) = guard.as_mut() else {
            return Ok(None);
        };
        if self.parser == ParserKind::Raw {
            // Fast path: zero-copy slice from cached BGZF block straight to PyString.
            // Safe under free-threaded 3.14t: PyTabixIterator holds no Py<T> references
            // so GC never acquires `self.iter`, and ASCII/UTF-8 PyString::new cannot run Python.
            let Some(raw) = it.next_line_ref().map_err(io_err)? else {
                return Ok(None);
            };
            if self.encoding.eq_ignore_ascii_case("ascii") && raw.is_ascii() {
                // SAFETY: validated ASCII is valid UTF-8.
                let s = unsafe { std::str::from_utf8_unchecked(raw) };
                return Ok(Some(PyString::new(py, s).into_any().unbind()));
            }
            if (self.encoding.eq_ignore_ascii_case("utf-8")
                || self.encoding.eq_ignore_ascii_case("utf8"))
                && let Ok(s) = std::str::from_utf8(raw)
            {
                return Ok(Some(PyString::new(py, s).into_any().unbind()));
            }
            let owned = raw.to_vec();
            drop(guard);
            return decode_bytes_pystr(&owned, &self.encoding, py)
                .map(|s| Some(s.into_any().unbind()));
        }
        let next = it.next_line().map_err(io_err)?;
        drop(guard);
        let Some(raw) = next else {
            return Ok(None);
        };
        wrap_raw_row(py, &raw, &self.encoding, self.parser).map(Some)
    }
}

const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn has_bgzf_eof_block(path: &str) -> std::io::Result<bool> {
    use std::io::{Read, Seek, SeekFrom};
    let mut file = std::fs::File::open(path)?;
    let len = file.metadata()?.len();
    if len < BGZF_EOF_BLOCK.len() as u64 {
        return Ok(false);
    }
    file.seek(SeekFrom::End(-(BGZF_EOF_BLOCK.len() as i64)))?;
    let mut tail = [0u8; 28];
    file.read_exact(&mut tail)?;
    Ok(tail == BGZF_EOF_BLOCK)
}

fn tabix_file_metadata(handle: &TabixHandle) -> (&'static str, &'static str, String, (i32, i32)) {
    match handle.meta().format {
        IndexFormat::Vcf => {
            let mut ver = (-1, -1);
            if let Ok(lines) = handle.read_header_lines() {
                for line in lines {
                    if let Some(rest) = line.strip_prefix(b"##fileformat=VCFv")
                        && let Ok(s) = std::str::from_utf8(rest)
                        && let Some((maj, min)) = s.trim().split_once('.')
                        && let (Ok(ma), Ok(mi)) = (maj.parse::<i32>(), min.parse::<i32>())
                    {
                        ver = (ma, mi);
                        break;
                    }
                }
            }
            let desc = if ver.0 >= 0 && ver.1 >= 0 {
                format!(
                    "VCF version {}.{} BGZF-compressed variant calling data",
                    ver.0, ver.1
                )
            } else {
                "VCF BGZF-compressed variant calling data".to_owned()
            };
            ("VARIANTS", "VCF", desc, ver)
        }
        IndexFormat::Sam => {
            let mut ver = (-1, -1);
            if let Ok(lines) = handle.read_header_lines() {
                for line in lines {
                    if line.starts_with(b"@HD\t")
                        && let Ok(s) = std::str::from_utf8(&line)
                    {
                        for field in s.split('\t').skip(1) {
                            if let Some(vn) = field.strip_prefix("VN:")
                                && let Some((maj, min)) = vn.split_once('.')
                                && let (Ok(ma), Ok(mi)) = (maj.parse::<i32>(), min.parse::<i32>())
                            {
                                ver = (ma, mi);
                                break;
                            }
                        }
                        break;
                    }
                }
            }
            let desc = if ver.0 >= 0 && ver.1 >= 0 {
                format!(
                    "SAM version {}.{} BGZF-compressed sequence data",
                    ver.0, ver.1
                )
            } else {
                "SAM BGZF-compressed sequence data".to_owned()
            };
            ("ALIGNMENTS", "SAM", desc, ver)
        }
        IndexFormat::Generic(CoordinateSystem::Bed) => (
            "REGIONS",
            "BED",
            "BED BGZF-compressed genomic region data".to_owned(),
            (-1, -1),
        ),
        IndexFormat::Generic(CoordinateSystem::Gff) => (
            "UNKNOWN",
            "TEXT_FORMAT",
            "unknown BGZF-compressed data".to_owned(),
            (-1, -1),
        ),
    }
}

#[pyclass(name = "TabixFile", module = "pysamx", extends = crate::shared::PyHTSFile, subclass)]
pub struct PyTabixFile {
    filename: String,
    selected_index: String,
    category: &'static str,
    format: &'static str,
    description: String,
    version: (i32, i32),
    threads: i32,
    encoding: String,
    default_parser: ParserKind,
    closed_flag: Arc<AtomicBool>,
    inner: Mutex<Option<Arc<TabixHandle>>>,
    shared_full_scan: Mutex<Option<Arc<Mutex<Option<TabixRecordIter>>>>>,
    last_cursor: Mutex<Option<Arc<Mutex<Option<TabixRecordIter>>>>>,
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
    #[pyo3(signature = (filename, mode="r", parser=None, index=None, encoding="ascii", threads=1))]
    fn new(
        filename: &Bound<'_, PyAny>,
        mode: &str,
        parser: Option<&Bound<'_, PyAny>>,
        index: Option<&Bound<'_, PyAny>>,
        encoding: &str,
        threads: i32,
    ) -> PyResult<PyClassInitializer<Self>> {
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
        let handle = TabixHandle::open(Path::new(&path_str), index_str.as_deref().map(Path::new))
            .map_err(io_err)?;

        let selected_index = handle.index_path().to_owned();
        let (category, format, description, version) = tabix_file_metadata(&handle);
        Ok(
            PyClassInitializer::from(crate::shared::PyHTSFile::base()).add_subclass(Self {
                filename: path_str,
                selected_index,
                category,
                format,
                description,
                version,
                threads: threads.max(1),
                encoding: encoding.to_string(),
                default_parser,
                closed_flag: Arc::new(AtomicBool::new(false)),
                inner: Mutex::new(Some(Arc::new(handle))),
                shared_full_scan: Mutex::new(None),
                last_cursor: Mutex::new(None),
            }),
        )
    }

    #[getter]
    fn filename<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.filename.as_bytes())
    }

    #[getter]
    fn is_closed(&self) -> bool {
        self.closed()
    }

    #[getter]
    fn is_read(&self) -> bool {
        !self.closed()
    }

    #[getter]
    fn is_write(&self) -> bool {
        false
    }

    #[getter]
    fn is_stream(&self) -> bool {
        self.filename == "-"
    }

    #[getter]
    fn is_remote(&self) -> bool {
        samx_core::remote::is_url(&self.filename)
    }

    #[getter]
    fn category(&self) -> &'static str {
        self.category
    }

    #[getter]
    fn compression(&self) -> &'static str {
        "BGZF"
    }

    #[getter]
    fn format(&self) -> &'static str {
        self.format
    }

    #[getter]
    fn description(&self) -> &str {
        &self.description
    }

    #[getter]
    fn version(&self) -> (i32, i32) {
        if self.closed() {
            (-1, -1)
        } else {
            self.version
        }
    }

    #[pyo3(signature = (ignore_truncation=false))]
    fn check_truncation(&self, py: Python<'_>, ignore_truncation: bool) -> PyResult<()> {
        if self.closed() {
            return Err(closed_err());
        }
        if self.filename != "-"
            && !self.is_remote()
            && !has_bgzf_eof_block(&self.filename).map_err(io_err)?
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
    fn is_bam(&self) -> bool {
        false
    }
    #[getter]
    fn is_cram(&self) -> bool {
        false
    }
    #[getter]
    fn is_sam(&self) -> bool {
        self.format == "SAM"
    }
    #[getter]
    fn is_vcf(&self) -> bool {
        self.format == "VCF"
    }
    #[getter]
    fn is_bcf(&self) -> bool {
        false
    }

    #[getter]
    fn mode(&self) -> &str {
        "r"
    }

    #[getter]
    fn threads(&self) -> i32 {
        self.threads
    }

    #[getter]
    fn filename_index<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.selected_index.as_bytes())
    }

    #[getter]
    fn index_filename(&self) -> Option<String> {
        None
    }

    // pysam's TabixFile inherits these HTSFile methods without implementing
    // reference-ID translation. Preserve its NotImplementedError contract.
    fn get_tid(&self, contig: &str) -> PyResult<i32> {
        let _ = contig;
        Err(PyNotImplementedError::new_err(()))
    }
    fn get_reference_name(&self, tid: i32) -> PyResult<String> {
        let _ = tid;
        Err(PyNotImplementedError::new_err(()))
    }
    fn is_valid_tid(&self, tid: i32) -> PyResult<bool> {
        let _ = tid;
        Err(PyNotImplementedError::new_err(()))
    }
    fn is_valid_reference_name(&self, contig: &str) -> PyResult<bool> {
        let _ = contig;
        Err(PyNotImplementedError::new_err(()))
    }

    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (contig=None, start=None, stop=None, region=None, tid=None, reference=None, end=None))]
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
        if contig.is_some() || reference.is_some() || region.is_some() || tid.is_some() {
            return Err(PyNotImplementedError::new_err(()));
        }
        // With no reference supplied pysam ignores coordinate arguments.
        let _ = (start, stop, end);
        Ok((0, 0, 0, i64::from(i32::MAX)))
    }

    fn flush(&self) {}

    fn reset(&self) -> PyResult<i32> {
        self.seek(0, 0)
    }

    fn tell(&self) -> PyResult<u64> {
        self.handle()?;
        let cursor = self.last_cursor.lock().unwrap_or_else(|p| p.into_inner());
        Ok(cursor
            .as_ref()
            .and_then(|it| {
                it.lock()
                    .unwrap_or_else(|p| p.into_inner())
                    .as_ref()
                    .map(TabixRecordIter::tell)
            })
            .unwrap_or(0))
    }

    #[pyo3(signature = (offset, whence=0))]
    fn seek(&self, offset: u64, whence: i32) -> PyResult<i32> {
        let handle = self.handle()?;
        if whence != 0 {
            return Ok(-1);
        }
        let mut shared = self
            .shared_full_scan
            .lock()
            .unwrap_or_else(|p| p.into_inner());
        let mut cursor = self.last_cursor.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(it) = cursor.as_ref() {
            let mut guard = it.lock().unwrap_or_else(|p| p.into_inner());
            if let Some(record_iter) = guard.as_mut() {
                record_iter.seek(offset).map_err(io_err)?;
                *shared = Some(Arc::clone(it));
                return Ok(0);
            }
        }
        let mut it = handle.iter_records(None, None, None).map_err(io_err)?;
        it.seek(offset).map_err(io_err)?;
        let it = Arc::new(Mutex::new(Some(it)));
        *shared = Some(Arc::clone(&it));
        *cursor = Some(it);
        Ok(0)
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
            out.push(decode_bytes(&raw, &self.encoding, py)?);
        }
        Ok(out)
    }

    #[getter]
    fn closed(&self) -> bool {
        self.closed_flag.load(Ordering::Acquire)
    }

    #[getter]
    fn is_open(&self) -> PyCallableBool {
        PyCallableBool::new(!self.closed())
    }

    fn close(&self) {
        self.closed_flag.store(true, Ordering::Release);
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        *guard = None;
        let mut shared = self
            .shared_full_scan
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        *shared = None;
        *self.last_cursor.lock().unwrap_or_else(|p| p.into_inner()) = None;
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

        let parent_closed = if multiple_iterators {
            None
        } else {
            Some(Arc::clone(&self.closed_flag))
        };

        // For `multiple_iterators=False` full-file scans, share the cursor across fetch()
        // calls to mirror htslib's single-handle position (`testJoinedIterators`).
        if !multiple_iterators && q_ref.is_none() {
            let mut shared = self
                .shared_full_scan
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            if let Some(ref existing) = *shared {
                let alive = existing
                    .lock()
                    .unwrap_or_else(|poisoned| poisoned.into_inner())
                    .is_some();
                if alive {
                    *self.last_cursor.lock().unwrap_or_else(|p| p.into_inner()) =
                        Some(Arc::clone(existing));
                    return Ok(PyTabixIterator {
                        iter: Arc::clone(existing),
                        parent_closed,
                        encoding: self.encoding.clone(),
                        parser: parser_kind,
                    });
                }
            }
            let it = h
                .iter_records(None, q_start, q_end)
                .map_err(|err| match err.kind() {
                    std::io::ErrorKind::InvalidInput => PyValueError::new_err(err.to_string()),
                    _ => io_err(err),
                })?;
            let arc = Arc::new(Mutex::new(Some(it)));
            *shared = Some(Arc::clone(&arc));
            *self.last_cursor.lock().unwrap_or_else(|p| p.into_inner()) = Some(Arc::clone(&arc));
            return Ok(PyTabixIterator {
                iter: arc,
                parent_closed,
                encoding: self.encoding.clone(),
                parser: parser_kind,
            });
        }

        let it = h
            .iter_records(q_ref.as_deref(), q_start, q_end)
            .map_err(|err| match err.kind() {
                std::io::ErrorKind::InvalidInput => PyValueError::new_err(err.to_string()),
                _ => io_err(err),
            })?;

        let iter = Arc::new(Mutex::new(Some(it)));
        if !multiple_iterators {
            *self.last_cursor.lock().unwrap_or_else(|p| p.into_inner()) = Some(Arc::clone(&iter));
        }
        Ok(PyTabixIterator {
            iter,
            parent_closed,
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
    filename
        .py()
        .detach(|| tabix::tabix_index(Path::new(&path_str), &opts))
        .map_err(|e| match e.kind() {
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
    wrap_raw_row(py, line.as_bytes(), "utf-8", kind)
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
