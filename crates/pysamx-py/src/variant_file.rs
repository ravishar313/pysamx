//! `VariantFile`, `VariantHeader`, `VariantRecord`, and view PyO3 bindings for VCF/VCF.gz/BCF.
//!
//! All `#[pyclass]` types are `Send + Sync` (compiled under `#[pymodule(gil_used = false)]`),
//! guard mutable state behind `Mutex`, and raise `ValueError("I/O operation on closed file")`
//! on closed handles instead of panicking.

use pyo3::sync::MutexExt;
use pyo3::{PyTraverseError, PyVisit};
use std::fs::File;
use std::io::{self, Seek, SeekFrom, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, Weak};

use noodles::vcf;
use noodles::vcf::header::record::value::map::format::Type as FormatType;
use noodles::vcf::header::record::value::map::info::Type as InfoType;
use noodles::vcf::variant::record_buf::info::field::{
    Value as InfoValue, value::Array as InfoArray,
};
use noodles::vcf::variant::record_buf::samples::sample::{
    Value as SampleValue, value::Array as SampleArray,
};
use noodles::vcf::variant::record_buf::{RecordBuf, Samples};
use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError, PyUnicodeDecodeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyAnyMethods, PyBool, PyBytes, PyDict, PyInt, PyList, PyString, PyTuple};

use pysamx_core::io_bridge::SeekableInput;
use pysamx_core::vcf::{
    BcfHeaderCache, IndexedVariantQuery, RawBcfRecord, RawVariantRecord, RawVcfRecord, SmallGt,
    VariantFormat, VariantIndex, VariantReader, VariantWriter, build_genotype,
    decode_vcf_bytes_lossless, default_header, encode_vcf_bytes_lossless, format_header,
    format_number_repr, format_record, format_type_str, format_value_is_single, genotype_is_phased,
    header_add_format, header_add_line, header_add_meta, header_add_sample, header_ensure_contig,
    header_meta_lines, header_version, info_number_is_format_only, info_number_repr, info_type_str,
    info_value_is_single, parse_header_str, parse_mode, parse_position, parse_region_str,
    query_indexed_file, record_alleles_variant_types, record_pos, record_start, record_stop,
    remember_header_line, remove_info_key, sample_get, sample_set, set_record_alts,
    set_record_filters, set_record_id, set_record_stop, strip_header_internal_caches,
    subset_header, sync_string_maps,
};

use crate::shared::{
    PyCallableBool, PyHTSFile, PyStreamOwner, io_err, lock_no_reenter, lock_no_reenter_detached,
    register_open_writer, unregister_open_writer,
};

const CLOSED_ERR: &str = "I/O operation on closed file";

#[inline]
fn closed_err() -> PyErr {
    PyValueError::new_err(CLOSED_ERR)
}

#[inline]
fn lock_unpoison<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    Python::attach(|py| m.lock_py_attached(py).unwrap_or_else(|e| e.into_inner()))
}

#[inline]
fn lock_py<'a, T>(m: &'a Mutex<T>, py: Python<'_>) -> MutexGuard<'a, T> {
    m.lock_py_attached(py).unwrap_or_else(|e| e.into_inner())
}

/// Decode raw (non-BYTE_ESC) file bytes directly to a Python `str`, raising
/// `UnicodeDecodeError` if the slice contains invalid UTF-8 bytes.
#[inline]
fn raw_bytes_to_pystr<'py>(py: Python<'py>, bytes: &[u8]) -> PyResult<Bound<'py, PyString>> {
    match std::str::from_utf8(bytes) {
        Ok(s) => Ok(PyString::new(py, s)),
        Err(err) => Err(PyUnicodeDecodeError::new_utf8(py, bytes, err)?.into()),
    }
}

#[inline]
fn allele_opt_to_py(py: Python<'_>, pos: Option<usize>, n_alleles: usize) -> PyResult<Py<PyAny>> {
    match pos {
        Some(idx) if idx < n_alleles => Ok(idx.into_pyobject(py)?.into_any().unbind()),
        _ => Ok(py.None()),
    }
}

/// Optional `default` argument for `pop(key, default=...)` that distinguishes an omitted
/// argument from an explicit `default=None` while accepting both positional and keyword forms.
enum PopArg {
    Missing,
    Value(Py<PyAny>),
}

impl<'a, 'py> FromPyObject<'a, 'py> for PopArg {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        Ok(Self::Value(obj.to_owned().unbind()))
    }
}

/// Convert a zero-alloc `SmallGt` directly into a Python tuple of `int | None`.
#[inline]
fn small_gt_to_py(py: Python<'_>, gt: &SmallGt, n_alleles: usize) -> PyResult<Py<PyAny>> {
    let slice = gt.as_slice();
    match slice.len() {
        0 => Ok(PyTuple::empty(py).into_any().unbind()),
        1 => Ok(
            PyTuple::new(py, [allele_opt_to_py(py, slice[0], n_alleles)?])?
                .into_any()
                .unbind(),
        ),
        2 => Ok(PyTuple::new(
            py,
            [
                allele_opt_to_py(py, slice[0], n_alleles)?,
                allele_opt_to_py(py, slice[1], n_alleles)?,
            ],
        )?
        .into_any()
        .unbind()),
        3 => Ok(PyTuple::new(
            py,
            [
                allele_opt_to_py(py, slice[0], n_alleles)?,
                allele_opt_to_py(py, slice[1], n_alleles)?,
                allele_opt_to_py(py, slice[2], n_alleles)?,
            ],
        )?
        .into_any()
        .unbind()),
        4 => Ok(PyTuple::new(
            py,
            [
                allele_opt_to_py(py, slice[0], n_alleles)?,
                allele_opt_to_py(py, slice[1], n_alleles)?,
                allele_opt_to_py(py, slice[2], n_alleles)?,
                allele_opt_to_py(py, slice[3], n_alleles)?,
            ],
        )?
        .into_any()
        .unbind()),
        _ => {
            let elems: Vec<Py<PyAny>> = slice
                .iter()
                .map(|&a| allele_opt_to_py(py, a, n_alleles))
                .collect::<PyResult<_>>()?;
            Ok(PyTuple::new(py, elems)?.into_any().unbind())
        }
    }
}

/// Release Python while Rust performs blocking I/O. File-like callbacks attach as needed.
fn io_detached<T: Send>(f: impl FnOnce() -> io::Result<T> + Send) -> PyResult<T> {
    Python::attach(|py| py.detach(f)).map_err(variant_io_err)
}

fn variant_io_err(err: io::Error) -> PyErr {
    if let Some(e) = err.get_ref().and_then(|e| e.downcast_ref::<PyErr>()) {
        return Python::attach(|py| e.clone_ref(py));
    }
    io_err(err)
}

/// Decode an internal lossless VCF string back to strict UTF-8 for Python,
/// restoring escaped literal `U+E000` (`\u{E000}\u{E000}` -> `\u{E000}`) and
/// raising `UnicodeDecodeError` if the underlying bytes are non-UTF-8.
fn unescape_vcf_string<'a>(py: Python<'_>, s: &'a str) -> PyResult<std::borrow::Cow<'a, str>> {
    match encode_vcf_bytes_lossless(s) {
        std::borrow::Cow::Borrowed(_) => Ok(std::borrow::Cow::Borrowed(s)),
        std::borrow::Cow::Owned(raw) => match String::from_utf8(raw) {
            Ok(unescaped) => Ok(std::borrow::Cow::Owned(unescaped)),
            Err(err) => {
                let utf8_err = err.utf8_error();
                let bytes = err.into_bytes();
                Err(PyUnicodeDecodeError::new_utf8(py, &bytes, utf8_err)?.into())
            }
        },
    }
}

fn checked_vcf_string(s: String) -> PyResult<String> {
    Python::attach(|py| Ok(unescape_vcf_string(py, &s)?.into_owned()))
}

/// Escape a valid UTF-8 Python string into the internal lossless VCF codec
/// so literal `U+E000` sequences never collide with raw-byte or empty-element markers.
fn escape_py_vcf_string(s: &str) -> String {
    decode_vcf_bytes_lossless(s.as_bytes()).into_owned()
}

// ---------------------------------------------------------------------------
// Python file-like stream adapters (`Send`)
// ---------------------------------------------------------------------------

struct PyFileReader {
    obj: Weak<Py<PyAny>>,
    pending: Vec<u8>,
    offset: usize,
}

impl io::Read for PyFileReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.offset < self.pending.len() {
            let n = buf.len().min(self.pending.len() - self.offset);
            buf[..n].copy_from_slice(&self.pending[self.offset..self.offset + n]);
            self.offset += n;
            return Ok(n);
        }
        Python::attach(|py| {
            let obj = self
                .obj
                .upgrade()
                .ok_or_else(|| io::Error::other("file-like object was cleared"))?;
            let res = obj
                .bind(py)
                .call_method1("read", (buf.len(),))
                .map_err(io::Error::other)?;
            let data: Vec<u8> = if let Ok(b) = res.extract::<Vec<u8>>() {
                b
            } else if let Ok(s) = res.extract::<String>() {
                s.into_bytes()
            } else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "read() must return bytes or str",
                ));
            };
            let n = data.len().min(buf.len());
            buf[..n].copy_from_slice(&data[..n]);
            self.pending = data;
            self.offset = n;
            Ok(n)
        })
    }
}

impl Seek for PyFileReader {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let (offset, whence): (i64, i32) = match pos {
            SeekFrom::Start(n) => (n as i64, 0),
            SeekFrom::Current(n) => (n - (self.pending.len() - self.offset) as i64, 1),
            SeekFrom::End(n) => (n, 2),
        };
        Python::attach(|py| {
            let obj = self
                .obj
                .upgrade()
                .ok_or_else(|| io::Error::other("file-like object was cleared"))?;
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
            self.offset = 0;
            Ok(new_pos as u64)
        })
    }
}

struct PyFileWriter {
    obj: Weak<Py<PyAny>>,
}

impl Write for PyFileWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        Python::attach(|py| {
            let obj = self
                .obj
                .upgrade()
                .ok_or_else(|| io::Error::other("file-like object was cleared"))?;
            let py_bytes = PyBytes::new(py, buf);
            let res = obj
                .bind(py)
                .call_method1("write", (py_bytes,))
                .map_err(io::Error::other)?;
            if let Ok(n) = res.extract::<usize>() {
                Ok(n.min(buf.len()))
            } else {
                Ok(buf.len())
            }
        })
    }

    fn flush(&mut self) -> io::Result<()> {
        Python::attach(|py| {
            let obj = self
                .obj
                .upgrade()
                .ok_or_else(|| io::Error::other("file-like object was cleared"))?;
            if obj.bind(py).hasattr("flush").unwrap_or(false) {
                let _ = obj
                    .bind(py)
                    .call_method0("flush")
                    .map_err(io::Error::other)?;
            }
            Ok(())
        })
    }
}

/// Extract a filesystem path from `str | bytes | os.PathLike`.
fn extract_path(obj: &Bound<'_, PyAny>) -> PyResult<PathBuf> {
    if let Ok(s) = obj.extract::<String>() {
        return Ok(PathBuf::from(s));
    }
    if let Ok(b) = obj.extract::<Vec<u8>>() {
        #[cfg(unix)]
        {
            use std::os::unix::ffi::OsStringExt;
            return Ok(PathBuf::from(std::ffi::OsString::from_vec(b)));
        }
        #[cfg(not(unix))]
        {
            let s = String::from_utf8(b)
                .map_err(|e| PyValueError::new_err(format!("invalid path bytes: {e}")))?;
            return Ok(PathBuf::from(s));
        }
    }
    if obj.hasattr("__fspath__")? {
        let fs = obj.call_method0("__fspath__")?;
        return extract_path(&fs);
    }
    Err(PyTypeError::new_err(
        "expected str, bytes, os.PathLike, or file-like object",
    ))
}

fn path_to_pybytes(py: Python<'_>, path: &std::path::Path) -> Py<PyBytes> {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        PyBytes::new(py, path.as_os_str().as_bytes()).unbind()
    }
    #[cfg(not(unix))]
    {
        PyBytes::new(py, path.to_string_lossy().as_bytes()).unbind()
    }
}

// ---------------------------------------------------------------------------
// Value conversion helpers (noodles <-> Python)
// ---------------------------------------------------------------------------

fn info_value_to_py(
    py: Python<'_>,
    header: &vcf::Header,
    key: &str,
    val: Option<&InfoValue>,
) -> PyResult<Py<PyAny>> {
    let single = info_value_is_single(header, key).unwrap_or(true);
    let Some(v) = val else {
        return Ok(py.None());
    };
    match v {
        InfoValue::Flag => Ok(true.into_pyobject(py)?.to_owned().into_any().unbind()),
        InfoValue::Integer(n) => {
            if single {
                Ok((*n).into_pyobject(py)?.into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [*n])?.into_any().unbind())
            }
        }
        InfoValue::Float(f) => {
            let d = f64::from(*f);
            if single {
                Ok(d.into_pyobject(py)?.into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [d])?.into_any().unbind())
            }
        }
        InfoValue::Character(c) => {
            let raw_s = c.to_string();
            let s = unescape_vcf_string(py, &raw_s)?;
            if single {
                Ok(PyString::new(py, &s).into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [s.as_ref()])?.into_any().unbind())
            }
        }
        InfoValue::String(s) => {
            let decoded = unescape_vcf_string(py, s)?;
            let values: Vec<&str> = decoded.split(',').collect();
            if single && values.len() == 1 {
                Ok(PyString::new(py, &decoded).into_any().unbind())
            } else {
                let elems: Vec<Py<PyAny>> = values
                    .into_iter()
                    .map(|v| {
                        if v.is_empty() {
                            py.None()
                        } else {
                            PyString::new(py, v).into_any().unbind()
                        }
                    })
                    .collect();
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
        }
        InfoValue::Array(arr) => match arr {
            InfoArray::Integer(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match vs[0] {
                        Some(n) => n.into_pyobject(py)?.into_any().unbind(),
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(n) => Ok::<_, PyErr>(n.into_pyobject(py)?.into_any().unbind()),
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            InfoArray::Float(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match vs[0] {
                        Some(f) => f64::from(f).into_pyobject(py)?.into_any().unbind(),
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(f) => {
                            Ok::<_, PyErr>(f64::from(*f).into_pyobject(py)?.into_any().unbind())
                        }
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            InfoArray::Character(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match vs[0] {
                        Some(c) => {
                            let raw_s = c.to_string();
                            let s = unescape_vcf_string(py, &raw_s)?;
                            PyString::new(py, &s).into_any().unbind()
                        }
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(c) => {
                            let raw_s = c.to_string();
                            let s = unescape_vcf_string(py, &raw_s)?;
                            Ok(PyString::new(py, &s).into_any().unbind())
                        }
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            InfoArray::String(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match &vs[0] {
                        Some(s) if !s.is_empty() => {
                            let decoded = unescape_vcf_string(py, s)?;
                            PyString::new(py, &decoded).into_any().unbind()
                        }
                        _ => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(s) if !s.is_empty() => {
                            let decoded = unescape_vcf_string(py, s)?;
                            Ok(PyString::new(py, &decoded).into_any().unbind())
                        }
                        _ => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
        },
    }
}

fn py_to_info_value(
    header: &vcf::Header,
    key: &str,
    obj: &Bound<'_, PyAny>,
) -> PyResult<Option<InfoValue>> {
    let meta = header
        .infos()
        .get(key)
        .ok_or_else(|| PyKeyError::new_err(format!("Unknown INFO field: {key}")))?;
    let ty = meta.ty();
    let single = info_value_is_single(header, key).unwrap_or(true);

    if ty == InfoType::Flag {
        let b: bool = obj.is_truthy()?;
        return Ok(if b { Some(InfoValue::Flag) } else { None });
    }
    if obj.is_none() {
        return Ok(None);
    }

    match ty {
        InfoType::Integer => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let n: i32 = obj.extract()?;
                Ok(Some(InfoValue::Integer(n)))
            } else if let Ok(it) = obj.try_iter() {
                let mut vs = Vec::new();
                for item in it {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        Some(item.extract::<i32>()?)
                    });
                }
                Ok(Some(InfoValue::Array(InfoArray::Integer(vs))))
            } else {
                let n: i32 = obj.extract()?;
                Ok(Some(InfoValue::Array(InfoArray::Integer(vec![Some(n)]))))
            }
        }
        InfoType::Float => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let f: f64 = obj.extract()?;
                Ok(Some(InfoValue::Float(f as f32)))
            } else if let Ok(it) = obj.try_iter() {
                let mut vs = Vec::new();
                for item in it {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        Some(item.extract::<f64>()? as f32)
                    });
                }
                Ok(Some(InfoValue::Array(InfoArray::Float(vs))))
            } else {
                let f: f64 = obj.extract()?;
                Ok(Some(InfoValue::Array(InfoArray::Float(vec![Some(
                    f as f32,
                )]))))
            }
        }
        InfoType::Character => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let s: String = obj.extract()?;
                let c = s
                    .chars()
                    .next()
                    .ok_or_else(|| PyValueError::new_err("character INFO value cannot be empty"))?;
                Ok(Some(InfoValue::Character(c)))
            } else if let Ok(it) = obj.try_iter() {
                let mut vs = Vec::new();
                for item in it {
                    let item = item?;
                    if item.is_none() {
                        vs.push(None);
                    } else {
                        let s: String = item.extract()?;
                        vs.push(s.chars().next());
                    }
                }
                Ok(Some(InfoValue::Array(InfoArray::Character(vs))))
            } else {
                let s: String = obj.extract()?;
                Ok(Some(InfoValue::Array(InfoArray::Character(vec![
                    s.chars().next(),
                ]))))
            }
        }
        InfoType::String => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let s: String = obj.extract()?;
                Ok(Some(InfoValue::String(escape_py_vcf_string(&s))))
            } else if !obj.is_instance_of::<PyString>() {
                let mut vs = Vec::new();
                for item in obj.try_iter()? {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        let s: String = item.extract()?;
                        Some(escape_py_vcf_string(&s))
                    });
                }
                Ok(Some(InfoValue::Array(InfoArray::String(vs))))
            } else {
                let s: String = obj.extract()?;
                Ok(Some(InfoValue::Array(InfoArray::String(vec![Some(
                    escape_py_vcf_string(&s),
                )]))))
            }
        }
        InfoType::Flag => unreachable!(),
    }
}

fn sample_value_to_py(
    py: Python<'_>,
    header: &vcf::Header,
    key: &str,
    val: Option<&SampleValue>,
    n_alleles: usize,
) -> PyResult<Py<PyAny>> {
    if key == "GT" && matches!(val, Some(SampleValue::String(_))) {
        return Ok(PyTuple::empty(py).into_any().unbind());
    }
    let single = format_value_is_single(header, key).unwrap_or(true);
    let Some(v) = val else {
        // In pysam/htslib, omitted/missing array FORMAT fields return `(None,)`,
        // whereas scalar fields (and GT) return `None`.
        if !single {
            return Ok(PyTuple::new(py, [py.None()])?.into_any().unbind());
        }
        return Ok(py.None());
    };
    match v {
        SampleValue::Genotype(gt) => {
            let elems: Vec<Py<PyAny>> = gt
                .as_ref()
                .iter()
                .map(|a| match a.position() {
                    Some(idx) if idx < n_alleles => {
                        Ok::<_, PyErr>(idx.into_pyobject(py)?.into_any().unbind())
                    }
                    _ => Ok(py.None()),
                })
                .collect::<PyResult<_>>()?;
            Ok(PyTuple::new(py, elems)?.into_any().unbind())
        }
        SampleValue::Integer(n) => {
            if single {
                Ok((*n).into_pyobject(py)?.into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [*n])?.into_any().unbind())
            }
        }
        SampleValue::Float(f) => {
            let d = f64::from(*f);
            if single {
                Ok(d.into_pyobject(py)?.into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [d])?.into_any().unbind())
            }
        }
        SampleValue::Character(c) => {
            let raw_s = c.to_string();
            let s = unescape_vcf_string(py, &raw_s)?;
            if single {
                Ok(PyString::new(py, &s).into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [s.as_ref()])?.into_any().unbind())
            }
        }
        SampleValue::String(s) => {
            if s.is_empty() {
                if single {
                    return Ok(py.None());
                }
                return Ok(PyTuple::new(py, [py.None()])?.into_any().unbind());
            }
            let decoded = unescape_vcf_string(py, s)?;
            let values: Vec<&str> = decoded.split(',').collect();
            if single && values.len() == 1 {
                Ok(PyString::new(py, &decoded).into_any().unbind())
            } else {
                let elems: Vec<Py<PyAny>> = values
                    .into_iter()
                    .map(|v| {
                        if v.is_empty() {
                            py.None()
                        } else {
                            PyString::new(py, v).into_any().unbind()
                        }
                    })
                    .collect();
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
        }
        SampleValue::Array(arr) => match arr {
            SampleArray::Integer(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match vs[0] {
                        Some(n) => n.into_pyobject(py)?.into_any().unbind(),
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(n) => Ok::<_, PyErr>(n.into_pyobject(py)?.into_any().unbind()),
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            SampleArray::Float(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match vs[0] {
                        Some(f) => f64::from(f).into_pyobject(py)?.into_any().unbind(),
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(f) => {
                            Ok::<_, PyErr>(f64::from(*f).into_pyobject(py)?.into_any().unbind())
                        }
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            SampleArray::Character(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match vs[0] {
                        Some(c) => {
                            let raw_s = c.to_string();
                            let s = unescape_vcf_string(py, &raw_s)?;
                            PyString::new(py, &s).into_any().unbind()
                        }
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(c) => {
                            let raw_s = c.to_string();
                            let s = unescape_vcf_string(py, &raw_s)?;
                            Ok(PyString::new(py, &s).into_any().unbind())
                        }
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            SampleArray::String(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match &vs[0] {
                        Some(s) if !s.is_empty() => {
                            let decoded = unescape_vcf_string(py, s)?;
                            PyString::new(py, &decoded).into_any().unbind()
                        }
                        _ => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(s) if !s.is_empty() => {
                            let decoded = unescape_vcf_string(py, s)?;
                            Ok(PyString::new(py, &decoded).into_any().unbind())
                        }
                        _ => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
        },
    }
}

fn py_to_sample_value(
    header: &vcf::Header,
    key: &str,
    obj: &Bound<'_, PyAny>,
    existing_phased: bool,
) -> PyResult<Option<SampleValue>> {
    if obj.is_none() {
        return Ok(
            if header
                .formats()
                .get(key)
                .is_some_and(|m| m.ty() == FormatType::String)
                && key != "GT"
            {
                Some(SampleValue::String(String::new()))
            } else {
                None
            },
        );
    }
    if key == "GT" {
        if let Ok(s) = obj.extract::<String>() {
            let gt = s
                .parse()
                .map_err(|e| PyValueError::new_err(format!("invalid GT {s:?}: {e}")))?;
            return Ok(Some(SampleValue::Genotype(gt)));
        }
        let mut indices = Vec::new();
        for item in obj.try_iter()? {
            let item = item?;
            if item.is_none() {
                indices.push(None);
            } else {
                let i: i64 = item.extract()?;
                if i < 0 {
                    indices.push(None);
                } else {
                    indices.push(Some(i as usize));
                }
            }
        }
        return Ok(Some(SampleValue::Genotype(build_genotype(
            &indices,
            existing_phased,
        ))));
    }

    let meta = header
        .formats()
        .get(key)
        .ok_or_else(|| PyKeyError::new_err(format!("Unknown FORMAT field: {key}")))?;
    let ty = meta.ty();
    let single = format_value_is_single(header, key).unwrap_or(true);

    match ty {
        FormatType::Integer => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let n: i32 = obj.extract()?;
                Ok(Some(SampleValue::Integer(n)))
            } else if let Ok(it) = obj.try_iter() {
                let mut vs = Vec::new();
                for item in it {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        Some(item.extract::<i32>()?)
                    });
                }
                Ok(Some(SampleValue::Array(SampleArray::Integer(vs))))
            } else {
                let n: i32 = obj.extract()?;
                Ok(Some(SampleValue::Array(SampleArray::Integer(vec![Some(
                    n,
                )]))))
            }
        }
        FormatType::Float => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let f: f64 = obj.extract()?;
                Ok(Some(SampleValue::Float(f as f32)))
            } else if let Ok(it) = obj.try_iter() {
                let mut vs = Vec::new();
                for item in it {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        Some(item.extract::<f64>()? as f32)
                    });
                }
                Ok(Some(SampleValue::Array(SampleArray::Float(vs))))
            } else {
                let f: f64 = obj.extract()?;
                Ok(Some(SampleValue::Array(SampleArray::Float(vec![Some(
                    f as f32,
                )]))))
            }
        }
        FormatType::Character => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let s: String = obj.extract()?;
                let c = s.chars().next().ok_or_else(|| {
                    PyValueError::new_err("character FORMAT value cannot be empty")
                })?;
                Ok(Some(SampleValue::Character(c)))
            } else {
                let mut vs = Vec::new();
                for item in obj.try_iter()? {
                    let item = item?;
                    if item.is_none() {
                        vs.push(None);
                    } else {
                        let s: String = item.extract()?;
                        vs.push(s.chars().next());
                    }
                }
                Ok(Some(SampleValue::Array(SampleArray::Character(vs))))
            }
        }
        FormatType::String => {
            if single && !obj.is_instance_of::<PyTuple>() && !obj.is_instance_of::<PyList>() {
                let s: String = obj.extract()?;
                Ok(Some(SampleValue::String(escape_py_vcf_string(&s))))
            } else if !obj.is_instance_of::<PyString>() {
                let mut vs = Vec::new();
                for item in obj.try_iter()? {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        let s: String = item.extract()?;
                        Some(escape_py_vcf_string(&s))
                    });
                }
                Ok(Some(SampleValue::Array(SampleArray::String(vs))))
            } else {
                let s: String = obj.extract()?;
                Ok(Some(SampleValue::Array(SampleArray::String(vec![Some(
                    escape_py_vcf_string(&s),
                )]))))
            }
        }
    }
}

fn number_to_py(py: Python<'_>, pair: (Option<usize>, &'static str)) -> PyResult<Py<PyAny>> {
    match pair.0 {
        Some(n) => Ok(n.into_pyobject(py)?.into_any().unbind()),
        None => Ok(PyString::new(py, pair.1).into_any().unbind()),
    }
}

/// Shared record construction helper used by both `VariantHeader.new_record` and `VariantFile.new_record`.
#[allow(clippy::too_many_arguments)]
fn build_new_record(
    header_arc: Arc<Mutex<vcf::Header>>,
    contig: Option<&str>,
    start: i64,
    stop: Option<i64>,
    alleles: Option<&Bound<'_, PyAny>>,
    id: Option<&str>,
    qual: Option<f64>,
    filter: Option<&Bound<'_, PyAny>>,
    info: Option<&Bound<'_, PyDict>>,
    samples: Option<&Bound<'_, PyAny>>,
) -> PyResult<PyVariantRecord> {
    let mut rec = RecordBuf::default();
    let header_guard = lock_unpoison(&header_arc).clone();
    if let Some(c) = contig {
        *rec.reference_sequence_name_mut() = escape_py_vcf_string(c);
    } else if let Some(first) = header_guard.contigs().keys().next() {
        *rec.reference_sequence_name_mut() = first.clone();
    }
    let pos_1based = (start + 1).max(1);
    *rec.variant_start_mut() = Some(parse_position(pos_1based).map_err(io_err)?);

    if let Some(al_obj) = alleles {
        let mut list: Vec<String> = Vec::new();
        for item in al_obj.try_iter()? {
            let s: String = item?.extract()?;
            list.push(escape_py_vcf_string(&s));
        }
        if let Some((first, rest)) = list.split_first() {
            *rec.reference_bases_mut() = first.clone();
            if !rest.is_empty() {
                set_record_alts(&mut rec, Some(rest));
            }
        }
    } else {
        *rec.reference_bases_mut() = "N".to_owned();
    }

    if let Some(s) = stop {
        let is_symbolic = rec.alternate_bases().as_ref().is_empty()
            || rec.alternate_bases().as_ref().iter().any(|a| {
                a.as_deref().is_some_and(|al| {
                    al.starts_with('<') || al == "*" || al.contains('[') || al.contains(']')
                })
            });
        if is_symbolic {
            set_record_stop(&mut rec, s);
        }
    }
    if let Some(id_str) = id {
        let escaped = escape_py_vcf_string(id_str);
        set_record_id(&mut rec, Some(&escaped));
    }
    if let Some(q) = qual {
        *rec.quality_score_mut() = Some(q as f32);
    }
    if let Some(f_obj) = filter {
        if let Ok(s) = f_obj.extract::<String>() {
            set_record_filters(&mut rec, &[s]);
        } else {
            let mut names = Vec::new();
            for item in f_obj.try_iter()? {
                names.push(item?.extract::<String>()?);
            }
            set_record_filters(&mut rec, &names);
        }
    }
    if let Some(info_dict) = info {
        for (k, v) in info_dict.iter() {
            let key: String = k.extract()?;
            let val = py_to_info_value(&header_guard, &key, &v)?;
            if let Some(iv) = val {
                rec.info_mut().insert(key, Some(iv));
            }
        }
    }
    let n_samples = header_guard.sample_names().len();
    *rec.samples_mut() = Samples::new(Default::default(), vec![Vec::new(); n_samples]);
    if let Some(s_obj) = samples {
        let items: Vec<Bound<'_, PyAny>> = s_obj.try_iter()?.collect::<PyResult<_>>()?;
        for (idx, item) in items.into_iter().enumerate() {
            if let Ok(d) = item.cast::<PyDict>() {
                for (k, v) in d.iter() {
                    let key: String = k.extract()?;
                    let sv = py_to_sample_value(&header_guard, &key, &v, false)?;
                    sample_set(&mut rec, n_samples, idx, &key, sv);
                }
            }
        }
    } else if n_samples > 0 {
        // Initialize empty sample rows matching header sample count.
        *rec.samples_mut() = Samples::new(Default::default(), vec![Vec::new(); n_samples]);
    }
    if rec.info().get("END").is_some() {
        ensure_end_header(&mut lock_unpoison(&header_arc))?;
    }

    Ok(PyVariantRecord {
        inner: Arc::new(Mutex::new(RecordInner {
            header: header_arc,
            storage: RecordStorage::Decoded(Box::new(rec)),
        })),
    })
}

fn ensure_end_header(h: &mut vcf::Header) -> PyResult<()> {
    if !h.infos().contains_key("END") {
        header_add_line(h, "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">").map_err(io_err)?;
    }
    Ok(())
}

#[derive(Default)]
struct RawFieldCache {
    last_chrom: Vec<u8>,
    last_filter: Vec<u8>,
    last_format: Vec<u8>,
}

fn ensure_dummy_contig(h: &mut vcf::Header, name: &str) {
    if !h.contigs().contains_key(name) {
        header_ensure_contig(h, name);
        remember_header_line(h, format!("##contig=<ID={name}>"));
    }
}

fn ensure_dummy_info(h: &mut vcf::Header, key: &str) {
    use vcf::header::record::value::{Map, map};
    if !h.infos().contains_key(key) {
        h.infos_mut().insert(
            key.to_owned(),
            Map::<map::Info>::new(map::info::Number::Count(1), InfoType::String, "Dummy"),
        );
        remember_header_line(
            h,
            format!("##INFO=<ID={key},Number=1,Type=String,Description=\"Dummy\">"),
        );
    }
}

fn ensure_dummy_format(h: &mut vcf::Header, key: &str) {
    use vcf::header::record::value::{Map, map};
    if !h.formats().contains_key(key) {
        h.formats_mut().insert(
            key.to_owned(),
            Map::<map::Format>::new(map::format::Number::Count(1), FormatType::String, "Dummy"),
        );
        remember_header_line(
            h,
            format!("##FORMAT=<ID={key},Number=1,Type=String,Description=\"Dummy\">"),
        );
    }
}

fn ensure_dummy_filter(h: &mut vcf::Header, key: &str) {
    use vcf::header::record::value::{Map, map};
    if !h.filters().contains_key(key) {
        h.filters_mut()
            .insert(key.to_owned(), Map::<map::Filter>::new("Dummy"));
        remember_header_line(h, format!("##FILTER=<ID={key},Description=\"Dummy\">"));
    }
}

/// Fast zero-lock registration check for lazy records: only locks `header_arc` when a record
/// actually introduces a contig/FILTER/INFO/FORMAT key absent from the file's header.
fn register_raw_record_fields(
    py: Python<'_>,
    header_arc: &Mutex<vcf::Header>,
    raw: &RawVariantRecord,
    cache: Option<&mut RawFieldCache>,
) {
    match raw {
        RawVariantRecord::Bcf(bcf) => {
            if !bcf.has_undeclared {
                return;
            }
            let mut h = lock_py(header_arc, py);
            ensure_dummy_contig(&mut h, bcf.chrom());
            for key in bcf.filter_keys() {
                ensure_dummy_filter(&mut h, key);
            }
            for key in bcf.info_keys() {
                ensure_dummy_info(&mut h, key);
            }
            for key in bcf.format_keys() {
                ensure_dummy_format(&mut h, key);
            }
        }
        RawVariantRecord::Vcf(vcf) => {
            let raw_h = &vcf.raw_header;
            let mut h_guard: Option<MutexGuard<'_, vcf::Header>> = None;
            let mut cache = cache;

            // 1. Contig check (cached across consecutive records on same chromosome)
            let chrom_b = vcf.chrom_bytes();
            let chrom_same = cache
                .as_deref()
                .is_some_and(|c| c.last_chrom.as_slice() == chrom_b);
            if !chrom_same {
                let chrom_s = if vcf.is_clean_utf8 {
                    std::borrow::Cow::Borrowed(std::str::from_utf8(chrom_b).expect("utf8"))
                } else {
                    decode_vcf_bytes_lossless(chrom_b)
                };
                if !raw_h.contigs().contains_key(chrom_s.as_ref()) {
                    let h = h_guard.get_or_insert_with(|| lock_py(header_arc, py));
                    ensure_dummy_contig(h, chrom_s.as_ref());
                }
                if let Some(c) = cache.as_deref_mut() {
                    c.last_chrom.clear();
                    c.last_chrom.extend_from_slice(chrom_b);
                }
            }

            // 2. Filter check (skip '.' and 'PASS' and identical consecutive FILTER column)
            let flt_b = vcf.filter_bytes();
            if !flt_b.is_empty() && flt_b != b"." && flt_b != b"PASS" {
                let flt_same = cache
                    .as_deref()
                    .is_some_and(|c| c.last_filter.as_slice() == flt_b);
                if !flt_same {
                    for part in flt_b.split(|&b| b == b';') {
                        if part.is_empty() || part == b"." || part == b"PASS" {
                            continue;
                        }
                        let ks = if vcf.is_clean_utf8 {
                            std::borrow::Cow::Borrowed(std::str::from_utf8(part).expect("utf8"))
                        } else {
                            decode_vcf_bytes_lossless(part)
                        };
                        if !raw_h.filters().contains_key(ks.as_ref()) {
                            let h = h_guard.get_or_insert_with(|| lock_py(header_arc, py));
                            ensure_dummy_filter(h, ks.as_ref());
                        }
                    }
                    if let Some(c) = cache.as_deref_mut() {
                        c.last_filter.clear();
                        c.last_filter.extend_from_slice(flt_b);
                    }
                }
            }

            // 3. FORMAT keys check (skip identical consecutive FORMAT column)
            if let Some(fmt_b) = vcf.format_bytes()
                && !fmt_b.is_empty()
                && fmt_b != b"."
            {
                let fmt_same = cache
                    .as_deref()
                    .is_some_and(|c| c.last_format.as_slice() == fmt_b);
                if !fmt_same {
                    for part in fmt_b.split(|&b| b == b':') {
                        if part.is_empty() {
                            continue;
                        }
                        let ks = if vcf.is_clean_utf8 {
                            std::borrow::Cow::Borrowed(std::str::from_utf8(part).expect("utf8"))
                        } else {
                            decode_vcf_bytes_lossless(part)
                        };
                        if !raw_h.formats().contains_key(ks.as_ref()) {
                            let h = h_guard.get_or_insert_with(|| lock_py(header_arc, py));
                            ensure_dummy_format(h, ks.as_ref());
                        }
                    }
                    if let Some(c) = cache {
                        c.last_format.clear();
                        c.last_format.extend_from_slice(fmt_b);
                    }
                }
            }

            // 4. INFO keys check (scan only key names before '=', zero value parsing)
            let info_b = vcf.info_bytes();
            if !info_b.is_empty() && info_b != b"." {
                let mut pos = 0usize;
                while pos < info_b.len() {
                    let tok_end = match memchr::memchr(b';', &info_b[pos..]) {
                        Some(rel) => pos + rel,
                        None => info_b.len(),
                    };
                    let tok = &info_b[pos..tok_end];
                    if !tok.is_empty() {
                        let kb = match memchr::memchr(b'=', tok) {
                            Some(eq) => &tok[..eq],
                            None => tok,
                        };
                        let ks = if vcf.is_clean_utf8 {
                            std::borrow::Cow::Borrowed(std::str::from_utf8(kb).expect("utf8"))
                        } else {
                            decode_vcf_bytes_lossless(kb)
                        };
                        if !raw_h.infos().contains_key(ks.as_ref()) {
                            let h = h_guard.get_or_insert_with(|| lock_py(header_arc, py));
                            ensure_dummy_info(h, ks.as_ref());
                        }
                    }
                    pos = tok_end + 1;
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// VariantHeader & mapping views
// ---------------------------------------------------------------------------

#[pyclass(name = "VariantHeaderContig", module = "pysamx")]
pub struct PyVariantHeaderContig {
    name: String,
    length: Option<usize>,
    id: usize,
    header: Arc<Mutex<vcf::Header>>,
}

#[pymethods]
impl PyVariantHeaderContig {
    #[getter]
    fn name(&self) -> PyResult<String> {
        checked_vcf_string(self.name.clone())
    }

    #[getter]
    fn length(&self) -> Option<usize> {
        self.length
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
    }

    #[getter]
    fn header_record(&self) -> PyVariantHeaderRecord {
        let prefix = format!("##contig=<ID={}", self.name);
        if let Ok(lines) = header_meta_lines(&lock_unpoison(&self.header))
            && let Some(line) = lines.into_iter().find(|l| {
                l.strip_prefix(&prefix)
                    .is_some_and(|rest| rest.starts_with(',') || rest.starts_with('>'))
            })
        {
            return PyVariantHeaderRecord { line };
        }
        let line = match self.length {
            Some(len) => format!("##contig=<ID={},length={len}>", self.name),
            None => format!("##contig=<ID={}>", self.name),
        };
        PyVariantHeaderRecord { line }
    }

    fn __repr__(&self) -> String {
        format!(
            "VariantHeaderContig(name={:?}, length={:?}, id={})",
            self.name, self.length, self.id
        )
    }
}

#[pyclass(name = "VariantHeaderContigs", module = "pysamx")]
pub struct PyVariantHeaderContigs {
    header: Arc<Mutex<vcf::Header>>,
}

#[pymethods]
impl PyVariantHeaderContigs {
    fn itervalues(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.values())?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.items())?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iterkeys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.keys())?
            .call_method0("__iter__")?
            .unbind())
    }

    #[getter]
    fn header(&self) -> PyVariantHeader {
        PyVariantHeader::from_arc(Arc::clone(&self.header))
    }

    #[pyo3(signature = (key, default=None))]
    fn get(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        match self.__getitem__(key) {
            Ok(value) => Ok(Py::new(py, value)?.into_any()),
            Err(e)
                if e.is_instance_of::<PyKeyError>(py) || e.is_instance_of::<PyIndexError>(py) =>
            {
                Ok(default.unwrap_or_else(|| py.None()))
            }
            Err(e) => Err(e),
        }
    }

    fn keys(&self) -> Vec<String> {
        lock_unpoison(&self.header)
            .contigs()
            .keys()
            .cloned()
            .collect()
    }

    fn values(&self) -> Vec<PyVariantHeaderContig> {
        lock_unpoison(&self.header)
            .contigs()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| PyVariantHeaderContig {
                name: name.clone(),
                length: map.length(),
                id: i,
                header: Arc::clone(&self.header),
            })
            .collect()
    }

    fn items(&self) -> Vec<(String, PyVariantHeaderContig)> {
        lock_unpoison(&self.header)
            .contigs()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| {
                (
                    name.clone(),
                    PyVariantHeaderContig {
                        name: name.clone(),
                        length: map.length(),
                        id: i,
                        header: Arc::clone(&self.header),
                    },
                )
            })
            .collect()
    }

    #[pyo3(signature = (id, length=None, **kwargs))]
    fn add(
        &self,
        id: &str,
        length: Option<usize>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        let mut h = lock_unpoison(&self.header);
        let mut parts = vec![format!("ID={id}")];
        if let Some(len) = length {
            parts.push(format!("length={len}"));
        }
        if let Some(kw) = kwargs {
            for (k, v) in kw.iter() {
                if v.is_none() {
                    continue;
                }
                let ks: String = k.extract()?;
                let vs: String = escape_py_vcf_string(&v.str()?.extract::<String>()?);
                let escaped = vs.replace('\\', "\\\\").replace('"', "\\\"");
                parts.push(format!("{ks}=\"{escaped}\""));
            }
        }
        let line = format!("##contig=<{}>", parts.join(","));
        header_add_line(&mut h, &line).map_err(io_err)
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.header).contigs().len()
    }

    fn __contains__(&self, key: &Bound<'_, PyAny>) -> bool {
        if let Ok(name) = key.extract::<String>() {
            lock_unpoison(&self.header).contigs().contains_key(&name)
        } else if let Ok(idx) = key.extract::<isize>() {
            let len = lock_unpoison(&self.header).contigs().len() as isize;
            idx >= -len && idx < len
        } else {
            false
        }
    }

    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<PyVariantHeaderContig> {
        let name = key.extract::<String>().ok();
        let index = if name.is_none() {
            key.extract::<isize>().ok()
        } else {
            None
        };
        let h = lock_unpoison(&self.header);
        if let Some(name) = name {
            if let Some((idx, k, map)) = h.contigs().get_full(&name) {
                return Ok(PyVariantHeaderContig {
                    name: k.clone(),
                    length: map.length(),
                    id: idx,
                    header: Arc::clone(&self.header),
                });
            }
            return Err(PyKeyError::new_err(format!("contig {name:?} not found")));
        }
        if let Some(mut idx) = index {
            let len = h.contigs().len() as isize;
            if idx < 0 {
                idx += len;
            }
            if idx >= 0
                && idx < len
                && let Some((k, map)) = h.contigs().get_index(idx as usize)
            {
                return Ok(PyVariantHeaderContig {
                    name: k.clone(),
                    length: map.length(),
                    id: idx as usize,
                    header: Arc::clone(&self.header),
                });
            }
            return Err(PyIndexError::new_err("contig index out of range"));
        }
        Err(PyTypeError::new_err("contig key must be str or int"))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }
}

#[pyclass(name = "VariantHeaderFilter", module = "pysamx")]
pub struct PyVariantHeaderFilter {
    name: String,
    description: String,
    id: usize,
}

#[pymethods]
impl PyVariantHeaderFilter {
    #[getter]
    fn name(&self) -> PyResult<String> {
        checked_vcf_string(self.name.clone())
    }

    #[getter]
    fn description(&self) -> PyResult<String> {
        checked_vcf_string(self.description.clone())
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
    }

    #[getter]
    fn record(&self) -> PyVariantHeaderRecord {
        let escaped = self.description.replace('\\', "\\\\").replace('"', "\\\"");
        PyVariantHeaderRecord {
            line: format!("##FILTER=<ID={},Description=\"{escaped}\">", self.name),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "VariantHeaderFilter(name={:?}, description={:?}, id={})",
            self.name, self.description, self.id
        )
    }
}

#[pyclass(name = "VariantHeaderFilters", module = "pysamx")]
pub struct PyVariantHeaderFilters {
    header: Arc<Mutex<vcf::Header>>,
}

#[pymethods]
impl PyVariantHeaderFilters {
    fn keys(&self) -> Vec<String> {
        lock_unpoison(&self.header)
            .filters()
            .keys()
            .cloned()
            .collect()
    }

    fn values(&self) -> Vec<PyVariantHeaderFilter> {
        lock_unpoison(&self.header)
            .filters()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| PyVariantHeaderFilter {
                name: name.clone(),
                description: map.description().to_owned(),
                id: i,
            })
            .collect()
    }

    fn items(&self) -> Vec<(String, PyVariantHeaderFilter)> {
        lock_unpoison(&self.header)
            .filters()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| {
                (
                    name.clone(),
                    PyVariantHeaderFilter {
                        name: name.clone(),
                        description: map.description().to_owned(),
                        id: i,
                    },
                )
            })
            .collect()
    }

    #[pyo3(signature = (id, number=None, r#type=None, description=""))]
    fn add(
        &self,
        id: &str,
        number: Option<&Bound<'_, PyAny>>,
        r#type: Option<&str>,
        description: &str,
    ) -> PyResult<()> {
        let _ = (number, r#type);
        let mut h = lock_unpoison(&self.header);
        header_add_meta(
            &mut h,
            "FILTER",
            None,
            Some(&[
                ("ID".to_owned(), id.to_owned()),
                ("Description".to_owned(), escape_py_vcf_string(description)),
            ]),
        )
        .map_err(io_err)
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.header).filters().len()
    }

    fn __contains__(&self, key: &str) -> bool {
        lock_unpoison(&self.header).filters().contains_key(key)
    }

    fn __getitem__(&self, key: &str) -> PyResult<PyVariantHeaderFilter> {
        let h = lock_unpoison(&self.header);
        if let Some((idx, k, map)) = h.filters().get_full(key) {
            return Ok(PyVariantHeaderFilter {
                name: k.clone(),
                description: map.description().to_owned(),
                id: idx,
            });
        }
        Err(PyKeyError::new_err(format!("filter {key:?} not found")))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }
}

#[pyclass(name = "VariantHeaderInfoEntry", module = "pysamx")]
pub struct PyVariantHeaderInfoEntry {
    name: String,
    number: (Option<usize>, &'static str),
    ty: &'static str,
    description: String,
    id: usize,
}

#[pymethods]
impl PyVariantHeaderInfoEntry {
    #[getter]
    fn name(&self) -> PyResult<String> {
        checked_vcf_string(self.name.clone())
    }

    #[getter]
    fn number(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        number_to_py(py, self.number)
    }

    #[getter]
    fn r#type(&self) -> &str {
        self.ty
    }

    #[getter]
    fn description(&self) -> PyResult<String> {
        checked_vcf_string(self.description.clone())
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
    }

    #[getter]
    fn record(&self) -> PyVariantHeaderRecord {
        let num = match self.number {
            (Some(n), _) => n.to_string(),
            (None, s) => s.to_owned(),
        };
        let escaped = self.description.replace('\\', "\\\\").replace('"', "\\\"");
        PyVariantHeaderRecord {
            line: format!(
                "##INFO=<ID={},Number={num},Type={},Description=\"{escaped}\">",
                self.name, self.ty
            ),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "VariantHeaderInfoEntry(name={:?}, type={:?}, description={:?})",
            self.name, self.ty, self.description
        )
    }
}

#[pyclass(name = "VariantHeaderInfo", module = "pysamx")]
pub struct PyVariantHeaderInfo {
    header: Arc<Mutex<vcf::Header>>,
}

#[pymethods]
impl PyVariantHeaderInfo {
    fn keys(&self) -> Vec<String> {
        lock_unpoison(&self.header)
            .infos()
            .keys()
            .cloned()
            .collect()
    }

    fn values(&self) -> Vec<PyVariantHeaderInfoEntry> {
        lock_unpoison(&self.header)
            .infos()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| PyVariantHeaderInfoEntry {
                name: name.clone(),
                number: info_number_repr(map.number()),
                ty: info_type_str(map.ty()),
                description: map.description().to_owned(),
                id: i,
            })
            .collect()
    }

    fn items(&self) -> Vec<(String, PyVariantHeaderInfoEntry)> {
        lock_unpoison(&self.header)
            .infos()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| {
                (
                    name.clone(),
                    PyVariantHeaderInfoEntry {
                        name: name.clone(),
                        number: info_number_repr(map.number()),
                        ty: info_type_str(map.ty()),
                        description: map.description().to_owned(),
                        id: i,
                    },
                )
            })
            .collect()
    }

    #[pyo3(signature = (id, number, r#type, description=""))]
    fn add(
        &self,
        id: &str,
        number: &Bound<'_, PyAny>,
        r#type: &str,
        description: &str,
    ) -> PyResult<()> {
        let num_str: String = if let Ok(n) = number.extract::<i64>() {
            n.to_string()
        } else {
            number.extract::<String>()?
        };
        let mut h = lock_unpoison(&self.header);
        header_add_meta(
            &mut h,
            "INFO",
            None,
            Some(&[
                ("ID".to_owned(), id.to_owned()),
                ("Number".to_owned(), num_str),
                ("Type".to_owned(), r#type.to_owned()),
                ("Description".to_owned(), escape_py_vcf_string(description)),
            ]),
        )
        .map_err(io_err)
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.header).infos().len()
    }

    fn __contains__(&self, key: &str) -> bool {
        lock_unpoison(&self.header).infos().contains_key(key)
    }

    fn __getitem__(&self, key: &str) -> PyResult<PyVariantHeaderInfoEntry> {
        let h = lock_unpoison(&self.header);
        if let Some((idx, k, map)) = h.infos().get_full(key) {
            return Ok(PyVariantHeaderInfoEntry {
                name: k.clone(),
                number: info_number_repr(map.number()),
                ty: info_type_str(map.ty()),
                description: map.description().to_owned(),
                id: idx,
            });
        }
        Err(PyKeyError::new_err(format!("INFO field {key:?} not found")))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }
}

#[pyclass(name = "VariantHeaderFormatEntry", module = "pysamx")]
pub struct PyVariantHeaderFormatEntry {
    name: String,
    number: (Option<usize>, &'static str),
    ty: &'static str,
    description: String,
    id: usize,
}

#[pymethods]
impl PyVariantHeaderFormatEntry {
    #[getter]
    fn name(&self) -> PyResult<String> {
        checked_vcf_string(self.name.clone())
    }

    #[getter]
    fn number(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        number_to_py(py, self.number)
    }

    #[getter]
    fn r#type(&self) -> &str {
        self.ty
    }

    #[getter]
    fn description(&self) -> PyResult<String> {
        checked_vcf_string(self.description.clone())
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
    }

    #[getter]
    fn record(&self) -> PyVariantHeaderRecord {
        let num = match self.number {
            (Some(n), _) => n.to_string(),
            (None, s) => s.to_owned(),
        };
        let escaped = self.description.replace('\\', "\\\\").replace('"', "\\\"");
        PyVariantHeaderRecord {
            line: format!(
                "##FORMAT=<ID={},Number={num},Type={},Description=\"{escaped}\">",
                self.name, self.ty
            ),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "VariantHeaderFormatEntry(name={:?}, type={:?}, description={:?})",
            self.name, self.ty, self.description
        )
    }
}

#[pyclass(name = "VariantHeaderFormats", module = "pysamx")]
pub struct PyVariantHeaderFormats {
    header: Arc<Mutex<vcf::Header>>,
}

#[pymethods]
impl PyVariantHeaderFormats {
    fn keys(&self) -> Vec<String> {
        lock_unpoison(&self.header)
            .formats()
            .keys()
            .cloned()
            .collect()
    }

    fn values(&self) -> Vec<PyVariantHeaderFormatEntry> {
        lock_unpoison(&self.header)
            .formats()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| PyVariantHeaderFormatEntry {
                name: name.clone(),
                number: format_number_repr(map.number()),
                ty: format_type_str(map.ty()),
                description: map.description().to_owned(),
                id: i,
            })
            .collect()
    }

    fn items(&self) -> Vec<(String, PyVariantHeaderFormatEntry)> {
        lock_unpoison(&self.header)
            .formats()
            .iter()
            .enumerate()
            .map(|(i, (name, map))| {
                (
                    name.clone(),
                    PyVariantHeaderFormatEntry {
                        name: name.clone(),
                        number: format_number_repr(map.number()),
                        ty: format_type_str(map.ty()),
                        description: map.description().to_owned(),
                        id: i,
                    },
                )
            })
            .collect()
    }

    #[pyo3(signature = (id, number, r#type, description=""))]
    fn add(
        &self,
        id: &str,
        number: &Bound<'_, PyAny>,
        r#type: &str,
        description: &str,
    ) -> PyResult<()> {
        let num_str: String = if let Ok(n) = number.extract::<i64>() {
            n.to_string()
        } else {
            number.extract::<String>()?
        };
        let mut h = lock_unpoison(&self.header);
        header_add_format(
            &mut h,
            id,
            &num_str,
            r#type,
            &escape_py_vcf_string(description),
        )
        .map_err(io_err)
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.header).formats().len()
    }

    fn __contains__(&self, key: &str) -> bool {
        lock_unpoison(&self.header).formats().contains_key(key)
    }

    fn __getitem__(&self, key: &str) -> PyResult<PyVariantHeaderFormatEntry> {
        let h = lock_unpoison(&self.header);
        if let Some((idx, k, map)) = h.formats().get_full(key) {
            return Ok(PyVariantHeaderFormatEntry {
                name: k.clone(),
                number: format_number_repr(map.number()),
                ty: format_type_str(map.ty()),
                description: map.description().to_owned(),
                id: idx,
            });
        }
        Err(PyKeyError::new_err(format!(
            "FORMAT field {key:?} not found"
        )))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }
}

#[pyclass(name = "VariantHeaderSamples", module = "pysamx")]
pub struct PyVariantHeaderSamples {
    header: Arc<Mutex<vcf::Header>>,
}

#[pymethods]
impl PyVariantHeaderSamples {
    fn add(&self, name: &str) -> PyResult<()> {
        header_add_sample(
            &mut lock_unpoison(&self.header),
            &escape_py_vcf_string(name),
        )
        .map_err(io_err)
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.header).sample_names().len()
    }

    fn __contains__(&self, name: &str) -> bool {
        lock_unpoison(&self.header)
            .sample_names()
            .contains(&escape_py_vcf_string(name))
    }

    fn __getitem__(&self, mut idx: isize) -> PyResult<String> {
        let h = lock_unpoison(&self.header);
        let len = h.sample_names().len() as isize;
        if idx < 0 {
            idx += len;
        }
        if idx >= 0 && idx < len {
            return checked_vcf_string(h.sample_names()[idx as usize].clone());
        }
        Err(PyIndexError::new_err("sample index out of range"))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let raw_names: Vec<String> = lock_unpoison(&slf.header)
            .sample_names()
            .iter()
            .cloned()
            .collect();
        let names: Vec<String> = raw_names
            .iter()
            .map(|n| Ok(unescape_vcf_string(py, n)?.into_owned()))
            .collect::<PyResult<_>>()?;
        let list = PyList::new(py, names)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __repr__(&self) -> String {
        let names: Vec<String> = lock_unpoison(&self.header)
            .sample_names()
            .iter()
            .cloned()
            .collect();
        format!("{names:?}")
    }
}

fn parse_structured_header_attrs(raw_val: &str) -> Option<Vec<(String, String)>> {
    let inner = raw_val.strip_prefix('<')?.strip_suffix('>')?;
    let mut out = Vec::new();
    let bytes = inner.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let key_start = i;
        while i < bytes.len() && bytes[i] != b'=' {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let key = inner[key_start..i].trim().to_owned();
        i += 1; // skip '='
        let val_start = i;
        let mut in_quotes = false;
        let mut escaped = false;
        while i < bytes.len() {
            let b = bytes[i];
            if escaped {
                escaped = false;
            } else if b == b'\\' && in_quotes {
                escaped = true;
            } else if b == b'"' {
                in_quotes = !in_quotes;
            } else if b == b',' && !in_quotes {
                break;
            }
            i += 1;
        }
        let val = inner[val_start..i].to_owned();
        if !key.is_empty() {
            out.push((key, val));
        }
        if i < bytes.len() && bytes[i] == b',' {
            i += 1;
        }
    }
    Some(out)
}

#[pyclass(name = "VariantHeaderRecord", module = "pysamx")]
#[derive(Clone)]
pub struct PyVariantHeaderRecord {
    line: String,
}

impl PyVariantHeaderRecord {
    fn raw_key_val(&self) -> (&str, &str) {
        let body = self.line.strip_prefix("##").unwrap_or(&self.line);
        body.split_once('=').unwrap_or((body, ""))
    }

    fn parsed_attrs(&self) -> Option<Vec<(String, String)>> {
        let (_, val) = self.raw_key_val();
        parse_structured_header_attrs(val)
    }
}

#[pymethods]
impl PyVariantHeaderRecord {
    #[getter]
    fn key(&self) -> String {
        self.raw_key_val().0.to_owned()
    }

    #[getter]
    fn r#type(&self) -> &'static str {
        let (k, v) = self.raw_key_val();
        if v.starts_with('<') && v.ends_with('>') {
            match k {
                "FILTER" => "FILTER",
                "INFO" => "INFO",
                "FORMAT" => "FORMAT",
                "contig" => "CONTIG",
                _ => "STRUCTURED",
            }
        } else {
            "GENERIC"
        }
    }

    #[getter]
    fn value(&self) -> PyResult<Option<String>> {
        let (_, v) = self.raw_key_val();
        if v.starts_with('<') && v.ends_with('>') {
            Ok(None)
        } else {
            checked_vcf_string(v.to_owned()).map(Some)
        }
    }

    fn keys(&self) -> Vec<String> {
        self.parsed_attrs()
            .unwrap_or_default()
            .into_iter()
            .map(|(k, _)| k)
            .collect()
    }

    fn values(&self, py: Python<'_>) -> PyResult<Vec<String>> {
        self.parsed_attrs()
            .unwrap_or_default()
            .into_iter()
            .map(|(_, v)| Ok(unescape_vcf_string(py, &v)?.into_owned()))
            .collect()
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, String)>> {
        self.parsed_attrs()
            .unwrap_or_default()
            .into_iter()
            .map(|(k, v)| Ok((k, unescape_vcf_string(py, &v)?.into_owned())))
            .collect()
    }

    fn iterkeys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.keys())?
            .call_method0("__iter__")?
            .unbind())
    }

    fn itervalues(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.values(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.items(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        if let Some(attrs) = self.parsed_attrs()
            && let Some((_, v)) = attrs.into_iter().find(|(k, _)| k == key)
        {
            let decoded = unescape_vcf_string(py, &v)?;
            return Ok(PyString::new(py, &decoded).into_any().unbind());
        }
        Ok(default.unwrap_or_else(|| py.None()))
    }

    #[getter]
    fn attrs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let items = self.items(py)?;
        let pairs: Vec<Bound<'py, PyTuple>> = items
            .into_iter()
            .map(|(k, v)| PyTuple::new(py, [k, v]))
            .collect::<PyResult<_>>()?;
        PyTuple::new(py, pairs)
    }

    #[pyo3(signature = (key, default=PopArg::Missing))]
    fn pop(&self, key: &str, default: PopArg) -> PyResult<Py<PyAny>> {
        if self.__contains__(key) {
            return Err(PyTypeError::new_err(
                "'VariantHeaderRecord' object does not support item deletion",
            ));
        }
        match default {
            PopArg::Value(v) => Ok(v),
            PopArg::Missing => Err(PyKeyError::new_err(key.to_owned())),
        }
    }

    #[pyo3(signature = (items=None, /, **kwargs))]
    fn update(
        &self,
        items: Option<&Bound<'_, PyAny>>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        let _ = (items, kwargs);
        Err(PyTypeError::new_err(
            "'VariantHeaderRecord' object does not support item assignment",
        ))
    }

    fn __getitem__(&self, py: Python<'_>, key: &str) -> PyResult<String> {
        if let Some(attrs) = self.parsed_attrs()
            && let Some((_, v)) = attrs.into_iter().find(|(k, _)| k == key)
        {
            return Ok(unescape_vcf_string(py, &v)?.into_owned());
        }
        Err(PyKeyError::new_err(key.to_owned()))
    }

    fn __len__(&self) -> usize {
        self.parsed_attrs().map_or(0, |a| a.len())
    }

    fn __iter__(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.iterkeys(py)
    }

    fn __contains__(&self, sub: &str) -> bool {
        if let Some(attrs) = self.parsed_attrs() {
            attrs.iter().any(|(k, _)| k == sub)
        } else {
            false
        }
    }

    fn __str__(&self) -> PyResult<String> {
        checked_vcf_string(format!("{}\n", self.line))
    }

    fn __repr__(&self) -> String {
        format!("VariantHeaderRecord({:?})", format!("{}\n", self.line))
    }
}

#[pyclass(subclass, name = "VariantHeader", module = "pysamx")]
#[derive(Clone)]
pub struct PyVariantHeader {
    pub(crate) inner: Arc<Mutex<vcf::Header>>,
}

impl PyVariantHeader {
    pub(crate) fn from_header(header: vcf::Header) -> Self {
        Self {
            inner: Arc::new(Mutex::new(header)),
        }
    }

    pub(crate) fn from_arc(inner: Arc<Mutex<vcf::Header>>) -> Self {
        Self { inner }
    }

    pub(crate) fn clone_header(&self) -> vcf::Header {
        lock_unpoison(&self.inner).clone()
    }
}

#[pymethods]
impl PyVariantHeader {
    fn merge(&self, header: &PyVariantHeader) -> PyResult<()> {
        let incoming = header.clone_header();
        let mut target = lock_unpoison(&self.inner);
        let existing = header_meta_lines(&target).map_err(io_err)?;
        for line in header_meta_lines(&incoming).map_err(io_err)? {
            let key = line
                .strip_prefix("##")
                .unwrap_or(&line)
                .split('=')
                .next()
                .unwrap_or("");
            if key == "fileformat" {
                continue;
            }
            let present = if let Some((_, body)) = line.split_once("=<ID=") {
                let id = body.split([',', '>']).next().unwrap_or("");
                match key {
                    "contig" => target.contigs().contains_key(id),
                    "INFO" => target.infos().contains_key(id),
                    "FORMAT" => target.formats().contains_key(id),
                    "FILTER" => target.filters().contains_key(id),
                    _ => existing
                        .iter()
                        .any(|l| l.starts_with(&format!("##{key}=<ID={id},"))),
                }
            } else {
                existing.iter().any(|l| l.starts_with(&format!("##{key}=")))
            };
            if !present {
                header_add_line(&mut target, &line).map_err(io_err)?;
            }
        }
        sync_string_maps(&mut target).map_err(io_err)
    }

    #[getter]
    fn alts(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        let out = PyDict::new(py);
        for line in header_meta_lines(&lock_unpoison(&self.inner)).map_err(io_err)? {
            if let Some(body) = line.strip_prefix("##ALT=<ID=") {
                let name = body.split([',', '>']).next().unwrap_or("");
                out.set_item(
                    name,
                    Py::new(py, PyVariantHeaderRecord { line: line.clone() })?,
                )?;
            }
        }
        Ok(out.unbind())
    }

    #[new]
    #[pyo3(signature = (text=None, samples=None))]
    fn new(text: Option<&str>, samples: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        let mut h = match text {
            Some(s) => parse_header_str(&escape_py_vcf_string(s)).map_err(io_err)?,
            None => default_header(),
        };
        if let Some(s_obj) = samples {
            for item in s_obj.try_iter()? {
                let name: String = item?.extract()?;
                header_add_sample(&mut h, &escape_py_vcf_string(&name)).map_err(io_err)?;
            }
        }
        Ok(Self::from_header(h))
    }

    #[getter]
    fn version(&self) -> String {
        header_version(&lock_unpoison(&self.inner))
    }

    #[getter]
    fn contigs(&self) -> PyVariantHeaderContigs {
        PyVariantHeaderContigs {
            header: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn filters(&self) -> PyVariantHeaderFilters {
        PyVariantHeaderFilters {
            header: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn info(&self) -> PyVariantHeaderInfo {
        PyVariantHeaderInfo {
            header: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn formats(&self) -> PyVariantHeaderFormats {
        PyVariantHeaderFormats {
            header: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn samples(&self) -> PyVariantHeaderSamples {
        PyVariantHeaderSamples {
            header: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn records(&self) -> PyResult<Vec<PyVariantHeaderRecord>> {
        let lines = header_meta_lines(&lock_unpoison(&self.inner)).map_err(io_err)?;
        Ok(lines
            .into_iter()
            .map(|line| PyVariantHeaderRecord { line })
            .collect())
    }

    fn add_record(&self, record: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        let Some(rec) = record else {
            return Err(PyValueError::new_err("Record must not be None"));
        };
        if rec.is_none() {
            return Err(PyValueError::new_err("Record must not be None"));
        }
        let line: String = if let Ok(hr) = rec.cast::<PyVariantHeaderRecord>() {
            hr.borrow().line.clone()
        } else {
            escape_py_vcf_string(&rec.str()?.extract::<String>()?)
        };
        let mut h = lock_unpoison(&self.inner);
        header_add_line(&mut h, &line).map_err(io_err)
    }

    fn add_line(&self, line: &str) -> PyResult<()> {
        let mut h = lock_unpoison(&self.inner);
        header_add_line(&mut h, &escape_py_vcf_string(line)).map_err(io_err)
    }

    #[pyo3(signature = (key, value=None, items=None))]
    fn add_meta(
        &self,
        key: &str,
        value: Option<&Bound<'_, PyAny>>,
        items: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        let val_str = match value {
            Some(v) if !v.is_none() => Some(escape_py_vcf_string(&v.str()?.extract::<String>()?)),
            _ => None,
        };
        let item_pairs: Option<Vec<(String, String)>> = match items {
            Some(obj) if !obj.is_none() => {
                let mut pairs = Vec::new();
                if let Ok(d) = obj.cast::<PyDict>() {
                    for (k, v) in d.iter() {
                        pairs.push((
                            k.str()?.extract()?,
                            escape_py_vcf_string(&v.str()?.extract::<String>()?),
                        ));
                    }
                } else {
                    for elem in obj.try_iter()? {
                        let elem = elem?;
                        let pair: (Bound<'_, PyAny>, Bound<'_, PyAny>) = elem.extract()?;
                        pairs.push((
                            pair.0.str()?.extract()?,
                            escape_py_vcf_string(&pair.1.str()?.extract::<String>()?),
                        ));
                    }
                }
                Some(pairs)
            }
            _ => None,
        };
        let mut h = lock_unpoison(&self.inner);
        header_add_meta(&mut h, key, val_str.as_deref(), item_pairs.as_deref()).map_err(io_err)
    }

    fn add_sample(&self, name: &str) -> PyResult<()> {
        let mut h = lock_unpoison(&self.inner);
        header_add_sample(&mut h, &escape_py_vcf_string(name)).map_err(io_err)
    }

    #[pyo3(signature = (*names))]
    fn add_samples(&self, names: &Bound<'_, PyTuple>) -> PyResult<()> {
        let mut flat: Vec<String> = Vec::new();
        for item in names.iter() {
            if let Ok(s) = item.extract::<String>() {
                flat.push(escape_py_vcf_string(&s));
            } else {
                for sub in item.try_iter()? {
                    let s: String = sub?.extract()?;
                    flat.push(escape_py_vcf_string(&s));
                }
            }
        }
        let mut h = lock_unpoison(&self.inner);
        for name in flat {
            header_add_sample(&mut h, &name).map_err(io_err)?;
        }
        Ok(())
    }

    #[pyo3(signature = (contig=None, start=0, stop=None, alleles=None, id=None, qual=None, filter=None, info=None, samples=None))]
    #[allow(clippy::too_many_arguments)]
    fn new_record(
        &self,
        contig: Option<&str>,
        start: i64,
        stop: Option<i64>,
        alleles: Option<&Bound<'_, PyAny>>,
        id: Option<&str>,
        qual: Option<f64>,
        filter: Option<&Bound<'_, PyAny>>,
        info: Option<&Bound<'_, PyDict>>,
        samples: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyVariantRecord> {
        build_new_record(
            Arc::clone(&self.inner),
            contig,
            start,
            stop,
            alleles,
            id,
            qual,
            filter,
            info,
            samples,
        )
    }

    fn copy(&self) -> Self {
        let h = lock_unpoison(&self.inner).clone();
        Self::from_header(h)
    }

    fn __str__(&self) -> PyResult<String> {
        checked_vcf_string(format_header(&lock_unpoison(&self.inner)).map_err(io_err)?)
    }

    fn __repr__(&self) -> String {
        let h = lock_unpoison(&self.inner);
        format!(
            "VariantHeader(version={:?}, contigs={}, samples={})",
            header_version(&h),
            h.contigs().len(),
            h.sample_names().len()
        )
    }

    fn __copy__(&self) -> Self {
        self.copy()
    }

    fn __getstate__(&self) -> PyResult<String> {
        checked_vcf_string(format_header(&lock_unpoison(&self.inner)).map_err(io_err)?)
    }

    fn __setstate__(&self, state: &str) -> PyResult<()> {
        let h = parse_header_str(&escape_py_vcf_string(state)).map_err(io_err)?;
        *lock_unpoison(&self.inner) = h;
        Ok(())
    }

    fn __reduce__(slf: PyRef<'_, Self>) -> PyResult<(Py<PyAny>, (String,))> {
        let py = slf.py();
        let text = format_header(&lock_unpoison(&slf.inner)).map_err(io_err)?;
        let fn_obj = py
            .import("pysamx._pysamx")?
            .getattr("_unpickle_variant_header")?
            .unbind();
        Ok((fn_obj, (text,)))
    }
}

// ---------------------------------------------------------------------------
// VariantRecord & sub-views
// ---------------------------------------------------------------------------

pub(crate) enum RecordStorage {
    Decoded(Box<RecordBuf>),
    RawBcf(RawBcfRecord),
    RawVcf(RawVcfRecord),
}

pub(crate) struct RecordInner {
    pub(crate) header: Arc<Mutex<vcf::Header>>,
    pub(crate) storage: RecordStorage,
}

impl RecordInner {
    fn materialize(&mut self) -> PyResult<&mut RecordBuf> {
        match &self.storage {
            RecordStorage::Decoded(_) => {}
            RecordStorage::RawBcf(raw) => {
                let rec = raw.materialize().map_err(io_err)?;
                self.storage = RecordStorage::Decoded(Box::new(rec));
            }
            RecordStorage::RawVcf(raw) => {
                let rec = raw.materialize().map_err(io_err)?;
                self.storage = RecordStorage::Decoded(Box::new(rec));
            }
        }
        match &mut self.storage {
            RecordStorage::Decoded(rec) => Ok(rec),
            _ => unreachable!(),
        }
    }

    fn filter_keys(&self) -> Vec<String> {
        match &self.storage {
            RecordStorage::Decoded(rec) => rec.filters().as_ref().iter().cloned().collect(),
            RecordStorage::RawBcf(raw) => {
                raw.filter_keys().into_iter().map(str::to_owned).collect()
            }
            RecordStorage::RawVcf(raw) => raw
                .filter_keys()
                .into_iter()
                .map(|b| decode_vcf_bytes_lossless(b).into_owned())
                .collect(),
        }
    }

    fn format_keys(&self) -> Vec<String> {
        match &self.storage {
            RecordStorage::Decoded(rec) => rec.samples().keys().as_ref().iter().cloned().collect(),
            RecordStorage::RawBcf(raw) => {
                raw.format_keys().into_iter().map(str::to_owned).collect()
            }
            RecordStorage::RawVcf(raw) => raw
                .format_keys()
                .into_iter()
                .map(|b| decode_vcf_bytes_lossless(b).into_owned())
                .collect(),
        }
    }

    fn has_format_key(&self, key: &str) -> bool {
        match &self.storage {
            RecordStorage::Decoded(rec) => rec.samples().keys().as_ref().contains(key),
            RecordStorage::RawBcf(raw) => raw.has_format_key(key),
            RecordStorage::RawVcf(raw) => raw.has_format_key(key),
        }
    }

    fn sample_count(&self) -> usize {
        match &self.storage {
            RecordStorage::Decoded(rec) => rec.samples().values().count(),
            RecordStorage::RawBcf(raw) => raw.sample_count(),
            RecordStorage::RawVcf(raw) => raw.sample_count(),
        }
    }
}

#[pyclass(name = "VariantRecordFilter", module = "pysamx")]
pub struct PyVariantRecordFilter {
    inner: Arc<Mutex<RecordInner>>,
}

#[pymethods]
impl PyVariantRecordFilter {
    fn itervalues(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.values(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.items(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iterkeys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.keys(py))?
            .call_method0("__iter__")?
            .unbind())
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, PyVariantHeaderFilter)>> {
        let (header_arc, names) = {
            let guard = lock_py(&self.inner, py);
            (Arc::clone(&guard.header), guard.filter_keys())
        };
        let view = PyVariantHeaderFilters { header: header_arc };
        names
            .into_iter()
            .map(|key| Ok((key.clone(), view.__getitem__(&key)?)))
            .collect()
    }

    fn values(&self, py: Python<'_>) -> PyResult<Vec<PyVariantHeaderFilter>> {
        Ok(self.items(py)?.into_iter().map(|(_, v)| v).collect())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        if !self.__contains__(py, key) {
            return Ok(default.unwrap_or_else(|| py.None()));
        }
        let header = Arc::clone(&lock_py(&self.inner, py).header);
        Ok(Py::new(py, PyVariantHeaderFilters { header }.__getitem__(key)?)?.into_any())
    }

    fn keys(&self, py: Python<'_>) -> Vec<String> {
        lock_py(&self.inner, py).filter_keys()
    }

    fn add(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let s: String = if let Ok(st) = key.cast::<PyString>() {
            st.to_str()?.to_owned()
        } else if let Ok(b) = key.cast::<PyBytes>() {
            match std::str::from_utf8(b.as_bytes()) {
                Ok(v) => v.to_owned(),
                Err(_) => {
                    return Err(PyKeyError::new_err(format!(
                        "Invalid filter: {:?}",
                        b.as_bytes()
                    )));
                }
            }
        } else {
            return Err(PyTypeError::new_err(
                "Argument must be string, bytes or unicode.",
            ));
        };
        if s == "." || s == "PASS" {
            let mut guard = lock_py(&self.inner, py);
            let filters = guard.materialize()?.filters_mut().as_mut();
            filters.clear();
            filters.insert("PASS".to_owned());
            return Ok(());
        }
        let header = Arc::clone(&lock_py(&self.inner, py).header);
        if !lock_py(&header, py).filters().contains_key(&s) {
            return Err(PyKeyError::new_err(format!("Invalid filter: {s}")));
        }
        let mut guard = lock_py(&self.inner, py);
        let filters = guard.materialize()?.filters_mut().as_mut();
        filters.shift_remove("PASS");
        filters.insert(s);
        Ok(())
    }

    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        guard.materialize()?.filters_mut().as_mut().clear();
        Ok(())
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec.filters().as_ref().len(),
            RecordStorage::RawBcf(raw) => raw.filter_keys().len(),
            RecordStorage::RawVcf(raw) => raw.filter_keys().len(),
        }
    }

    fn __bool__(&self, py: Python<'_>) -> bool {
        self.__len__(py) > 0
    }

    fn __getitem__(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
    ) -> PyResult<PyVariantHeaderFilter> {
        let (header, name) = {
            let guard = lock_py(&self.inner, py);
            let filters = guard.filter_keys();
            let resolved = if let Ok(s) = key.extract::<String>() {
                if !filters.iter().any(|f| f == &s) && !(s == "PASS" && filters.is_empty()) {
                    return Err(PyKeyError::new_err(format!("filter {s:?} not present")));
                }
                s
            } else if let Ok(mut idx) = key.extract::<isize>() {
                let len = filters.len() as isize;
                if idx < 0 {
                    idx += len;
                }
                if idx < 0 || idx >= len {
                    return Err(PyIndexError::new_err("filter index out of range"));
                }
                filters[idx as usize].clone()
            } else {
                return Err(PyTypeError::new_err("filter key must be str or int"));
            };
            (Arc::clone(&guard.header), resolved)
        };
        PyVariantHeaderFilters { header }.__getitem__(&name)
    }

    fn __delitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        let filters = guard.materialize()?.filters_mut().as_mut();
        if let Ok(s) = key.extract::<String>() {
            if !filters.shift_remove(&s) {
                return Err(PyKeyError::new_err(format!("filter {s:?} not present")));
            }
            return Ok(());
        }
        if let Ok(mut idx) = key.extract::<isize>() {
            let len = filters.len() as isize;
            if idx < 0 {
                idx += len;
            }
            if idx < 0 || idx >= len {
                return Err(PyIndexError::new_err("filter index out of range"));
            }
            filters.shift_remove_index(idx as usize);
            return Ok(());
        }
        Err(PyTypeError::new_err("filter key must be str or int"))
    }

    fn __contains__(&self, py: Python<'_>, name: &str) -> bool {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let f = rec.filters().as_ref();
                (name == "PASS" && f.is_empty()) || f.contains(name)
            }
            RecordStorage::RawBcf(raw) => {
                let keys = raw.filter_keys();
                (name == "PASS" && keys.is_empty()) || keys.contains(&name)
            }
            RecordStorage::RawVcf(raw) => {
                let keys = raw.filter_keys();
                (name == "PASS" && keys.is_empty()) || keys.contains(&name.as_bytes())
            }
        }
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys(py);
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __repr__(&self, py: Python<'_>) -> String {
        let keys = self.keys(py);
        format!("{keys:?}")
    }
}

#[pyclass(name = "VariantRecordInfo", module = "pysamx")]
pub struct PyVariantRecordInfo {
    inner: Arc<Mutex<RecordInner>>,
}

#[pymethods]
impl PyVariantRecordInfo {
    fn itervalues(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.values(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.items(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iterkeys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.keys(py))?
            .call_method0("__iter__")?
            .unbind())
    }

    #[pyo3(signature = (items=None, /, **kwargs))]
    fn update(
        &self,
        py: Python<'_>,
        items: Option<&Bound<'_, PyAny>>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        if let Some(obj) = items
            && !obj.is_none()
        {
            if obj.hasattr("items")? {
                let it = obj.call_method0("items")?;
                for pair in it.try_iter()? {
                    let pair = pair?;
                    let (k, v): (String, Bound<'_, PyAny>) = pair.extract()?;
                    self.__setitem__(py, &k, &v)?;
                }
            } else {
                for pair in obj.try_iter()? {
                    let pair = pair?;
                    let (k, v): (String, Bound<'_, PyAny>) = pair.extract()?;
                    self.__setitem__(py, &k, &v)?;
                }
            }
        }
        if let Some(kw) = kwargs {
            for (k, v) in kw.iter() {
                let key: String = k.extract()?;
                self.__setitem__(py, &key, &v)?;
            }
        }
        Ok(())
    }

    #[pyo3(signature = (key, default=PopArg::Missing))]
    fn pop(&self, py: Python<'_>, key: &str, default: PopArg) -> PyResult<Py<PyAny>> {
        if !self.__contains__(py, key) {
            return match default {
                PopArg::Value(v) => Ok(v),
                PopArg::Missing => Err(PyKeyError::new_err(key.to_owned())),
            };
        }
        let value = self.__getitem__(py, key)?;
        self.__delitem__(py, key)?;
        Ok(value)
    }

    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        guard
            .materialize()?
            .info_mut()
            .as_mut()
            .retain(|key, _| key == "END");
        Ok(())
    }

    fn keys(&self, py: Python<'_>) -> Vec<String> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec
                .info()
                .as_ref()
                .keys()
                .filter(|k| k.as_str() != "END")
                .cloned()
                .collect(),
            RecordStorage::RawBcf(raw) => raw
                .info_keys()
                .into_iter()
                .filter(|&k| k != "END")
                .map(str::to_owned)
                .collect(),
            RecordStorage::RawVcf(raw) => raw
                .info_keys()
                .into_iter()
                .filter(|&k| k != b"END")
                .map(|b| decode_vcf_bytes_lossless(b).into_owned())
                .collect(),
        }
    }

    fn values(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec
                .info()
                .as_ref()
                .iter()
                .filter(|(k, _)| k.as_str() != "END")
                .map(|(k, v)| info_value_to_py(py, &h, k, v.as_ref()))
                .collect(),
            RecordStorage::RawBcf(raw) => raw
                .decode_all_info(&raw.cache.raw_header)
                .map_err(io_err)?
                .into_iter()
                .filter(|(k, _)| k.as_str() != "END")
                .map(|(k, v)| info_value_to_py(py, &h, &k, v.as_ref()))
                .collect(),
            RecordStorage::RawVcf(raw) => raw
                .decode_all_info(&raw.raw_header)
                .into_iter()
                .filter(|(k, _)| k.as_str() != "END")
                .map(|(k, v)| info_value_to_py(py, &h, &k, v.as_ref()))
                .collect(),
        }
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, Py<PyAny>)>> {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec
                .info()
                .as_ref()
                .iter()
                .filter(|(k, _)| k.as_str() != "END")
                .map(|(k, v)| Ok((k.clone(), info_value_to_py(py, &h, k, v.as_ref())?)))
                .collect(),
            RecordStorage::RawBcf(raw) => raw
                .decode_all_info(&raw.cache.raw_header)
                .map_err(io_err)?
                .into_iter()
                .filter(|(k, _)| k.as_str() != "END")
                .map(|(k, v)| {
                    let pv = info_value_to_py(py, &h, &k, v.as_ref())?;
                    Ok((k, pv))
                })
                .collect(),
            RecordStorage::RawVcf(raw) => raw
                .decode_all_info(&raw.raw_header)
                .into_iter()
                .filter(|(k, _)| k.as_str() != "END")
                .map(|(k, v)| {
                    let pv = info_value_to_py(py, &h, &k, v.as_ref())?;
                    Ok((k, pv))
                })
                .collect(),
        }
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        let Some(meta) = h.infos().get(key) else {
            return Err(PyValueError::new_err("Invalid header"));
        };
        if let Some(num_s) = info_number_is_format_only(meta.number()) {
            return Err(PyValueError::new_err(format!(
                "Number={num_s} is only valid as a FORMAT field"
            )));
        }
        match &guard.storage {
            RecordStorage::Decoded(rec) => match rec.info().get(key) {
                Some(v) => info_value_to_py(py, &h, key, v),
                None if meta.ty() == InfoType::Flag => {
                    Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
                }
                None => Ok(default.unwrap_or_else(|| py.None())),
            },
            RecordStorage::RawBcf(raw) => {
                match raw.get_info(&raw.cache.raw_header, key).map_err(io_err)? {
                    Some(v) => info_value_to_py(py, &h, key, v.as_ref()),
                    None if meta.ty() == InfoType::Flag => {
                        Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
                    }
                    None => Ok(default.unwrap_or_else(|| py.None())),
                }
            }
            RecordStorage::RawVcf(raw) => match raw.get_info(&raw.raw_header, key) {
                Some(v) => info_value_to_py(py, &h, key, v.as_ref()),
                None if meta.ty() == InfoType::Flag => {
                    Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
                }
                None => Ok(default.unwrap_or_else(|| py.None())),
            },
        }
    }

    fn __getitem__(&self, py: Python<'_>, key: &str) -> PyResult<Py<PyAny>> {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        let Some(meta) = h.infos().get(key) else {
            return Err(PyKeyError::new_err(format!("Unknown INFO field: {key}")));
        };
        if let Some(num_s) = info_number_is_format_only(meta.number()) {
            return Err(PyValueError::new_err(format!(
                "Number={num_s} is only valid as a FORMAT field"
            )));
        }
        match &guard.storage {
            RecordStorage::Decoded(rec) => match rec.info().get(key) {
                Some(v) => info_value_to_py(py, &h, key, v),
                None if meta.ty() == InfoType::Flag => {
                    Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
                }
                None => Err(PyKeyError::new_err(format!("Invalid INFO field: {key}"))),
            },
            RecordStorage::RawBcf(raw) => {
                match raw.get_info(&raw.cache.raw_header, key).map_err(io_err)? {
                    Some(v) => info_value_to_py(py, &h, key, v.as_ref()),
                    None if meta.ty() == InfoType::Flag => {
                        Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
                    }
                    None => Err(PyKeyError::new_err(format!("Invalid INFO field: {key}"))),
                }
            }
            RecordStorage::RawVcf(raw) => match raw.get_info(&raw.raw_header, key) {
                Some(v) => info_value_to_py(py, &h, key, v.as_ref()),
                None if meta.ty() == InfoType::Flag => {
                    Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
                }
                None => Err(PyKeyError::new_err(format!("Invalid INFO field: {key}"))),
            },
        }
    }

    fn __setitem__(&self, py: Python<'_>, key: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let h = {
            let guard = lock_py(&self.inner, py);
            lock_py(&guard.header, py).clone()
        };
        let converted = py_to_info_value(&h, key, value)?;
        let mut guard = lock_py(&self.inner, py);
        let rec = guard.materialize()?;
        match converted {
            Some(v) => {
                rec.info_mut().insert(key.to_owned(), Some(v));
            }
            None => {
                remove_info_key(rec.info_mut(), key);
            }
        }
        Ok(())
    }

    fn __delitem__(&self, py: Python<'_>, key: &str) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        if !remove_info_key(guard.materialize()?.info_mut(), key) {
            return Err(PyKeyError::new_err(format!(
                "INFO field {key:?} not present"
            )));
        }
        Ok(())
    }

    fn __contains__(&self, py: Python<'_>, key: &str) -> bool {
        if key == "END" {
            return false;
        }
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec.info().get(key).is_some(),
            RecordStorage::RawBcf(raw) => raw.has_info_key(key),
            RecordStorage::RawVcf(raw) => raw.has_info_key(key),
        }
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec
                .info()
                .as_ref()
                .keys()
                .filter(|k| k.as_str() != "END")
                .count(),
            RecordStorage::RawBcf(raw) => {
                raw.info_keys().into_iter().filter(|&k| k != "END").count()
            }
            RecordStorage::RawVcf(raw) => {
                raw.info_keys().into_iter().filter(|&k| k != b"END").count()
            }
        }
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys(py);
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }
}

#[pyclass(name = "VariantRecordFormat", module = "pysamx")]
pub struct PyVariantRecordFormat {
    inner: Arc<Mutex<RecordInner>>,
}

#[pymethods]
impl PyVariantRecordFormat {
    fn itervalues(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.values(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.items(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iterkeys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.keys(py))?
            .call_method0("__iter__")?
            .unbind())
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, PyVariantHeaderFormatEntry)>> {
        let (header, keys) = {
            let guard = lock_py(&self.inner, py);
            (Arc::clone(&guard.header), guard.format_keys())
        };
        let view = PyVariantHeaderFormats { header };
        keys.into_iter()
            .map(|key| Ok((key.clone(), view.__getitem__(&key)?)))
            .collect()
    }

    fn values(&self, py: Python<'_>) -> PyResult<Vec<PyVariantHeaderFormatEntry>> {
        Ok(self.items(py)?.into_iter().map(|(_, v)| v).collect())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        if !self.__contains__(py, key) {
            return Ok(default.unwrap_or_else(|| py.None()));
        }
        let header = Arc::clone(&lock_py(&self.inner, py).header);
        Ok(Py::new(py, PyVariantHeaderFormats { header }.__getitem__(key)?)?.into_any())
    }

    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        let n = lock_py(&guard.header, py).sample_names().len();
        *guard.materialize()?.samples_mut() = Samples::new(Default::default(), vec![Vec::new(); n]);
        Ok(())
    }

    fn keys(&self, py: Python<'_>) -> Vec<String> {
        lock_py(&self.inner, py).format_keys()
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec.samples().keys().as_ref().len(),
            RecordStorage::RawBcf(raw) => {
                if matches!(&raw.subset, Some(keep) if keep.is_empty()) {
                    0
                } else {
                    raw.n_fmt_raw()
                }
            }
            RecordStorage::RawVcf(raw) => raw.format_keys().len(),
        }
    }

    fn __bool__(&self, py: Python<'_>) -> bool {
        self.__len__(py) > 0
    }

    fn __getitem__(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
    ) -> PyResult<PyVariantHeaderFormatEntry> {
        let (header, name) = {
            let guard = lock_py(&self.inner, py);
            let keys = guard.format_keys();
            let resolved = if let Ok(s) = key.extract::<String>() {
                if !keys.iter().any(|k| k == &s) {
                    return Err(PyKeyError::new_err(format!(
                        "FORMAT field {s:?} not present"
                    )));
                }
                s
            } else if let Ok(mut idx) = key.extract::<isize>() {
                let len = keys.len() as isize;
                if idx < 0 {
                    idx += len;
                }
                if idx < 0 || idx >= len {
                    return Err(PyIndexError::new_err("FORMAT index out of range"));
                }
                keys[idx as usize].clone()
            } else {
                return Err(PyTypeError::new_err("FORMAT key must be str or int"));
            };
            (Arc::clone(&guard.header), resolved)
        };
        PyVariantHeaderFormats { header }.__getitem__(&name)
    }

    fn __delitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        let rec = guard.materialize()?;
        let pos = {
            let keys = rec.samples().keys().as_ref();
            if let Ok(s) = key.extract::<String>() {
                keys.get_index_of(&s)
                    .ok_or_else(|| PyKeyError::new_err(format!("FORMAT field {s:?} not present")))?
            } else if let Ok(mut idx) = key.extract::<isize>() {
                let len = keys.len() as isize;
                if idx < 0 {
                    idx += len;
                }
                if idx < 0 || idx >= len {
                    return Err(PyIndexError::new_err("FORMAT index out of range"));
                }
                idx as usize
            } else {
                return Err(PyTypeError::new_err("FORMAT key must be str or int"));
            }
        };
        let (mut keys, mut rows): (
            vcf::variant::record_buf::samples::Keys,
            Vec<Vec<Option<SampleValue>>>,
        ) = std::mem::take(rec.samples_mut()).into();
        keys.as_mut().shift_remove_index(pos);
        for row in &mut rows {
            if pos < row.len() {
                row.remove(pos);
            }
        }
        *rec.samples_mut() = Samples::new(keys, rows);
        Ok(())
    }

    fn __contains__(&self, py: Python<'_>, key: &str) -> bool {
        lock_py(&self.inner, py).has_format_key(key)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys(py);
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }
}

#[pyclass(name = "VariantRecordSample", module = "pysamx")]
pub struct PyVariantRecordSample {
    inner: Arc<Mutex<RecordInner>>,
    sample_idx: usize,
}

#[pymethods]
impl PyVariantRecordSample {
    fn itervalues(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.values(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.items(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iterkeys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.keys(py))?
            .call_method0("__iter__")?
            .unbind())
    }

    #[getter]
    fn index(&self) -> usize {
        self.sample_idx
    }

    fn clear(&self, py: Python<'_>) -> PyResult<()> {
        for key in self.keys(py) {
            let missing = py.None();
            self.__setitem__(py, &key, missing.bind(py))?;
            if key == "GT" {
                let mut guard = lock_py(&self.inner, py);
                let n = lock_py(&guard.header, py).sample_names().len();
                sample_set(
                    guard.materialize()?,
                    n,
                    self.sample_idx,
                    "GT",
                    Some(SampleValue::Genotype(build_genotype(&[None], false))),
                );
            }
        }
        Ok(())
    }

    #[pyo3(signature = (key, default=PopArg::Missing))]
    fn pop(&self, py: Python<'_>, key: &str, default: PopArg) -> PyResult<Py<PyAny>> {
        if !self.__contains__(py, key) {
            return match default {
                PopArg::Value(v) => Ok(v),
                PopArg::Missing => Err(PyKeyError::new_err(key.to_owned())),
            };
        }
        let value = self.__getitem__(py, key)?;
        if key == "GT" {
            let mut guard = lock_py(&self.inner, py);
            let n = lock_py(&guard.header, py).sample_names().len();
            sample_set(
                guard.materialize()?,
                n,
                self.sample_idx,
                key,
                Some(SampleValue::Genotype(build_genotype(&[None], false))),
            );
        } else {
            self.__setitem__(py, key, py.None().bind(py))?;
        }
        Ok(value)
    }

    #[getter]
    fn name(&self, py: Python<'_>) -> PyResult<String> {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        let raw = h
            .sample_names()
            .get_index(self.sample_idx)
            .cloned()
            .unwrap_or_default();
        Ok(unescape_vcf_string(py, &raw)?.into_owned())
    }

    fn keys(&self, py: Python<'_>) -> Vec<String> {
        lock_py(&self.inner, py).format_keys()
    }

    fn values(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let Some(sample) = rec.samples().get_index(self.sample_idx) else {
                    return Ok(Vec::new());
                };
                let n_alleles = 1 + rec.alternate_bases().as_ref().len();
                let vals = sample.values();
                sample
                    .keys()
                    .as_ref()
                    .iter()
                    .enumerate()
                    .map(|(i, k)| {
                        sample_value_to_py(
                            py,
                            &h,
                            k,
                            vals.get(i).and_then(|o| o.as_ref()),
                            n_alleles,
                        )
                    })
                    .collect()
            }
            RecordStorage::RawBcf(raw) => {
                if self.sample_idx >= raw.sample_count() {
                    return Ok(Vec::new());
                }
                let n_alleles = raw.n_allele().max(1);
                raw.format_keys()
                    .into_iter()
                    .map(|k| {
                        let v = raw
                            .get_sample_field(&raw.cache.raw_header, self.sample_idx, k)
                            .map_err(io_err)?
                            .flatten();
                        sample_value_to_py(py, &h, k, v.as_ref(), n_alleles)
                    })
                    .collect()
            }
            RecordStorage::RawVcf(raw) => {
                if self.sample_idx >= raw.sample_count() {
                    return Ok(Vec::new());
                }
                let n_alleles = raw.n_alleles();
                raw.format_keys()
                    .into_iter()
                    .map(|kb| {
                        let k = decode_vcf_bytes_lossless(kb);
                        let v = raw
                            .get_sample_field(&raw.raw_header, self.sample_idx, k.as_ref())
                            .flatten();
                        sample_value_to_py(py, &h, k.as_ref(), v.as_ref(), n_alleles)
                    })
                    .collect()
            }
        }
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, Py<PyAny>)>> {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let Some(sample) = rec.samples().get_index(self.sample_idx) else {
                    return Ok(Vec::new());
                };
                let n_alleles = 1 + rec.alternate_bases().as_ref().len();
                let vals = sample.values();
                sample
                    .keys()
                    .as_ref()
                    .iter()
                    .enumerate()
                    .map(|(i, k)| {
                        Ok((
                            k.clone(),
                            sample_value_to_py(
                                py,
                                &h,
                                k,
                                vals.get(i).and_then(|o| o.as_ref()),
                                n_alleles,
                            )?,
                        ))
                    })
                    .collect()
            }
            RecordStorage::RawBcf(raw) => {
                if self.sample_idx >= raw.sample_count() {
                    return Ok(Vec::new());
                }
                let n_alleles = raw.n_allele().max(1);
                raw.format_keys()
                    .into_iter()
                    .map(|k| {
                        let v = raw
                            .get_sample_field(&raw.cache.raw_header, self.sample_idx, k)
                            .map_err(io_err)?
                            .flatten();
                        Ok((
                            k.to_owned(),
                            sample_value_to_py(py, &h, k, v.as_ref(), n_alleles)?,
                        ))
                    })
                    .collect()
            }
            RecordStorage::RawVcf(raw) => {
                if self.sample_idx >= raw.sample_count() {
                    return Ok(Vec::new());
                }
                let n_alleles = raw.n_alleles();
                raw.format_keys()
                    .into_iter()
                    .map(|kb| {
                        let k = decode_vcf_bytes_lossless(kb).into_owned();
                        let v = raw
                            .get_sample_field(&raw.raw_header, self.sample_idx, &k)
                            .flatten();
                        let pv = sample_value_to_py(py, &h, &k, v.as_ref(), n_alleles)?;
                        Ok((k, pv))
                    })
                    .collect()
            }
        }
    }

    #[pyo3(signature = (items=None, /, **kwargs))]
    fn update(
        &self,
        py: Python<'_>,
        items: Option<&Bound<'_, PyAny>>,
        kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        if let Some(obj) = items
            && !obj.is_none()
        {
            if obj.hasattr("items")? {
                let it = obj.call_method0("items")?;
                for pair in it.try_iter()? {
                    let pair = pair?;
                    let (k, v): (String, Bound<'_, PyAny>) = pair.extract()?;
                    self.__setitem__(py, &k, &v)?;
                }
            } else {
                for pair in obj.try_iter()? {
                    let pair = pair?;
                    let (k, v): (String, Bound<'_, PyAny>) = pair.extract()?;
                    self.__setitem__(py, &k, &v)?;
                }
            }
        }
        if let Some(kw) = kwargs {
            for (k, v) in kw.iter() {
                let key: String = k.extract()?;
                self.__setitem__(py, &key, &v)?;
            }
        }
        Ok(())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let h = lock_py(&guard.header, py);
                let n_alleles = 1 + rec.alternate_bases().as_ref().len();
                match sample_get(rec, self.sample_idx, key) {
                    Some(v) => sample_value_to_py(py, &h, key, v, n_alleles),
                    None => Ok(default.unwrap_or_else(|| py.None())),
                }
            }
            RecordStorage::RawBcf(raw) => {
                let n_alleles = raw.n_allele().max(1);
                if key == "GT" {
                    return match raw.get_sample_gt_fast(self.sample_idx).map_err(io_err)? {
                        Some(Some(gt)) => small_gt_to_py(py, &gt, n_alleles),
                        Some(None) => Ok(py.None()),
                        None => Ok(default.unwrap_or_else(|| py.None())),
                    };
                }
                let h = lock_py(&guard.header, py);
                match raw
                    .get_sample_field(&raw.cache.raw_header, self.sample_idx, key)
                    .map_err(io_err)?
                {
                    Some(v) => sample_value_to_py(py, &h, key, v.as_ref(), n_alleles),
                    None => Ok(default.unwrap_or_else(|| py.None())),
                }
            }
            RecordStorage::RawVcf(raw) => {
                if key == "GT" {
                    return match raw.get_sample_gt_fast(self.sample_idx) {
                        Some(Some(gt)) => small_gt_to_py(py, &gt, raw.n_alleles()),
                        Some(None) => Ok(py.None()),
                        None => Ok(default.unwrap_or_else(|| py.None())),
                    };
                }
                let h = lock_py(&guard.header, py);
                match raw.get_sample_field(&raw.raw_header, self.sample_idx, key) {
                    Some(v) => sample_value_to_py(py, &h, key, v.as_ref(), raw.n_alleles()),
                    None => Ok(default.unwrap_or_else(|| py.None())),
                }
            }
        }
    }

    #[getter]
    fn phased(&self, py: Python<'_>) -> bool {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => match sample_get(rec, self.sample_idx, "GT") {
                Some(Some(SampleValue::Genotype(gt))) => genotype_is_phased(gt),
                _ => false,
            },
            RecordStorage::RawBcf(raw) => raw
                .get_sample_gt_fast(self.sample_idx)
                .ok()
                .flatten()
                .flatten()
                .is_some_and(|gt| gt.is_phased()),
            RecordStorage::RawVcf(raw) => raw
                .get_sample_gt_fast(self.sample_idx)
                .flatten()
                .is_some_and(|gt| gt.is_phased()),
        }
    }

    #[setter]
    fn set_phased(&self, py: Python<'_>, phased: bool) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        let n_samples = lock_py(&guard.header, py).sample_names().len();
        let rec = guard.materialize()?;
        let indices: Option<Vec<Option<usize>>> = match sample_get(rec, self.sample_idx, "GT") {
            Some(Some(SampleValue::Genotype(gt))) => {
                Some(gt.as_ref().iter().map(|a| a.position()).collect())
            }
            _ => None,
        };
        if let Some(idx_vec) = indices {
            let new_gt = build_genotype(&idx_vec, phased);
            sample_set(
                rec,
                n_samples,
                self.sample_idx,
                "GT",
                Some(SampleValue::Genotype(new_gt)),
            );
        }
        Ok(())
    }

    #[getter]
    fn allele_indices(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let val = self.get(py, "GT", None)?;
        if val.is_none(py) {
            Ok(PyTuple::empty(py).into_any().unbind())
        } else {
            Ok(val)
        }
    }

    #[getter]
    fn alleles(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let Some(Some(SampleValue::Genotype(gt))) = sample_get(rec, self.sample_idx, "GT")
                else {
                    return Ok(PyTuple::empty(py).unbind());
                };
                let ref_base = unescape_vcf_string(py, rec.reference_bases())?;
                let alts = rec.alternate_bases().as_ref();
                let mut elems: Vec<Py<PyAny>> = Vec::with_capacity(gt.as_ref().len());
                for a in gt.as_ref().iter() {
                    match a.position() {
                        None => elems.push(py.None()),
                        Some(0) => elems.push(PyString::new(py, &ref_base).into_any().unbind()),
                        Some(i) => {
                            if let Some(Some(alt)) = alts.get(i - 1) {
                                let decoded = unescape_vcf_string(py, alt)?;
                                elems.push(PyString::new(py, &decoded).into_any().unbind());
                            } else {
                                elems.push(py.None());
                            }
                        }
                    }
                }
                Ok(PyTuple::new(py, elems)?.unbind())
            }
            RecordStorage::RawBcf(raw) => {
                let Some(Some(gt)) = raw.get_sample_gt_fast(self.sample_idx).map_err(io_err)?
                else {
                    return Ok(PyTuple::empty(py).unbind());
                };
                let ref_b = raw.ref_bytes();
                let alts = raw.alt_slices();
                let mut elems: Vec<Py<PyAny>> = Vec::with_capacity(gt.as_slice().len());
                for &pos in gt.as_slice() {
                    match pos {
                        None => elems.push(py.None()),
                        Some(0) => elems.push(raw_bytes_to_pystr(py, ref_b)?.into_any().unbind()),
                        Some(i) => {
                            if let Some(&alt_b) = alts.get(i - 1)
                                && !alt_b.is_empty()
                                && alt_b != b"."
                            {
                                elems.push(raw_bytes_to_pystr(py, alt_b)?.into_any().unbind());
                            } else {
                                elems.push(py.None());
                            }
                        }
                    }
                }
                Ok(PyTuple::new(py, elems)?.unbind())
            }
            RecordStorage::RawVcf(raw) => {
                let Some(Some(gt)) = raw.get_sample_gt_fast(self.sample_idx) else {
                    return Ok(PyTuple::empty(py).unbind());
                };
                let ref_b = raw.ref_bytes();
                let alt_all = raw.alt_bytes();
                let alts: Vec<&[u8]> = if alt_all.is_empty() || alt_all == b"." {
                    Vec::new()
                } else {
                    alt_all
                        .split(|&b| b == b',')
                        .filter(|a| !a.is_empty() && *a != b".")
                        .collect()
                };
                let mut elems: Vec<Py<PyAny>> = Vec::with_capacity(gt.as_slice().len());
                for &pos in gt.as_slice() {
                    match pos {
                        None => elems.push(py.None()),
                        Some(0) => elems.push(raw_bytes_to_pystr(py, ref_b)?.into_any().unbind()),
                        Some(i) => {
                            if let Some(&alt_b) = alts.get(i - 1) {
                                elems.push(raw_bytes_to_pystr(py, alt_b)?.into_any().unbind());
                            } else {
                                elems.push(py.None());
                            }
                        }
                    }
                }
                Ok(PyTuple::new(py, elems)?.unbind())
            }
        }
    }

    #[setter]
    fn set_alleles(&self, py: Python<'_>, value: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        let mut values = Vec::new();
        if let Some(value) = value.filter(|v| !v.is_none()) {
            for item in value.try_iter()? {
                let item = item?;
                if item.is_instance_of::<PyInt>() && !item.is_instance_of::<PyBool>() {
                    return Err(PyValueError::new_err(
                        "Use .allele_indices to set integer allele indices",
                    ));
                }
                values.push(if item.is_none() {
                    None
                } else {
                    Some(escape_py_vcf_string(&item.extract::<String>()?))
                });
            }
        }
        if values.len() == 1 && values[0].is_none() {
            values.clear();
        }
        let mut guard = lock_py(&self.inner, py);
        let n_samples = lock_py(&guard.header, py).sample_names().len();
        let rec = guard.materialize()?;
        let phased = match sample_get(rec, self.sample_idx, "GT") {
            Some(Some(SampleValue::Genotype(gt))) => genotype_is_phased(gt),
            _ => false,
        };
        let mut indices = Vec::new();
        for value in values {
            indices.push(match value {
                None => None,
                Some(s) if s == rec.reference_bases() => Some(0),
                Some(s) => Some(rec.alternate_bases().as_ref().iter().position(|a| a.as_deref() == Some(&s)).ok_or_else(|| PyValueError::new_err("One or more of the supplied sample alleles are not defined as alleles of the corresponding VariantRecord. First set the .alleles of this record to define the alleles"))? + 1),
            });
        }
        sample_set(
            rec,
            n_samples,
            self.sample_idx,
            "GT",
            Some(SampleValue::Genotype(build_genotype(&indices, phased))),
        );
        Ok(())
    }

    fn __getitem__(&self, py: Python<'_>, key: &str) -> PyResult<Py<PyAny>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let h = lock_py(&guard.header, py);
                let n_alleles = 1 + rec.alternate_bases().as_ref().len();
                match sample_get(rec, self.sample_idx, key) {
                    Some(v) => sample_value_to_py(py, &h, key, v, n_alleles),
                    None => Err(PyKeyError::new_err(format!(
                        "FORMAT field {key:?} not found"
                    ))),
                }
            }
            RecordStorage::RawBcf(raw) => {
                let n_alleles = raw.n_allele().max(1);
                if key == "GT" {
                    return match raw.get_sample_gt_fast(self.sample_idx).map_err(io_err)? {
                        Some(Some(gt)) => small_gt_to_py(py, &gt, n_alleles),
                        Some(None) => Ok(py.None()),
                        None => Err(PyKeyError::new_err(format!(
                            "FORMAT field {key:?} not found"
                        ))),
                    };
                }
                let h = lock_py(&guard.header, py);
                match raw
                    .get_sample_field(&raw.cache.raw_header, self.sample_idx, key)
                    .map_err(io_err)?
                {
                    Some(v) => sample_value_to_py(py, &h, key, v.as_ref(), n_alleles),
                    None => Err(PyKeyError::new_err(format!(
                        "FORMAT field {key:?} not found"
                    ))),
                }
            }
            RecordStorage::RawVcf(raw) => {
                if key == "GT" {
                    return match raw.get_sample_gt_fast(self.sample_idx) {
                        Some(Some(gt)) => small_gt_to_py(py, &gt, raw.n_alleles()),
                        Some(None) => Ok(py.None()),
                        None => Err(PyKeyError::new_err(format!(
                            "FORMAT field {key:?} not found"
                        ))),
                    };
                }
                let h = lock_py(&guard.header, py);
                match raw.get_sample_field(&raw.raw_header, self.sample_idx, key) {
                    Some(v) => sample_value_to_py(py, &h, key, v.as_ref(), raw.n_alleles()),
                    None => Err(PyKeyError::new_err(format!(
                        "FORMAT field {key:?} not found"
                    ))),
                }
            }
        }
    }

    fn __setitem__(&self, py: Python<'_>, key: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let (h, existing_phased) = {
            let guard = lock_py(&self.inner, py);
            let phased = match &guard.storage {
                RecordStorage::Decoded(rec) => match sample_get(rec, self.sample_idx, "GT") {
                    Some(Some(SampleValue::Genotype(gt))) => genotype_is_phased(gt),
                    _ => false,
                },
                RecordStorage::RawBcf(raw) => raw
                    .get_sample_gt_fast(self.sample_idx)
                    .ok()
                    .flatten()
                    .flatten()
                    .is_some_and(|gt| gt.is_phased()),
                RecordStorage::RawVcf(raw) => raw
                    .get_sample_gt_fast(self.sample_idx)
                    .flatten()
                    .is_some_and(|gt| gt.is_phased()),
            };
            let h = lock_py(&guard.header, py).clone();
            (h, phased)
        };
        let n_samples = h.sample_names().len();
        let converted = py_to_sample_value(&h, key, value, existing_phased)?;
        let mut guard = lock_py(&self.inner, py);
        let rec = guard.materialize()?;
        sample_set(rec, n_samples, self.sample_idx, key, converted);
        Ok(())
    }

    fn __contains__(&self, py: Python<'_>, key: &str) -> bool {
        lock_py(&self.inner, py).has_format_key(key)
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec.samples().keys().as_ref().len(),
            RecordStorage::RawBcf(raw) => {
                if matches!(&raw.subset, Some(keep) if keep.is_empty()) {
                    0
                } else {
                    raw.n_fmt_raw()
                }
            }
            RecordStorage::RawVcf(raw) => raw.format_keys().len(),
        }
    }

    fn __bool__(&self, py: Python<'_>) -> bool {
        self.__len__(py) > 0
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys(py);
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __repr__(&self, py: Python<'_>) -> String {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        let name = h
            .sample_names()
            .get_index(self.sample_idx)
            .map(String::as_str)
            .unwrap_or("");
        format!("VariantRecordSample(name={name:?})")
    }
}

#[pyclass(name = "VariantRecordSamples", module = "pysamx")]
pub struct PyVariantRecordSamples {
    inner: Arc<Mutex<RecordInner>>,
}

#[pymethods]
impl PyVariantRecordSamples {
    fn itervalues(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.values(py))?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iteritems(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.items(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    fn iterkeys(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        Ok(PyList::new(py, self.keys(py)?)?
            .call_method0("__iter__")?
            .unbind())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
        default: Option<Py<PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        match self.__getitem__(py, key) {
            Ok(value) => Ok(Py::new(py, value)?.into_any()),
            Err(e)
                if e.is_instance_of::<PyKeyError>(py) || e.is_instance_of::<PyIndexError>(py) =>
            {
                Ok(default.unwrap_or_else(|| py.None()))
            }
            Err(e) => Err(e),
        }
    }

    fn keys(&self, py: Python<'_>) -> PyResult<Vec<String>> {
        let raw: Vec<String> = {
            let guard = lock_py(&self.inner, py);
            let n = guard.sample_count();
            let h = lock_py(&guard.header, py);
            h.sample_names().iter().take(n).cloned().collect()
        };
        raw.iter()
            .map(|n| Ok(unescape_vcf_string(py, n)?.into_owned()))
            .collect()
    }

    fn values(&self, py: Python<'_>) -> Vec<PyVariantRecordSample> {
        let n = {
            let guard = lock_py(&self.inner, py);
            let rec_n = guard.sample_count();
            match &guard.storage {
                // Fast path: raw record count already matches header (or subset).
                RecordStorage::RawBcf(_) | RecordStorage::RawVcf(_) => rec_n,
                RecordStorage::Decoded(_) => {
                    let h = lock_py(&guard.header, py);
                    rec_n.min(h.sample_names().len())
                }
            }
        };
        (0..n)
            .map(|idx| PyVariantRecordSample {
                inner: Arc::clone(&self.inner),
                sample_idx: idx,
            })
            .collect()
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, PyVariantRecordSample)>> {
        let raw: Vec<(usize, String)> = {
            let guard = lock_py(&self.inner, py);
            let n = guard.sample_count();
            let h = lock_py(&guard.header, py);
            h.sample_names()
                .iter()
                .take(n)
                .enumerate()
                .map(|(idx, name)| (idx, name.clone()))
                .collect()
        };
        raw.into_iter()
            .map(|(idx, name)| {
                let decoded = unescape_vcf_string(py, &name)?.into_owned();
                Ok((
                    decoded,
                    PyVariantRecordSample {
                        inner: Arc::clone(&self.inner),
                        sample_idx: idx,
                    },
                ))
            })
            .collect()
    }

    fn __len__(&self, py: Python<'_>) -> usize {
        lock_py(&self.inner, py).sample_count()
    }

    fn __contains__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> bool {
        let name = key.extract::<String>().ok();
        let index = if name.is_none() {
            key.extract::<isize>().ok()
        } else {
            None
        };
        let guard = lock_py(&self.inner, py);
        let n = guard.sample_count();
        if let Some(name) = name {
            let h = lock_py(&guard.header, py);
            let escaped = escape_py_vcf_string(&name);
            h.sample_names()
                .get_index_of(escaped.as_str())
                .is_some_and(|i| i < n)
        } else if let Some(idx) = index {
            let len = n as isize;
            idx >= -len && idx < len
        } else {
            false
        }
    }

    fn __getitem__(
        &self,
        py: Python<'_>,
        key: &Bound<'_, PyAny>,
    ) -> PyResult<PyVariantRecordSample> {
        if let Ok(mut idx) = key.extract::<isize>() {
            let n = lock_py(&self.inner, py).sample_count();
            let len = n as isize;
            if idx < 0 {
                idx += len;
            }
            if idx >= 0 && idx < len {
                return Ok(PyVariantRecordSample {
                    inner: Arc::clone(&self.inner),
                    sample_idx: idx as usize,
                });
            }
            return Err(PyIndexError::new_err("sample index out of range"));
        }
        if let Ok(name) = key.extract::<String>() {
            let guard = lock_py(&self.inner, py);
            let n = guard.sample_count();
            let h = lock_py(&guard.header, py);
            let escaped = escape_py_vcf_string(&name);
            if let Some(idx) = h
                .sample_names()
                .get_index_of(escaped.as_str())
                .filter(|&i| i < n)
            {
                return Ok(PyVariantRecordSample {
                    inner: Arc::clone(&self.inner),
                    sample_idx: idx,
                });
            }
            return Err(PyKeyError::new_err(format!("sample {name:?} not found")));
        }
        Err(PyTypeError::new_err("sample key must be str or int"))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys(py)?;
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    #[pyo3(signature = (*_args, **_kwargs))]
    fn update(
        &self,
        _args: &Bound<'_, PyTuple>,
        _kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        Err(PyTypeError::new_err(
            "'VariantRecordSamples' object does not support item assignment",
        ))
    }

    #[pyo3(signature = (*_args, **_kwargs))]
    fn pop(&self, _args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<()> {
        Err(PyTypeError::new_err(
            "'VariantRecordSamples' object does not support item deletion",
        ))
    }
}

#[pyclass(subclass, name = "VariantRecord", module = "pysamx")]
#[derive(Clone)]
pub struct PyVariantRecord {
    pub(crate) inner: Arc<Mutex<RecordInner>>,
}

impl PyVariantRecord {
    pub(crate) fn from_parts(header: Arc<Mutex<vcf::Header>>, record: RecordBuf) -> Self {
        Self {
            inner: Arc::new(Mutex::new(RecordInner {
                header,
                storage: RecordStorage::Decoded(Box::new(record)),
            })),
        }
    }

    pub(crate) fn from_raw(header: Arc<Mutex<vcf::Header>>, raw: RawVariantRecord) -> Self {
        let storage = match raw {
            RawVariantRecord::Bcf(r) => RecordStorage::RawBcf(r),
            RawVariantRecord::Vcf(r) => RecordStorage::RawVcf(r),
        };
        Self {
            inner: Arc::new(Mutex::new(RecordInner { header, storage })),
        }
    }

    fn snapshot_pickle_pair(&self, py: Python<'_>) -> PyResult<(String, String)> {
        let mut guard = lock_py(&self.inner, py);
        let header_arc = Arc::clone(&guard.header);
        let rec = guard.materialize()?;
        let h = lock_py(&header_arc, py);
        Ok((
            format_header(&h).map_err(io_err)?,
            format_record(&h, rec).map_err(io_err)?,
        ))
    }
}

#[pyfunction]
fn _unpickle_variant_header(header_text: &str) -> PyResult<PyVariantHeader> {
    let header = parse_header_str(header_text).map_err(io_err)?;
    Ok(PyVariantHeader::from_header(header))
}

#[pyfunction]
fn _unpickle_variant_record(header_text: &str, record_line: &str) -> PyResult<PyVariantRecord> {
    let header = parse_header_str(header_text).map_err(io_err)?;
    let rec = pysamx_core::vcf::parse_record_line(&header, record_line).map_err(io_err)?;
    Ok(PyVariantRecord::from_parts(
        Arc::new(Mutex::new(header)),
        rec,
    ))
}

#[pymethods]
impl PyVariantRecord {
    #[getter]
    fn header(&self, py: Python<'_>) -> PyVariantHeader {
        let guard = lock_py(&self.inner, py);
        PyVariantHeader::from_arc(Arc::clone(&guard.header))
    }

    #[getter]
    fn chrom(&self, py: Python<'_>) -> PyResult<Py<PyString>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let s = unescape_vcf_string(py, rec.reference_sequence_name())?;
                Ok(PyString::new(py, &s).unbind())
            }
            RecordStorage::RawBcf(raw) => {
                let s = unescape_vcf_string(py, raw.chrom())?;
                Ok(PyString::new(py, &s).unbind())
            }
            RecordStorage::RawVcf(raw) => Ok(raw_bytes_to_pystr(py, raw.chrom_bytes())?.unbind()),
        }
    }

    #[setter]
    fn set_chrom(&self, py: Python<'_>, chrom: &str) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        *guard.materialize()?.reference_sequence_name_mut() = escape_py_vcf_string(chrom);
        Ok(())
    }

    #[getter]
    fn contig(&self, py: Python<'_>) -> PyResult<Py<PyString>> {
        self.chrom(py)
    }

    #[setter]
    fn set_contig(&self, py: Python<'_>, contig: &str) -> PyResult<()> {
        self.set_chrom(py, contig)
    }

    #[getter]
    fn pos(&self, py: Python<'_>) -> i64 {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => record_pos(rec),
            RecordStorage::RawBcf(raw) => raw.pos(),
            RecordStorage::RawVcf(raw) => raw.pos(),
        }
    }

    #[setter]
    fn set_pos(&self, py: Python<'_>, pos: i64) -> PyResult<()> {
        let p = parse_position(pos).map_err(io_err)?;
        let mut guard = lock_py(&self.inner, py);
        *guard.materialize()?.variant_start_mut() = Some(p);
        Ok(())
    }

    #[getter]
    fn start(&self, py: Python<'_>) -> i64 {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => record_start(rec),
            RecordStorage::RawBcf(raw) => raw.start(),
            RecordStorage::RawVcf(raw) => raw.start(),
        }
    }

    #[setter]
    fn set_start(&self, py: Python<'_>, start: i64) -> PyResult<()> {
        let p = parse_position(start + 1).map_err(io_err)?;
        let mut guard = lock_py(&self.inner, py);
        *guard.materialize()?.variant_start_mut() = Some(p);
        Ok(())
    }

    #[getter]
    fn stop(&self, py: Python<'_>) -> i64 {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => record_stop(rec),
            RecordStorage::RawBcf(raw) => raw.stop(),
            RecordStorage::RawVcf(raw) => raw.stop(),
        }
    }

    #[setter]
    fn set_stop(&self, py: Python<'_>, stop: i64) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        let header_arc = Arc::clone(&guard.header);
        let rec = guard.materialize()?;
        set_record_stop(rec, stop);
        if rec.info().get("END").is_some() {
            ensure_end_header(&mut lock_py(&header_arc, py))?;
        }
        Ok(())
    }

    #[getter]
    fn rlen(&self, py: Python<'_>) -> i64 {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => record_stop(rec) - record_start(rec),
            RecordStorage::RawBcf(raw) => raw.rlen(),
            RecordStorage::RawVcf(raw) => raw.rlen(),
        }
    }

    #[getter]
    fn rid(&self, py: Python<'_>) -> i64 {
        let guard = lock_py(&self.inner, py);
        let h = lock_py(&guard.header, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => h
                .contigs()
                .get_index_of(rec.reference_sequence_name())
                .map(|i| i as i64)
                .unwrap_or(-1),
            RecordStorage::RawBcf(raw) => {
                let raw_rid = raw.rid_raw();
                let chrom = raw.chrom();
                if raw.cache.contigs_identity
                    && raw_rid >= 0
                    && h.contigs()
                        .get_index(raw_rid as usize)
                        .is_some_and(|(k, _)| k == chrom)
                {
                    return i64::from(raw_rid);
                }
                h.contigs()
                    .get_index_of(chrom)
                    .map(|i| i as i64)
                    .unwrap_or(-1)
            }
            RecordStorage::RawVcf(raw) => {
                let chrom_b = raw.chrom_bytes();
                let chrom = if raw.is_clean_utf8 {
                    std::borrow::Cow::Borrowed(std::str::from_utf8(chrom_b).expect("utf8"))
                } else {
                    decode_vcf_bytes_lossless(chrom_b)
                };
                h.contigs()
                    .get_index_of(chrom.as_ref())
                    .map(|i| i as i64)
                    .unwrap_or(-1)
            }
        }
    }

    #[getter]
    fn id(&self, py: Python<'_>) -> PyResult<Option<Py<PyString>>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let ids = rec.ids().as_ref();
                if ids.is_empty() {
                    Ok(None)
                } else {
                    let parts: Vec<&str> = ids.iter().map(String::as_str).collect();
                    let joined = parts.join(";");
                    let s = unescape_vcf_string(py, &joined)?;
                    Ok(Some(PyString::new(py, &s).unbind()))
                }
            }
            RecordStorage::RawBcf(raw) => {
                let idb = raw.id_bytes();
                if idb.is_empty() {
                    return Ok(None);
                }
                if memchr::memchr(b';', idb).is_none() {
                    return Ok(Some(raw_bytes_to_pystr(py, idb)?.unbind()));
                }
                let mut seen: Vec<&[u8]> = Vec::new();
                for part in idb.split(|&b| b == b';') {
                    if !part.is_empty() && !seen.contains(&part) {
                        seen.push(part);
                    }
                }
                if seen.is_empty() {
                    return Ok(None);
                }
                let mut joined = Vec::with_capacity(idb.len());
                for (i, p) in seen.iter().enumerate() {
                    if i > 0 {
                        joined.push(b';');
                    }
                    joined.extend_from_slice(p);
                }
                Ok(Some(raw_bytes_to_pystr(py, &joined)?.unbind()))
            }
            RecordStorage::RawVcf(raw) => {
                let idb = raw.id_bytes().trim_ascii();
                if idb.is_empty() || idb == b"." {
                    return Ok(None);
                }
                if memchr::memchr(b';', idb).is_none() {
                    return Ok(Some(raw_bytes_to_pystr(py, idb)?.unbind()));
                }
                let mut seen: Vec<&[u8]> = Vec::new();
                for part in idb.split(|&b| b == b';') {
                    if !part.is_empty() && !seen.contains(&part) {
                        seen.push(part);
                    }
                }
                if seen.is_empty() {
                    return Ok(None);
                }
                let mut joined = Vec::with_capacity(idb.len());
                for (i, p) in seen.iter().enumerate() {
                    if i > 0 {
                        joined.push(b';');
                    }
                    joined.extend_from_slice(p);
                }
                Ok(Some(raw_bytes_to_pystr(py, &joined)?.unbind()))
            }
        }
    }

    #[setter]
    fn set_id(&self, py: Python<'_>, id: Option<&str>) -> PyResult<()> {
        let escaped = id.map(escape_py_vcf_string);
        let mut guard = lock_py(&self.inner, py);
        set_record_id(guard.materialize()?, escaped.as_deref());
        Ok(())
    }

    #[getter]
    fn r#ref(&self, py: Python<'_>) -> PyResult<Py<PyString>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let s = unescape_vcf_string(py, rec.reference_bases())?;
                Ok(PyString::new(py, &s).unbind())
            }
            RecordStorage::RawBcf(raw) => Ok(raw_bytes_to_pystr(py, raw.ref_bytes())?.unbind()),
            RecordStorage::RawVcf(raw) => Ok(raw_bytes_to_pystr(py, raw.ref_bytes())?.unbind()),
        }
    }

    #[setter]
    fn set_ref(&self, py: Python<'_>, ref_bases: &str) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        *guard.materialize()?.reference_bases_mut() = escape_py_vcf_string(ref_bases);
        Ok(())
    }

    #[getter]
    fn alts(&self, py: Python<'_>) -> PyResult<Option<Py<PyTuple>>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let alts: Vec<&str> = rec
                    .alternate_bases()
                    .as_ref()
                    .iter()
                    .filter_map(|a| a.as_deref())
                    .collect();
                if alts.is_empty() {
                    Ok(None)
                } else {
                    let decoded: Vec<String> = alts
                        .iter()
                        .map(|s| Ok(unescape_vcf_string(py, s)?.into_owned()))
                        .collect::<PyResult<_>>()?;
                    Ok(Some(PyTuple::new(py, decoded)?.unbind()))
                }
            }
            RecordStorage::RawBcf(raw) => {
                let slices = raw.alt_slices();
                if slices.is_empty() {
                    return Ok(None);
                }
                if slices.len() == 1 {
                    let a = slices[0];
                    if a.is_empty() || a == b"." {
                        return Ok(None);
                    }
                    return Ok(Some(
                        PyTuple::new(py, [raw_bytes_to_pystr(py, a)?])?.unbind(),
                    ));
                }
                let mut out: Vec<Bound<'_, PyString>> = Vec::with_capacity(slices.len());
                for a in slices {
                    if !a.is_empty() && a != b"." {
                        out.push(raw_bytes_to_pystr(py, a)?);
                    }
                }
                if out.is_empty() {
                    Ok(None)
                } else {
                    Ok(Some(PyTuple::new(py, out)?.unbind()))
                }
            }
            RecordStorage::RawVcf(raw) => {
                let alt = raw.alt_bytes();
                if alt.is_empty() || alt == b"." {
                    return Ok(None);
                }
                if memchr::memchr(b',', alt).is_none() {
                    return Ok(Some(
                        PyTuple::new(py, [raw_bytes_to_pystr(py, alt)?])?.unbind(),
                    ));
                }
                let mut out: Vec<Bound<'_, PyString>> = Vec::with_capacity(2);
                for a in alt.split(|&b| b == b',') {
                    if !a.is_empty() && a != b"." {
                        out.push(raw_bytes_to_pystr(py, a)?);
                    }
                }
                if out.is_empty() {
                    Ok(None)
                } else {
                    Ok(Some(PyTuple::new(py, out)?.unbind()))
                }
            }
        }
    }

    #[setter]
    fn set_alts(&self, py: Python<'_>, alts: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        let list: Option<Vec<String>> = match alts {
            None => None,
            Some(obj) if obj.is_none() => None,
            Some(obj) => {
                let mut v = Vec::new();
                for item in obj.try_iter()? {
                    let s: String = item?.extract()?;
                    v.push(escape_py_vcf_string(&s));
                }
                Some(v)
            }
        };
        let mut guard = lock_py(&self.inner, py);
        set_record_alts(guard.materialize()?, list.as_deref());
        Ok(())
    }

    #[getter]
    fn alleles(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => {
                let mut all = Vec::with_capacity(1 + rec.alternate_bases().as_ref().len());
                all.push(rec.reference_bases());
                for a in rec.alternate_bases().as_ref().iter() {
                    if let Some(s) = a.as_deref() {
                        all.push(s);
                    }
                }
                let decoded: Vec<String> = all
                    .iter()
                    .map(|s| Ok(unescape_vcf_string(py, s)?.into_owned()))
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, decoded)?.unbind())
            }
            RecordStorage::RawBcf(raw) => {
                let ref_s = raw_bytes_to_pystr(py, raw.ref_bytes())?;
                let slices = raw.alt_slices();
                if slices.len() == 1 && !slices[0].is_empty() && slices[0] != b"." {
                    return Ok(
                        PyTuple::new(py, [ref_s, raw_bytes_to_pystr(py, slices[0])?])?.unbind(),
                    );
                }
                let mut out: Vec<Bound<'_, PyString>> = Vec::with_capacity(1 + slices.len());
                out.push(ref_s);
                for a in slices {
                    if !a.is_empty() && a != b"." {
                        out.push(raw_bytes_to_pystr(py, a)?);
                    }
                }
                Ok(PyTuple::new(py, out)?.unbind())
            }
            RecordStorage::RawVcf(raw) => {
                let ref_s = raw_bytes_to_pystr(py, raw.ref_bytes())?;
                let alt = raw.alt_bytes();
                if alt.is_empty() || alt == b"." {
                    return Ok(PyTuple::new(py, [ref_s])?.unbind());
                }
                if memchr::memchr(b',', alt).is_none() {
                    return Ok(PyTuple::new(py, [ref_s, raw_bytes_to_pystr(py, alt)?])?.unbind());
                }
                let mut out: Vec<Bound<'_, PyString>> = Vec::with_capacity(3);
                out.push(ref_s);
                for a in alt.split(|&b| b == b',') {
                    if !a.is_empty() && a != b"." {
                        out.push(raw_bytes_to_pystr(py, a)?);
                    }
                }
                Ok(PyTuple::new(py, out)?.unbind())
            }
        }
    }

    #[setter]
    fn set_alleles(&self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut list: Vec<String> = Vec::new();
        for item in value.try_iter()? {
            let s: String = item?.extract()?;
            list.push(escape_py_vcf_string(&s));
        }
        if list.len() < 2 {
            return Err(PyValueError::new_err("Must set at least 2 alleles"));
        }
        let mut guard = lock_py(&self.inner, py);
        let rec = guard.materialize()?;
        *rec.reference_bases_mut() = list[0].clone();
        set_record_alts(rec, Some(&list[1..]));
        Ok(())
    }

    #[getter]
    fn alleles_variant_types(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let guard = lock_py(&self.inner, py);
        let vtypes = match &guard.storage {
            RecordStorage::Decoded(rec) => record_alleles_variant_types(rec),
            RecordStorage::RawBcf(raw) => raw.alleles_variant_types(),
            RecordStorage::RawVcf(raw) => raw.alleles_variant_types(),
        };
        Ok(PyTuple::new(py, vtypes)?.unbind())
    }

    fn translate(&self, py: Python<'_>, dst_header: Option<&PyVariantHeader>) -> PyResult<()> {
        let Some(dst) = dst_header else {
            return Err(PyValueError::new_err("dst_header must not be None"));
        };
        let mut guard = lock_py(&self.inner, py);
        if Arc::ptr_eq(&guard.header, &dst.inner) {
            return Ok(());
        }
        let src_samples = lock_py(&guard.header, py).sample_names().len();
        let dst_samples = lock_py(&dst.inner, py).sample_names().len();
        if src_samples != dst_samples {
            return Err(PyValueError::new_err(format!(
                "Cannot translate record.  Number of samples does not match header ({src_samples} vs {dst_samples})"
            )));
        }
        let _ = guard.materialize()?;
        guard.header = Arc::clone(&dst.inner);
        Ok(())
    }

    #[getter]
    fn qual(&self, py: Python<'_>) -> Option<f64> {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => rec.quality_score().map(f64::from),
            RecordStorage::RawBcf(raw) => raw.qual().map(f64::from),
            RecordStorage::RawVcf(raw) => raw.qual().map(f64::from),
        }
    }

    #[setter]
    fn set_qual(&self, py: Python<'_>, qual: Option<f64>) -> PyResult<()> {
        let mut guard = lock_py(&self.inner, py);
        *guard.materialize()?.quality_score_mut() = qual.map(|q| q as f32);
        Ok(())
    }

    #[getter]
    fn filter(&self) -> PyVariantRecordFilter {
        PyVariantRecordFilter {
            inner: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn info(&self) -> PyVariantRecordInfo {
        PyVariantRecordInfo {
            inner: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn format(&self) -> PyVariantRecordFormat {
        PyVariantRecordFormat {
            inner: Arc::clone(&self.inner),
        }
    }

    #[getter]
    fn samples(&self) -> PyVariantRecordSamples {
        PyVariantRecordSamples {
            inner: Arc::clone(&self.inner),
        }
    }

    fn copy(&self, py: Python<'_>) -> Self {
        let guard = lock_py(&self.inner, py);
        let storage = match &guard.storage {
            RecordStorage::Decoded(rec) => RecordStorage::Decoded(rec.clone()),
            RecordStorage::RawBcf(raw) => RecordStorage::RawBcf(raw.clone()),
            RecordStorage::RawVcf(raw) => RecordStorage::RawVcf(raw.clone()),
        };
        Self {
            inner: Arc::new(Mutex::new(RecordInner {
                header: Arc::clone(&guard.header),
                storage,
            })),
        }
    }

    fn __copy__(&self, py: Python<'_>) -> Self {
        self.copy(py)
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let mut guard = lock_py(&self.inner, py);
        let header_arc = Arc::clone(&guard.header);
        let rec = guard.materialize()?;
        let h = lock_py(&header_arc, py);
        let text = format_record(&h, rec).map_err(io_err)?;
        Ok(unescape_vcf_string(py, &text)?.into_owned())
    }

    fn __repr__(&self, py: Python<'_>) -> String {
        let guard = lock_py(&self.inner, py);
        match &guard.storage {
            RecordStorage::Decoded(rec) => format!(
                "VariantRecord(chrom={:?}, pos={}, ref={:?})",
                rec.reference_sequence_name(),
                record_pos(rec),
                rec.reference_bases()
            ),
            RecordStorage::RawBcf(raw) => format!(
                "VariantRecord(chrom={:?}, pos={}, ref={:?})",
                raw.chrom(),
                raw.pos(),
                String::from_utf8_lossy(raw.ref_bytes())
            ),
            RecordStorage::RawVcf(raw) => format!(
                "VariantRecord(chrom={:?}, pos={}, ref={:?})",
                String::from_utf8_lossy(raw.chrom_bytes()),
                raw.pos(),
                String::from_utf8_lossy(raw.ref_bytes())
            ),
        }
    }

    fn __getstate__(&self, py: Python<'_>) -> PyResult<(String, String)> {
        self.snapshot_pickle_pair(py)
    }

    fn __setstate__(&self, py: Python<'_>, state: (String, String)) -> PyResult<()> {
        let header = parse_header_str(&state.0).map_err(io_err)?;
        let rec = pysamx_core::vcf::parse_record_line(&header, &state.1).map_err(io_err)?;
        let mut guard = lock_py(&self.inner, py);
        guard.header = Arc::new(Mutex::new(header));
        guard.storage = RecordStorage::Decoded(Box::new(rec));
        Ok(())
    }

    fn __reduce__(slf: PyRef<'_, Self>) -> PyResult<(Py<PyAny>, (String, String))> {
        let py = slf.py();
        let pair = slf.snapshot_pickle_pair(py)?;
        let fn_obj = py
            .import("pysamx._pysamx")?
            .getattr("_unpickle_variant_record")?
            .unbind();
        Ok((fn_obj, pair))
    }
}

// ---------------------------------------------------------------------------
// VariantFile & iterator
// ---------------------------------------------------------------------------

#[allow(clippy::large_enum_variant)]
enum IoHandle {
    Reader {
        reader: VariantReader,
        header_cache: BcfHeaderCache,
        field_cache: RawFieldCache,
        data_start: u64,
        index: Option<VariantIndex>,
        fetched_any: bool,
        subset_indices: Option<Arc<[usize]>>,
        empty_subset: Arc<[usize]>,
        drop_samples: bool,
    },
    Writer {
        writer: VariantWriter,
    },
}

struct VariantFileState {
    handle: IoHandle,
    header: Arc<Mutex<vcf::Header>>,
    format: VariantFormat,
    filename: Option<PathBuf>,
}

#[pyclass(name = "VariantFileIterator", module = "pysamx")]
pub struct PyVariantFileIterator {
    owner: Option<Py<PyVariantFile>>,
    query: Mutex<Option<IndexedVariantQuery>>,
    indexed: bool,
    header: Arc<Mutex<vcf::Header>>,
    subset: Option<Arc<[usize]>>,
}

#[pymethods]
impl PyVariantFileIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }
    fn __next__(&self, py: Python<'_>) -> PyResult<Option<PyVariantRecord>> {
        let Some(owner) = &self.owner else {
            return Ok(None);
        };
        let file = owner.bind(py).borrow();
        if file.closed() {
            return Err(closed_err());
        }
        if !self.indexed {
            return file.__next__(py);
        }
        let mut query = lock_py(&self.query, py);
        let Some(query) = query.as_mut() else {
            return Ok(None);
        };
        let subset = self.subset.clone();
        let raw_opt = if file.is_regular_file {
            query.next_raw(subset).transpose().map_err(variant_io_err)?
        } else {
            py.detach(|| query.next_raw(subset).transpose())
                .map_err(variant_io_err)?
        };
        let Some(raw) = raw_opt else {
            return Ok(None);
        };
        register_raw_record_fields(py, &self.header, &raw, None);
        Ok(Some(PyVariantRecord::from_raw(
            Arc::clone(&self.header),
            raw,
        )))
    }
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

#[pyclass(name = "VariantIndex", module = "pysamx")]
pub struct PyVariantIndex {
    refs: Vec<String>,
}

#[pymethods]
impl PyVariantIndex {
    fn __len__(&self) -> usize {
        self.refs.len()
    }

    fn __bool__(&self) -> bool {
        !self.refs.is_empty()
    }

    fn __contains__(&self, key: &Bound<'_, PyAny>) -> bool {
        if let Ok(name) = key.extract::<String>() {
            self.refs.iter().any(|r| r == &name)
        } else {
            false
        }
    }

    fn __getitem__(&self, py: Python<'_>, key: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        if let Ok(idx) = key.extract::<isize>() {
            let len = self.refs.len() as isize;
            let norm = if idx < 0 { idx + len } else { idx };
            if norm >= 0 && norm < len {
                return Ok(PyString::new(py, &self.refs[norm as usize])
                    .into_any()
                    .unbind());
            }
            return Err(PyIndexError::new_err("index out of range"));
        }
        let name: String = key.extract()?;
        if let Some(pos) = self.refs.iter().position(|r| r == &name) {
            return Ok(pos.into_pyobject(py)?.into_any().unbind());
        }
        Err(PyKeyError::new_err(format!(
            "contig {name:?} not found in index"
        )))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let list = PyList::new(py, &slf.refs)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        if let Some(pos) = self.refs.iter().position(|r| r == key) {
            Ok(pos.into_pyobject(py)?.into_any().unbind())
        } else {
            Ok(default.unwrap_or_else(|| py.None()))
        }
    }

    fn keys(&self) -> Vec<String> {
        self.refs.clone()
    }

    fn values(&self) -> Vec<usize> {
        (0..self.refs.len()).collect()
    }

    fn items(&self) -> Vec<(String, usize)> {
        self.refs
            .iter()
            .enumerate()
            .map(|(i, r)| (r.clone(), i))
            .collect()
    }

    #[pyo3(signature = (*_args, **_kwargs))]
    fn update(
        &self,
        _args: &Bound<'_, PyTuple>,
        _kwargs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<()> {
        Err(PyTypeError::new_err(
            "'VariantIndex' object does not support item assignment",
        ))
    }

    #[pyo3(signature = (*_args, **_kwargs))]
    fn pop(&self, _args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<()> {
        Err(PyTypeError::new_err(
            "'VariantIndex' object does not support item deletion",
        ))
    }
}

#[pyclass(subclass, name = "VariantFile", module = "pysamx", extends = PyHTSFile)]
pub struct PyVariantFile {
    closed: AtomicBool,
    py_file: Option<Py<PyStreamOwner>>,
    state: Arc<Mutex<Option<VariantFileState>>>,
    lock_owner_tid: Arc<AtomicU64>,
    header: Arc<Mutex<vcf::Header>>,
    cached_index: Option<Vec<String>>,
    cached_index_path: Option<PathBuf>,
    writer_id: u64,
    mode: String,
    threads: usize,
    ignore_truncation: bool,
    dropped_samples: AtomicBool,
    /// Saved read metadata for properties after close? Wait: `closed`/`is_open` work without state.
    last_filename: Option<PathBuf>,
    last_format: VariantFormat,
    is_stream: bool,
    is_regular_file: bool,
    is_write: bool,
}

fn finish_variant_state(
    state: &Mutex<Option<VariantFileState>>,
    owner: &AtomicU64,
) -> PyResult<()> {
    let mut guard = lock_no_reenter_detached(state, owner, "VariantFile")?;
    if let Some(st) = guard.take()
        && let IoHandle::Writer { mut writer } = st.handle
    {
        writer.set_deferred_header(&lock_unpoison(&st.header));
        writer.finish().map_err(variant_io_err)?;
    }
    Ok(())
}

impl PyVariantFile {
    fn lock_state(&self) -> PyResult<crate::shared::TrackedGuard<'_, Option<VariantFileState>>> {
        Python::attach(|py| lock_no_reenter(&self.state, &self.lock_owner_tid, py, "VariantFile"))
    }

    #[inline]
    fn lock_state_py<'a>(
        &'a self,
        py: Python<'_>,
    ) -> PyResult<crate::shared::TrackedGuard<'a, Option<VariantFileState>>> {
        lock_no_reenter(&self.state, &self.lock_owner_tid, py, "VariantFile")
    }

    fn subset_samples_internal(&self, names: &[String]) -> PyResult<()> {
        let mut guard = self.lock_state()?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        match &mut st.handle {
            IoHandle::Reader {
                fetched_any,
                subset_indices,
                ..
            } => {
                if *fetched_any {
                    return Err(PyValueError::new_err(
                        "cannot subset samples after fetching records",
                    ));
                }
                let mut h = lock_unpoison(&st.header);
                let (new_h, keep) = subset_header(&h, names).map_err(io_err)?;
                *h = new_h;
                *subset_indices = Some(keep.into());
                Ok(())
            }
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "cannot subset samples on a VariantFile opened for writing",
            )),
        }
    }

    fn register_writer(&mut self, py: Python<'_>) {
        if !self.is_write {
            return;
        }
        if let Some(owner) = &self.py_file {
            let state = Arc::downgrade(&self.state);
            let tid = Arc::clone(&self.lock_owner_tid);
            owner.borrow(py).set_on_clear(Box::new(move |py| {
                if let Some(state) = state.upgrade() {
                    let _ = py.detach(|| finish_variant_state(&state, &tid));
                }
            }));
        }
        let state = Arc::downgrade(&self.state);
        let tid = Arc::clone(&self.lock_owner_tid);
        self.writer_id = register_open_writer(Box::new(move |py| {
            if let Some(state) = state.upgrade() {
                let _ = py.detach(|| finish_variant_state(&state, &tid));
            }
        }));
    }
}

impl Drop for PyVariantFile {
    fn drop(&mut self) {
        unregister_open_writer(self.writer_id);
        self.closed.store(true, Ordering::Release);
        let finish = || {
            let _ = finish_variant_state(&self.state, &self.lock_owner_tid);
        };
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            if Python::try_attach(|py| py.detach(finish)).is_none() {
                finish();
            }
        }));
    }
}

#[pymethods]
impl PyVariantFile {
    #[getter]
    fn mode(&self, py: Python<'_>) -> Py<PyBytes> {
        PyBytes::new(py, self.mode.as_bytes()).unbind()
    }
    #[getter]
    fn threads(&self) -> usize {
        self.threads
    }
    #[getter]
    fn is_closed(&self) -> bool {
        self.closed()
    }
    #[getter]
    fn is_reading(&self) -> bool {
        false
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
        false
    }
    #[getter]
    fn header_written(&self) -> PyResult<bool> {
        let guard = self.lock_state()?;
        Ok(
            matches!(guard.as_ref().map(|s| &s.handle), Some(IoHandle::Writer { writer }) if writer.header_written()),
        )
    }
    #[getter]
    fn drop_samples(&self) -> bool {
        self.dropped_samples.load(Ordering::Acquire)
    }
    #[setter]
    fn set_drop_samples(&self, value: bool) -> PyResult<()> {
        let mut guard = self.lock_state()?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        if let IoHandle::Reader { drop_samples, .. } = &mut st.handle {
            *drop_samples = value;
        }
        self.dropped_samples.store(value, Ordering::Release);
        Ok(())
    }

    #[pyo3(signature = (ignore_truncation=None))]
    fn check_truncation(&self, ignore_truncation: Option<bool>) -> PyResult<()> {
        if self.closed() {
            return Err(closed_err());
        }
        if self.last_format.is_bgzf()
            && !ignore_truncation.unwrap_or(self.ignore_truncation)
            && let Some(path) = &self.last_filename
            && !self.is_stream
            && !self.is_remote()
            && !self.is_write
        {
            let mut file = File::open(path).map_err(io_err)?;
            let size = file.metadata().map_err(io_err)?.len();
            const EOF: &[u8] = &[
                31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0,
                0, 0, 0,
            ];
            if size < EOF.len() as u64 {
                return Err(PyValueError::new_err(
                    "no BGZF EOF marker; file may be truncated",
                ));
            }
            file.seek(SeekFrom::End(-(EOF.len() as i64)))
                .map_err(io_err)?;
            let mut tail = [0; 28];
            std::io::Read::read_exact(&mut file, &mut tail).map_err(io_err)?;
            if tail != EOF {
                return Err(PyValueError::new_err(
                    "no BGZF EOF marker; file may be truncated",
                ));
            }
        }
        Ok(())
    }

    fn get_tid(&self, reference: &str) -> PyResult<i64> {
        if self.closed() {
            return Err(closed_err());
        }
        Ok(lock_unpoison(&self.header)
            .contigs()
            .get_index_of(reference)
            .map(|n| n as i64)
            .unwrap_or(-1))
    }
    fn get_reference_name(&self, tid: i64) -> PyResult<String> {
        if self.closed() {
            return Err(closed_err());
        }
        let h = lock_unpoison(&self.header);
        usize::try_from(tid)
            .ok()
            .and_then(|i| h.contigs().get_index(i))
            .map(|(n, _)| n.clone())
            .ok_or_else(|| PyValueError::new_err("Invalid reference id"))
    }
    fn is_valid_tid(&self, tid: i64) -> bool {
        tid >= 0 && (tid as usize) < lock_unpoison(&self.header).contigs().len()
    }
    fn is_valid_reference_name(&self, contig: &str) -> bool {
        lock_unpoison(&self.header).contigs().contains_key(contig)
    }

    fn copy(&self, py: Python<'_>) -> PyResult<Py<Self>> {
        if self.closed() {
            return Err(closed_err());
        }
        let path = self
            .last_filename
            .as_ref()
            .ok_or_else(|| PyValueError::new_err("cannot reopen a file-like VariantFile"))?;
        if self.is_write {
            return Err(PyValueError::new_err("cannot copy a writer"));
        }
        let filename = path_to_pybytes(py, path);
        let index = self
            .cached_index_path
            .as_ref()
            .map(|p| path_to_pybytes(py, p));
        let copied = Py::new(
            py,
            Self::new(
                filename.bind(py).as_any(),
                &self.mode,
                index.as_ref().map(|p| p.bind(py).as_any()),
                None,
                self.drop_samples(),
                true,
                self.ignore_truncation,
                self.threads,
            )?,
        )?;
        if !self.drop_samples() {
            let names: Vec<String> = lock_unpoison(&self.header)
                .sample_names()
                .iter()
                .cloned()
                .collect();
            copied.bind(py).borrow().subset_samples_internal(&names)?;
        }
        Ok(copied)
    }

    #[pyo3(signature = (contig=None, start=None, stop=None, region=None, tid=None, reference=None, end=None))]
    #[allow(clippy::too_many_arguments)]
    fn parse_region(
        &self,
        contig: Option<&str>,
        start: Option<i64>,
        stop: Option<i64>,
        region: Option<&str>,
        tid: Option<i64>,
        reference: Option<&str>,
        end: Option<i64>,
    ) -> PyResult<(i32, i64, i64, i64)> {
        if self.closed() {
            return Err(closed_err());
        }
        if contig.is_some() && reference.is_some() {
            return Err(PyValueError::new_err(
                "contig and reference should not both be specified",
            ));
        }
        if stop.is_some() && end.is_some() {
            return Err(PyValueError::new_err(
                "stop and end should not both be specified",
            ));
        }
        let (name, start, stop) = if let Some(region) = region.filter(|r| !r.is_empty()) {
            if self.is_valid_reference_name(region) || matches!(region, "*" | ".") {
                (Some(region.to_owned()), start, stop.or(end))
            } else {
                let (c, s, e) = parse_region_str(region).map_err(io_err)?;
                (Some(c), s, e)
            }
        } else {
            (contig.or(reference).map(str::to_owned), start, stop.or(end))
        };
        let id = if let Some(tid) = tid {
            if !self.is_valid_tid(tid) {
                return Err(PyIndexError::new_err("invalid tid"));
            }
            tid
        } else if let Some(name) = name {
            match name.as_str() {
                "*" => -2,
                "." => -3,
                _ => {
                    let id = self.get_tid(&name)?;
                    if id < 0 {
                        return Err(PyValueError::new_err(format!("invalid contig `{name}`")));
                    }
                    id
                }
            }
        } else {
            return Ok((0, 0, 0, i64::from(i32::MAX)));
        };
        let start = start.unwrap_or(0);
        let stop = stop.unwrap_or(i64::from(i32::MAX));
        if !(0..i64::from(i32::MAX)).contains(&start) {
            return Err(PyValueError::new_err(format!(
                "start out of range ({start})"
            )));
        }
        if !(0..=i64::from(i32::MAX)).contains(&stop) {
            return Err(PyValueError::new_err(format!("stop out of range ({stop})")));
        }
        if stop < start {
            return Err(PyValueError::new_err("invalid coordinates"));
        }
        Ok((1, id, start, stop))
    }

    #[new]
    #[pyo3(signature = (
        filename,
        mode="r",
        index_filename=None,
        header=None,
        drop_samples=false,
        duplicate_filehandle=true,
        ignore_truncation=false,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        filename: &Bound<'_, PyAny>,
        mode: &str,
        index_filename: Option<&Bound<'_, PyAny>>,
        header: Option<&PyVariantHeader>,
        drop_samples: bool,
        duplicate_filehandle: bool,
        ignore_truncation: bool,
        threads: usize,
    ) -> PyResult<PyClassInitializer<Self>> {
        let _ = duplicate_filehandle;
        if threads > 1 && ignore_truncation {
            return Err(PyValueError::new_err(
                "cannot use multiple threads with ignore_truncation",
            ));
        }
        let parsed = parse_mode(mode).map_err(io_err)?;

        let is_file_like = !filename.is_instance_of::<PyString>()
            && !filename.is_instance_of::<PyBytes>()
            && !filename.hasattr("__fspath__")?
            && (filename.hasattr("read")? || filename.hasattr("write")?);

        let py = filename.py();
        let py_file = if is_file_like {
            Some(Py::new(
                py,
                PyStreamOwner::new(Arc::new(filename.clone().unbind())),
            )?)
        } else {
            None
        };
        let weak_stream = py_file
            .as_ref()
            .and_then(|owner| owner.borrow(py).downgrade());

        if parsed.is_write {
            let fmt = parsed.format.unwrap_or(VariantFormat::Vcf);
            let hdr_raw = match header {
                Some(h) => h.clone_header(),
                None => default_header(),
            };
            let (sink, path_opt): (Box<dyn Write + Send>, Option<PathBuf>) = if is_file_like {
                let obj = weak_stream.clone().unwrap();
                (Box::new(PyFileWriter { obj }), None)
            } else {
                let p = extract_path(filename)?;
                let sink: Box<dyn Write + Send> = if p.as_os_str() == "-" {
                    Box::new(std::io::stdout())
                } else {
                    Box::new(File::create(&p).map_err(io_err)?)
                };
                (sink, Some(p))
            };
            let is_dash = path_opt.as_deref().and_then(|p| p.to_str()) == Some("-");
            let (writer, synced_hdr) =
                io_detached(|| VariantWriter::open(sink, fmt, parsed.compression_level, &hdr_raw))?;
            let header_arc = Arc::new(Mutex::new(synced_hdr));
            let mut result = Self {
                closed: AtomicBool::new(false),
                py_file,
                last_filename: path_opt.clone(),
                last_format: fmt,
                is_stream: is_file_like || is_dash,
                is_regular_file: false,
                is_write: true,
                lock_owner_tid: Arc::new(AtomicU64::new(0)),
                header: Arc::clone(&header_arc),
                cached_index: None,
                cached_index_path: None,
                writer_id: 0,
                mode: mode.into(),
                threads,
                ignore_truncation,
                dropped_samples: AtomicBool::new(drop_samples),
                state: Arc::new(Mutex::new(Some(VariantFileState {
                    handle: IoHandle::Writer { writer },
                    header: header_arc,
                    format: fmt,
                    filename: path_opt,
                }))),
            };
            result.register_writer(py);
            return Ok(PyClassInitializer::from(PyHTSFile::base()).add_subclass(result));
        }

        // Read mode
        let mut is_regular_file = false;
        let (input, path_opt): (SeekableInput, Option<PathBuf>) = if is_file_like {
            let obj = weak_stream.clone().unwrap();
            (
                SeekableInput::Custom(Box::new(PyFileReader {
                    obj,
                    pending: Vec::new(),
                    offset: 0,
                })),
                None,
            )
        } else {
            let p = extract_path(filename)?;
            let input = if p.as_os_str() == "-" {
                SeekableInput::Stream(samx_core::io::open_stream("/dev/stdin").map_err(io_err)?)
            } else if p.to_str().is_some_and(samx_core::remote::is_url) {
                SeekableInput::Stream(io_detached(|| samx_core::io::open_stream(&p))?)
            } else {
                let f = File::open(&p).map_err(io_err)?;
                is_regular_file = f.metadata().map(|m| m.is_file()).unwrap_or(false);
                SeekableInput::File(f)
            };
            (input, Some(p))
        };
        let is_dash = path_opt.as_deref().and_then(|p| p.to_str()) == Some("-");

        let (reader, mut hdr, fmt, data_start) =
            io_detached(|| VariantReader::open(input, parsed.format))?;
        let mut raw_header = hdr.clone();
        strip_header_internal_caches(&mut raw_header);
        let header_cache = BcfHeaderCache::new(Arc::new(raw_header));

        let explicit_idx = match index_filename {
            Some(obj) if !obj.is_none() => Some(extract_path(obj)?),
            _ => None,
        };
        let (discovered_idx, loaded_index) = if let Some(ip) = explicit_idx {
            let idx = VariantIndex::load(&ip).map_err(io_err)?;
            (Some(ip), Some(idx))
        } else if let Some(ip) = path_opt.as_deref().and_then(VariantIndex::discover) {
            match VariantIndex::load(&ip) {
                Ok(idx) => (Some(ip), Some(idx)),
                Err(_) => (None, None),
            }
        } else {
            (None, None)
        };

        // Match htslib: populate missing header contigs from an attached VCF index.
        if fmt.is_vcf()
            && let Some(ref idx) = loaded_index
        {
            let mut added = false;
            for name in idx.reference_names() {
                if !hdr.contigs().contains_key(&name) {
                    header_ensure_contig(&mut hdr, &name);
                    added = true;
                }
            }
            if added {
                let _ = sync_string_maps(&mut hdr);
            }
        }

        if drop_samples {
            hdr.sample_names_mut().clear();
        }

        let header_arc = Arc::new(Mutex::new(hdr));
        let cached_index = loaded_index.as_ref().map(|idx| {
            let names = idx.reference_names();
            if names.is_empty() {
                lock_unpoison(&header_arc)
                    .contigs()
                    .keys()
                    .cloned()
                    .collect()
            } else {
                names
            }
        });
        let empty_subset: Arc<[usize]> = Arc::from(&[][..]);
        Ok(
            PyClassInitializer::from(PyHTSFile::base()).add_subclass(Self {
                closed: AtomicBool::new(false),
                py_file,
                last_filename: path_opt.clone(),
                last_format: fmt,
                is_stream: is_file_like || is_dash,
                is_regular_file,
                is_write: false,
                lock_owner_tid: Arc::new(AtomicU64::new(0)),
                header: Arc::clone(&header_arc),
                cached_index,
                cached_index_path: discovered_idx.clone(),
                writer_id: 0,
                mode: mode.into(),
                threads,
                ignore_truncation,
                dropped_samples: AtomicBool::new(drop_samples),
                state: Arc::new(Mutex::new(Some(VariantFileState {
                    handle: IoHandle::Reader {
                        reader,
                        header_cache,
                        field_cache: RawFieldCache::default(),
                        data_start,
                        index: loaded_index,
                        fetched_any: false,
                        subset_indices: if drop_samples {
                            Some(Arc::clone(&empty_subset))
                        } else {
                            None
                        },
                        empty_subset,
                        drop_samples,
                    },
                    header: header_arc,
                    format: fmt,
                    filename: path_opt,
                }))),
            }),
        )
    }

    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(obj) = &self.py_file {
            visit.call(obj)?;
        }
        Ok(())
    }

    // Called by the Python tp_finalize hook, before GC clears wrapper attributes.
    fn _finalize(&self, py: Python<'_>) {
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| self.close(py)));
    }

    fn __clear__(&mut self, py: Python<'_>) {
        let _ = self.close(py);
        self.py_file = None;
    }

    #[getter]
    fn filename(&self, py: Python<'_>) -> Option<Py<PyBytes>> {
        self.last_filename.as_ref().map(|p| path_to_pybytes(py, p))
    }

    #[getter]
    fn header(&self) -> PyResult<PyVariantHeader> {
        if self.closed() {
            return Err(closed_err());
        }
        Ok(PyVariantHeader::from_arc(Arc::clone(&self.header)))
    }

    #[getter]
    fn is_open(&self) -> PyCallableBool {
        PyCallableBool::new(!self.closed.load(Ordering::Acquire))
    }

    #[getter]
    fn closed(&self) -> bool {
        self.closed.load(Ordering::Acquire)
    }

    #[getter]
    fn is_vcf(&self) -> bool {
        self.last_format.is_vcf()
    }

    #[getter]
    fn is_bcf(&self) -> bool {
        self.last_format.is_bcf()
    }

    #[getter]
    fn compression(&self) -> &'static str {
        self.last_format.compression_name()
    }

    #[getter]
    fn format(&self) -> &'static str {
        self.last_format.format_name()
    }

    #[getter]
    fn category(&self) -> &'static str {
        "VARIANTS"
    }

    fn subset_samples(&self, include_samples: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut names = Vec::new();
        for item in include_samples.try_iter()? {
            names.push(escape_py_vcf_string(&item?.extract::<String>()?));
        }
        self.subset_samples_internal(&names)
    }

    #[pyo3(signature = (contig=None, start=0, stop=None, alleles=None, id=None, qual=None, filter=None, info=None, samples=None))]
    #[allow(clippy::too_many_arguments)]
    fn new_record(
        &self,
        contig: Option<&str>,
        start: i64,
        stop: Option<i64>,
        alleles: Option<&Bound<'_, PyAny>>,
        id: Option<&str>,
        qual: Option<f64>,
        filter: Option<&Bound<'_, PyAny>>,
        info: Option<&Bound<'_, PyDict>>,
        samples: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyVariantRecord> {
        let guard = self.lock_state()?;
        let st = guard.as_ref().ok_or_else(closed_err)?;
        let header = Arc::clone(&st.header);
        drop(guard);
        build_new_record(
            header, contig, start, stop, alleles, id, qual, filter, info, samples,
        )
    }

    #[pyo3(signature = (contig=None, start=None, stop=None, region=None, reopen=false, end=None, reference=None))]
    #[allow(clippy::too_many_arguments)]
    fn fetch(
        slf: PyRef<'_, Self>,
        contig: Option<&str>,
        start: Option<i64>,
        stop: Option<i64>,
        region: Option<&str>,
        reopen: bool,
        end: Option<i64>,
        reference: Option<&str>,
    ) -> PyResult<PyVariantFileIterator> {
        let _ = reopen;
        let mut guard = slf.lock_state()?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        let header = Arc::clone(&st.header);
        let (contig, start, stop) = if let Some(region) = region {
            if lock_unpoison(&header).contigs().contains_key(region) {
                (Some(region.to_owned()), None, None)
            } else {
                let (c, s, e) = parse_region_str(region).map_err(io_err)?;
                (Some(c), s, e)
            }
        } else {
            (contig.or(reference).map(str::to_owned), start, stop.or(end))
        };
        if start.is_some_and(|s| s < 0) {
            return Err(PyValueError::new_err("start out of range"));
        }
        if stop.is_some_and(|e| e < start.unwrap_or(0)) {
            return Err(PyValueError::new_err("stop out of range"));
        }
        let IoHandle::Reader {
            reader,
            header_cache,
            data_start,
            index,
            fetched_any,
            subset_indices,
            empty_subset,
            drop_samples,
            ..
        } = &mut st.handle
        else {
            return Err(PyValueError::new_err(
                "fetch() called on VariantFile opened for writing",
            ));
        };
        let query = if let Some(contig) = contig {
            if !lock_unpoison(&header).contigs().contains_key(&contig) {
                return Err(PyValueError::new_err(format!("invalid contig `{contig}`")));
            }
            let index = index.as_ref().ok_or_else(|| {
                PyValueError::new_err("fetch called on variantfile without index")
            })?;
            let path = st
                .filename
                .as_deref()
                .ok_or_else(|| PyValueError::new_err("indexed fetch requires a path"))?;
            Some(io_detached(|| {
                query_indexed_file(path, st.format, header_cache, index, &contig, start, stop)
            })?)
        } else {
            io_detached(|| reader.seek(*data_start))?;
            None
        };
        *fetched_any = true;
        let subset = if *drop_samples {
            Some(Arc::clone(empty_subset))
        } else {
            subset_indices.clone()
        };
        let indexed = query.is_some();
        drop(guard);
        Ok(PyVariantFileIterator {
            owner: Some(slf.into()),
            query: Mutex::new(query),
            indexed,
            header,
            subset,
        })
    }

    fn write(&self, py: Python<'_>, record: &PyVariantRecord) -> PyResult<()> {
        let mut guard = self.lock_state_py(py)?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        let IoHandle::Writer { writer } = &mut st.handle else {
            return Err(PyValueError::new_err(
                "write() called on VariantFile opened for reading",
            ));
        };
        let rec = lock_py(&record.inner, py).materialize()?.clone();
        let hdr = lock_py(&st.header, py).clone();
        if rec.samples().values().count() != hdr.sample_names().len() {
            return Err(PyValueError::new_err(
                "Invalid VariantRecord. Number of samples does not match header",
            ));
        }
        io_detached(|| writer.write_record(&hdr, &rec))
    }

    fn tell(&self) -> PyResult<u64> {
        let mut guard = self.lock_state()?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        match &mut st.handle {
            IoHandle::Reader { reader, .. } => io_detached(|| reader.tell()),
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "tell() is not supported in write mode",
            )),
        }
    }

    #[pyo3(signature = (offset, whence=0))]
    fn seek(&self, offset: u64, whence: i32) -> PyResult<u64> {
        let mut guard = self.lock_state()?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        match &mut st.handle {
            IoHandle::Reader { reader, .. } => match whence {
                0 => io_detached(|| reader.seek(offset)),
                1 if offset == 0 => io_detached(|| reader.tell()),
                _ => Err(PyValueError::new_err("unsupported seek whence")),
            },
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "seek() is not supported in write mode",
            )),
        }
    }

    fn reset(&self) -> PyResult<u64> {
        let mut guard = self.lock_state()?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        match &mut st.handle {
            IoHandle::Reader {
                reader, data_start, ..
            } => io_detached(|| reader.seek(*data_start)),
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "reset() is not supported in write mode",
            )),
        }
    }

    fn flush(&self) -> PyResult<()> {
        let mut guard = self.lock_state()?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        if let IoHandle::Writer { writer } = &mut st.handle {
            io_detached(|| writer.flush())?;
        }
        Ok(())
    }

    fn close(&self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| finish_variant_state(&self.state, &self.lock_owner_tid))?;
        self.closed.store(true, Ordering::Release);
        unregister_open_writer(self.writer_id);
        if let Some(owner) = &self.py_file {
            owner.borrow(py).clear_on_clear();
        }
        Ok(())
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        if slf.closed.load(Ordering::Acquire) {
            return Err(closed_err());
        }
        Ok(slf)
    }

    #[pyo3(signature = (_exc_type=None, _exc_value=None, _traceback=None))]
    fn __exit__(
        &self,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_value: Option<&Bound<'_, PyAny>>,
        _traceback: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<bool> {
        Python::attach(|py| self.close(py))?;
        Ok(false)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        if slf.closed.load(Ordering::Acquire) {
            return Err(closed_err());
        }
        Ok(slf)
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<PyVariantRecord>> {
        let mut guard = self.lock_state_py(py)?;
        let st = guard.as_mut().ok_or_else(closed_err)?;
        let header_arc = Arc::clone(&st.header);
        let IoHandle::Reader {
            reader,
            header_cache,
            field_cache,
            fetched_any,
            subset_indices,
            empty_subset,
            drop_samples,
            ..
        } = &mut st.handle
        else {
            return Err(PyValueError::new_err(
                "cannot iterate over VariantFile opened for writing",
            ));
        };
        *fetched_any = true;
        let subset = if *drop_samples {
            Some(Arc::clone(empty_subset))
        } else {
            subset_indices.clone()
        };
        let raw_opt = if self.is_regular_file {
            reader
                .read_raw_record(header_cache, subset)
                .map_err(variant_io_err)?
        } else {
            py.detach(|| reader.read_raw_record(header_cache, subset))
                .map_err(variant_io_err)?
        };
        if let Some(raw) = raw_opt {
            register_raw_record_fields(py, &header_arc, &raw, Some(field_cache));
            Ok(Some(PyVariantRecord::from_raw(header_arc, raw)))
        } else {
            Ok(None)
        }
    }

    #[getter]
    fn version(&self) -> PyResult<(u32, u32)> {
        let guard = self.lock_state()?;
        let st = guard.as_ref().ok_or_else(closed_err)?;
        let h = lock_unpoison(&st.header);
        Ok(st.format.version(h.file_format()))
    }

    #[getter]
    fn description(&self) -> PyResult<String> {
        let guard = self.lock_state()?;
        let st = guard.as_ref().ok_or_else(closed_err)?;
        let h = lock_unpoison(&st.header);
        Ok(st.format.description(h.file_format()))
    }

    #[getter]
    fn is_stream(&self) -> bool {
        self.is_stream
    }

    #[getter]
    fn is_read(&self) -> bool {
        !self.closed.load(Ordering::Acquire) && !self.is_write
    }

    #[getter]
    fn is_write(&self) -> bool {
        !self.closed.load(Ordering::Acquire) && self.is_write
    }

    #[getter]
    fn is_remote(&self) -> bool {
        self.last_filename
            .as_ref()
            .and_then(|p| p.to_str())
            .is_some_and(samx_core::remote::is_url)
    }

    #[getter]
    fn index(&self) -> Option<PyVariantIndex> {
        if self.closed() {
            return None;
        }
        self.cached_index
            .clone()
            .map(|refs| PyVariantIndex { refs })
    }

    #[getter]
    fn index_filename(&self, py: Python<'_>) -> Option<Py<PyBytes>> {
        if self.closed() {
            return None;
        }
        self.cached_index_path
            .as_ref()
            .map(|p| path_to_pybytes(py, p))
    }
}

/// Register all VCF/BCF variant classes and unpickling helper into `_pysamx`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // Register in the extension as well as any package wrapper: direct extension
    // users and base checkouts must flush while Python streams are still alive.
    m.py()
        .import("atexit")?
        .call_method1("register", (m.getattr("_flush_open_writers")?,))?;
    m.add_class::<PyVariantHeaderContig>()?;
    m.add_class::<PyVariantHeaderContigs>()?;
    m.add_class::<PyVariantHeaderFilter>()?;
    m.add_class::<PyVariantHeaderFilters>()?;
    m.add_class::<PyVariantHeaderInfoEntry>()?;
    m.add_class::<PyVariantHeaderInfo>()?;
    m.add_class::<PyVariantHeaderFormatEntry>()?;
    m.add_class::<PyVariantHeaderFormats>()?;
    m.add_class::<PyVariantHeaderSamples>()?;
    m.add_class::<PyVariantHeaderRecord>()?;
    m.add_class::<PyVariantHeader>()?;
    m.add_class::<PyVariantRecordFilter>()?;
    m.add_class::<PyVariantRecordInfo>()?;
    m.add_class::<PyVariantRecordFormat>()?;
    m.add_class::<PyVariantRecordSample>()?;
    m.add_class::<PyVariantRecordSamples>()?;
    m.add_class::<PyVariantRecord>()?;
    m.add_class::<PyVariantFileIterator>()?;
    m.add_class::<PyVariantIndex>()?;
    m.add_class::<PyVariantFile>()?;
    // PyO3 does not yet map Rust __del__ methods to tp_finalize. Installing a
    // Python function lets CPython finalize cycles before any tp_clear runs,
    // while file-like wrappers still have their attributes (e.g. self.raw).
    let finalize = m.py().eval(c"lambda self: self._finalize()", None, None)?;
    m.getattr("VariantFile")?.setattr("__del__", finalize)?;
    m.add_function(wrap_pyfunction!(_unpickle_variant_header, m)?)?;
    m.add_function(wrap_pyfunction!(_unpickle_variant_record, m)?)?;
    Ok(())
}
