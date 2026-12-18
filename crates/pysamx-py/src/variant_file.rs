//! `VariantFile`, `VariantHeader`, `VariantRecord`, and view PyO3 bindings for VCF/VCF.gz/BCF.
//!
//! All `#[pyclass]` types are `Send + Sync` (compiled under `#[pymodule(gil_used = false)]`),
//! guard mutable state behind `Mutex`, and raise `ValueError("I/O operation on closed file")`
//! on closed handles instead of panicking.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, Seek, SeekFrom, Write};
use std::path::PathBuf;
use std::sync::{Arc, Mutex, MutexGuard};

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
use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyAnyMethods, PyBool, PyBytes, PyDict, PyInt, PyList, PyString, PyTuple};

use pysamx_core::io_bridge::SeekableInput;
use pysamx_core::vcf::{
    VariantFormat, VariantIndex, VariantReader, VariantWriter, build_genotype, default_header,
    format_header, format_number_repr, format_record, format_type_str, format_value_is_single,
    genotype_is_phased, header_add_format, header_add_line, header_add_meta, header_add_sample,
    header_ensure_contig, header_meta_lines, header_version, info_number_is_format_only,
    info_number_repr, info_type_str, info_value_is_single, parse_header_str, parse_mode,
    parse_position, parse_region_str, query_indexed_file, record_alleles_variant_types,
    record_overlaps, record_pos, record_start, record_stop, remove_info_key, sample_get,
    sample_set, set_record_alts, set_record_filters, set_record_id, set_record_stop, subset_header,
    subset_record_samples, sync_string_maps,
};

use crate::shared::io_err;

const CLOSED_ERR: &str = "I/O operation on closed file";

#[inline]
fn closed_err() -> PyErr {
    PyValueError::new_err(CLOSED_ERR)
}

#[inline]
fn lock_unpoison<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

// ---------------------------------------------------------------------------
// Python file-like stream adapters (`Send`)
// ---------------------------------------------------------------------------

struct PyFileReader {
    obj: Py<PyAny>,
}

impl io::Read for PyFileReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        Python::attach(|py| {
            let res = self
                .obj
                .bind(py)
                .call_method1("read", (buf.len(),))
                .map_err(|e| io::Error::other(e.to_string()))?;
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
            Ok(n)
        })
    }
}

impl Seek for PyFileReader {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let (offset, whence): (i64, i32) = match pos {
            SeekFrom::Start(n) => (n as i64, 0),
            SeekFrom::Current(n) => (n, 1),
            SeekFrom::End(n) => (n, 2),
        };
        Python::attach(|py| {
            let res = self
                .obj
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
            Ok(new_pos as u64)
        })
    }
}

struct PyFileWriter {
    obj: Py<PyAny>,
}

impl Write for PyFileWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        Python::attach(|py| {
            let py_bytes = PyBytes::new(py, buf);
            let res = self
                .obj
                .bind(py)
                .call_method1("write", (py_bytes,))
                .map_err(|e| io::Error::other(e.to_string()))?;
            if let Ok(n) = res.extract::<usize>() {
                Ok(n)
            } else {
                Ok(buf.len())
            }
        })
    }

    fn flush(&mut self) -> io::Result<()> {
        Python::attach(|py| {
            if self.obj.bind(py).hasattr("flush").unwrap_or(false) {
                let _ = self
                    .obj
                    .bind(py)
                    .call_method0("flush")
                    .map_err(|e| io::Error::other(e.to_string()))?;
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
            let s = c.to_string();
            if single {
                Ok(PyString::new(py, &s).into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [s])?.into_any().unbind())
            }
        }
        InfoValue::String(s) => {
            if single {
                Ok(PyString::new(py, s).into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [s.as_str()])?.into_any().unbind())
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
                        Some(c) => PyString::new(py, &c.to_string()).into_any().unbind(),
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(c) => Ok(PyString::new(py, &c.to_string()).into_any().unbind()),
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            InfoArray::String(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match &vs[0] {
                        Some(s) => PyString::new(py, s).into_any().unbind(),
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(s) => Ok(PyString::new(py, s).into_any().unbind()),
                        None => Ok(py.None()),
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
                Ok(Some(InfoValue::String(s)))
            } else if !obj.is_instance_of::<PyString>() {
                let mut vs = Vec::new();
                for item in obj.try_iter()? {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        Some(item.extract::<String>()?)
                    });
                }
                Ok(Some(InfoValue::Array(InfoArray::String(vs))))
            } else {
                let s: String = obj.extract()?;
                Ok(Some(InfoValue::Array(InfoArray::String(vec![Some(s)]))))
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
) -> PyResult<Py<PyAny>> {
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
                    Some(idx) => Ok::<_, PyErr>(idx.into_pyobject(py)?.into_any().unbind()),
                    None => Ok(py.None()),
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
            let s = c.to_string();
            if single {
                Ok(PyString::new(py, &s).into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [s])?.into_any().unbind())
            }
        }
        SampleValue::String(s) => {
            if s.is_empty() || s == "." {
                return Ok(py.None());
            }
            if single {
                Ok(PyString::new(py, s).into_any().unbind())
            } else {
                Ok(PyTuple::new(py, [s.as_str()])?.into_any().unbind())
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
                        Some(c) => PyString::new(py, &c.to_string()).into_any().unbind(),
                        None => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(c) => Ok(PyString::new(py, &c.to_string()).into_any().unbind()),
                        None => Ok(py.None()),
                    })
                    .collect::<PyResult<_>>()?;
                Ok(PyTuple::new(py, elems)?.into_any().unbind())
            }
            SampleArray::String(vs) => {
                if single && vs.len() == 1 {
                    return Ok(match &vs[0] {
                        Some(s) if !s.is_empty() && s != "." => {
                            PyString::new(py, s).into_any().unbind()
                        }
                        _ => py.None(),
                    });
                }
                let elems: Vec<Py<PyAny>> = vs
                    .iter()
                    .map(|x| match x {
                        Some(s) if !s.is_empty() && s != "." => {
                            Ok(PyString::new(py, s).into_any().unbind())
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
        return Ok(None);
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
                Ok(Some(SampleValue::String(s)))
            } else if !obj.is_instance_of::<PyString>() {
                let mut vs = Vec::new();
                for item in obj.try_iter()? {
                    let item = item?;
                    vs.push(if item.is_none() {
                        None
                    } else {
                        Some(item.extract::<String>()?)
                    });
                }
                Ok(Some(SampleValue::Array(SampleArray::String(vs))))
            } else {
                let s: String = obj.extract()?;
                Ok(Some(SampleValue::Array(SampleArray::String(vec![Some(s)]))))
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
    let header_guard = lock_unpoison(&header_arc);
    if let Some(c) = contig {
        *rec.reference_sequence_name_mut() = c.to_owned();
    } else if let Some(first) = header_guard.contigs().keys().next() {
        *rec.reference_sequence_name_mut() = first.clone();
    }
    let pos_1based = (start + 1).max(1);
    *rec.variant_start_mut() = Some(parse_position(pos_1based).map_err(io_err)?);

    if let Some(al_obj) = alleles {
        let mut list: Vec<String> = Vec::new();
        for item in al_obj.try_iter()? {
            list.push(item?.extract::<String>()?);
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
        set_record_stop(&mut rec, s);
    }
    if id.is_some() {
        set_record_id(&mut rec, id);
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
    drop(header_guard);

    Ok(PyVariantRecord {
        inner: Arc::new(Mutex::new(RecordInner {
            header: header_arc,
            record: rec,
        })),
    })
}

// ---------------------------------------------------------------------------
// VariantHeader & mapping views
// ---------------------------------------------------------------------------

#[pyclass(name = "VariantHeaderContig", module = "pysamx")]
pub struct PyVariantHeaderContig {
    name: String,
    length: Option<usize>,
    id: usize,
}

#[pymethods]
impl PyVariantHeaderContig {
    #[getter]
    fn name(&self) -> &str {
        &self.name
    }

    #[getter]
    fn length(&self) -> Option<usize> {
        self.length
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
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
                    },
                )
            })
            .collect()
    }

    #[pyo3(signature = (name, length=None))]
    fn add(&self, name: &str, length: Option<usize>) -> PyResult<()> {
        let mut h = lock_unpoison(&self.header);
        let line = match length {
            Some(len) => format!("##contig=<ID={name},length={len}>"),
            None => format!("##contig=<ID={name}>"),
        };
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
        let h = lock_unpoison(&self.header);
        if let Ok(name) = key.extract::<String>() {
            if let Some((idx, k, map)) = h.contigs().get_full(&name) {
                return Ok(PyVariantHeaderContig {
                    name: k.clone(),
                    length: map.length(),
                    id: idx,
                });
            }
            return Err(PyKeyError::new_err(format!("contig {name:?} not found")));
        }
        if let Ok(mut idx) = key.extract::<isize>() {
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
    fn name(&self) -> &str {
        &self.name
    }

    #[getter]
    fn description(&self) -> &str {
        &self.description
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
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
                ("Description".to_owned(), description.to_owned()),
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
    fn name(&self) -> &str {
        &self.name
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
    fn description(&self) -> &str {
        &self.description
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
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
                ("Description".to_owned(), description.to_owned()),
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
    fn name(&self) -> &str {
        &self.name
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
    fn description(&self) -> &str {
        &self.description
    }

    #[getter]
    fn id(&self) -> usize {
        self.id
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
        header_add_format(&mut h, id, &num_str, r#type, description).map_err(io_err)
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
    fn __len__(&self) -> usize {
        lock_unpoison(&self.header).sample_names().len()
    }

    fn __contains__(&self, name: &str) -> bool {
        lock_unpoison(&self.header).sample_names().contains(name)
    }

    fn __getitem__(&self, mut idx: isize) -> PyResult<String> {
        let h = lock_unpoison(&self.header);
        let len = h.sample_names().len() as isize;
        if idx < 0 {
            idx += len;
        }
        if idx >= 0 && idx < len {
            return Ok(h.sample_names()[idx as usize].clone());
        }
        Err(PyIndexError::new_err("sample index out of range"))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let names: Vec<String> = lock_unpoison(&slf.header)
            .sample_names()
            .iter()
            .cloned()
            .collect();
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

#[pyclass(name = "VariantHeaderRecord", module = "pysamx")]
#[derive(Clone)]
pub struct PyVariantHeaderRecord {
    line: String,
}

#[pymethods]
impl PyVariantHeaderRecord {
    #[getter]
    fn key(&self) -> String {
        let body = self.line.strip_prefix("##").unwrap_or(&self.line);
        body.split_once('=')
            .map(|(k, _)| k.to_owned())
            .unwrap_or_else(|| body.to_owned())
    }

    #[getter]
    fn value(&self) -> String {
        let body = self.line.strip_prefix("##").unwrap_or(&self.line);
        body.split_once('=')
            .map(|(_, v)| v.to_owned())
            .unwrap_or_default()
    }

    fn __contains__(&self, sub: &str) -> bool {
        self.line.contains(sub)
    }

    fn __str__(&self) -> String {
        format!("{}\n", self.line)
    }

    fn __repr__(&self) -> String {
        format!("VariantHeaderRecord({:?})", format!("{}\n", self.line))
    }
}

#[pyclass(name = "VariantHeader", module = "pysamx")]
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
    #[new]
    #[pyo3(signature = (text=None, samples=None))]
    fn new(text: Option<&str>, samples: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        let mut h = match text {
            Some(s) => parse_header_str(s).map_err(io_err)?,
            None => default_header(),
        };
        if let Some(s_obj) = samples {
            for item in s_obj.try_iter()? {
                let name: String = item?.extract()?;
                header_add_sample(&mut h, &name).map_err(io_err)?;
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
            rec.str()?.extract::<String>()?
        };
        let mut h = lock_unpoison(&self.inner);
        header_add_line(&mut h, &line).map_err(io_err)
    }

    fn add_line(&self, line: &str) -> PyResult<()> {
        let mut h = lock_unpoison(&self.inner);
        header_add_line(&mut h, line).map_err(io_err)
    }

    #[pyo3(signature = (key, value=None, items=None))]
    fn add_meta(
        &self,
        key: &str,
        value: Option<&Bound<'_, PyAny>>,
        items: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<()> {
        let val_str = match value {
            Some(v) if !v.is_none() => Some(v.str()?.extract::<String>()?),
            _ => None,
        };
        let item_pairs: Option<Vec<(String, String)>> = match items {
            Some(obj) if !obj.is_none() => {
                let mut pairs = Vec::new();
                if let Ok(d) = obj.cast::<PyDict>() {
                    for (k, v) in d.iter() {
                        pairs.push((k.str()?.extract()?, v.str()?.extract()?));
                    }
                } else {
                    for elem in obj.try_iter()? {
                        let elem = elem?;
                        let pair: (Bound<'_, PyAny>, Bound<'_, PyAny>) = elem.extract()?;
                        pairs.push((pair.0.str()?.extract()?, pair.1.str()?.extract()?));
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
        header_add_sample(&mut h, name).map_err(io_err)
    }

    #[pyo3(signature = (*names))]
    fn add_samples(&self, names: &Bound<'_, PyTuple>) -> PyResult<()> {
        let mut flat: Vec<String> = Vec::new();
        for item in names.iter() {
            if let Ok(s) = item.extract::<String>() {
                flat.push(s);
            } else {
                for sub in item.try_iter()? {
                    flat.push(sub?.extract::<String>()?);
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
        format_header(&lock_unpoison(&self.inner)).map_err(io_err)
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
        format_header(&lock_unpoison(&self.inner)).map_err(io_err)
    }

    fn __setstate__(&self, state: &str) -> PyResult<()> {
        let h = parse_header_str(state).map_err(io_err)?;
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

pub(crate) struct RecordInner {
    pub(crate) header: Arc<Mutex<vcf::Header>>,
    pub(crate) record: RecordBuf,
}

#[pyclass(name = "VariantRecordFilter", module = "pysamx")]
pub struct PyVariantRecordFilter {
    inner: Arc<Mutex<RecordInner>>,
}

#[pymethods]
impl PyVariantRecordFilter {
    fn keys(&self) -> Vec<String> {
        let guard = lock_unpoison(&self.inner);
        guard.record.filters().as_ref().iter().cloned().collect()
    }

    fn add(&self, name: &str) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.inner);
        if name.is_empty() || name == "." {
            return Ok(());
        }
        guard.record.filters_mut().as_mut().insert(name.to_owned());
        Ok(())
    }

    fn clear(&self) {
        let mut guard = lock_unpoison(&self.inner);
        guard.record.filters_mut().as_mut().clear();
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.inner).record.filters().as_ref().len()
    }

    fn __contains__(&self, name: &str) -> bool {
        lock_unpoison(&self.inner)
            .record
            .filters()
            .as_ref()
            .contains(name)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __repr__(&self) -> String {
        let keys = self.keys();
        format!("{keys:?}")
    }
}

#[pyclass(name = "VariantRecordInfo", module = "pysamx")]
pub struct PyVariantRecordInfo {
    inner: Arc<Mutex<RecordInner>>,
}

#[pymethods]
impl PyVariantRecordInfo {
    fn keys(&self) -> Vec<String> {
        lock_unpoison(&self.inner)
            .record
            .info()
            .as_ref()
            .keys()
            .filter(|k| k.as_str() != "END")
            .cloned()
            .collect()
    }

    fn values(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        guard
            .record
            .info()
            .as_ref()
            .iter()
            .filter(|(k, _)| k.as_str() != "END")
            .map(|(k, v)| info_value_to_py(py, &h, k, v.as_ref()))
            .collect()
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, Py<PyAny>)>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        guard
            .record
            .info()
            .as_ref()
            .iter()
            .filter(|(k, _)| k.as_str() != "END")
            .map(|(k, v)| Ok((k.clone(), info_value_to_py(py, &h, k, v.as_ref())?)))
            .collect()
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        let Some(meta) = h.infos().get(key) else {
            return Err(PyValueError::new_err("Invalid header"));
        };
        if let Some(num_s) = info_number_is_format_only(meta.number()) {
            return Err(PyValueError::new_err(format!(
                "Number={num_s} is only valid as a FORMAT field"
            )));
        }
        match guard.record.info().get(key) {
            Some(v) => info_value_to_py(py, &h, key, v),
            None if meta.ty() == InfoType::Flag => {
                Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
            }
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    fn __getitem__(&self, py: Python<'_>, key: &str) -> PyResult<Py<PyAny>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        let Some(meta) = h.infos().get(key) else {
            return Err(PyKeyError::new_err(format!("Unknown INFO field: {key}")));
        };
        if let Some(num_s) = info_number_is_format_only(meta.number()) {
            return Err(PyValueError::new_err(format!(
                "Number={num_s} is only valid as a FORMAT field"
            )));
        }
        match guard.record.info().get(key) {
            Some(v) => info_value_to_py(py, &h, key, v),
            None if meta.ty() == InfoType::Flag => {
                Ok(false.into_pyobject(py)?.to_owned().into_any().unbind())
            }
            None => Err(PyKeyError::new_err(format!("Invalid INFO field: {key}"))),
        }
    }

    fn __setitem__(&self, key: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.inner);
        let converted = {
            let h = lock_unpoison(&guard.header);
            py_to_info_value(&h, key, value)?
        };
        match converted {
            Some(v) => {
                guard.record.info_mut().insert(key.to_owned(), Some(v));
            }
            None => {
                remove_info_key(guard.record.info_mut(), key);
            }
        }
        Ok(())
    }

    fn __delitem__(&self, key: &str) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.inner);
        if !remove_info_key(guard.record.info_mut(), key) {
            return Err(PyKeyError::new_err(format!(
                "INFO field {key:?} not present"
            )));
        }
        Ok(())
    }

    fn __contains__(&self, key: &str) -> bool {
        if key == "END" {
            return false;
        }
        lock_unpoison(&self.inner).record.info().get(key).is_some()
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.inner)
            .record
            .info()
            .as_ref()
            .keys()
            .filter(|k| k.as_str() != "END")
            .count()
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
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
    fn keys(&self) -> Vec<String> {
        lock_unpoison(&self.inner)
            .record
            .samples()
            .keys()
            .as_ref()
            .iter()
            .cloned()
            .collect()
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.inner)
            .record
            .samples()
            .keys()
            .as_ref()
            .len()
    }

    fn __contains__(&self, key: &str) -> bool {
        lock_unpoison(&self.inner)
            .record
            .samples()
            .keys()
            .as_ref()
            .contains(key)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }
}

#[pyclass(name = "VariantRecordSample", module = "pysamx")]
pub struct PyVariantRecordSample {
    inner: Arc<Mutex<RecordInner>>,
    sample_idx: usize,
    name: String,
}

#[pymethods]
impl PyVariantRecordSample {
    #[getter]
    fn name(&self) -> &str {
        &self.name
    }

    fn keys(&self) -> Vec<String> {
        lock_unpoison(&self.inner)
            .record
            .samples()
            .keys()
            .as_ref()
            .iter()
            .cloned()
            .collect()
    }

    fn values(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        let Some(sample) = guard.record.samples().get_index(self.sample_idx) else {
            return Ok(Vec::new());
        };
        let vals = sample.values();
        sample
            .keys()
            .as_ref()
            .iter()
            .enumerate()
            .map(|(i, k)| sample_value_to_py(py, &h, k, vals.get(i).and_then(|o| o.as_ref())))
            .collect()
    }

    fn items(&self, py: Python<'_>) -> PyResult<Vec<(String, Py<PyAny>)>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        let Some(sample) = guard.record.samples().get_index(self.sample_idx) else {
            return Ok(Vec::new());
        };
        let vals = sample.values();
        sample
            .keys()
            .as_ref()
            .iter()
            .enumerate()
            .map(|(i, k)| {
                Ok((
                    k.clone(),
                    sample_value_to_py(py, &h, k, vals.get(i).and_then(|o| o.as_ref()))?,
                ))
            })
            .collect()
    }

    #[pyo3(signature = (items=None, /, **kwargs))]
    fn update(
        &self,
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
                    self.__setitem__(&k, &v)?;
                }
            } else {
                for pair in obj.try_iter()? {
                    let pair = pair?;
                    let (k, v): (String, Bound<'_, PyAny>) = pair.extract()?;
                    self.__setitem__(&k, &v)?;
                }
            }
        }
        if let Some(kw) = kwargs {
            for (k, v) in kw.iter() {
                let key: String = k.extract()?;
                self.__setitem__(&key, &v)?;
            }
        }
        Ok(())
    }

    #[pyo3(signature = (key, default=None))]
    fn get(&self, py: Python<'_>, key: &str, default: Option<Py<PyAny>>) -> PyResult<Py<PyAny>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        match sample_get(&guard.record, self.sample_idx, key) {
            Some(v) => sample_value_to_py(py, &h, key, v),
            None => Ok(default.unwrap_or_else(|| py.None())),
        }
    }

    #[getter]
    fn phased(&self) -> bool {
        let guard = lock_unpoison(&self.inner);
        match sample_get(&guard.record, self.sample_idx, "GT") {
            Some(Some(SampleValue::Genotype(gt))) => genotype_is_phased(gt),
            _ => false,
        }
    }

    #[setter]
    fn set_phased(&self, phased: bool) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.inner);
        let n_samples = lock_unpoison(&guard.header).sample_names().len();
        let indices: Option<Vec<Option<usize>>> =
            match sample_get(&guard.record, self.sample_idx, "GT") {
                Some(Some(SampleValue::Genotype(gt))) => {
                    Some(gt.as_ref().iter().map(|a| a.position()).collect())
                }
                _ => None,
            };
        if let Some(idx_vec) = indices {
            let new_gt = build_genotype(&idx_vec, phased);
            sample_set(
                &mut guard.record,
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
        self.get(py, "GT", None)
    }

    #[getter]
    fn alleles(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let guard = lock_unpoison(&self.inner);
        let Some(Some(SampleValue::Genotype(gt))) =
            sample_get(&guard.record, self.sample_idx, "GT")
        else {
            return Ok(PyTuple::empty(py).unbind());
        };
        let ref_base = guard.record.reference_bases();
        let alts = guard.record.alternate_bases().as_ref();
        let mut elems: Vec<Py<PyAny>> = Vec::with_capacity(gt.as_ref().len());
        for a in gt.as_ref().iter() {
            match a.position() {
                None => elems.push(py.None()),
                Some(0) => elems.push(PyString::new(py, ref_base).into_any().unbind()),
                Some(i) => {
                    if let Some(Some(alt)) = alts.get(i - 1) {
                        elems.push(PyString::new(py, alt).into_any().unbind());
                    } else {
                        elems.push(py.None());
                    }
                }
            }
        }
        Ok(PyTuple::new(py, elems)?.unbind())
    }

    #[setter]
    fn set_alleles(&self, value: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.inner);
        let existing_phased = match sample_get(&guard.record, self.sample_idx, "GT") {
            Some(Some(SampleValue::Genotype(gt))) => genotype_is_phased(gt),
            _ => false,
        };
        let n_samples = lock_unpoison(&guard.header).sample_names().len();
        let Some(val) = value else {
            let empty_gt = build_genotype(&[], false);
            sample_set(
                &mut guard.record,
                n_samples,
                self.sample_idx,
                "GT",
                Some(SampleValue::Genotype(empty_gt)),
            );
            return Ok(());
        };
        if val.is_none() {
            let empty_gt = build_genotype(&[], false);
            sample_set(
                &mut guard.record,
                n_samples,
                self.sample_idx,
                "GT",
                Some(SampleValue::Genotype(empty_gt)),
            );
            return Ok(());
        }
        let items: Vec<Bound<'_, PyAny>> = val.try_iter()?.collect::<PyResult<_>>()?;
        if items.is_empty() || (items.len() == 1 && items[0].is_none()) {
            let empty_gt = build_genotype(&[], false);
            sample_set(
                &mut guard.record,
                n_samples,
                self.sample_idx,
                "GT",
                Some(SampleValue::Genotype(empty_gt)),
            );
            return Ok(());
        }
        if items
            .iter()
            .any(|x| x.is_instance_of::<PyInt>() && !x.is_instance_of::<PyBool>())
        {
            return Err(PyValueError::new_err(
                "Use .allele_indices to set integer allele indices",
            ));
        }
        let mut indices = Vec::with_capacity(items.len());
        {
            let ref_base = guard.record.reference_bases();
            let alts = guard.record.alternate_bases().as_ref();
            for item in &items {
                if item.is_none() {
                    indices.push(None);
                    continue;
                }
                let s: String = item.extract()?;
                if s == ref_base {
                    indices.push(Some(0));
                } else if let Some(pos) = alts.iter().position(|a| a.as_deref() == Some(s.as_str()))
                {
                    indices.push(Some(pos + 1));
                } else {
                    return Err(PyValueError::new_err(
                        "One or more of the supplied sample alleles are not defined as alleles of the corresponding VariantRecord. First set the .alleles of this record to define the alleles",
                    ));
                }
            }
        }
        let gt = build_genotype(&indices, existing_phased);
        sample_set(
            &mut guard.record,
            n_samples,
            self.sample_idx,
            "GT",
            Some(SampleValue::Genotype(gt)),
        );
        Ok(())
    }

    fn __getitem__(&self, py: Python<'_>, key: &str) -> PyResult<Py<PyAny>> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        match sample_get(&guard.record, self.sample_idx, key) {
            Some(v) => sample_value_to_py(py, &h, key, v),
            None => Err(PyKeyError::new_err(format!(
                "FORMAT field {key:?} not found"
            ))),
        }
    }

    fn __setitem__(&self, key: &str, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.inner);
        let existing_phased = match sample_get(&guard.record, self.sample_idx, "GT") {
            Some(Some(SampleValue::Genotype(gt))) => genotype_is_phased(gt),
            _ => false,
        };
        let (converted, n_samples) = {
            let h = lock_unpoison(&guard.header);
            (
                py_to_sample_value(&h, key, value, existing_phased)?,
                h.sample_names().len(),
            )
        };
        sample_set(
            &mut guard.record,
            n_samples,
            self.sample_idx,
            key,
            converted,
        );
        Ok(())
    }

    fn __contains__(&self, key: &str) -> bool {
        lock_unpoison(&self.inner)
            .record
            .samples()
            .keys()
            .as_ref()
            .contains(key)
    }

    fn __len__(&self) -> usize {
        lock_unpoison(&self.inner)
            .record
            .samples()
            .keys()
            .as_ref()
            .len()
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
        let list = PyList::new(py, keys)?;
        Ok(list.call_method0("__iter__")?.unbind())
    }

    fn __repr__(&self) -> String {
        format!("VariantRecordSample(name={:?})", self.name)
    }
}

#[pyclass(name = "VariantRecordSamples", module = "pysamx")]
pub struct PyVariantRecordSamples {
    inner: Arc<Mutex<RecordInner>>,
}

#[pymethods]
impl PyVariantRecordSamples {
    fn keys(&self) -> Vec<String> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        h.sample_names().iter().cloned().collect()
    }

    fn values(&self) -> Vec<PyVariantRecordSample> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        h.sample_names()
            .iter()
            .enumerate()
            .map(|(idx, name)| PyVariantRecordSample {
                inner: Arc::clone(&self.inner),
                sample_idx: idx,
                name: name.clone(),
            })
            .collect()
    }

    fn items(&self) -> Vec<(String, PyVariantRecordSample)> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        h.sample_names()
            .iter()
            .enumerate()
            .map(|(idx, name)| {
                (
                    name.clone(),
                    PyVariantRecordSample {
                        inner: Arc::clone(&self.inner),
                        sample_idx: idx,
                        name: name.clone(),
                    },
                )
            })
            .collect()
    }

    fn __len__(&self) -> usize {
        let guard = lock_unpoison(&self.inner);
        lock_unpoison(&guard.header).sample_names().len()
    }

    fn __contains__(&self, key: &Bound<'_, PyAny>) -> bool {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        if let Ok(name) = key.extract::<String>() {
            h.sample_names().contains(name.as_str())
        } else if let Ok(idx) = key.extract::<isize>() {
            let len = h.sample_names().len() as isize;
            idx >= -len && idx < len
        } else {
            false
        }
    }

    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<PyVariantRecordSample> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        if let Ok(name) = key.extract::<String>() {
            if let Some(idx) = h.sample_names().get_index_of(name.as_str()) {
                return Ok(PyVariantRecordSample {
                    inner: Arc::clone(&self.inner),
                    sample_idx: idx,
                    name,
                });
            }
            return Err(PyKeyError::new_err(format!("sample {name:?} not found")));
        }
        if let Ok(mut idx) = key.extract::<isize>() {
            let len = h.sample_names().len() as isize;
            if idx < 0 {
                idx += len;
            }
            if idx >= 0 && idx < len {
                let u = idx as usize;
                return Ok(PyVariantRecordSample {
                    inner: Arc::clone(&self.inner),
                    sample_idx: u,
                    name: h.sample_names()[u].clone(),
                });
            }
            return Err(PyIndexError::new_err("sample index out of range"));
        }
        Err(PyTypeError::new_err("sample key must be str or int"))
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let keys = slf.keys();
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

#[pyclass(name = "VariantRecord", module = "pysamx")]
#[derive(Clone)]
pub struct PyVariantRecord {
    pub(crate) inner: Arc<Mutex<RecordInner>>,
}

impl PyVariantRecord {
    pub(crate) fn from_parts(header: Arc<Mutex<vcf::Header>>, record: RecordBuf) -> Self {
        Self {
            inner: Arc::new(Mutex::new(RecordInner { header, record })),
        }
    }

    fn snapshot_pickle_pair(&self) -> PyResult<(String, String)> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        Ok((
            format_header(&h).map_err(io_err)?,
            format_record(&h, &guard.record).map_err(io_err)?,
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
    fn header(&self) -> PyVariantHeader {
        let guard = lock_unpoison(&self.inner);
        PyVariantHeader::from_arc(Arc::clone(&guard.header))
    }

    #[getter]
    fn chrom(&self) -> String {
        lock_unpoison(&self.inner)
            .record
            .reference_sequence_name()
            .to_owned()
    }

    #[setter]
    fn set_chrom(&self, chrom: &str) {
        *lock_unpoison(&self.inner)
            .record
            .reference_sequence_name_mut() = chrom.to_owned();
    }

    #[getter]
    fn contig(&self) -> String {
        self.chrom()
    }

    #[setter]
    fn set_contig(&self, contig: &str) {
        self.set_chrom(contig);
    }

    #[getter]
    fn pos(&self) -> i64 {
        record_pos(&lock_unpoison(&self.inner).record)
    }

    #[setter]
    fn set_pos(&self, pos: i64) -> PyResult<()> {
        let p = parse_position(pos).map_err(io_err)?;
        *lock_unpoison(&self.inner).record.variant_start_mut() = Some(p);
        Ok(())
    }

    #[getter]
    fn start(&self) -> i64 {
        record_start(&lock_unpoison(&self.inner).record)
    }

    #[setter]
    fn set_start(&self, start: i64) -> PyResult<()> {
        let p = parse_position(start + 1).map_err(io_err)?;
        *lock_unpoison(&self.inner).record.variant_start_mut() = Some(p);
        Ok(())
    }

    #[getter]
    fn stop(&self) -> i64 {
        record_stop(&lock_unpoison(&self.inner).record)
    }

    #[setter]
    fn set_stop(&self, stop: i64) {
        set_record_stop(&mut lock_unpoison(&self.inner).record, stop);
    }

    #[getter]
    fn rlen(&self) -> i64 {
        let guard = lock_unpoison(&self.inner);
        record_stop(&guard.record) - record_start(&guard.record)
    }

    #[getter]
    fn rid(&self) -> i64 {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        let chrom = guard.record.reference_sequence_name();
        h.contigs()
            .get_index_of(chrom)
            .map(|i| i as i64)
            .unwrap_or(-1)
    }

    #[getter]
    fn id(&self) -> Option<String> {
        let guard = lock_unpoison(&self.inner);
        let ids = guard.record.ids().as_ref();
        if ids.is_empty() {
            None
        } else {
            let parts: Vec<&str> = ids.iter().map(String::as_str).collect();
            Some(parts.join(";"))
        }
    }

    #[setter]
    fn set_id(&self, id: Option<&str>) {
        set_record_id(&mut lock_unpoison(&self.inner).record, id);
    }

    #[getter]
    fn r#ref(&self) -> String {
        lock_unpoison(&self.inner)
            .record
            .reference_bases()
            .to_owned()
    }

    #[setter]
    fn set_ref(&self, ref_bases: &str) {
        *lock_unpoison(&self.inner).record.reference_bases_mut() = ref_bases.to_owned();
    }

    #[getter]
    fn alts(&self, py: Python<'_>) -> PyResult<Option<Py<PyTuple>>> {
        let guard = lock_unpoison(&self.inner);
        let alts: Vec<&str> = guard
            .record
            .alternate_bases()
            .as_ref()
            .iter()
            .filter_map(|a| a.as_deref())
            .collect();
        if alts.is_empty() {
            Ok(None)
        } else {
            Ok(Some(PyTuple::new(py, alts)?.unbind()))
        }
    }

    #[setter]
    fn set_alts(&self, alts: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        let list: Option<Vec<String>> = match alts {
            None => None,
            Some(obj) if obj.is_none() => None,
            Some(obj) => {
                let mut v = Vec::new();
                for item in obj.try_iter()? {
                    v.push(item?.extract::<String>()?);
                }
                Some(v)
            }
        };
        set_record_alts(&mut lock_unpoison(&self.inner).record, list.as_deref());
        Ok(())
    }

    #[getter]
    fn alleles(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let guard = lock_unpoison(&self.inner);
        let mut all = Vec::with_capacity(1 + guard.record.alternate_bases().as_ref().len());
        all.push(guard.record.reference_bases());
        for a in guard.record.alternate_bases().as_ref().iter() {
            if let Some(s) = a.as_deref() {
                all.push(s);
            }
        }
        Ok(PyTuple::new(py, all)?.unbind())
    }

    #[setter]
    fn set_alleles(&self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut list: Vec<String> = Vec::new();
        for item in value.try_iter()? {
            list.push(item?.extract::<String>()?);
        }
        if list.len() < 2 {
            return Err(PyValueError::new_err("Must set at least 2 alleles"));
        }
        let mut guard = lock_unpoison(&self.inner);
        *guard.record.reference_bases_mut() = list[0].clone();
        set_record_alts(&mut guard.record, Some(&list[1..]));
        Ok(())
    }

    #[getter]
    fn alleles_variant_types(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let guard = lock_unpoison(&self.inner);
        let vtypes = record_alleles_variant_types(&guard.record);
        Ok(PyTuple::new(py, vtypes)?.unbind())
    }

    fn translate(&self, dst_header: Option<&PyVariantHeader>) -> PyResult<()> {
        let Some(dst) = dst_header else {
            return Err(PyValueError::new_err("dst_header must not be None"));
        };
        let mut guard = lock_unpoison(&self.inner);
        if Arc::ptr_eq(&guard.header, &dst.inner) {
            return Ok(());
        }
        let src_samples = lock_unpoison(&guard.header).sample_names().len();
        let dst_samples = lock_unpoison(&dst.inner).sample_names().len();
        if src_samples != dst_samples {
            return Err(PyValueError::new_err(format!(
                "Cannot translate record.  Number of samples does not match header ({src_samples} vs {dst_samples})"
            )));
        }
        guard.header = Arc::clone(&dst.inner);
        Ok(())
    }

    #[getter]
    fn qual(&self) -> Option<f64> {
        lock_unpoison(&self.inner)
            .record
            .quality_score()
            .map(f64::from)
    }

    #[setter]
    fn set_qual(&self, qual: Option<f64>) {
        *lock_unpoison(&self.inner).record.quality_score_mut() = qual.map(|q| q as f32);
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

    fn copy(&self) -> Self {
        let guard = lock_unpoison(&self.inner);
        let h_clone = lock_unpoison(&guard.header).clone();
        let r_clone = guard.record.clone();
        Self::from_parts(Arc::new(Mutex::new(h_clone)), r_clone)
    }

    fn __copy__(&self) -> Self {
        self.copy()
    }

    fn __str__(&self) -> PyResult<String> {
        let guard = lock_unpoison(&self.inner);
        let h = lock_unpoison(&guard.header);
        format_record(&h, &guard.record).map_err(io_err)
    }

    fn __repr__(&self) -> String {
        let guard = lock_unpoison(&self.inner);
        format!(
            "VariantRecord(chrom={:?}, pos={}, ref={:?})",
            guard.record.reference_sequence_name(),
            record_pos(&guard.record),
            guard.record.reference_bases()
        )
    }

    fn __getstate__(&self) -> PyResult<(String, String)> {
        self.snapshot_pickle_pair()
    }

    fn __setstate__(&self, state: (String, String)) -> PyResult<()> {
        let header = parse_header_str(&state.0).map_err(io_err)?;
        let rec = pysamx_core::vcf::parse_record_line(&header, &state.1).map_err(io_err)?;
        let mut guard = lock_unpoison(&self.inner);
        guard.header = Arc::new(Mutex::new(header));
        guard.record = rec;
        Ok(())
    }

    fn __reduce__(slf: PyRef<'_, Self>) -> PyResult<(Py<PyAny>, (String, String))> {
        let py = slf.py();
        let pair = slf.snapshot_pickle_pair()?;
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
        raw_header: vcf::Header,
        data_start: u64,
        index: Option<VariantIndex>,
        index_path: Option<PathBuf>,
        fetched_any: bool,
        subset_indices: Option<Vec<usize>>,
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
    state: Mutex<Option<VecDeque<PyVariantRecord>>>,
}

#[pymethods]
impl PyVariantFileIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self) -> PyResult<Option<PyVariantRecord>> {
        let mut guard = lock_unpoison(&self.state);
        let Some(q) = guard.as_mut() else {
            return Ok(None);
        };
        Ok(q.pop_front())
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

#[pyclass(name = "VariantFile", module = "pysamx")]
pub struct PyVariantFile {
    state: Mutex<Option<VariantFileState>>,
    /// Saved read metadata for properties after close? Wait: `closed`/`is_open` work without state.
    last_filename: Option<PathBuf>,
    last_format: VariantFormat,
    is_stream: bool,
    is_write: bool,
}

#[pymethods]
impl PyVariantFile {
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
    ) -> PyResult<Self> {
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

        if parsed.is_write {
            let fmt = parsed.format.unwrap_or(VariantFormat::Vcf);
            let hdr_raw = match header {
                Some(h) => h.clone_header(),
                None => default_header(),
            };
            let (sink, path_opt): (Box<dyn Write + Send>, Option<PathBuf>) = if is_file_like {
                let obj = filename.clone().unbind();
                (Box::new(PyFileWriter { obj }), None)
            } else {
                let p = extract_path(filename)?;
                let f = File::create(&p).map_err(io_err)?;
                (Box::new(f), Some(p))
            };
            let is_dash = path_opt.as_deref().and_then(|p| p.to_str()) == Some("-");
            let (writer, synced_hdr) =
                VariantWriter::open(sink, fmt, parsed.compression_level, &hdr_raw)
                    .map_err(io_err)?;
            let header_arc = Arc::new(Mutex::new(synced_hdr));
            return Ok(Self {
                last_filename: path_opt.clone(),
                last_format: fmt,
                is_stream: is_file_like || is_dash,
                is_write: true,
                state: Mutex::new(Some(VariantFileState {
                    handle: IoHandle::Writer { writer },
                    header: header_arc,
                    format: fmt,
                    filename: path_opt,
                })),
            });
        }

        // Read mode
        let (input, path_opt): (SeekableInput, Option<PathBuf>) = if is_file_like {
            let obj = filename.clone().unbind();
            (SeekableInput::Custom(Box::new(PyFileReader { obj })), None)
        } else {
            let p = extract_path(filename)?;
            let f = File::open(&p).map_err(io_err)?;
            (SeekableInput::File(f), Some(p))
        };
        let is_dash = path_opt.as_deref().and_then(|p| p.to_str()) == Some("-");

        let (reader, mut hdr, fmt, data_start) =
            VariantReader::open(input, parsed.format).map_err(io_err)?;
        let raw_header = hdr.clone();

        let explicit_idx = match index_filename {
            Some(obj) if !obj.is_none() => Some(extract_path(obj)?),
            _ => None,
        };
        let discovered_idx =
            explicit_idx.or_else(|| path_opt.as_deref().and_then(VariantIndex::discover));
        let loaded_index = match discovered_idx.as_deref() {
            Some(ip) => Some(VariantIndex::load(ip).map_err(io_err)?),
            None => None,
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
            let _ = sync_string_maps(&mut hdr);
        }

        let header_arc = Arc::new(Mutex::new(hdr));
        Ok(Self {
            last_filename: path_opt.clone(),
            last_format: fmt,
            is_stream: is_file_like || is_dash,
            is_write: false,
            state: Mutex::new(Some(VariantFileState {
                handle: IoHandle::Reader {
                    reader,
                    raw_header,
                    data_start,
                    index: loaded_index,
                    index_path: discovered_idx,
                    fetched_any: false,
                    subset_indices: if drop_samples { Some(Vec::new()) } else { None },
                    drop_samples,
                },
                header: header_arc,
                format: fmt,
                filename: path_opt,
            })),
        })
    }

    #[getter]
    fn filename(&self, py: Python<'_>) -> Option<Py<PyBytes>> {
        self.last_filename.as_ref().map(|p| path_to_pybytes(py, p))
    }

    #[getter]
    fn header(&self) -> PyResult<PyVariantHeader> {
        let guard = lock_unpoison(&self.state);
        let st = guard.as_ref().ok_or_else(closed_err)?;
        Ok(PyVariantHeader::from_arc(Arc::clone(&st.header)))
    }

    #[getter]
    fn is_open(&self) -> bool {
        lock_unpoison(&self.state).is_some()
    }

    #[getter]
    fn closed(&self) -> bool {
        lock_unpoison(&self.state).is_none()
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
            names.push(item?.extract::<String>()?);
        }
        let mut guard = lock_unpoison(&self.state);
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
                let (new_h, keep) = subset_header(&h, &names).map_err(io_err)?;
                *h = new_h;
                *subset_indices = Some(keep);
                Ok(())
            }
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "cannot subset samples on a VariantFile opened for writing",
            )),
        }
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
        let guard = lock_unpoison(&self.state);
        let st = guard.as_ref().ok_or_else(closed_err)?;
        build_new_record(
            Arc::clone(&st.header),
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

    #[pyo3(signature = (contig=None, start=None, stop=None, region=None, reopen=false, end=None, reference=None))]
    #[allow(clippy::too_many_arguments)]
    fn fetch(
        &self,
        contig: Option<&str>,
        start: Option<i64>,
        stop: Option<i64>,
        region: Option<&str>,
        reopen: bool,
        end: Option<i64>,
        reference: Option<&str>,
    ) -> PyResult<PyVariantFileIterator> {
        let _ = reopen;
        let stop_eff = stop.or(end);
        let contig_eff = contig.or(reference);

        let mut guard = lock_unpoison(&self.state);
        let st = guard.as_mut().ok_or_else(closed_err)?;
        let header_arc = Arc::clone(&st.header);
        let fmt = st.format;
        let file_path = st.filename.clone();

        let (reader, raw_hdr_snap, index, fetched_any, subset_indices, drop_samples) =
            match &mut st.handle {
                IoHandle::Reader {
                    reader,
                    raw_header,
                    index,
                    fetched_any,
                    subset_indices,
                    drop_samples,
                    ..
                } => (
                    reader,
                    raw_header.clone(),
                    index,
                    fetched_any,
                    subset_indices.clone(),
                    *drop_samples,
                ),
                IoHandle::Writer { .. } => {
                    return Err(PyValueError::new_err(
                        "fetch() called on VariantFile opened for writing",
                    ));
                }
            };

        let (q_contig, q_start, q_stop) = if let Some(reg_str) = region {
            let (c, s, e) = parse_region_str(reg_str).map_err(io_err)?;
            (Some(c), s, e)
        } else {
            (contig_eff.map(ToOwned::to_owned), start, stop_eff)
        };

        *fetched_any = true;
        let mut records_out: VecDeque<PyVariantRecord> = VecDeque::new();

        if let Some(c) = q_contig {
            if let (Some(dp), Some(idx)) = (file_path.as_deref(), index.as_ref()) {
                let raw = query_indexed_file(dp, fmt, &raw_hdr_snap, idx, &c, q_start, q_stop)
                    .map_err(io_err)?;
                for mut rec in raw {
                    if let Some(ref keep) = subset_indices {
                        subset_record_samples(&mut rec, keep);
                    } else if drop_samples {
                        subset_record_samples(&mut rec, &[]);
                    }
                    records_out
                        .push_back(PyVariantRecord::from_parts(Arc::clone(&header_arc), rec));
                }
            } else if index.is_none() {
                return Err(PyValueError::new_err(
                    "fetch called on variantfile without index",
                ));
            } else {
                // Fallback linear scan if no filesystem path (e.g. BytesIO)
                let qs = q_start.unwrap_or(0).max(0);
                let mut rec = RecordBuf::default();
                while reader
                    .read_record(&raw_hdr_snap, &mut rec)
                    .map_err(io_err)?
                {
                    if record_overlaps(&rec, &c, qs, q_stop) {
                        let mut out_rec = rec.clone();
                        if let Some(ref keep) = subset_indices {
                            subset_record_samples(&mut out_rec, keep);
                        } else if drop_samples {
                            subset_record_samples(&mut out_rec, &[]);
                        }
                        records_out.push_back(PyVariantRecord::from_parts(
                            Arc::clone(&header_arc),
                            out_rec,
                        ));
                    }
                }
            }
        } else {
            // Sequential scan from current cursor.
            let mut rec = RecordBuf::default();
            while reader
                .read_record(&raw_hdr_snap, &mut rec)
                .map_err(io_err)?
            {
                let mut out_rec = rec.clone();
                if let Some(ref keep) = subset_indices {
                    subset_record_samples(&mut out_rec, keep);
                } else if drop_samples {
                    subset_record_samples(&mut out_rec, &[]);
                }
                records_out.push_back(PyVariantRecord::from_parts(
                    Arc::clone(&header_arc),
                    out_rec,
                ));
            }
        }

        Ok(PyVariantFileIterator {
            state: Mutex::new(Some(records_out)),
        })
    }

    fn write(&self, record: &PyVariantRecord) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.state);
        let st = guard.as_mut().ok_or_else(closed_err)?;
        let IoHandle::Writer { writer } = &mut st.handle else {
            return Err(PyValueError::new_err(
                "write() called on VariantFile opened for reading",
            ));
        };
        let hdr = lock_unpoison(&st.header);
        let rec_guard = lock_unpoison(&record.inner);
        writer.write_record(&hdr, &rec_guard.record).map_err(io_err)
    }

    fn tell(&self) -> PyResult<u64> {
        let mut guard = lock_unpoison(&self.state);
        let st = guard.as_mut().ok_or_else(closed_err)?;
        match &mut st.handle {
            IoHandle::Reader { reader, .. } => reader.tell().map_err(io_err),
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "tell() is not supported in write mode",
            )),
        }
    }

    fn seek(&self, pos: u64) -> PyResult<u64> {
        let mut guard = lock_unpoison(&self.state);
        let st = guard.as_mut().ok_or_else(closed_err)?;
        match &mut st.handle {
            IoHandle::Reader { reader, .. } => reader.seek(pos).map_err(io_err),
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "seek() is not supported in write mode",
            )),
        }
    }

    fn reset(&self) -> PyResult<u64> {
        let mut guard = lock_unpoison(&self.state);
        let st = guard.as_mut().ok_or_else(closed_err)?;
        match &mut st.handle {
            IoHandle::Reader {
                reader, data_start, ..
            } => reader.seek(*data_start).map_err(io_err),
            IoHandle::Writer { .. } => Err(PyValueError::new_err(
                "reset() is not supported in write mode",
            )),
        }
    }

    fn flush(&self) -> PyResult<()> {
        let mut guard = lock_unpoison(&self.state);
        let st = guard.as_mut().ok_or_else(closed_err)?;
        if let IoHandle::Writer { writer } = &mut st.handle {
            writer.flush().map_err(io_err)?;
        }
        Ok(())
    }

    fn close(&self) -> PyResult<()> {
        let taken = lock_unpoison(&self.state).take();
        if let Some(st) = taken
            && let IoHandle::Writer { writer } = st.handle
        {
            writer.finish().map_err(io_err)?;
        }
        Ok(())
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        if lock_unpoison(&slf.state).is_none() {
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
        self.close()?;
        Ok(false)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        if lock_unpoison(&slf.state).is_none() {
            return Err(closed_err());
        }
        Ok(slf)
    }

    fn __next__(&self) -> PyResult<Option<PyVariantRecord>> {
        let mut guard = lock_unpoison(&self.state);
        let st = guard.as_mut().ok_or_else(closed_err)?;
        let header_arc = Arc::clone(&st.header);
        let IoHandle::Reader {
            reader,
            raw_header,
            fetched_any,
            subset_indices,
            drop_samples,
            ..
        } = &mut st.handle
        else {
            return Err(PyValueError::new_err(
                "cannot iterate over VariantFile opened for writing",
            ));
        };
        *fetched_any = true;
        let mut rec = RecordBuf::default();
        if reader.read_record(raw_header, &mut rec).map_err(io_err)? {
            if let Some(keep) = subset_indices {
                subset_record_samples(&mut rec, keep);
            } else if *drop_samples {
                subset_record_samples(&mut rec, &[]);
            }
            Ok(Some(PyVariantRecord::from_parts(header_arc, rec)))
        } else {
            Ok(None)
        }
    }

    #[getter]
    fn version(&self) -> PyResult<(u32, u32)> {
        let guard = lock_unpoison(&self.state);
        let st = guard.as_ref().ok_or_else(closed_err)?;
        let h = lock_unpoison(&st.header);
        Ok(st.format.version(h.file_format()))
    }

    #[getter]
    fn description(&self) -> PyResult<String> {
        let guard = lock_unpoison(&self.state);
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
        lock_unpoison(&self.state).is_some() && !self.is_write
    }

    #[getter]
    fn is_write(&self) -> bool {
        lock_unpoison(&self.state).is_some() && self.is_write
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
        let guard = lock_unpoison(&self.state);
        let st = guard.as_ref()?;
        if let IoHandle::Reader {
            index: Some(idx), ..
        } = &st.handle
        {
            let mut refs = idx.reference_names();
            if refs.is_empty() {
                refs = lock_unpoison(&st.header)
                    .contigs()
                    .keys()
                    .cloned()
                    .collect();
            }
            Some(PyVariantIndex { refs })
        } else {
            None
        }
    }

    #[getter]
    fn index_filename(&self, py: Python<'_>) -> Option<Py<PyBytes>> {
        let guard = lock_unpoison(&self.state);
        let st = guard.as_ref()?;
        if let IoHandle::Reader { index_path, .. } = &st.handle {
            index_path.as_ref().map(|p| path_to_pybytes(py, p))
        } else {
            None
        }
    }
}

/// Register all VCF/BCF variant classes and unpickling helper into `_pysamx`.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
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
    m.add_function(wrap_pyfunction!(_unpickle_variant_header, m)?)?;
    m.add_function(wrap_pyfunction!(_unpickle_variant_record, m)?)?;
    Ok(())
}
