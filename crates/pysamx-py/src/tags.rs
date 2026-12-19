//! SAM/BAM auxiliary tag helpers (`get_tag`, `set_tag`, `has_tag`, `get_tags`, `set_tags`)
//! backed directly by `samx_core::pileup::bam::Bam` raw aux bytes.

use pyo3::exceptions::{PyKeyError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyAny, PyBool, PyBytes, PyFloat, PyInt, PyList, PyString, PyTuple, PyType};
use samx_core::pileup::bam::Bam;
use samx_core::sort::record::{aux_get, skip_aux};

/// Cached `array.array` Python type (thread-safe for free-threaded Python `3.14t`).
static ARRAY_TYPE: PyOnceLock<Py<PyType>> = PyOnceLock::new();

pub(crate) fn array_type(py: Python<'_>) -> PyResult<&Bound<'_, PyType>> {
    ARRAY_TYPE
        .get_or_try_init(py, || {
            let mod_ = py.import("array")?;
            let cls = mod_.getattr("array")?.cast_into::<PyType>()?;
            Ok(cls.unbind())
        })
        .map(|t| t.bind(py))
}

/// Construct a Python `array.array(typecode)` populated from raw little-endian bytes.
pub(crate) fn py_array_from_bytes(
    py: Python<'_>,
    typecode: &str,
    raw: &[u8],
) -> PyResult<Py<PyAny>> {
    let cls = array_type(py)?;
    let arr = cls.call1((typecode,))?;
    if !raw.is_empty() {
        arr.call_method1("frombytes", (PyBytes::new(py, raw),))?;
    }
    Ok(arr.unbind())
}

/// Construct a Python `array.array('B', raw)` from a byte slice.
pub(crate) fn py_uint8_array(py: Python<'_>, raw: &[u8]) -> PyResult<Py<PyAny>> {
    py_array_from_bytes(py, "B", raw)
}

/// Construct a Python `array.array('I', vals)` from a slice of `u32`.
pub(crate) fn py_uint32_array(py: Python<'_>, vals: &[u32]) -> PyResult<Py<PyAny>> {
    let mut raw = Vec::with_capacity(vals.len() * 4);
    for &v in vals {
        raw.extend_from_slice(&v.to_le_bytes());
    }
    py_array_from_bytes(py, "I", &raw)
}

/// Map BAM `B` array subtype byte to Python `array.array` typecode and element size.
pub(crate) fn b_subtype_info(subtype: u8) -> Option<(&'static str, usize)> {
    match subtype {
        b'c' => Some(("b", 1)),
        b'C' => Some(("B", 1)),
        b's' => Some(("h", 2)),
        b'S' => Some(("H", 2)),
        b'i' => Some(("i", 4)),
        b'I' => Some(("I", 4)),
        b'f' => Some(("f", 4)),
        _ => None,
    }
}

/// Map Python `array.array` typecode to BAM `B` array subtype byte.
fn typecode_to_b_subtype(tc: &str) -> Option<u8> {
    match tc {
        "b" => Some(b'c'),
        "B" => Some(b'C'),
        "h" => Some(b's'),
        "H" => Some(b'S'),
        "i" => Some(b'i'),
        "I" => Some(b'I'),
        "f" => Some(b'f'),
        _ => None,
    }
}

/// Parse a 2-character tag name into `[u8; 2]`.
pub(crate) fn parse_tag_name(tag: &str) -> PyResult<[u8; 2]> {
    let b = tag.as_bytes();
    if b.len() != 2 {
        return Err(PyValueError::new_err(format!(
            "tag must be a 2-character string, got {tag:?}"
        )));
    }
    Ok([b[0], b[1]])
}

/// Decode a single BAM aux value starting at its type byte (`v[0]`).
/// Returns `(python_value, type_string)` where `type_string` matches pysam (`"i"`, `"Bi"`, ...).
pub(crate) fn decode_aux_value(py: Python<'_>, v: &[u8]) -> PyResult<(Py<PyAny>, String)> {
    if v.is_empty() {
        return Err(PyValueError::new_err("corrupted aux data: truncated value"));
    }
    let typ = v[0];
    let val: Py<PyAny> = match typ {
        b'A' => {
            if v.len() < 2 {
                return Err(PyValueError::new_err("corrupted aux data: truncated A tag"));
            }
            let ch = v[1] as char;
            PyString::new(py, &ch.to_string()).into_any().unbind()
        }
        b'c' => {
            if v.len() < 2 {
                return Err(PyValueError::new_err("corrupted aux data: truncated c tag"));
            }
            (v[1] as i8).into_pyobject(py)?.into_any().unbind()
        }
        b'C' => {
            if v.len() < 2 {
                return Err(PyValueError::new_err("corrupted aux data: truncated C tag"));
            }
            v[1].into_pyobject(py)?.into_any().unbind()
        }
        b's' => {
            if v.len() < 3 {
                return Err(PyValueError::new_err("corrupted aux data: truncated s tag"));
            }
            i16::from_le_bytes([v[1], v[2]])
                .into_pyobject(py)?
                .into_any()
                .unbind()
        }
        b'S' => {
            if v.len() < 3 {
                return Err(PyValueError::new_err("corrupted aux data: truncated S tag"));
            }
            u16::from_le_bytes([v[1], v[2]])
                .into_pyobject(py)?
                .into_any()
                .unbind()
        }
        b'i' => {
            if v.len() < 5 {
                return Err(PyValueError::new_err("corrupted aux data: truncated i tag"));
            }
            i32::from_le_bytes([v[1], v[2], v[3], v[4]])
                .into_pyobject(py)?
                .into_any()
                .unbind()
        }
        b'I' => {
            if v.len() < 5 {
                return Err(PyValueError::new_err("corrupted aux data: truncated I tag"));
            }
            u32::from_le_bytes([v[1], v[2], v[3], v[4]])
                .into_pyobject(py)?
                .into_any()
                .unbind()
        }
        b'f' => {
            if v.len() < 5 {
                return Err(PyValueError::new_err("corrupted aux data: truncated f tag"));
            }
            (f32::from_le_bytes([v[1], v[2], v[3], v[4]]) as f64)
                .into_pyobject(py)?
                .into_any()
                .unbind()
        }
        b'd' => {
            if v.len() < 9 {
                return Err(PyValueError::new_err("corrupted aux data: truncated d tag"));
            }
            f64::from_le_bytes([v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]])
                .into_pyobject(py)?
                .into_any()
                .unbind()
        }
        b'Z' | b'H' => {
            let s = &v[1..];
            let end = s.iter().position(|&b| b == 0).unwrap_or(s.len());
            let st = String::from_utf8_lossy(&s[..end]);
            PyString::new(py, &st).into_any().unbind()
        }
        b'B' => {
            if v.len() < 6 {
                return Err(PyValueError::new_err("corrupted aux data: truncated B tag"));
            }
            let subtype = v[1];
            let (tc, elem_size) = b_subtype_info(subtype).ok_or_else(|| {
                PyValueError::new_err(format!("unknown B array subtype: {}", subtype as char))
            })?;
            let n = u32::from_le_bytes([v[2], v[3], v[4], v[5]]) as usize;
            let nbytes = n
                .checked_mul(elem_size)
                .ok_or_else(|| PyValueError::new_err("B array byte size overflow"))?;
            let raw = v.get(6..6 + nbytes).ok_or_else(|| {
                PyValueError::new_err("corrupted aux data: truncated B array payload")
            })?;
            let arr = py_array_from_bytes(py, tc, raw)?;
            let tstr = format!("B{}", subtype as char);
            return Ok((arr, tstr));
        }
        other => {
            return Err(PyValueError::new_err(format!(
                "unknown aux value type byte: {other}"
            )));
        }
    };
    Ok((val, (typ as char).to_string()))
}

/// Format a single raw BAM aux entry (`tag: [u8; 2]`, `v` starting at type byte) as SAM text.
pub(crate) fn format_aux_sam(tag: &[u8; 2], v: &[u8]) -> PyResult<String> {
    if v.is_empty() {
        return Err(PyValueError::new_err("corrupted aux data"));
    }
    let t0 = tag[0] as char;
    let t1 = tag[1] as char;
    let typ = v[0];
    let s = match typ {
        b'A' => format!("{t0}{t1}:A:{}", v[1] as char),
        b'c' => format!("{t0}{t1}:i:{}", v[1] as i8),
        b'C' => format!("{t0}{t1}:i:{}", v[1]),
        b's' => format!("{t0}{t1}:i:{}", i16::from_le_bytes([v[1], v[2]])),
        b'S' => format!("{t0}{t1}:i:{}", u16::from_le_bytes([v[1], v[2]])),
        b'i' => format!(
            "{t0}{t1}:i:{}",
            i32::from_le_bytes([v[1], v[2], v[3], v[4]])
        ),
        b'I' => format!(
            "{t0}{t1}:i:{}",
            u32::from_le_bytes([v[1], v[2], v[3], v[4]])
        ),
        b'f' => {
            let fv = f32::from_le_bytes([v[1], v[2], v[3], v[4]]);
            format!("{t0}{t1}:f:{}", format_sam_float(fv))
        }
        b'd' => {
            let dv = f64::from_le_bytes([v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]]);
            format!("{t0}{t1}:f:{dv}")
        }
        b'Z' | b'H' => {
            let body = &v[1..];
            let end = body.iter().position(|&b| b == 0).unwrap_or(body.len());
            format!(
                "{t0}{t1}:{}:{}",
                typ as char,
                String::from_utf8_lossy(&body[..end])
            )
        }
        b'B' => {
            let subtype = v[1];
            let n = u32::from_le_bytes([v[2], v[3], v[4], v[5]]) as usize;
            let mut out = format!("{t0}{t1}:B:{}", subtype as char);
            let body = &v[6..];
            match subtype {
                b'c' => {
                    for &b in &body[..n] {
                        out.push(',');
                        out.push_str(&(b as i8).to_string());
                    }
                }
                b'C' => {
                    for &b in &body[..n] {
                        out.push(',');
                        out.push_str(&b.to_string());
                    }
                }
                b's' => {
                    for ch in body[..n * 2].as_chunks::<2>().0 {
                        out.push(',');
                        out.push_str(&i16::from_le_bytes([ch[0], ch[1]]).to_string());
                    }
                }
                b'S' => {
                    for ch in body[..n * 2].as_chunks::<2>().0 {
                        out.push(',');
                        out.push_str(&u16::from_le_bytes([ch[0], ch[1]]).to_string());
                    }
                }
                b'i' => {
                    for ch in body[..n * 4].as_chunks::<4>().0 {
                        out.push(',');
                        out.push_str(&i32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]).to_string());
                    }
                }
                b'I' => {
                    for ch in body[..n * 4].as_chunks::<4>().0 {
                        out.push(',');
                        out.push_str(&u32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]).to_string());
                    }
                }
                b'f' => {
                    for ch in body[..n * 4].as_chunks::<4>().0 {
                        let fv = f32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]);
                        out.push(',');
                        out.push_str(&format_sam_float(fv));
                    }
                }
                other => {
                    return Err(PyValueError::new_err(format!(
                        "unknown B array subtype: {}",
                        other as char
                    )));
                }
            }
            out
        }
        other => {
            return Err(PyValueError::new_err(format!(
                "unknown aux value type byte: {other}"
            )));
        }
    };
    Ok(s)
}

/// Format a float with C `%g`'s six significant digits and signed exponent.
fn format_sam_float(v: f32) -> String {
    if !v.is_finite() {
        return v.to_string().to_lowercase();
    }
    if v == 0.0 {
        return if v.is_sign_negative() { "-0" } else { "0" }.into();
    }
    let scientific = format!("{v:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("scientific float");
    let exponent: i32 = exponent.parse().expect("float exponent");
    if !(-4..6).contains(&exponent) {
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        format!("{mantissa}e{exponent:+03}")
    } else {
        let raw = format!("{v:.precision$}", precision = (5 - exponent) as usize);
        if raw.contains('.') {
            raw.trim_end_matches('0').trim_end_matches('.').into()
        } else {
            raw
        }
    }
}

/// Choose the smallest integer BAM aux type matching htslib/pysam `set_tag` auto-typing.
fn infer_int_type(v: i64) -> PyResult<(u8, Vec<u8>)> {
    if v >= 0 {
        if v <= u8::MAX as i64 {
            Ok((b'C', vec![v as u8]))
        } else if v <= u16::MAX as i64 {
            Ok((b'S', (v as u16).to_le_bytes().to_vec()))
        } else if v <= u32::MAX as i64 {
            Ok((b'I', (v as u32).to_le_bytes().to_vec()))
        } else {
            Err(PyValueError::new_err(format!(
                "integer value {v} out of range for BAM aux tag"
            )))
        }
    } else if v >= i8::MIN as i64 {
        Ok((b'c', vec![v as i8 as u8]))
    } else if v >= i16::MIN as i64 {
        Ok((b's', (v as i16).to_le_bytes().to_vec()))
    } else if v >= i32::MIN as i64 {
        Ok((b'i', (v as i32).to_le_bytes().to_vec()))
    } else {
        Err(PyValueError::new_err(format!(
            "integer value {v} out of range for BAM aux tag"
        )))
    }
}

/// Encode a Python sequence / `array.array` as a BAM `B` array payload (subtype + u32 len + data).
fn encode_b_array(
    py: Python<'_>,
    value: &Bound<'_, PyAny>,
    explicit_subtype: Option<u8>,
) -> PyResult<Vec<u8>> {
    let arr_cls = array_type(py)?;
    if value.is_instance(arr_cls)? {
        let tc: String = value.getattr("typecode")?.extract()?;
        let native_sub = typecode_to_b_subtype(&tc).ok_or_else(|| {
            PyValueError::new_err(format!("unsupported array typecode for BAM tag: {tc:?}"))
        })?;
        let target_sub = explicit_subtype.unwrap_or(native_sub);
        if target_sub == native_sub {
            let len: usize = value.len()?;
            let raw_bytes: Vec<u8> = value.call_method0("tobytes")?.extract()?;
            let mut out = Vec::with_capacity(5 + raw_bytes.len());
            out.push(target_sub);
            out.extend_from_slice(&(len as u32).to_le_bytes());
            out.extend_from_slice(&raw_bytes);
            return Ok(out);
        }
        // Fall through to element-wise conversion if subtype differs.
        let items: Vec<Bound<'_, PyAny>> = value.try_iter()?.collect::<PyResult<_>>()?;
        return encode_b_elements(&items, target_sub);
    }

    let items: Vec<Bound<'_, PyAny>> = value.try_iter()?.collect::<PyResult<_>>()?;
    let subtype = match explicit_subtype {
        Some(s) => s,
        None => infer_b_subtype(&items)?,
    };
    encode_b_elements(&items, subtype)
}

fn infer_b_subtype(items: &[Bound<'_, PyAny>]) -> PyResult<u8> {
    if items.is_empty() {
        return Ok(b'i');
    }
    let mut has_float = false;
    let mut min_v: i64 = 0;
    let mut max_v: i64 = 0;
    let mut first_int = true;
    for item in items {
        if item.is_instance_of::<PyFloat>() {
            has_float = true;
        } else if item.is_instance_of::<PyInt>() {
            let v: i64 = item.extract()?;
            if first_int {
                min_v = v;
                max_v = v;
                first_int = false;
            } else {
                min_v = min_v.min(v);
                max_v = max_v.max(v);
            }
        } else {
            return Err(PyTypeError::new_err(
                "B array elements must be int or float",
            ));
        }
    }
    if has_float {
        return Ok(b'f');
    }
    if min_v >= 0 {
        if max_v <= u8::MAX as i64 {
            Ok(b'C')
        } else if max_v <= u16::MAX as i64 {
            Ok(b'S')
        } else if max_v <= u32::MAX as i64 {
            Ok(b'I')
        } else {
            Err(PyValueError::new_err("integer out of range for B array"))
        }
    } else if min_v >= i8::MIN as i64 && max_v <= i8::MAX as i64 {
        Ok(b'c')
    } else if min_v >= i16::MIN as i64 && max_v <= i16::MAX as i64 {
        Ok(b's')
    } else if min_v >= i32::MIN as i64 && max_v <= i32::MAX as i64 {
        Ok(b'i')
    } else {
        Err(PyValueError::new_err("integer out of range for B array"))
    }
}

fn encode_b_elements(items: &[Bound<'_, PyAny>], subtype: u8) -> PyResult<Vec<u8>> {
    let (_, elem_size) = b_subtype_info(subtype).ok_or_else(|| {
        PyValueError::new_err(format!("invalid B array subtype: {}", subtype as char))
    })?;
    let mut out = Vec::with_capacity(5 + items.len() * elem_size);
    out.push(subtype);
    out.extend_from_slice(&(items.len() as u32).to_le_bytes());
    for item in items {
        match subtype {
            b'c' => {
                let v: i8 = item.extract()?;
                out.push(v as u8);
            }
            b'C' => {
                let v: u8 = item.extract()?;
                out.push(v);
            }
            b's' => {
                let v: i16 = item.extract()?;
                out.extend_from_slice(&v.to_le_bytes());
            }
            b'S' => {
                let v: u16 = item.extract()?;
                out.extend_from_slice(&v.to_le_bytes());
            }
            b'i' => {
                let v: i32 = item.extract()?;
                out.extend_from_slice(&v.to_le_bytes());
            }
            b'I' => {
                let v: u32 = item.extract()?;
                out.extend_from_slice(&v.to_le_bytes());
            }
            b'f' => {
                let v: f64 = item.extract()?;
                out.extend_from_slice(&(v as f32).to_le_bytes());
            }
            _ => unreachable!(),
        }
    }
    Ok(out)
}

/// Extract an integer from `value`, truncating Python `float` values to match pysam's
/// `set_tag(tag, float_val, value_type='i')` behavior.
fn extract_int_coerce<T: TryFrom<i64>>(value: &Bound<'_, PyAny>) -> PyResult<T> {
    let iv: i64 = if value.is_instance_of::<PyFloat>() {
        let f: f64 = value.extract()?;
        if !f.is_finite() {
            return Err(PyValueError::new_err(
                "cannot convert non-finite float to integer tag",
            ));
        }
        f as i64
    } else {
        value.extract()?
    };
    T::try_from(iv).map_err(|_| {
        PyValueError::new_err(format!("integer value {iv} out of range for BAM aux tag"))
    })
}

/// Encode `(value, value_type)` into `(bam_type_byte, payload_bytes)`.
pub(crate) fn encode_aux_value(
    py: Python<'_>,
    value: &Bound<'_, PyAny>,
    value_type: Option<&str>,
) -> PyResult<(u8, Vec<u8>)> {
    if let Some(vt) = value_type {
        let vb = vt.as_bytes();
        match vb {
            [b'A'] | [b'a'] => {
                let s: String = if value.is_instance_of::<PyBytes>() {
                    String::from_utf8_lossy(value.cast::<PyBytes>()?.as_bytes()).into_owned()
                } else {
                    value.extract()?
                };
                if s.len() != 1 || !s.is_ascii() {
                    return Err(PyValueError::new_err(
                        "A tag value must be a single ASCII character",
                    ));
                }
                Ok((b'A', vec![s.as_bytes()[0]]))
            }
            [b'c'] => {
                let v: i8 = extract_int_coerce(value)?;
                Ok((b'c', vec![v as u8]))
            }
            [b'C'] => {
                let v: u8 = extract_int_coerce(value)?;
                Ok((b'C', vec![v]))
            }
            [b's'] => {
                let v: i16 = extract_int_coerce(value)?;
                Ok((b's', v.to_le_bytes().to_vec()))
            }
            [b'S'] => {
                let v: u16 = extract_int_coerce(value)?;
                Ok((b'S', v.to_le_bytes().to_vec()))
            }
            [b'i'] => {
                let v: i32 = extract_int_coerce(value)?;
                Ok((b'i', v.to_le_bytes().to_vec()))
            }
            [b'I'] => {
                let v: u32 = extract_int_coerce(value)?;
                Ok((b'I', v.to_le_bytes().to_vec()))
            }
            [b'f'] => {
                let v: f64 = value.extract()?;
                Ok((b'f', (v as f32).to_le_bytes().to_vec()))
            }
            [b'd'] => {
                let v: f64 = value.extract()?;
                Ok((b'd', v.to_le_bytes().to_vec()))
            }
            [b'Z'] | [b'H'] => {
                let mut bytes: Vec<u8> = if let Ok(b) = value.cast::<PyBytes>() {
                    b.as_bytes().to_vec()
                } else {
                    value.extract::<String>()?.into_bytes()
                };
                if bytes.contains(&0) {
                    return Err(PyValueError::new_err("string tag cannot contain NUL byte"));
                }
                bytes.push(0);
                Ok((vb[0], bytes))
            }
            [b'B'] => {
                let payload = encode_b_array(py, value, None)?;
                Ok((b'B', payload))
            }
            [b'B', sub] if b_subtype_info(*sub).is_some() => {
                let payload = encode_b_array(py, value, Some(*sub))?;
                Ok((b'B', payload))
            }
            _ => Err(PyValueError::new_err(format!("invalid value_type: {vt:?}"))),
        }
    } else if value.is_instance_of::<PyBool>() {
        let v: bool = value.extract()?;
        Ok((b'C', vec![u8::from(v)]))
    } else if value.is_instance_of::<PyInt>() {
        let v: i64 = value.extract()?;
        infer_int_type(v)
    } else if value.is_instance_of::<PyFloat>() {
        let v: f64 = value.extract()?;
        Ok((b'f', (v as f32).to_le_bytes().to_vec()))
    } else if let Ok(s) = value.cast::<PyString>() {
        let mut bytes = s.to_str()?.as_bytes().to_vec();
        if bytes.contains(&0) {
            return Err(PyValueError::new_err("string tag cannot contain NUL byte"));
        }
        bytes.push(0);
        Ok((b'Z', bytes))
    } else if let Ok(b) = value.cast::<PyBytes>() {
        let mut bytes = b.as_bytes().to_vec();
        if bytes.contains(&0) {
            return Err(PyValueError::new_err("string tag cannot contain NUL byte"));
        }
        bytes.push(0);
        Ok((b'Z', bytes))
    } else {
        let arr_cls = array_type(py)?;
        if value.is_instance(arr_cls)?
            || value.is_instance_of::<PyList>()
            || value.is_instance_of::<PyTuple>()
        {
            let payload = encode_b_array(py, value, None)?;
            Ok((b'B', payload))
        } else {
            Err(PyTypeError::new_err(format!(
                "unsupported tag value type: {}",
                value.get_type().name()?
            )))
        }
    }
}

pub(crate) fn get_tag(
    py: Python<'_>,
    bam: &Bam,
    tag: &str,
    with_value_type: bool,
) -> PyResult<Py<PyAny>> {
    let key = parse_tag_name(tag)?;
    let aux = bam.aux();
    let idx = aux_get(aux, key)
        .map_err(|_| PyValueError::new_err("corrupted aux data"))?
        .ok_or_else(|| PyKeyError::new_err(format!("tag '{tag}' not present")))?;
    let (val, typ) = decode_aux_value(py, &aux[idx..])?;
    if with_value_type {
        Ok((val, typ).into_pyobject(py)?.into_any().unbind())
    } else {
        Ok(val)
    }
}

pub(crate) fn has_tag(bam: &Bam, tag: &str) -> PyResult<bool> {
    let key = parse_tag_name(tag)?;
    Ok(bam.aux_get(&key).is_some())
}

pub(crate) fn set_tag(
    py: Python<'_>,
    bam: &mut Bam,
    tag: &str,
    value: &Bound<'_, PyAny>,
    value_type: Option<&str>,
    replace: bool,
) -> PyResult<()> {
    let key = parse_tag_name(tag)?;
    if value.is_none() {
        bam.aux_del(&key);
        return Ok(());
    }
    let (typ, payload) = encode_aux_value(py, value, value_type)?;
    if replace {
        bam.aux_del(&key);
    }
    bam.aux_append(&key, typ, &payload);
    Ok(())
}

pub(crate) fn get_tags(py: Python<'_>, bam: &Bam, with_value_type: bool) -> PyResult<Py<PyList>> {
    let aux = bam.aux();
    let out = PyList::empty(py);
    let mut s = 0usize;
    while aux.len().saturating_sub(s) >= 3 {
        let tag_str = format!("{}{}", aux[s] as char, aux[s + 1] as char);
        let end =
            skip_aux(aux, s + 2).ok_or_else(|| PyValueError::new_err("corrupted aux data"))?;
        let (val, typ) = decode_aux_value(py, &aux[s + 2..end])?;
        if with_value_type {
            // Match pysam 0.24.1: `get_tags(with_value_type=True)` reports `"B"` for array tags,
            // while `get_tag(tag, with_value_type=True)` reports `"B" + subtype` (e.g. `"Bi"`).
            let short_typ = if typ.starts_with('B') {
                "B".to_string()
            } else {
                typ
            };
            out.append((tag_str, val, short_typ))?;
        } else {
            out.append((tag_str, val))?;
        }
        s = end;
    }
    Ok(out.unbind())
}

pub(crate) fn set_tags(py: Python<'_>, bam: &mut Bam, tags: &Bound<'_, PyAny>) -> PyResult<()> {
    let mut staged = bam.clone();
    let target = bam;
    let bam = &mut staged;
    // Clear existing aux bytes first, matching pysam's `set_tags`.
    let aux_len = bam.aux().len();
    if aux_len > 0 {
        let new_len = bam.data.len() - aux_len;
        bam.data.truncate(new_len);
    }
    if tags.is_none() {
        *target = staged;
        return Ok(());
    }
    for entry in tags.try_iter()? {
        let entry = entry?;
        let tup = entry.cast::<PyTuple>()?;
        let n = tup.len();
        if n != 2 && n != 3 {
            return Err(PyValueError::new_err(
                "each tag entry must be a (tag, value) or (tag, value, value_type) tuple",
            ));
        }
        let tag: String = tup.get_item(0)?.extract()?;
        let val = tup.get_item(1)?;
        let vt: Option<String> = if n == 3 {
            let item = tup.get_item(2)?;
            if item.is_none() {
                None
            } else {
                Some(item.extract()?)
            }
        } else {
            None
        };
        set_tag(py, bam, &tag, &val, vt.as_deref(), false)?;
    }
    *target = staged;
    Ok(())
}

/// Format all aux tags on `bam` as tab-separated SAM fields (each prefixed with nothing).
pub(crate) fn all_aux_sam_fields(bam: &Bam) -> PyResult<Vec<String>> {
    let aux = bam.aux();
    let mut out = Vec::new();
    let mut s = 0usize;
    while aux.len().saturating_sub(s) >= 3 {
        let tag = [aux[s], aux[s + 1]];
        let end =
            skip_aux(aux, s + 2).ok_or_else(|| PyValueError::new_err("corrupted aux data"))?;
        out.push(format_aux_sam(&tag, &aux[s + 2..end])?);
        s = end;
    }
    Ok(out)
}
