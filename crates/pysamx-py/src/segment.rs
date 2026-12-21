//! `AlignedSegment` PyO3 binding (Phase 1A).

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};
use std::io::Cursor;
use std::sync::Arc;

use noodles::sam;
use noodles::sam::alignment::RecordBuf;
use pyo3::exceptions::{PyAssertionError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes, PyDict, PyList, PyTuple, PyType};
use samx_core::header::Header;
use samx_core::pileup::bam::{Bam, SEQ_NT16_STR, SEQ_NT16_TABLE, cigar_type};
use samx_core::pileup::mods::{BaseMod, ModState};

use crate::header::{PyAlignmentHeader, header_from_state};
use crate::shared::{
    bam_to_disk_bytes, build_bam, empty_bam, io_err, reg2bin, sam_record_buf_to_bam,
};
use crate::tags::{
    all_aux_sam_fields, get_tag, get_tags, has_tag, py_uint8_array, py_uint32_array, set_tag,
    set_tags,
};

const BAM_FPAIRED: u16 = 0x1;
const BAM_FPROPER_PAIR: u16 = 0x2;
const BAM_FUNMAP: u16 = 0x4;
const BAM_FMUNMAP: u16 = 0x8;
const BAM_FREVERSE: u16 = 0x10;
const BAM_FMREVERSE: u16 = 0x20;
const BAM_FREAD1: u16 = 0x40;
const BAM_FREAD2: u16 = 0x80;
const BAM_FSECONDARY: u16 = 0x100;
const BAM_FQCFAIL: u16 = 0x200;
const BAM_FDUP: u16 = 0x400;
const BAM_FSUPPLEMENTARY: u16 = 0x800;

const CIGAR_OPS: &[u8; 10] = b"MIDNSHP=XB";

#[pyclass(subclass, name = "AlignedSegment", module = "pysamx")]
#[derive(Clone)]
pub struct PyAlignedSegment {
    pub(crate) bam: Bam,
    pub(crate) header: Option<Arc<Header>>,
}

impl PyAlignedSegment {
    pub(crate) fn from_bam(bam: Bam, header: Option<Arc<Header>>) -> Self {
        Self { bam, header }
    }

    #[allow(dead_code)]
    pub(crate) fn from_raw(raw: Vec<u8>, header: Option<Arc<Header>>) -> PyResult<Self> {
        let mut bam = Bam::default();
        bam.load(raw).map_err(io_err)?;
        Ok(Self { bam, header })
    }

    pub(crate) fn empty(header: Option<Arc<Header>>) -> Self {
        Self {
            bam: empty_bam(),
            header,
        }
    }

    pub(crate) fn bam(&self) -> &Bam {
        &self.bam
    }

    fn set_flag_bit(&mut self, bit: u16, val: bool) {
        let cur = self.bam.flag();
        let next = if val { cur | bit } else { cur & !bit };
        self.set_flag_raw(next);
    }

    fn set_flag_raw(&mut self, flag: u16) {
        self.bam.data[14..16].copy_from_slice(&flag.to_le_bytes());
        self.refresh_bin();
    }

    fn refresh_bin(&mut self) {
        let pos = self.bam.pos();
        let bin = if pos < 0 {
            4680u16
        } else {
            reg2bin(pos, self.bam.endpos())
        };
        self.bam.data[10..12].copy_from_slice(&bin.to_le_bytes());
    }

    fn rebuild(
        &mut self,
        qname: &[u8],
        cigar: &[u32],
        seq_packed: &[u8],
        l_seq: usize,
        qual: &[u8],
    ) -> PyResult<()> {
        let b = build_bam(
            self.bam.tid(),
            self.bam.pos(),
            self.bam.mapq(),
            self.bam.flag(),
            self.bam.mtid(),
            self.bam.mpos(),
            self.bam.isize(),
            qname,
            cigar,
            seq_packed,
            l_seq,
            qual,
            self.bam.aux(),
        )
        .map_err(io_err)?;
        self.bam = b;
        Ok(())
    }

    fn decoded_seq(&self) -> Option<String> {
        let n = self.bam.l_qseq();
        if n == 0 {
            return None;
        }
        let mut s = Vec::with_capacity(n);
        for i in 0..n {
            s.push(SEQ_NT16_STR[self.bam.seqi(i) as usize]);
        }
        Some(String::from_utf8(s).expect("SEQ_NT16_STR is ASCII"))
    }

    fn has_qual(&self) -> bool {
        let q = self.bam.qual();
        !q.is_empty() && q[0] != 0xff
    }

    fn qual_slice_bounds(&self) -> (usize, usize) {
        if self.bam.cigar.is_empty() {
            return (0, self.bam.l_qseq());
        }
        let total = if self.bam.l_qseq() > 0 {
            self.bam.l_qseq()
        } else {
            self.bam
                .cigar
                .iter()
                .filter(|&&c| cigar_type(c & 0xf) & 1 != 0)
                .map(|&c| (c >> 4) as usize)
                .sum()
        };
        if total == 0 {
            return (0, 0);
        }
        let start = leading_soft_clip(&self.bam.cigar).min(total);
        let trailing = trailing_soft_clip(&self.bam.cigar).min(total - start);
        (start, total - trailing)
    }

    fn validate_tid(&self, tid: i32) -> PyResult<()> {
        if tid == -1 {
            return Ok(());
        }
        if tid < -1 {
            return Err(PyValueError::new_err(format!("invalid reference id {tid}")));
        }
        if let Some(ref hdr) = self.header {
            let n = hdr.parsed().reference_sequences().len();
            if (tid as usize) >= n {
                return Err(PyValueError::new_err(format!(
                    "reference id {tid} does not exist in header"
                )));
            }
        }
        Ok(())
    }

    fn ref_name_for_tid(&self, tid: i32) -> PyResult<Option<String>> {
        if tid < 0 {
            return Ok(None);
        }
        let Some(ref hdr) = self.header else {
            return Err(PyValueError::new_err(
                "segment has no header associated with it",
            ));
        };
        let refs = hdr.parsed().reference_sequences();
        let (name, _) = refs
            .get_index(tid as usize)
            .ok_or_else(|| PyValueError::new_err(format!("invalid reference_id {tid}")))?;
        Ok(Some(String::from_utf8_lossy(name.as_ref()).into_owned()))
    }

    fn tid_for_ref_name(&self, name: Option<&str>) -> PyResult<i32> {
        let Some(name) = name else {
            return Ok(-1);
        };
        if name == "*" {
            return Ok(-1);
        }
        let Some(ref hdr) = self.header else {
            return Err(PyValueError::new_err(
                "segment has no header associated with it",
            ));
        };
        match hdr
            .parsed()
            .reference_sequences()
            .get_index_of(name.as_bytes())
        {
            Some(i) => Ok(i as i32),
            None => Err(PyValueError::new_err(format!(
                "invalid reference name '{name}'"
            ))),
        }
    }

    fn md_tag_bytes(&self) -> PyResult<&[u8]> {
        let md = self
            .bam
            .aux_get(b"MD")
            .ok_or_else(|| PyValueError::new_err("MD tag not present"))?;
        if md.is_empty() {
            return Err(PyValueError::new_err("MD tag not present"));
        }
        match md[0] {
            b'Z' => {
                let s = &md[1..];
                let end = s.iter().position(|&b| b == 0).unwrap_or(s.len());
                Ok(&s[..end])
            }
            b'A' if md.len() >= 2 => Ok(&md[1..2]),
            _ => Err(PyTypeError::new_err("MD tag is not a string")),
        }
    }

    fn modified_bases_impl(&self, py: Python<'_>, forward: bool) -> PyResult<Option<Py<PyDict>>> {
        let dict = PyDict::new(py);
        if self.bam.aux_get(b"MM").is_none() && self.bam.aux_get(b"Mm").is_none() {
            return Ok(Some(dict.unbind()));
        }
        let mut state = ModState::default();
        if state.parse(&self.bam).is_err() {
            return Ok(None);
        }
        let l_qseq = self.bam.l_qseq();
        // ModState validates syntax but does not reject forward MM deltas that
        // run beyond the last canonical base. Validate every group before
        // exposing any partial result.
        let mm = self
            .bam
            .aux_get(b"MM")
            .or_else(|| self.bam.aux_get(b"Mm"))
            .expect("MM checked");
        for group in mm[1..]
            .split(|&b| b == b';' || b == 0)
            .filter(|g| !g.is_empty())
        {
            let Some(comma) = group.iter().position(|&b| b == b',') else {
                continue;
            };
            let code = match group[0] {
                b'A' => 1,
                b'C' => 2,
                b'G' => 4,
                b'T' | b'U' => 8,
                b'N' => 15,
                _ => return Ok(None),
            };
            let code = if self.bam.flag() & BAM_FREVERSE != 0 {
                match code {
                    1 => 8,
                    2 => 4,
                    4 => 2,
                    8 => 1,
                    c => c,
                }
            } else {
                code
            };
            let available = if code == 15 {
                l_qseq
            } else {
                (0..l_qseq).filter(|&i| self.bam.seqi(i) == code).count()
            };
            let mut used = 0usize;
            for delta in group[comma + 1..].split(|&b| b == b',') {
                let delta = std::str::from_utf8(delta)
                    .ok()
                    .and_then(|d| d.parse::<usize>().ok());
                let Some(next) = delta
                    .and_then(|d| d.checked_add(1))
                    .and_then(|d| used.checked_add(d))
                else {
                    return Ok(None);
                };
                if next > available {
                    return Ok(None);
                }
                used = next;
            }
        }
        let is_rev = self.bam.flag() & BAM_FREVERSE != 0;
        let mut buf: Vec<BaseMod> = Vec::new();
        // BTreeMap keeps deterministic key order.
        #[derive(Eq, PartialEq, Ord, PartialOrd)]
        enum ModKey {
            Char(u8, u8, char),
            Chebi(u8, u8, i32),
        }
        let mut grouped: BTreeMap<ModKey, Vec<(usize, i32)>> = BTreeMap::new();
        for qpos in 0..l_qseq {
            if state.next_pos(&self.bam, &mut buf).is_err() {
                return Ok(None);
            }
            let reported_pos = if forward && is_rev {
                l_qseq - 1 - qpos
            } else {
                qpos
            };
            for m in &buf {
                // Match pysam 0.24.1:
                // - `modified_bases`: strand is flipped on reverse-aligned reads (ref strand)
                // - `modified_bases_forward`: strand is read-forward MM strand
                let strand = if !forward && is_rev {
                    m.strand ^ 1
                } else {
                    m.strand
                };
                let key = if m.modified_base < 0 {
                    ModKey::Chebi(m.canonical_base, strand, -m.modified_base)
                } else {
                    ModKey::Char(m.canonical_base, strand, m.modified_base as u8 as char)
                };
                grouped.entry(key).or_default().push((reported_pos, m.qual));
            }
        }
        for (key, entries) in grouped {
            let py_key: Py<PyAny> = match key {
                ModKey::Char(cb, st, mc) => {
                    let cbs = (cb as char).to_string();
                    let mcs = mc.to_string();
                    (cbs, st, mcs).into_pyobject(py)?.into_any().unbind()
                }
                ModKey::Chebi(cb, st, code) => {
                    let cbs = (cb as char).to_string();
                    (cbs, st, code).into_pyobject(py)?.into_any().unbind()
                }
            };
            let py_val = PyList::new(py, entries)?;
            dict.set_item(py_key, py_val)?;
        }
        Ok(Some(dict.unbind()))
    }
}

fn leading_soft_clip(cigar: &[u32]) -> usize {
    let mut n = 0usize;
    for &c in cigar {
        match c & 0xf {
            5 | 6 => continue, // H, P
            4 => n += (c >> 4) as usize,
            _ => break,
        }
    }
    n
}

fn trailing_soft_clip(cigar: &[u32]) -> usize {
    let mut n = 0usize;
    for &c in cigar.iter().rev() {
        match c & 0xf {
            5 | 6 => continue, // H, P
            4 => n += (c >> 4) as usize,
            _ => break,
        }
    }
    n
}

fn pack_seq(seq: &str) -> Vec<u8> {
    let bytes = seq.as_bytes();
    let mut packed = vec![0u8; bytes.len().div_ceil(2)];
    for (i, &b) in bytes.iter().enumerate() {
        let code = SEQ_NT16_TABLE[b as usize];
        packed[i >> 1] |= code << ((!i & 1) << 2);
    }
    packed
}

fn parse_cigar_string(s: &str) -> PyResult<Vec<u32>> {
    if s.is_empty() || s == "*" {
        return Ok(Vec::new());
    }
    let bytes = s.as_bytes();
    let mut i = 0usize;
    let mut out = Vec::new();
    while i < bytes.len() {
        let start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == start || i >= bytes.len() {
            return Err(PyValueError::new_err(format!(
                "invalid CIGAR string: {s:?}"
            )));
        }
        let len: u32 = s[start..i]
            .parse()
            .map_err(|_| PyValueError::new_err(format!("invalid CIGAR length in {s:?}")))?;
        if len >= (1 << 28) {
            return Err(PyValueError::new_err(
                "CIGAR operation length exceeds 28 bits",
            ));
        }
        let op_byte = bytes[i];
        i += 1;
        let op = CIGAR_OPS
            .iter()
            .position(|&c| c == op_byte)
            .ok_or_else(|| {
                PyValueError::new_err(format!("invalid CIGAR op '{}' in {s:?}", op_byte as char))
            })? as u32;
        out.push((len << 4) | op);
    }
    Ok(out)
}

fn format_cigar_string(cigar: &[u32]) -> Option<String> {
    if cigar.is_empty() {
        return None;
    }
    let mut out = String::with_capacity(cigar.len() * 3);
    for &c in cigar {
        let len = c >> 4;
        let op = (c & 0xf) as usize;
        if op >= CIGAR_OPS.len() {
            continue;
        }
        out.push_str(&len.to_string());
        out.push(CIGAR_OPS[op] as char);
    }
    Some(out)
}

fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'a' => b't',
        b'C' => b'G',
        b'c' => b'g',
        b'G' => b'C',
        b'g' => b'c',
        b'T' | b'U' => b'A',
        b't' | b'u' => b'a',
        b'M' => b'K',
        b'm' => b'k',
        b'R' => b'Y',
        b'r' => b'y',
        b'W' => b'W',
        b'w' => b'w',
        b'S' => b'S',
        b's' => b's',
        b'Y' => b'R',
        b'y' => b'r',
        b'K' => b'M',
        b'k' => b'm',
        b'V' => b'B',
        b'v' => b'b',
        b'H' => b'D',
        b'h' => b'd',
        b'D' => b'H',
        b'd' => b'h',
        b'B' => b'V',
        b'b' => b'v',
        b'N' => b'N',
        b'n' => b'n',
        b'=' => b'=',
        other => other,
    }
}

/// Tokenized MD:Z tag stream producing per-aligned-reference-base entries.
enum MdEvent {
    /// Matching base (true -> use query base uppercase).
    Match,
    /// Mismatch base (reference base byte, emitted lowercase in `get_aligned_pairs(with_seq=True)`).
    Mismatch(u8),
    /// Deletion base (reference base byte).
    Deletion(u8),
}

fn expand_md(md: &[u8]) -> PyResult<Vec<MdEvent>> {
    let mut out = Vec::new();
    let mut i = 0usize;
    while i < md.len() {
        if md[i].is_ascii_digit() {
            let start = i;
            while i < md.len() && md[i].is_ascii_digit() {
                i += 1;
            }
            let n: usize = std::str::from_utf8(&md[start..i])
                .map_err(|_| PyValueError::new_err("invalid MD tag"))?
                .parse()
                .map_err(|_| PyValueError::new_err("invalid MD tag"))?;
            for _ in 0..n {
                out.push(MdEvent::Match);
            }
        } else if md[i] == b'^' {
            i += 1;
            while i < md.len() && md[i].is_ascii_alphabetic() {
                out.push(MdEvent::Deletion(md[i]));
                i += 1;
            }
        } else if md[i].is_ascii_alphabetic() {
            out.push(MdEvent::Mismatch(md[i]));
            i += 1;
        } else {
            return Err(PyValueError::new_err(format!(
                "invalid character '{}' in MD tag",
                md[i] as char
            )));
        }
    }
    Ok(out)
}

#[pymethods]
impl PyAlignedSegment {
    #[new]
    #[pyo3(signature = (header=None))]
    fn new(header: Option<&Bound<'_, PyAlignmentHeader>>) -> Self {
        Self::empty(header.map(|h| h.borrow().arc()))
    }

    // ---- header & bin ----

    #[getter]
    fn header(&self) -> Option<PyAlignmentHeader> {
        self.header
            .as_ref()
            .map(|h| PyAlignmentHeader::from_arc(Arc::clone(h)))
    }

    #[setter]
    fn set_header(&mut self, header: Option<&Bound<'_, PyAlignmentHeader>>) {
        self.header = header.map(|h| h.borrow().arc());
    }

    #[getter]
    fn bin(&self) -> u16 {
        u16::from_le_bytes([self.bam.data[10], self.bam.data[11]])
    }

    #[setter]
    fn set_bin(&mut self, val: u16) {
        self.bam.data[10..12].copy_from_slice(&val.to_le_bytes());
    }

    // ---- core record fields ----

    #[getter]
    fn query_name(&self) -> Option<String> {
        let q = self.bam.qname();
        if q.is_empty() {
            None
        } else {
            Some(String::from_utf8_lossy(q).into_owned())
        }
    }

    #[setter]
    fn set_query_name(&mut self, name: Option<&str>) -> PyResult<()> {
        let qname = name.unwrap_or("").as_bytes();
        let cigar = self.bam.cigar.clone();
        let seq = self.bam.seq().to_vec();
        let l_seq = self.bam.l_qseq();
        let qual = self.bam.qual().to_vec();
        self.rebuild(qname, &cigar, &seq, l_seq, &qual)
    }

    #[getter]
    fn qname(&self) -> Option<String> {
        self.query_name()
    }

    #[setter]
    fn set_qname(&mut self, name: Option<&str>) -> PyResult<()> {
        self.set_query_name(name)
    }

    #[getter]
    fn flag(&self) -> u16 {
        self.bam.flag()
    }

    #[setter]
    fn set_flag(&mut self, val: u16) {
        self.set_flag_raw(val);
    }

    #[getter]
    fn reference_id(&self) -> i32 {
        self.bam.tid()
    }

    #[setter]
    fn set_reference_id(&mut self, tid: i32) -> PyResult<()> {
        self.validate_tid(tid)?;
        self.bam.data[0..4].copy_from_slice(&tid.to_le_bytes());
        Ok(())
    }

    #[getter]
    fn tid(&self) -> i32 {
        self.reference_id()
    }

    #[setter]
    fn set_tid(&mut self, tid: i32) -> PyResult<()> {
        self.set_reference_id(tid)
    }

    #[getter]
    fn rname(&self) -> i32 {
        self.reference_id()
    }

    #[setter]
    fn set_rname(&mut self, tid: i32) -> PyResult<()> {
        self.set_reference_id(tid)
    }

    #[getter]
    fn reference_name(&self) -> PyResult<Option<String>> {
        self.ref_name_for_tid(self.bam.tid())
    }

    #[setter]
    fn set_reference_name(&mut self, name: Option<&str>) -> PyResult<()> {
        let tid = self.tid_for_ref_name(name)?;
        self.set_reference_id(tid)
    }

    #[getter]
    fn reference_start(&self) -> i64 {
        self.bam.pos()
    }

    #[setter]
    fn set_reference_start(&mut self, pos: i64) {
        let clamped = pos.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;
        self.bam.data[4..8].copy_from_slice(&clamped.to_le_bytes());
        let mpos = self.bam.mpos();
        let tlen = self.bam.isize();
        self.bam.set_wide(pos, mpos, tlen);
        self.refresh_bin();
    }

    #[getter]
    fn pos(&self) -> i64 {
        self.reference_start()
    }

    #[setter]
    fn set_pos(&mut self, pos: i64) {
        self.set_reference_start(pos);
    }

    #[getter]
    fn reference_length(&self) -> Option<i64> {
        if self.bam.flag() & BAM_FUNMAP != 0 || self.bam.cigar.is_empty() {
            return None;
        }
        let rlen = self.bam.rlen();
        Some(rlen.max(1))
    }

    #[getter]
    fn alen(&self) -> Option<i64> {
        self.reference_length()
    }

    #[getter]
    fn reference_end(&self) -> Option<i64> {
        let rlen = self.reference_length()?;
        let pos = self.bam.pos();
        if pos < 0 { None } else { Some(pos + rlen) }
    }

    #[getter]
    fn aend(&self) -> Option<i64> {
        self.reference_end()
    }

    #[getter]
    fn mapping_quality(&self) -> u8 {
        self.bam.mapq()
    }

    #[setter]
    fn set_mapping_quality(&mut self, q: u8) {
        self.bam.set_mapq(q);
    }

    #[getter]
    fn mapq(&self) -> u8 {
        self.mapping_quality()
    }

    #[setter]
    fn set_mapq(&mut self, q: u8) {
        self.set_mapping_quality(q);
    }

    #[getter]
    fn next_reference_id(&self) -> i32 {
        self.bam.mtid()
    }

    #[setter]
    fn set_next_reference_id(&mut self, mtid: i32) -> PyResult<()> {
        self.validate_tid(mtid)?;
        self.bam.data[20..24].copy_from_slice(&mtid.to_le_bytes());
        Ok(())
    }

    #[getter]
    fn mrnm(&self) -> i32 {
        self.next_reference_id()
    }

    #[setter]
    fn set_mrnm(&mut self, mtid: i32) -> PyResult<()> {
        self.set_next_reference_id(mtid)
    }

    #[getter]
    fn next_reference_name(&self) -> PyResult<Option<String>> {
        self.ref_name_for_tid(self.bam.mtid())
    }

    #[setter]
    fn set_next_reference_name(&mut self, name: Option<&str>) -> PyResult<()> {
        let mtid = if name == Some("=") {
            self.bam.tid()
        } else {
            self.tid_for_ref_name(name)?
        };
        self.set_next_reference_id(mtid)
    }

    #[getter]
    fn next_reference_start(&self) -> i64 {
        self.bam.mpos()
    }

    #[setter]
    fn set_next_reference_start(&mut self, mpos: i64) {
        let clamped = mpos.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;
        self.bam.data[24..28].copy_from_slice(&clamped.to_le_bytes());
        let pos = self.bam.pos();
        let tlen = self.bam.isize();
        self.bam.set_wide(pos, mpos, tlen);
    }

    #[getter]
    fn mpos(&self) -> i64 {
        self.next_reference_start()
    }

    #[setter]
    fn set_mpos(&mut self, mpos: i64) {
        self.set_next_reference_start(mpos);
    }

    #[getter]
    fn template_length(&self) -> i64 {
        self.bam.isize()
    }

    #[setter]
    fn set_template_length(&mut self, tlen: i64) {
        let clamped = tlen.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32;
        self.bam.data[28..32].copy_from_slice(&clamped.to_le_bytes());
        let pos = self.bam.pos();
        let mpos = self.bam.mpos();
        self.bam.set_wide(pos, mpos, tlen);
    }

    #[getter]
    fn tlen(&self) -> i64 {
        self.template_length()
    }

    #[setter]
    fn set_tlen(&mut self, tlen: i64) {
        self.set_template_length(tlen);
    }

    // ---- CIGAR ----

    #[getter]
    fn cigartuples(&self) -> Option<Vec<(u32, u32)>> {
        if self.bam.cigar.is_empty() {
            return None;
        }
        Some(self.bam.cigar.iter().map(|&c| (c & 0xf, c >> 4)).collect())
    }

    #[setter]
    fn set_cigartuples(&mut self, tuples: Option<Vec<(u32, u32)>>) -> PyResult<()> {
        let cigar: Vec<u32> = match tuples {
            None => Vec::new(),
            Some(ts) => {
                let mut v = Vec::with_capacity(ts.len());
                for (op, len) in ts {
                    if op > 9 {
                        return Err(PyValueError::new_err(format!("invalid CIGAR op {op}")));
                    }
                    if len >= (1 << 28) {
                        return Err(PyValueError::new_err(format!(
                            "CIGAR length {len} too large"
                        )));
                    }
                    v.push((len << 4) | op);
                }
                v
            }
        };
        let qname = self.bam.qname().to_vec();
        let seq = self.bam.seq().to_vec();
        let l_seq = self.bam.l_qseq();
        let qual = self.bam.qual().to_vec();
        self.rebuild(&qname, &cigar, &seq, l_seq, &qual)
    }

    #[getter]
    fn cigar(&self) -> Option<Vec<(u32, u32)>> {
        Some(self.cigartuples().unwrap_or_default())
    }

    #[setter]
    fn set_cigar(&mut self, tuples: Option<Vec<(u32, u32)>>) -> PyResult<()> {
        self.set_cigartuples(tuples)
    }

    #[getter]
    fn cigarstring(&self) -> Option<String> {
        format_cigar_string(&self.bam.cigar)
    }

    #[setter]
    fn set_cigarstring(&mut self, s: Option<&str>) -> PyResult<()> {
        let cigar = match s {
            None => Vec::new(),
            Some(st) => parse_cigar_string(st)?,
        };
        let qname = self.bam.qname().to_vec();
        let seq = self.bam.seq().to_vec();
        let l_seq = self.bam.l_qseq();
        let qual = self.bam.qual().to_vec();
        self.rebuild(&qname, &cigar, &seq, l_seq, &qual)
    }

    fn get_cigar_stats(&self, py: Python<'_>) -> PyResult<(Py<PyAny>, Py<PyAny>)> {
        let mut counts = [0u32; 11];
        let mut blocks = [0u32; 11];
        for &c in &self.bam.cigar {
            let op = (c & 0xf) as usize;
            let len = c >> 4;
            if op < 10 {
                counts[op] = counts[op].saturating_add(len);
                blocks[op] = blocks[op].saturating_add(1);
            }
        }
        if let Some(nm) = self.bam.aux_get(b"NM") {
            let v = samx_core::sort::record::aux2i(nm);
            if v > 0 {
                counts[10] = v.min(u32::MAX as i64) as u32;
            }
        }
        Ok((py_uint32_array(py, &counts)?, py_uint32_array(py, &blocks)?))
    }

    // ---- sequence & qualities ----

    #[getter]
    fn query_sequence(&self) -> Option<String> {
        self.decoded_seq()
    }

    #[setter]
    fn set_query_sequence(&mut self, seq: Option<&str>) -> PyResult<()> {
        let qname = self.bam.qname().to_vec();
        let cigar = self.bam.cigar.clone();
        match seq {
            None | Some("*") => self.rebuild(&qname, &cigar, &[], 0, &[]),
            Some(s) => {
                let packed = pack_seq(s);
                let l_seq = s.len();
                let qual = vec![0xffu8; l_seq];
                self.rebuild(&qname, &cigar, &packed, l_seq, &qual)
            }
        }
    }

    #[getter]
    fn seq(&self) -> Option<String> {
        self.query_sequence()
    }

    #[setter]
    fn set_seq(&mut self, seq: Option<&str>) -> PyResult<()> {
        self.set_query_sequence(seq)
    }

    #[getter]
    fn query_qualities(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        if !self.has_qual() {
            return Ok(None);
        }
        Ok(Some(py_uint8_array(py, self.bam.qual())?))
    }

    #[setter]
    fn set_query_qualities(&mut self, quals: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        let l_seq = self.bam.l_qseq();
        match quals {
            None => {
                if l_seq > 0 {
                    self.bam.qual_mut().fill(0xff);
                }
                Ok(())
            }
            Some(obj) => {
                if let Ok(s) = obj.cast::<pyo3::types::PyString>() {
                    return self.set_query_qualities_str(Some(s.to_str()?));
                }
                let vals: Vec<u8> = if let Ok(b) = obj.cast::<PyBytes>() {
                    b.as_bytes().to_vec()
                } else {
                    obj.try_iter()?
                        .map(|item| item?.extract::<u8>())
                        .collect::<PyResult<Vec<u8>>>()?
                };
                if l_seq > 0 && vals.len() != l_seq {
                    return Err(PyValueError::new_err(format!(
                        "quality scores and query sequence have different lengths ({} vs {l_seq})",
                        vals.len()
                    )));
                }
                if l_seq == 0 && !vals.is_empty() {
                    return Err(PyValueError::new_err(
                        "cannot set quality scores without a query sequence",
                    ));
                }
                self.bam.qual_mut().copy_from_slice(&vals);
                Ok(())
            }
        }
    }

    #[getter]
    fn query_qualities_str(&self) -> Option<String> {
        if !self.has_qual() {
            return None;
        }
        let s: String = self
            .bam
            .qual()
            .iter()
            .map(|&q| (q.saturating_add(33)) as char)
            .collect();
        Some(s)
    }

    #[setter]
    fn set_query_qualities_str(&mut self, s: Option<&str>) -> PyResult<()> {
        let l_seq = self.bam.l_qseq();
        match s {
            None | Some("*") | Some("") => {
                if l_seq > 0 {
                    self.bam.qual_mut().fill(0xff);
                }
                Ok(())
            }
            Some(st) => {
                let bytes = st.as_bytes();
                if l_seq > 0 && bytes.len() != l_seq {
                    return Err(PyValueError::new_err(format!(
                        "quality string and query sequence have different lengths ({} vs {l_seq})",
                        bytes.len()
                    )));
                }
                if l_seq == 0 && !bytes.is_empty() {
                    return Err(PyValueError::new_err(
                        "cannot set quality string without a query sequence",
                    ));
                }
                for (dst, &src) in self.bam.qual_mut().iter_mut().zip(bytes.iter()) {
                    *dst = src
                        .checked_sub(33)
                        .ok_or_else(|| PyValueError::new_err("quality ASCII character below 33"))?;
                }
                Ok(())
            }
        }
    }

    #[getter]
    fn qual(&self) -> Option<String> {
        self.query_qualities_str()
    }

    #[setter]
    fn set_qual(&mut self, s: Option<&str>) -> PyResult<()> {
        self.set_query_qualities_str(s)
    }

    #[getter]
    fn query_length(&self) -> usize {
        self.bam.l_qseq()
    }

    #[getter]
    fn query_alignment_start(&self) -> usize {
        self.qual_slice_bounds().0
    }

    #[getter]
    fn qstart(&self) -> usize {
        self.query_alignment_start()
    }

    #[getter]
    fn query_alignment_end(&self) -> usize {
        self.qual_slice_bounds().1
    }

    #[getter]
    fn qend(&self) -> usize {
        self.query_alignment_end()
    }

    #[getter]
    fn query_alignment_length(&self) -> usize {
        let (s, e) = self.qual_slice_bounds();
        e.saturating_sub(s)
    }

    #[getter]
    fn qlen(&self) -> usize {
        self.query_alignment_length()
    }

    #[getter]
    fn query_alignment_sequence(&self) -> Option<String> {
        if self.bam.l_qseq() == 0 {
            return None;
        }
        let (s, e) = self.qual_slice_bounds();
        let mut out = Vec::with_capacity(e.saturating_sub(s));
        for i in s..e {
            out.push(SEQ_NT16_STR[self.bam.seqi(i) as usize]);
        }
        Some(String::from_utf8(out).expect("ASCII"))
    }

    #[getter]
    fn query(&self) -> Option<String> {
        self.query_alignment_sequence()
    }

    #[getter]
    fn query_alignment_qualities(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        if !self.has_qual() {
            return Ok(None);
        }
        let (s, e) = self.qual_slice_bounds();
        Ok(Some(py_uint8_array(py, &self.bam.qual()[s..e])?))
    }

    #[getter]
    fn qqual(&self) -> Option<String> {
        if !self.has_qual() {
            return None;
        }
        let (s, e) = self.qual_slice_bounds();
        let quals = self.bam.qual();
        let s = s.min(quals.len());
        let e = e.min(quals.len());
        Some(
            quals[s..e]
                .iter()
                .map(|&q| (q.saturating_add(33)) as char)
                .collect(),
        )
    }

    #[pyo3(signature = (always = false))]
    fn infer_query_length(&self, always: bool) -> Option<usize> {
        if always {
            return self.infer_read_length();
        }
        if self.bam.cigar.is_empty() {
            return None;
        }
        let q: usize = self
            .bam
            .cigar
            .iter()
            .filter(|&&c| cigar_type(c & 0xf) & 1 != 0)
            .map(|&c| (c >> 4) as usize)
            .sum();
        Some(q)
    }

    fn infer_read_length(&self) -> Option<usize> {
        if self.bam.cigar.is_empty() {
            return None;
        }
        let q: usize = self
            .bam
            .cigar
            .iter()
            .filter(|&&c| {
                let op = c & 0xf;
                cigar_type(op) & 1 != 0 || op == 5 // H
            })
            .map(|&c| (c >> 4) as usize)
            .sum();
        Some(q)
    }

    // ---- flag booleans ----

    #[getter]
    fn is_paired(&self) -> bool {
        self.bam.flag() & BAM_FPAIRED != 0
    }
    #[setter]
    fn set_is_paired(&mut self, v: bool) {
        self.set_flag_bit(BAM_FPAIRED, v);
    }

    #[getter]
    fn is_proper_pair(&self) -> bool {
        self.bam.flag() & BAM_FPROPER_PAIR != 0
    }
    #[setter]
    fn set_is_proper_pair(&mut self, v: bool) {
        self.set_flag_bit(BAM_FPROPER_PAIR, v);
    }

    #[getter]
    fn is_unmapped(&self) -> bool {
        self.bam.flag() & BAM_FUNMAP != 0
    }
    #[setter]
    fn set_is_unmapped(&mut self, v: bool) {
        self.set_flag_bit(BAM_FUNMAP, v);
    }

    #[getter]
    fn is_mapped(&self) -> bool {
        self.bam.flag() & BAM_FUNMAP == 0
    }
    #[setter]
    fn set_is_mapped(&mut self, v: bool) {
        self.set_flag_bit(BAM_FUNMAP, !v);
    }

    #[getter]
    fn mate_is_unmapped(&self) -> bool {
        self.bam.flag() & BAM_FMUNMAP != 0
    }
    #[setter]
    fn set_mate_is_unmapped(&mut self, v: bool) {
        self.set_flag_bit(BAM_FMUNMAP, v);
    }

    #[getter]
    fn mate_is_mapped(&self) -> bool {
        self.bam.flag() & BAM_FMUNMAP == 0
    }
    #[setter]
    fn set_mate_is_mapped(&mut self, v: bool) {
        self.set_flag_bit(BAM_FMUNMAP, !v);
    }

    #[getter]
    fn is_reverse(&self) -> bool {
        self.bam.flag() & BAM_FREVERSE != 0
    }
    #[setter]
    fn set_is_reverse(&mut self, v: bool) {
        self.set_flag_bit(BAM_FREVERSE, v);
    }

    #[getter]
    fn is_forward(&self) -> bool {
        self.bam.flag() & BAM_FREVERSE == 0
    }
    #[setter]
    fn set_is_forward(&mut self, v: bool) {
        self.set_flag_bit(BAM_FREVERSE, !v);
    }

    #[getter]
    fn mate_is_reverse(&self) -> bool {
        self.bam.flag() & BAM_FMREVERSE != 0
    }
    #[setter]
    fn set_mate_is_reverse(&mut self, v: bool) {
        self.set_flag_bit(BAM_FMREVERSE, v);
    }

    #[getter]
    fn mate_is_forward(&self) -> bool {
        self.bam.flag() & BAM_FMREVERSE == 0
    }
    #[setter]
    fn set_mate_is_forward(&mut self, v: bool) {
        self.set_flag_bit(BAM_FMREVERSE, !v);
    }

    #[getter]
    fn is_read1(&self) -> bool {
        self.bam.flag() & BAM_FREAD1 != 0
    }
    #[setter]
    fn set_is_read1(&mut self, v: bool) {
        self.set_flag_bit(BAM_FREAD1, v);
    }

    #[getter]
    fn is_read2(&self) -> bool {
        self.bam.flag() & BAM_FREAD2 != 0
    }
    #[setter]
    fn set_is_read2(&mut self, v: bool) {
        self.set_flag_bit(BAM_FREAD2, v);
    }

    #[getter]
    fn is_secondary(&self) -> bool {
        self.bam.flag() & BAM_FSECONDARY != 0
    }
    #[setter]
    fn set_is_secondary(&mut self, v: bool) {
        self.set_flag_bit(BAM_FSECONDARY, v);
    }

    #[getter]
    fn is_qcfail(&self) -> bool {
        self.bam.flag() & BAM_FQCFAIL != 0
    }
    #[setter]
    fn set_is_qcfail(&mut self, v: bool) {
        self.set_flag_bit(BAM_FQCFAIL, v);
    }

    #[getter]
    fn is_duplicate(&self) -> bool {
        self.bam.flag() & BAM_FDUP != 0
    }
    #[setter]
    fn set_is_duplicate(&mut self, v: bool) {
        self.set_flag_bit(BAM_FDUP, v);
    }

    #[getter]
    fn is_supplementary(&self) -> bool {
        self.bam.flag() & BAM_FSUPPLEMENTARY != 0
    }
    #[setter]
    fn set_is_supplementary(&mut self, v: bool) {
        self.set_flag_bit(BAM_FSUPPLEMENTARY, v);
    }

    // ---- alignment coordinate methods ----

    fn get_blocks(&self) -> Vec<(i64, i64)> {
        if self.bam.cigar.is_empty() {
            return Vec::new();
        }
        let mut rpos = self.bam.pos();
        let mut blocks: Vec<(i64, i64)> = Vec::new();
        for &c in &self.bam.cigar {
            let op = c & 0xf;
            let len = i64::from(c >> 4);
            match op {
                0 | 7 | 8 => {
                    // M, =, X: each operation emits a block (matching pysam 0.24.1 `get_blocks`)
                    blocks.push((rpos, rpos + len));
                    rpos += len;
                }
                2 | 3 => {
                    // D, N: consume reference without emitting a block
                    rpos += len;
                }
                _ => {} // I, S, H, P
            }
        }
        blocks
    }

    fn get_overlap(&self, start: i64, stop: i64) -> Option<i64> {
        if self.bam.cigar.is_empty() {
            return None;
        }
        if stop <= start {
            return Some(0);
        }
        let mut total = 0i64;
        for (bs, be) in self.get_blocks() {
            let lo = bs.max(start);
            let hi = be.min(stop);
            if hi > lo {
                total += hi - lo;
            }
        }
        Some(total)
    }

    #[pyo3(signature = (full_length=false))]
    fn get_reference_positions(&self, py: Python<'_>, full_length: bool) -> PyResult<Py<PyList>> {
        let out = PyList::empty(py);
        if self.bam.cigar.is_empty() {
            return Ok(out.unbind());
        }
        let mut rpos = self.bam.pos();
        for &c in &self.bam.cigar {
            let op = c & 0xf;
            let len = i64::from(c >> 4);
            match op {
                0 | 7 | 8 => {
                    for _ in 0..len {
                        out.append(rpos)?;
                        rpos += 1;
                    }
                }
                1 | 4 => {
                    if full_length {
                        for _ in 0..len {
                            out.append(py.None())?;
                        }
                    }
                }
                2 | 3 => {
                    rpos += len;
                }
                _ => {}
            }
        }
        Ok(out.unbind())
    }

    #[pyo3(signature = (matches_only=false, with_seq=false, with_cigar=false))]
    fn get_aligned_pairs(
        &self,
        py: Python<'_>,
        matches_only: bool,
        with_seq: bool,
        with_cigar: bool,
    ) -> PyResult<Py<PyList>> {
        let out = PyList::empty(py);
        let md_events = if with_seq {
            Some(expand_md(self.md_tag_bytes()?)?)
        } else {
            None
        };
        if self.bam.cigar.is_empty() {
            return Ok(out.unbind());
        }
        let mut md_idx = 0usize;
        let mut qpos = 0usize;
        let mut rpos = self.bam.pos();
        let l_seq = self.bam.l_qseq();
        let seq_base_at = |idx: usize| -> u8 {
            if idx < l_seq {
                SEQ_NT16_STR[self.bam.seqi(idx) as usize]
            } else {
                b'N'
            }
        };

        for &c in &self.bam.cigar {
            let op = c & 0xf;
            let len = (c >> 4) as usize;
            match op {
                0 | 7 | 8 => {
                    for _ in 0..len {
                        if let Some(ref events) = md_events {
                            let base_ch = match events.get(md_idx) {
                                Some(MdEvent::Match) => seq_base_at(qpos).to_ascii_uppercase(),
                                Some(MdEvent::Mismatch(b)) => b.to_ascii_lowercase(),
                                _ => {
                                    return Err(PyAssertionError::new_err(
                                        "Invalid MD tag: MD tag does not match CIGAR",
                                    ));
                                }
                            };
                            md_idx += 1;
                            let bs = (base_ch as char).to_string();
                            if with_cigar {
                                out.append((qpos, rpos, bs, op))?;
                            } else {
                                out.append((qpos, rpos, bs))?;
                            }
                        } else if with_cigar {
                            out.append((qpos, rpos, op))?;
                        } else {
                            out.append((qpos, rpos))?;
                        }
                        qpos += 1;
                        rpos += 1;
                    }
                }
                1 | 4 | 6 => {
                    for _ in 0..len {
                        if !matches_only {
                            match (with_seq, with_cigar) {
                                (true, true) => out.append((qpos, py.None(), py.None(), op))?,
                                (true, false) => out.append((qpos, py.None(), py.None()))?,
                                (false, true) => out.append((qpos, py.None(), op))?,
                                (false, false) => out.append((qpos, py.None()))?,
                            }
                        }
                        qpos += 1;
                    }
                }
                2 => {
                    for _ in 0..len {
                        if let Some(ref events) = md_events {
                            let base_ch = match events.get(md_idx) {
                                Some(MdEvent::Deletion(b)) => *b,
                                _ => {
                                    return Err(PyAssertionError::new_err(
                                        "Invalid MD tag: MD tag does not match CIGAR deletion",
                                    ));
                                }
                            };
                            md_idx += 1;
                            if !matches_only {
                                let bs = (base_ch as char).to_string();
                                if with_cigar {
                                    out.append((py.None(), rpos, bs, op))?;
                                } else {
                                    out.append((py.None(), rpos, bs))?;
                                }
                            }
                        } else if !matches_only {
                            if with_cigar {
                                out.append((py.None(), rpos, op))?;
                            } else {
                                out.append((py.None(), rpos))?;
                            }
                        }
                        rpos += 1;
                    }
                }
                3 => {
                    for _ in 0..len {
                        if !matches_only {
                            match (with_seq, with_cigar) {
                                (true, true) => out.append((py.None(), rpos, py.None(), op))?,
                                (true, false) => out.append((py.None(), rpos, py.None()))?,
                                (false, true) => out.append((py.None(), rpos, op))?,
                                (false, false) => out.append((py.None(), rpos))?,
                            }
                        }
                        rpos += 1;
                    }
                }
                _ => {} // H
            }
        }
        if let Some(ref events) = md_events
            && md_idx != events.len()
        {
            return Err(PyAssertionError::new_err(format!(
                "Invalid MD tag: MD length {} mismatch with CIGAR length {}",
                events.len(),
                md_idx
            )));
        }
        Ok(out.unbind())
    }

    fn get_reference_sequence(&self) -> PyResult<String> {
        if self.bam.cigar.is_empty() {
            return Err(PyValueError::new_err("CIGAR field not present"));
        }
        let events = expand_md(self.md_tag_bytes()?)?;
        let mut out = String::new();
        let mut md_idx = 0usize;
        let mut qpos = 0usize;
        let l_seq = self.bam.l_qseq();
        let seq_base_at = |idx: usize| -> u8 {
            if idx < l_seq {
                SEQ_NT16_STR[self.bam.seqi(idx) as usize]
            } else {
                b'N'
            }
        };
        for &c in &self.bam.cigar {
            let op = c & 0xf;
            let len = (c >> 4) as usize;
            match op {
                0 | 7 | 8 => {
                    for _ in 0..len {
                        match events.get(md_idx) {
                            Some(MdEvent::Match) => {
                                out.push(seq_base_at(qpos).to_ascii_uppercase() as char);
                            }
                            Some(MdEvent::Mismatch(b)) => {
                                out.push(b.to_ascii_lowercase() as char);
                            }
                            _ => {
                                return Err(PyValueError::new_err("MD tag does not match CIGAR"));
                            }
                        }
                        md_idx += 1;
                        qpos += 1;
                    }
                }
                1 | 4 | 6 => qpos += len,
                2 => {
                    for _ in 0..len {
                        match events.get(md_idx) {
                            Some(MdEvent::Deletion(b)) => {
                                out.push(b.to_ascii_uppercase() as char);
                            }
                            _ => {
                                return Err(PyValueError::new_err(
                                    "MD tag does not match CIGAR deletion",
                                ));
                            }
                        }
                        md_idx += 1;
                    }
                }
                _ => {}
            }
        }
        Ok(out)
    }

    fn get_forward_sequence(&self) -> Option<String> {
        let n = self.bam.l_qseq();
        if n == 0 {
            return None;
        }
        let mut out = Vec::with_capacity(n);
        if self.bam.flag() & BAM_FREVERSE != 0 {
            for i in (0..n).rev() {
                out.push(complement_base(SEQ_NT16_STR[self.bam.seqi(i) as usize]));
            }
        } else {
            for i in 0..n {
                out.push(SEQ_NT16_STR[self.bam.seqi(i) as usize]);
            }
        }
        Some(String::from_utf8(out).expect("ASCII"))
    }

    fn get_forward_qualities(&self, py: Python<'_>) -> PyResult<Option<Py<PyAny>>> {
        if !self.has_qual() {
            if self.bam.flag() & BAM_FREVERSE != 0 {
                return Err(PyTypeError::new_err(
                    "'NoneType' object is not subscriptable",
                ));
            }
            return Ok(None);
        }
        if self.bam.flag() & BAM_FREVERSE != 0 {
            let mut rev = self.bam.qual().to_vec();
            rev.reverse();
            Ok(Some(py_uint8_array(py, &rev)?))
        } else {
            Ok(Some(py_uint8_array(py, self.bam.qual())?))
        }
    }

    // ---- auxiliary tags ----

    #[pyo3(signature = (tag, with_value_type=false))]
    fn get_tag(&self, py: Python<'_>, tag: &str, with_value_type: bool) -> PyResult<Py<PyAny>> {
        get_tag(py, &self.bam, tag, with_value_type)
    }

    #[pyo3(signature = (tag, value, value_type=None, replace=true))]
    fn set_tag(
        &mut self,
        py: Python<'_>,
        tag: &str,
        value: &Bound<'_, PyAny>,
        value_type: Option<&str>,
        replace: bool,
    ) -> PyResult<()> {
        set_tag(py, &mut self.bam, tag, value, value_type, replace)
    }

    fn has_tag(&self, tag: &str) -> PyResult<bool> {
        has_tag(&self.bam, tag)
    }

    #[pyo3(signature = (with_value_type=false))]
    fn get_tags(&self, py: Python<'_>, with_value_type: bool) -> PyResult<Py<PyList>> {
        get_tags(py, &self.bam, with_value_type)
    }

    fn set_tags(&mut self, py: Python<'_>, tags: &Bound<'_, PyAny>) -> PyResult<()> {
        set_tags(py, &mut self.bam, tags)
    }

    #[getter]
    fn positions(&self, py: Python<'_>) -> PyResult<Py<PyList>> {
        self.get_reference_positions(py, false)
    }

    #[getter(aligned_pairs)]
    fn aligned_pairs_prop(&self, py: Python<'_>) -> PyResult<Py<PyList>> {
        self.get_aligned_pairs(py, false, false, false)
    }

    #[getter(blocks)]
    fn blocks_prop(&self) -> Vec<(i64, i64)> {
        self.get_blocks()
    }

    #[getter]
    fn rlen(&self) -> usize {
        self.query_length()
    }

    #[getter]
    fn inferred_length(&self) -> Option<usize> {
        self.infer_query_length(false)
    }

    #[getter]
    fn rnext(&self) -> i32 {
        self.next_reference_id()
    }

    #[setter]
    fn set_rnext(&mut self, tid: i32) -> PyResult<()> {
        self.set_next_reference_id(tid)
    }

    #[getter]
    fn pnext(&self) -> i64 {
        self.next_reference_start()
    }

    #[setter]
    fn set_pnext(&mut self, pos: i64) {
        self.set_next_reference_start(pos);
    }

    #[getter]
    fn isize(&self) -> i64 {
        self.template_length()
    }

    #[setter]
    fn set_isize(&mut self, len: i64) {
        self.set_template_length(len);
    }

    fn overlap(&self, start: i64, stop: i64) -> Option<i64> {
        self.get_overlap(start, stop)
    }

    #[pyo3(signature = (htsfile = None))]
    fn tostring(&self, htsfile: Option<&Bound<'_, PyAny>>) -> PyResult<String> {
        let _ = htsfile;
        self.to_string()
    }

    #[getter]
    fn query_alignment_qualities_str(&self) -> Option<String> {
        self.qqual()
    }

    // ---- base modifications ----

    #[getter]
    fn modified_bases(&self, py: Python<'_>) -> PyResult<Option<Py<PyDict>>> {
        self.modified_bases_impl(py, false)
    }

    #[getter]
    fn modified_bases_forward(&self, py: Python<'_>) -> PyResult<Option<Py<PyDict>>> {
        self.modified_bases_impl(py, true)
    }

    // ---- serialization, copy, comparison, pickle ----

    fn to_string(&self) -> PyResult<String> {
        let qname = self.bam.qname();
        let qname_str = if qname.is_empty() {
            "*"
        } else {
            std::str::from_utf8(qname).unwrap_or("*")
        };
        let flag = self.bam.flag();
        let tid = self.bam.tid();
        let rname = if tid < 0 {
            "*".to_string()
        } else if let Some(ref hdr) = self.header {
            hdr.parsed()
                .reference_sequences()
                .get_index(tid as usize)
                .map(|(n, _)| String::from_utf8_lossy(n.as_ref()).into_owned())
                .unwrap_or_else(|| "*".to_string())
        } else {
            "*".to_string()
        };
        let pos_1 = if self.bam.pos() < 0 {
            0
        } else {
            self.bam.pos() + 1
        };
        let mapq = self.bam.mapq();
        let cigar = format_cigar_string(&self.bam.cigar).unwrap_or_else(|| "*".to_string());
        let mtid = self.bam.mtid();
        let rnext = if mtid < 0 {
            "*".to_string()
        } else if mtid == tid {
            "=".to_string()
        } else if let Some(ref hdr) = self.header {
            hdr.parsed()
                .reference_sequences()
                .get_index(mtid as usize)
                .map(|(n, _)| String::from_utf8_lossy(n.as_ref()).into_owned())
                .unwrap_or_else(|| "*".to_string())
        } else {
            "*".to_string()
        };
        let pnext_1 = if self.bam.mpos() < 0 {
            0
        } else {
            self.bam.mpos() + 1
        };
        let tlen = self.bam.isize();
        let seq = self.decoded_seq().unwrap_or_else(|| "*".to_string());
        let qual = self
            .query_qualities_str()
            .unwrap_or_else(|| "*".to_string());

        let mut line = format!(
            "{qname_str}\t{flag}\t{rname}\t{pos_1}\t{mapq}\t{cigar}\t{rnext}\t{pnext_1}\t{tlen}\t{seq}\t{qual}"
        );
        for field in all_aux_sam_fields(&self.bam)? {
            line.push('\t');
            line.push_str(&field);
        }
        Ok(line)
    }

    #[classmethod]
    fn fromstring(
        _cls: &Bound<'_, PyType>,
        sam_line: &str,
        header: &Bound<'_, PyAlignmentHeader>,
    ) -> PyResult<Self> {
        let hdr_arc = header.borrow().arc();
        let mut text = sam_line.trim_end_matches('\n').to_string();
        text.push('\n');
        let mut cursor = Cursor::new(text.as_bytes());
        let mut reader = sam::io::Reader::new(&mut cursor);
        let mut rec = RecordBuf::default();
        let n = reader
            .read_record_buf(hdr_arc.parsed(), &mut rec)
            .map_err(io_err)?;
        if n == 0 {
            return Err(PyValueError::new_err("empty SAM record string"));
        }
        let bam = sam_record_buf_to_bam(&hdr_arc, &rec).map_err(io_err)?;
        Ok(Self::from_bam(bam, Some(hdr_arc)))
    }

    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        let d = PyDict::new(py);
        let qname = self.bam.qname();
        d.set_item(
            "name",
            if qname.is_empty() {
                "*"
            } else {
                std::str::from_utf8(qname).unwrap_or("*")
            },
        )?;
        d.set_item("flag", self.bam.flag().to_string())?;
        let tid = self.bam.tid();
        let rname = if tid < 0 {
            "*".to_string()
        } else if let Some(ref hdr) = self.header {
            hdr.parsed()
                .reference_sequences()
                .get_index(tid as usize)
                .map(|(n, _)| String::from_utf8_lossy(n.as_ref()).into_owned())
                .unwrap_or_else(|| "*".to_string())
        } else {
            "*".to_string()
        };
        d.set_item("ref_name", rname)?;
        let pos_1 = if self.bam.pos() < 0 {
            0
        } else {
            self.bam.pos() + 1
        };
        d.set_item("ref_pos", pos_1.to_string())?;
        d.set_item("map_quality", self.bam.mapq().to_string())?;
        d.set_item(
            "cigar",
            format_cigar_string(&self.bam.cigar).unwrap_or_else(|| "*".to_string()),
        )?;
        let mtid = self.bam.mtid();
        let rnext = if mtid < 0 {
            "*".to_string()
        } else if mtid == tid {
            "=".to_string()
        } else if let Some(ref hdr) = self.header {
            hdr.parsed()
                .reference_sequences()
                .get_index(mtid as usize)
                .map(|(n, _)| String::from_utf8_lossy(n.as_ref()).into_owned())
                .unwrap_or_else(|| "*".to_string())
        } else {
            "*".to_string()
        };
        d.set_item("next_ref_name", rnext)?;
        let pnext_1 = if self.bam.mpos() < 0 {
            0
        } else {
            self.bam.mpos() + 1
        };
        d.set_item("next_ref_pos", pnext_1.to_string())?;
        d.set_item("length", self.bam.isize().to_string())?;
        d.set_item("seq", self.decoded_seq().unwrap_or_else(|| "*".to_string()))?;
        d.set_item(
            "qual",
            self.query_qualities_str()
                .unwrap_or_else(|| "*".to_string()),
        )?;
        let tags = all_aux_sam_fields(&self.bam)?;
        d.set_item("tags", PyList::new(py, tags)?)?;
        Ok(d.unbind())
    }

    #[classmethod]
    fn from_dict(
        cls: &Bound<'_, PyType>,
        sam_dict: &Bound<'_, PyDict>,
        header: &Bound<'_, PyAlignmentHeader>,
    ) -> PyResult<Self> {
        let get_str = |key: &str, default: &str| -> PyResult<String> {
            match sam_dict.get_item(key)? {
                Some(v) => Ok(v.str()?.extract()?),
                None => Ok(default.to_string()),
            }
        };
        let mut line = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            get_str("name", "*")?,
            get_str("flag", "0")?,
            get_str("ref_name", "*")?,
            get_str("ref_pos", "0")?,
            get_str("map_quality", "0")?,
            get_str("cigar", "*")?,
            get_str("next_ref_name", "*")?,
            get_str("next_ref_pos", "0")?,
            get_str("length", "0")?,
            get_str("seq", "*")?,
            get_str("qual", "*")?,
        );
        if let Some(tags) = sam_dict.get_item("tags")? {
            for t in tags.try_iter()? {
                let ts: String = t?.extract()?;
                line.push('\t');
                line.push_str(&ts);
            }
        }
        Self::fromstring(cls, &line, header)
    }

    fn copy(&self) -> Self {
        self.clone()
    }

    fn __copy__(&self) -> Self {
        self.clone()
    }

    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.clone()
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let none = || "None".to_string();
        let rname = |tid| -> PyResult<String> {
            if self.header.is_some() {
                Ok(self
                    .ref_name_for_tid(tid)?
                    .unwrap_or_else(|| "*".to_string()))
            } else if tid < 0 {
                Ok("*".to_string())
            } else {
                Ok(tid.to_string())
            }
        };
        let qualities = match self.query_qualities(py)? {
            Some(q) => q.bind(py).repr()?.extract::<String>()?,
            None => none(),
        };
        let tags = PyList::empty(py);
        for entry in self.get_tags(py, true)?.bind(py).iter() {
            let entry = entry.cast::<PyTuple>()?;
            let tag = entry.get_item(0)?;
            let value = entry.get_item(1)?;
            let kind: String = entry.get_item(2)?.extract()?;
            // pysam's get_tags/str expose scalar uint32 tags through a signed C int,
            // whereas get_tag and the SAM representation retain their unsigned value.
            if kind == "I" {
                tags.append((tag, value.extract::<u32>()? as i32))?;
            } else {
                tags.append((tag, value))?;
            }
        }
        let tags: String = tags.repr()?.extract()?;
        Ok(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.query_name().unwrap_or_else(none),
            self.bam.flag(),
            rname(self.bam.tid())?,
            self.bam.pos() + 1,
            self.bam.mapq(),
            self.cigarstring().unwrap_or_else(none),
            rname(self.bam.mtid())?,
            self.bam.mpos() + 1,
            self.bam.isize(),
            self.query_sequence().unwrap_or_else(none),
            qualities,
            tags
        ))
    }

    fn __repr__(&self) -> String {
        format!(
            "AlignedSegment(query_name={:?}, flag={}, reference_id={}, reference_start={})",
            self.query_name(),
            self.bam.flag(),
            self.bam.tid(),
            self.bam.pos()
        )
    }

    fn compare(&self, other: &Bound<'_, PyAny>) -> PyResult<i32> {
        if other.is_none() {
            return Ok(-1);
        }
        let other_seg = other
            .cast::<PyAlignedSegment>()
            .map_err(|_| PyTypeError::new_err("other must be an AlignedSegment or None"))?;
        let o = other_seg.borrow();
        let ord = self
            .bam
            .pos()
            .cmp(&o.bam.pos())
            .then_with(|| self.bam.tid().cmp(&o.bam.tid()))
            .then_with(|| self.bam.mapq().cmp(&o.bam.mapq()))
            .then_with(|| self.bam.flag().cmp(&o.bam.flag()))
            .then_with(|| self.bam.mtid().cmp(&o.bam.mtid()))
            .then_with(|| self.bam.mpos().cmp(&o.bam.mpos()))
            .then_with(|| self.bam.isize().cmp(&o.bam.isize()))
            .then_with(|| self.bam.qname().cmp(o.bam.qname()))
            .then_with(|| self.bam.cigar.cmp(&o.bam.cigar))
            .then_with(|| self.bam.l_qseq().cmp(&o.bam.l_qseq()))
            .then_with(|| self.bam.seq().cmp(o.bam.seq()))
            .then_with(|| self.bam.qual().cmp(o.bam.qual()))
            .then_with(|| self.bam.aux().cmp(o.bam.aux()));
        Ok(match ord {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        })
    }

    fn __hash__(&self) -> isize {
        let mut h = DefaultHasher::new();
        self.bam.tid().hash(&mut h);
        self.bam.pos().hash(&mut h);
        self.bam.mapq().hash(&mut h);
        self.bam.flag().hash(&mut h);
        self.bam.mtid().hash(&mut h);
        self.bam.mpos().hash(&mut h);
        self.bam.isize().hash(&mut h);
        self.bam.qname().hash(&mut h);
        self.bam.cigar.hash(&mut h);
        self.bam.l_qseq().hash(&mut h);
        self.bam.seq().hash(&mut h);
        self.bam.qual().hash(&mut h);
        self.bam.aux().hash(&mut h);
        let v = h.finish() as isize;
        if v == -1 { -2 } else { v }
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        let Ok(other_seg) = other.cast::<PyAlignedSegment>() else {
            return false;
        };
        let o = other_seg.borrow();
        self.bam.tid() == o.bam.tid()
            && self.bam.pos() == o.bam.pos()
            && self.bam.mapq() == o.bam.mapq()
            && self.bam.flag() == o.bam.flag()
            && self.bam.mtid() == o.bam.mtid()
            && self.bam.mpos() == o.bam.mpos()
            && self.bam.isize() == o.bam.isize()
            && self.bam.qname() == o.bam.qname()
            && self.bam.cigar == o.bam.cigar
            && self.bam.l_qseq() == o.bam.l_qseq()
            && self.bam.seq() == o.bam.seq()
            && self.bam.qual() == o.bam.qual()
            && self.bam.aux() == o.bam.aux()
    }

    #[getter(tags)]
    fn tags_prop(&self, py: Python<'_>) -> PyResult<Py<PyList>> {
        get_tags(py, &self.bam, false)
    }

    #[setter(tags)]
    fn set_tags_prop(&mut self, py: Python<'_>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        set_tags(py, &mut self.bam, value)
    }

    fn opt(&self, py: Python<'_>, tag: &str) -> PyResult<Py<PyAny>> {
        get_tag(py, &self.bam, tag, false)
    }

    #[allow(non_snake_case)]
    #[pyo3(signature = (tag, value, value_type=None, replace=true))]
    fn setTag(
        &mut self,
        py: Python<'_>,
        tag: &str,
        value: &Bound<'_, PyAny>,
        value_type: Option<&str>,
        replace: bool,
    ) -> PyResult<()> {
        set_tag(py, &mut self.bam, tag, value, value_type, replace)
    }

    fn __getstate__(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let raw = PyBytes::new(py, &bam_to_disk_bytes(&self.bam));
        let hdr_bytes: Py<PyAny> = match &self.header {
            Some(h) => PyBytes::new(py, &h.to_bam_bytes()).into_any().unbind(),
            None => py.None(),
        };
        Ok((
            raw,
            self.bam.pos(),
            self.bam.mpos(),
            self.bam.isize(),
            hdr_bytes,
        )
            .into_pyobject(py)?
            .unbind())
    }

    fn __setstate__(&mut self, state: &Bound<'_, PyAny>) -> PyResult<()> {
        let tup = state
            .cast::<PyTuple>()
            .map_err(|_| PyTypeError::new_err("state must be a tuple"))?;
        if tup.len() != 5 {
            return Err(PyValueError::new_err(
                "invalid pickled AlignedSegment state",
            ));
        }
        let raw: Vec<u8> = tup.get_item(0)?.cast::<PyBytes>()?.as_bytes().to_vec();
        let pos: i64 = tup.get_item(1)?.extract()?;
        let mpos: i64 = tup.get_item(2)?.extract()?;
        let tlen: i64 = tup.get_item(3)?.extract()?;
        let hdr_item = tup.get_item(4)?;
        let header = if hdr_item.is_none() {
            None
        } else {
            let hb = hdr_item.cast::<PyBytes>()?.as_bytes();
            Some(Arc::new(header_from_state(hb)?))
        };
        let mut bam = Bam::default();
        bam.load(raw).map_err(io_err)?;
        if pos > i64::from(i32::MAX)
            || mpos > i64::from(i32::MAX)
            || tlen.abs() > i64::from(i32::MAX)
        {
            bam.set_wide(pos, mpos, tlen);
        }
        self.bam = bam;
        self.header = header;
        Ok(())
    }

    fn __reduce__(slf: Bound<'_, Self>, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        let state = slf.borrow().__getstate__(py)?;
        let cls = slf.get_type();
        let empty = PyTuple::empty(py);
        Ok((cls, empty, state).into_pyobject(py)?.unbind())
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyAlignedSegment>()?;
    Ok(())
}
