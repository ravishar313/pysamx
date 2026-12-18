//! `PileupColumn`, `PileupRead`, and `IteratorColumn` PyO3 bindings backed by
//! `samx_core::pileup` (Phase 1C).

use std::path::PathBuf;
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::{Arc, Mutex};

use pyo3::exceptions::{PyFileNotFoundError, PyOSError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyList, PyString};
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaFormat;
use samx_core::header::Header;
use samx_core::pileup::bam::{
    BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FUNMAP, Bam, SEQ_NT16_TABLE,
};
use samx_core::pileup::baq::{self, Baq};
use samx_core::pileup::input::{Input, InputOpts, OpenError};
use samx_core::pileup::{Entry, Plp, insertion};
use samx_core::region::{self, Region};

use crate::faidx::PyFastaFile;
use crate::segment::PyAlignedSegment;
use crate::shared::io_err;

/// Bases by 4-bit code, reverse and forward strand (code 0 is a reference match).
const LC: &[u8; 16] = b",acmgrsvtwyhkdbn";
const UC: &[u8; 16] = b".ACMGRSVTWYHKDBN";

/// Default flag filter matching pysam / samtools mpileup:
/// `BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP`.
const DEFAULT_FLAG_FILTER: i32 = 0x704;

/// A single read aligned to a pileup column (`pysam.PileupRead`).
#[pyclass(name = "PileupRead", module = "pysamx")]
#[derive(Clone)]
pub struct PyPileupRead {
    bam: Arc<Bam>,
    header: Option<Arc<Header>>,
    qpos: i32,
    indel: i32,
    level: usize,
    is_del: bool,
    is_refskip: bool,
    is_head: bool,
    is_tail: bool,
}

#[pymethods]
impl PyPileupRead {
    #[getter]
    fn alignment(&self) -> PyAlignedSegment {
        PyAlignedSegment::from_bam((*self.bam).clone(), self.header.clone())
    }

    #[getter]
    fn query_position(&self) -> Option<usize> {
        if self.is_del || self.is_refskip || self.qpos < 0 {
            None
        } else {
            Some(self.qpos as usize)
        }
    }

    #[getter]
    fn query_position_or_next(&self) -> usize {
        self.qpos.max(0) as usize
    }

    #[getter]
    fn indel(&self) -> i32 {
        self.indel
    }

    #[getter]
    fn level(&self) -> usize {
        self.level
    }

    #[getter]
    fn is_del(&self) -> bool {
        self.is_del
    }

    #[getter]
    fn is_refskip(&self) -> bool {
        self.is_refskip
    }

    #[getter]
    fn is_head(&self) -> bool {
        self.is_head
    }

    #[getter]
    fn is_tail(&self) -> bool {
        self.is_tail
    }

    fn __repr__(&self) -> String {
        format!(
            "PileupRead(qpos={:?}, indel={}, is_del={}, is_refskip={}, is_head={}, is_tail={})",
            self.query_position(),
            self.indel,
            self.is_del,
            self.is_refskip,
            self.is_head,
            self.is_tail,
        )
    }
}

/// Compact per-read entry stored inside `PyPileupColumn` without duplicating `Bam` payloads.
#[derive(Clone)]
struct ColEntry {
    bam: Arc<Bam>,
    qpos: i32,
    indel: i32,
    cigar_ind: i32,
    is_del: bool,
    is_refskip: bool,
    is_head: bool,
    is_tail: bool,
}

/// Checks whether a pileup entry passes the column's `min_base_quality` filter.
#[inline]
fn passes_min_bq(entry: &ColEntry, min_bq: u8) -> bool {
    if min_bq == 0 {
        return true;
    }
    let b = &entry.bam;
    if entry.qpos < 0 || (entry.qpos as usize) >= b.l_qseq() {
        return false;
    }
    b.qual_at(entry.qpos as usize) >= min_bq
}

/// A column of reads covering a single reference coordinate (`pysam.PileupColumn`).
#[pyclass(name = "PileupColumn", module = "pysamx")]
pub struct PyPileupColumn {
    tid: i32,
    reference_name: Arc<str>,
    pos: i64,
    header: Arc<Header>,
    entries: Vec<ColEntry>,
    ref_seq: Option<Arc<Vec<u8>>>,
    min_base_quality: AtomicU8,
}

#[pymethods]
impl PyPileupColumn {
    #[getter]
    fn reference_id(&self) -> i32 {
        self.tid
    }

    #[getter]
    fn tid(&self) -> i32 {
        self.tid
    }

    #[getter]
    fn reference_name(&self) -> &str {
        &self.reference_name
    }

    #[getter]
    fn reference_pos(&self) -> i64 {
        self.pos
    }

    #[getter]
    fn pos(&self) -> i64 {
        self.pos
    }

    /// Raw number of reads covering this position (before `min_base_quality` filtering),
    /// matching `pysam.PileupColumn.nsegments`.
    #[getter]
    fn nsegments(&self) -> usize {
        self.entries.len()
    }

    #[getter]
    fn n(&self) -> usize {
        self.entries.len()
    }

    /// Reads in this column passing `min_base_quality`.
    #[getter]
    fn pileups(&self) -> Vec<PyPileupRead> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.entries
            .iter()
            .filter(|e| passes_min_bq(e, min_bq))
            .map(|e| PyPileupRead {
                bam: Arc::clone(&e.bam),
                header: Some(Arc::clone(&self.header)),
                qpos: e.qpos,
                indel: e.indel,
                level: 0,
                is_del: e.is_del,
                is_refskip: e.is_refskip,
                is_head: e.is_head,
                is_tail: e.is_tail,
            })
            .collect()
    }

    /// Update the minimum base quality threshold applied by `pileups`, `get_num_aligned`,
    /// and the `get_query_*` / `get_mapping_qualities` methods.
    fn set_min_base_quality(&self, min_base_quality: u8) {
        self.min_base_quality
            .store(min_base_quality, Ordering::Relaxed);
    }

    /// Number of reads in this column passing `min_base_quality` (matches pysam 0.24.1:
    /// equals `len(pileups)` and `len(get_query_sequences())`).
    fn get_num_aligned(&self) -> usize {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.entries
            .iter()
            .filter(|e| passes_min_bq(e, min_bq))
            .count()
    }

    #[pyo3(signature = (mark_matches=false, mark_ends=false, add_indels=false))]
    fn get_query_sequences(
        &self,
        py: Python<'_>,
        mark_matches: bool,
        mark_ends: bool,
        add_indels: bool,
    ) -> PyResult<Py<PyAny>> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        let ref_seq = self.ref_seq.as_deref().map(Vec::as_slice);
        let mut ins_buf = Vec::new();
        let mut out_list = Vec::with_capacity(self.entries.len());

        for read in &self.entries {
            if !passes_min_bq(read, min_bq) {
                continue;
            }
            let b = &read.bam;
            let rev = b.is_rev();
            let mut s = String::new();

            if mark_ends && read.is_head {
                s.push('^');
                let q = b.mapq();
                s.push(if q > 93 { 126 } else { q + 33 } as char);
            }

            if !read.is_del {
                let mut c = if read.qpos >= 0 && (read.qpos as usize) < b.l_qseq() {
                    b.seqi(read.qpos as usize)
                } else {
                    15
                };
                if mark_matches {
                    if let Some(rf) = ref_seq {
                        let rb = if self.pos >= 0 && (self.pos as usize) < rf.len() {
                            SEQ_NT16_TABLE[rf[self.pos as usize] as usize]
                        } else {
                            15
                        };
                        if c == rb {
                            c = 0;
                        }
                    }
                }
                s.push((if rev { LC[c as usize] } else { UC[c as usize] }) as char);
            } else if add_indels {
                if read.is_refskip {
                    s.push(if rev { '<' } else { '>' });
                } else {
                    s.push('*');
                }
            }

            if add_indels {
                let mut del_len = -read.indel;
                if read.indel > 0 {
                    let entry = Entry {
                        node: 0,
                        qpos: read.qpos,
                        indel: read.indel,
                        is_del: read.is_del,
                        is_refskip: read.is_refskip,
                        is_head: read.is_head,
                        is_tail: read.is_tail,
                        cigar_ind: read.cigar_ind,
                    };
                    if let Some(len) = insertion(&entry, b, &mut ins_buf, &mut del_len) {
                        s.push('+');
                        s.push_str(&len.to_string());
                        for &ch in &ins_buf {
                            if rev {
                                s.push(
                                    if ch != b'*' {
                                        ch.to_ascii_lowercase()
                                    } else {
                                        b'*'
                                    } as char,
                                );
                            } else {
                                s.push(ch.to_ascii_uppercase() as char);
                            }
                        }
                    }
                }
                if del_len > 0 {
                    s.push('-');
                    s.push_str(&del_len.to_string());
                    for j in 1..=i64::from(del_len) {
                        let ch = match ref_seq {
                            Some(rf) if self.pos >= 0 && (self.pos + j) < rf.len() as i64 => {
                                rf[(self.pos + j) as usize]
                            }
                            _ => b'N',
                        };
                        s.push(
                            (if rev {
                                ch.to_ascii_lowercase()
                            } else {
                                ch.to_ascii_uppercase()
                            }) as char,
                        );
                    }
                }
            }

            if mark_ends && read.is_tail {
                s.push('$');
            }

            out_list.push(s);
        }

        // Match pysam 0.24.1 quirk: returns `""` (empty str) when 0 bases pass min_base_quality.
        if out_list.is_empty() {
            Ok(PyString::new(py, "").into_any().unbind())
        } else {
            Ok(PyList::new(py, out_list)?.into_any().unbind())
        }
    }

    fn get_query_qualities(&self) -> Vec<i32> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.entries
            .iter()
            .filter(|e| passes_min_bq(e, min_bq))
            .map(|e| {
                let b = &e.bam;
                if e.qpos < 0 || (e.qpos as usize) >= b.l_qseq() {
                    0
                } else {
                    i32::from(b.qual_at(e.qpos as usize))
                }
            })
            .collect()
    }

    fn get_mapping_qualities(&self) -> Vec<i32> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.entries
            .iter()
            .filter(|e| passes_min_bq(e, min_bq))
            .map(|e| i32::from(e.bam.mapq()))
            .collect()
    }

    fn get_query_names(&self) -> Vec<String> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.entries
            .iter()
            .filter(|e| passes_min_bq(e, min_bq))
            .map(|e| String::from_utf8_lossy(e.bam.qname()).into_owned())
            .collect()
    }

    fn get_query_positions(&self) -> Vec<usize> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.entries
            .iter()
            .filter(|e| passes_min_bq(e, min_bq))
            .map(|e| e.qpos.max(0) as usize)
            .collect()
    }

    fn __repr__(&self) -> String {
        format!(
            "PileupColumn(reference_name={:?}, pos={}, nsegments={})",
            self.reference_name,
            self.pos,
            self.entries.len(),
        )
    }
}

/// LRU-like small cache of whole reference sequences indexed by `tid`.
struct RefCache {
    fai: Faidx,
    slots: Vec<(i32, Option<Arc<Vec<u8>>>)>,
}

impl RefCache {
    fn new(fai: Faidx) -> Self {
        Self {
            fai,
            slots: Vec::with_capacity(4),
        }
    }

    fn get(&mut self, header: &Header, tid: i32) -> Option<Arc<Vec<u8>>> {
        if tid < 0 {
            return None;
        }
        if let Some(i) = self.slots.iter().position(|(t, _)| *t == tid) {
            let entry = self.slots.remove(i);
            let seq = entry.1.clone();
            self.slots.insert(0, entry);
            return seq;
        }
        let name = header
            .parsed()
            .reference_sequences()
            .get_index(tid as usize)
            .map(|(n, _)| n.as_slice())?;
        let seq = self.fai.fetch_seq_whole(name).map(Arc::new);
        self.slots.insert(0, (tid, seq.clone()));
        self.slots.truncate(4);
        seq
    }
}

struct FilterConfig {
    flag_filter: i32,
    flag_require: i32,
    ignore_orphans: bool,
    min_mapping_quality: i32,
    adjust_capq_threshold: i32,
    do_baq: bool,
    realn_flag: i32,
    min_base_quality: u8,
}

/// Per-node cached `Arc<Bam>` reset automatically by `Plp` whenever a new read occupies the slot.
#[derive(Default)]
struct NodeCache {
    bam: Option<Arc<Bam>>,
    /// Once true, `tweak_overlap_quality` cannot mutate this node anymore, so `bam` can be reused
    /// directly without checking `qual()`.
    finalized: bool,
}

#[inline]
fn node_might_be_tweaked_later(live: &Bam) -> bool {
    let flag = live.flag();
    if (flag & BAM_FMUNMAP) != 0 || (flag & BAM_FPROPER_PAIR) == 0 {
        return false;
    }
    let end = live.pos() + live.rlen();
    if (live.mtid() >= 0 && live.tid() != live.mtid())
        || (live.isize().abs() >= 2 * (live.l_qseq() as i64) && live.mpos() >= end)
    {
        return false;
    }
    live.mpos() >= live.pos() || ((flag & BAM_FPAIRED) != 0 && live.mpos() == -1)
}

struct PileupState {
    input: Input,
    plp: Plp<NodeCache>,
    baq: Baq,
    refs: Option<RefCache>,
    header: Arc<Header>,
    ref_names: Vec<Arc<str>>,
    empty_ref_name: Arc<str>,
    cfg: FilterConfig,
    ignore_overlaps: bool,
    /// `(tid, beg, end)` when a region query is active.
    region_bounds: Option<(i32, i64, i64)>,
    truncate: bool,
    done: bool,
}

impl PileupState {
    fn next_column(&mut self) -> PyResult<Option<PyPileupColumn>> {
        if self.done {
            return Ok(None);
        }
        loop {
            let input = &mut self.input;
            let refs = &mut self.refs;
            let header = &self.header;
            let baq = &mut self.baq;
            let cfg = &self.cfg;
            let mut read_err: Option<std::io::Error> = None;

            let step = self.plp.auto(&mut |b: &mut Bam| -> Result<bool, ()> {
                loop {
                    match input.next(b) {
                        Ok(false) => return Ok(false),
                        Ok(true) => {
                            let flag = i32::from(b.flag());
                            if b.tid() < 0 || (flag & i32::from(BAM_FUNMAP)) != 0 {
                                continue;
                            }
                            if cfg.flag_require != 0 && (cfg.flag_require & flag) == 0 {
                                continue;
                            }
                            if cfg.flag_filter != 0 && (cfg.flag_filter & flag) != 0 {
                                continue;
                            }
                            let ref_seq = match refs.as_mut() {
                                Some(rc) => rc.get(header, b.tid()),
                                None => None,
                            };
                            if let Some(rs) = ref_seq.as_deref() {
                                if b.pos() >= rs.len() as i64 {
                                    continue;
                                }
                                if cfg.do_baq {
                                    baq.realn(b, rs.as_slice(), cfg.realn_flag);
                                }
                                if cfg.adjust_capq_threshold > 10 {
                                    let q = baq::cap_mapq(
                                        b,
                                        rs.as_slice(),
                                        cfg.adjust_capq_threshold,
                                    );
                                    if q < 0 {
                                        continue;
                                    }
                                    if i32::from(b.mapq()) > q {
                                        b.set_mapq(q as u8);
                                    }
                                }
                            }
                            if i32::from(b.mapq()) < cfg.min_mapping_quality {
                                continue;
                            }
                            if cfg.ignore_orphans
                                && (b.flag() & BAM_FPAIRED) != 0
                                && (b.flag() & BAM_FPROPER_PAIR) == 0
                            {
                                continue;
                            }
                            return Ok(true);
                        }
                        Err(e) => {
                            read_err = Some(e);
                            return Err(());
                        }
                    }
                }
            });

            let (tid, pos) = match step {
                Ok(Some(p)) => p,
                Ok(None) => {
                    self.done = true;
                    return Ok(None);
                }
                Err(e) => {
                    self.done = true;
                    if let Some(ioe) = read_err {
                        return Err(io_err(ioe));
                    }
                    return Err(PyRuntimeError::new_err(e.to_string()));
                }
            };

            if self.truncate {
                if let Some((rt, rb, re)) = self.region_bounds {
                    if tid != rt || pos < rb || pos >= re {
                        continue;
                    }
                }
            }

            let ref_name = self
                .ref_names
                .get(tid as usize)
                .map(Arc::clone)
                .unwrap_or_else(|| Arc::clone(&self.empty_ref_name));
            let ref_seq = self
                .refs
                .as_mut()
                .and_then(|rc| rc.get(&self.header, tid));

            let n_entries = self.plp.entries().len();
            let mut entries = Vec::with_capacity(n_entries);
            let ignore_overlaps = self.ignore_overlaps;
            for i in 0..n_entries {
                let e = self.plp.entries()[i];
                let (live, cache) = self.plp.bam_data_mut(e.node);
                let bam = match cache.bam.as_ref() {
                    Some(existing) if cache.finalized => Arc::clone(existing),
                    Some(existing) => {
                        if existing.qual() == live.qual() {
                            Arc::clone(existing)
                        } else {
                            // `tweak_overlap_quality` ran on this mate; refresh once and finalize
                            // (each read is removed from the overlap map as soon as it is tweaked).
                            let fresh = Arc::new(live.clone());
                            cache.bam = Some(Arc::clone(&fresh));
                            cache.finalized = true;
                            fresh
                        }
                    }
                    None => {
                        let fresh = Arc::new(live.clone());
                        cache.bam = Some(Arc::clone(&fresh));
                        cache.finalized = !ignore_overlaps || !node_might_be_tweaked_later(live);
                        fresh
                    }
                };
                entries.push(ColEntry {
                    bam,
                    qpos: e.qpos,
                    indel: e.indel,
                    cigar_ind: e.cigar_ind,
                    is_del: e.is_del,
                    is_refskip: e.is_refskip,
                    is_head: e.is_head,
                    is_tail: e.is_tail,
                });
            }

            return Ok(Some(PyPileupColumn {
                tid,
                reference_name: ref_name,
                pos,
                header: Arc::clone(&self.header),
                entries,
                ref_seq,
                min_base_quality: AtomicU8::new(self.cfg.min_base_quality),
            }));
        }
    }
}

/// Iterator yielding `PileupColumn` objects (`pysam.IteratorColumn`).
#[pyclass(name = "IteratorColumn", module = "pysamx")]
pub struct PyIteratorColumn {
    state: Mutex<Option<PileupState>>,
    has_reference: bool,
}

#[pymethods]
impl PyIteratorColumn {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<PyPileupColumn>> {
        py.detach(|| {
            let mut guard = self
                .state
                .lock()
                .map_err(|_| PyRuntimeError::new_err("pileup iterator lock poisoned"))?;
            let Some(state) = guard.as_mut() else {
                return Ok(None);
            };
            let next = state.next_column()?;
            if next.is_none() {
                *guard = None;
            }
            Ok(next)
        })
    }

    fn has_reference(&self) -> bool {
        self.has_reference
    }

    #[allow(non_snake_case)]
    fn hasReference(&self) -> bool {
        self.has_reference
    }
}

fn open_err(path: &str, e: OpenError) -> PyErr {
    match e {
        OpenError::Open(msg) => {
            if msg.to_ascii_lowercase().contains("no such file") {
                PyFileNotFoundError::new_err(format!("could not open '{path}': {msg}"))
            } else {
                PyOSError::new_err(format!("could not open '{path}': {msg}"))
            }
        }
        OpenError::Header => PyValueError::new_err(format!("failed to read header from '{path}'")),
        OpenError::Index => {
            PyValueError::new_err(format!("fetch/pileup called on file without index: '{path}'"))
        }
    }
}

fn extract_fasta_path(obj: Option<&Bound<'_, PyAny>>) -> PyResult<Option<String>> {
    let Some(obj) = obj else {
        return Ok(None);
    };
    if obj.is_none() {
        return Ok(None);
    }
    if let Ok(fa) = obj.extract::<PyRef<'_, PyFastaFile>>() {
        return Ok(Some(fa.filename_str().to_string()));
    }
    if let Ok(s) = obj.extract::<String>() {
        return Ok(Some(s));
    }
    if let Ok(py_str) = obj.call_method0("__fspath__") {
        if let Ok(s) = py_str.cast::<PyString>() {
            return Ok(Some(s.to_str()?.to_string()));
        }
        if let Ok(s) = py_str.extract::<String>() {
            return Ok(Some(s));
        }
    }
    Err(PyTypeError::new_err(
        "fastafile must be a FastaFile, path string, or None",
    ))
}

fn resolve_region(
    header: &Header,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region_str: Option<&str>,
) -> PyResult<Option<Result<(i32, i64, i64), ()>>> {
    let refs = header.parsed().reference_sequences();
    if let Some(reg) = region_str {
        if !reg.is_empty() {
            let parsed = region::parse(reg, header)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
            return match parsed {
                Region::All => Ok(None),
                Region::Unmapped => Ok(Some(Err(()))),
                Region::Ref {
                    name,
                    start: s1,
                    end: e1,
                } => {
                    let Some((tid, _, info)) = refs.get_full(name.as_slice()) else {
                        return Err(PyValueError::new_err(format!("invalid region '{reg}'")));
                    };
                    let ref_len = usize::from(info.length()) as i64;
                    let beg = (s1 as i64 - 1).max(0);
                    let end = e1.map_or(ref_len, |e| (e as i64).min(ref_len));
                    if end <= beg || beg >= ref_len {
                        Ok(Some(Err(())))
                    } else {
                        Ok(Some(Ok((tid as i32, beg, end))))
                    }
                }
            };
        }
    }
    let Some(contig) = contig else {
        if start.is_some() || stop.is_some() {
            return Err(PyValueError::new_err(
                "start and stop require contig or region",
            ));
        }
        return Ok(None);
    };
    let Some((tid, _, info)) = refs.get_full(contig.as_bytes()) else {
        return Err(PyValueError::new_err(format!("invalid contig '{contig}'")));
    };
    let ref_len = usize::from(info.length()) as i64;
    let beg = start.unwrap_or(0).max(0);
    let end = stop.unwrap_or(ref_len).min(ref_len);
    if let (Some(s), Some(e)) = (start, stop) {
        if e < s {
            return Err(PyValueError::new_err(format!(
                "invalid region: stop ({e}) < start ({s})"
            )));
        }
    }
    if end <= beg || beg >= ref_len {
        return Ok(Some(Err(())));
    }
    Ok(Some(Ok((tid as i32, beg, end))))
}

/// Open a `samx_core::pileup`-backed column iterator for `AlignmentFile.pileup(...)`
/// and module-level `pileup_file(...)`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn open_pileup(
    py: Python<'_>,
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    reference: Option<&str>,
    end: Option<i64>,
    truncate: bool,
    max_depth: i32,
    stepper: &str,
    fastafile: Option<&Bound<'_, PyAny>>,
    ignore_overlaps: bool,
    flag_filter: i32,
    flag_require: i32,
    ignore_orphans: bool,
    min_base_quality: u8,
    adjust_capq_threshold: i32,
    min_mapping_quality: i32,
    compute_baq: bool,
    redo_baq: bool,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: usize,
) -> PyResult<PyIteratorColumn> {
    let contig = contig.or(reference);
    let stop = stop.or(end);
    let fasta_path = extract_fasta_path(fastafile)?;

    // Determine effective stepper behavior matching pysam 0.24.1.
    let (eff_ff, eff_fr, eff_no_orphan, eff_min_mq, eff_capq, use_ref, do_baq, realn_flag) =
        match stepper {
            "all" => (flag_filter, 0, false, 0, 0, false, false, 0),
            "nofilter" => (0, 0, false, 0, 0, false, false, 0),
            "samtools" => {
                let has_fa = fasta_path.is_some();
                let rflag = if redo_baq {
                    baq::BAQ_APPLY | baq::BAQ_EXTEND | baq::BAQ_REDO
                } else {
                    baq::BAQ_APPLY | baq::BAQ_EXTEND
                };
                (
                    flag_filter,
                    flag_require,
                    ignore_orphans,
                    min_mapping_quality,
                    adjust_capq_threshold,
                    has_fa,
                    compute_baq && has_fa,
                    rflag,
                )
            }
            other => {
                return Err(PyValueError::new_err(format!("unknown stepper '{other}'")));
            }
        };

    let ref_for_cram = reference_filename
        .map(PathBuf::from)
        .or_else(|| fasta_path.as_ref().map(PathBuf::from));
    let input_opts = InputOpts {
        reference: ref_for_cram,
        threads: threads.saturating_sub(1),
        decode_md: false,
        shared_reference: false,
        filter: None,
    };

    let has_region_arg = contig.is_some() || region.is_some_and(|r| !r.is_empty());
    let mut input = py
        .detach(|| Input::open(filename, index_filename, has_region_arg, &input_opts))
        .map_err(|e| open_err(filename, e))?;
    let header = Arc::new(input.header.clone());

    let region_bounds = match resolve_region(&header, contig, start, stop, region)? {
        None => None,
        Some(Err(())) => {
            return Ok(PyIteratorColumn {
                state: Mutex::new(None),
                has_reference: use_ref,
            });
        }
        Some(Ok(bounds)) => Some(bounds),
    };

    let refs = if use_ref {
        let fa_path = fasta_path.as_deref().expect("checked use_ref");
        let fai = py
            .detach(|| Faidx::load3(fa_path, None, None, FaFormat::Fasta))
            .map_err(|()| {
                PyOSError::new_err(format!("failed to load FASTA file '{fa_path}'"))
            })?;
        Some(RefCache::new(fai))
    } else {
        None
    };

    if let Some((tid, beg, end)) = region_bounds {
        input.query(tid, beg, end);
    } else {
        input.stream_all();
    }

    let mut plp: Plp<NodeCache> = Plp::new();
    if ignore_overlaps {
        plp.init_overlaps();
    }
    let maxcnt = if max_depth <= 0 { i32::MAX } else { max_depth };
    plp.set_maxcnt(maxcnt);

    let ref_names: Vec<Arc<str>> = header
        .parsed()
        .reference_sequences()
        .keys()
        .map(|k| Arc::<str>::from(String::from_utf8_lossy(k.as_slice())))
        .collect();

    let cfg = FilterConfig {
        flag_filter: eff_ff,
        flag_require: eff_fr,
        ignore_orphans: eff_no_orphan,
        min_mapping_quality: eff_min_mq,
        adjust_capq_threshold: eff_capq,
        do_baq,
        realn_flag,
        min_base_quality,
    };

    Ok(PyIteratorColumn {
        state: Mutex::new(Some(PileupState {
            input,
            plp,
            baq: Baq::default(),
            refs,
            header,
            ref_names,
            empty_ref_name: Arc::<str>::from(""),
            cfg,
            ignore_overlaps,
            region_bounds,
            truncate,
            done: false,
        })),
        has_reference: use_ref,
    })
}

/// Module-level helper returning a `PileupColumn` iterator over an alignment file.
#[pyfunction]
#[pyo3(signature = (
    filename,
    contig=None,
    start=None,
    stop=None,
    region=None,
    reference=None,
    end=None,
    truncate=false,
    max_depth=8000,
    stepper="all",
    fastafile=None,
    ignore_overlaps=true,
    flag_filter=DEFAULT_FLAG_FILTER,
    flag_require=0,
    ignore_orphans=true,
    min_base_quality=13,
    adjust_capq_threshold=0,
    min_mapping_quality=0,
    compute_baq=true,
    redo_baq=false,
    index_filename=None,
    reference_filename=None,
    threads=1,
))]
#[allow(clippy::too_many_arguments)]
fn pileup_file(
    py: Python<'_>,
    filename: &str,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region: Option<&str>,
    reference: Option<&str>,
    end: Option<i64>,
    truncate: bool,
    max_depth: i32,
    stepper: &str,
    fastafile: Option<&Bound<'_, PyAny>>,
    ignore_overlaps: bool,
    flag_filter: i32,
    flag_require: i32,
    ignore_orphans: bool,
    min_base_quality: u8,
    adjust_capq_threshold: i32,
    min_mapping_quality: i32,
    compute_baq: bool,
    redo_baq: bool,
    index_filename: Option<&str>,
    reference_filename: Option<&str>,
    threads: usize,
) -> PyResult<PyIteratorColumn> {
    open_pileup(
        py,
        filename,
        contig,
        start,
        stop,
        region,
        reference,
        end,
        truncate,
        max_depth,
        stepper,
        fastafile,
        ignore_overlaps,
        flag_filter,
        flag_require,
        ignore_orphans,
        min_base_quality,
        adjust_capq_threshold,
        min_mapping_quality,
        compute_baq,
        redo_baq,
        index_filename,
        reference_filename,
        threads,
    )
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyPileupRead>()?;
    m.add_class::<PyPileupColumn>()?;
    m.add_class::<PyIteratorColumn>()?;
    m.add_function(wrap_pyfunction!(pileup_file, m)?)?;
    Ok(())
}
