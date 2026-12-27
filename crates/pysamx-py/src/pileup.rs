//! `PileupColumn`, `PileupRead`, and `IteratorColumn` PyO3 bindings backed by
//! `samx_core::pileup` (Phase 1C + Step 3 short-window & streaming optimizations).

use std::io;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::{Arc, Mutex, Weak};

use crate::alignment_file::PyAlignmentFile;
use noodles::csi::BinningIndex;
use pyo3::exceptions::{PyFileNotFoundError, PyOSError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyList, PyString};
use pyo3::{PyTraverseError, PyVisit};
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaFormat;
use samx_core::header::Header;
use samx_core::pileup::bam::{
    BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FUNMAP, Bam, SEQ_NT16_TABLE,
};
use samx_core::pileup::baq::{self, Baq};
use samx_core::pileup::input::{Input, InputOpts, OpenError};
use samx_core::pileup::{Entry, Plp, insertion};
use samx_core::rawbam::{RawBamQuery, RawRecord, query_chunks};
use samx_core::region::{self, Region};
use samx_core::remote::is_url;

use crate::faidx::PyFastaFile;
use crate::segment::PyAlignedSegment;
use crate::shared::{catch_index, io_err, load_bam_index};

/// Bases by 4-bit code, reverse and forward strand (code 0 is a reference match).
const LC: &[u8; 16] = b",acmgrsvtwyhkdbn";
const UC: &[u8; 16] = b".ACMGRSVTWYHKDBN";

/// Default flag filter matching pysam / samtools mpileup:
/// `BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP`.
const DEFAULT_FLAG_FILTER: i32 = 0x704;

/// Maximum local region span (bp) kept single-threaded so short indexed pileups
/// avoid BGZF worker-thread pool startup/teardown overhead.
const SHORT_REGION_SINGLE_THREAD_BP: i64 = 500_000;

/// Send wrapper for `RawBamQuery` (holds a libdeflate handle with no thread-local state;
/// access is serialized by the `Mutex` around `PileupState`).
struct SendRawBamQuery(RawBamQuery);
// SAFETY: `RawBamQuery` has no thread-local or unsynchronized shared state; all access is
// exclusively guarded by `PileupState`'s `Mutex`.
unsafe impl Send for SendRawBamQuery {}

/// A single read aligned to a pileup column (`pysam.PileupRead`).
#[pyclass(subclass, name = "PileupRead", module = "pysamx")]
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
    fn is_del(&self) -> i32 {
        i32::from(self.is_del)
    }

    #[getter]
    fn is_refskip(&self) -> i32 {
        i32::from(self.is_refskip)
    }

    #[getter]
    fn is_head(&self) -> i32 {
        i32::from(self.is_head)
    }

    #[getter]
    fn is_tail(&self) -> i32 {
        i32::from(self.is_tail)
    }

    fn __str__(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            String::from_utf8_lossy(self.bam.qname()),
            self.bam.flag(),
            self.bam.pos(),
            self.bam.mapq(),
            self.qpos,
            self.indel,
            self.level,
            i32::from(self.is_del),
            i32::from(self.is_head),
            i32::from(self.is_tail),
            i32::from(self.is_refskip),
        )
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

/// Owned per-read entry used when a `PileupColumn` is retained past its streaming step.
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

#[inline]
fn passes_min_bq_raw(qpos: i32, b: &Bam, min_bq: u8) -> bool {
    if min_bq == 0 {
        return true;
    }
    if qpos < 0 || (qpos as usize) >= b.l_qseq() {
        return false;
    }
    b.qual_at(qpos as usize) >= min_bq
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn format_query_base(
    b: &Bam,
    qpos: i32,
    indel: i32,
    cigar_ind: i32,
    is_del: bool,
    is_refskip: bool,
    is_head: bool,
    is_tail: bool,
    pos: i64,
    ref_seq: Option<&[u8]>,
    mark_matches: bool,
    mark_ends: bool,
    add_indels: bool,
    ins_buf: &mut Vec<u8>,
) -> String {
    let rev = b.is_rev();
    let mut s = String::new();

    if mark_ends && is_head {
        s.push('^');
        let q = b.mapq();
        s.push(if q > 93 { 126 } else { q + 33 } as char);
    }

    if !is_del {
        let mut c = if qpos >= 0 && (qpos as usize) < b.l_qseq() {
            b.seqi(qpos as usize)
        } else {
            15
        };
        if mark_matches && let Some(rf) = ref_seq {
            let rb = if pos >= 0 && (pos as usize) < rf.len() {
                SEQ_NT16_TABLE[rf[pos as usize] as usize]
            } else {
                15
            };
            if c == rb {
                c = 0;
            }
        }
        s.push((if rev { LC[c as usize] } else { UC[c as usize] }) as char);
    } else if add_indels {
        if is_refskip {
            s.push(if rev { '<' } else { '>' });
        } else {
            s.push('*');
        }
    }

    if add_indels {
        let mut del_len = -indel;
        if indel > 0 {
            let entry = Entry {
                node: 0,
                qpos,
                indel,
                is_del,
                is_refskip,
                is_head,
                is_tail,
                cigar_ind,
            };
            if let Some(len) = insertion(&entry, b, ins_buf, &mut del_len) {
                s.push('+');
                s.push_str(&len.to_string());
                for &ch in ins_buf.iter() {
                    if rev {
                        s.push(if ch != b'*' {
                            ch.to_ascii_lowercase()
                        } else {
                            b'*'
                        } as char);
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
                    Some(rf) if pos >= 0 && (pos + j) < rf.len() as i64 => rf[(pos + j) as usize],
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

    if mark_ends && is_tail {
        s.push('$');
    }

    s
}

/// Backing storage for a `PyPileupColumn`.
///
/// Lock ordering invariant (deadlock-free): `PileupState` lock is ALWAYS acquired before
/// `ColStorage` lock. Callers holding `ColStorage` MUST release it before locking `PileupState`.
enum ColStorage {
    /// Column is currently backed by `PileupState` (either live at `state.epoch` or pending at
    /// `state.epoch - 1`). Automatically detached into `Owned` if the column survives past `prev`.
    Linked {
        state: Weak<Mutex<Option<PileupState>>>,
        epoch: u64,
    },
    /// Column has been materialized into independent owned entries (safe after iterator finishes).
    Owned(Vec<ColEntry>),
}

/// A column of reads covering a single reference coordinate (`pysam.PileupColumn`).
#[pyclass(subclass, name = "PileupColumn", module = "pysamx")]
pub struct PyPileupColumn {
    tid: i32,
    reference_name: Arc<str>,
    pos: i64,
    n_raw: usize,
    header: Arc<Header>,
    ref_seq: Option<Arc<Vec<u8>>>,
    min_base_quality: AtomicU8,
    storage: Arc<Mutex<ColStorage>>,
}

impl PyPileupColumn {
    /// Run either `on_live` directly over `Plp`'s in-place entries (zero allocation, zero `Arc`
    /// clones) when this column is still the iterator's live column, or `on_owned` over owned
    /// `ColEntry`s (materializing from `prev_col` if needed).
    fn visit_entries<R: Send>(
        &self,
        py: Python<'_>,
        on_live: impl FnOnce(&mut PileupState) -> R + Send,
        on_owned: impl FnOnce(&[ColEntry]) -> R + Send,
    ) -> PyResult<R> {
        let res: Result<R, &'static str> = py.detach(|| {
            let linked = {
                let guard = self
                    .storage
                    .lock()
                    .map_err(|_| "pileup column lock poisoned")?;
                match &*guard {
                    ColStorage::Owned(entries) => return Ok(on_owned(entries)),
                    ColStorage::Linked { state, epoch } => (state.upgrade(), *epoch),
                }
            };

            if let (Some(state_arc), epoch) = linked {
                let mut state_guard = state_arc
                    .lock()
                    .map_err(|_| "pileup iterator lock poisoned")?;
                if let Some(state) = state_guard.as_mut() {
                    if state.epoch == epoch {
                        return Ok(on_live(state));
                    }
                    if state.prev_col.as_ref().is_some_and(|p| p.epoch == epoch) {
                        state.materialize_prev_col();
                    }
                }
            }

            let guard = self
                .storage
                .lock()
                .map_err(|_| "pileup column lock poisoned")?;
            match &*guard {
                ColStorage::Owned(entries) => Ok(on_owned(entries)),
                ColStorage::Linked { .. } => Ok(on_owned(&[])),
            }
        });
        res.map_err(PyRuntimeError::new_err)
    }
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
        self.n_raw
    }

    #[getter]
    fn n(&self) -> usize {
        self.n_raw
    }

    /// Reads in this column passing `min_base_quality`.
    #[getter]
    fn pileups(&self, py: Python<'_>) -> PyResult<Vec<PyPileupRead>> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        let header = Arc::clone(&self.header);
        self.visit_entries(
            py,
            |state| {
                let n = state.plp.entries().len();
                let mut out = Vec::with_capacity(n);
                for i in 0..n {
                    let e = state.plp.entries()[i];
                    if !passes_min_bq_raw(e.qpos, state.plp.bam(e.node), min_bq) {
                        continue;
                    }
                    let (_, bam) = state.sync_live_node(e.node);
                    out.push(PyPileupRead {
                        bam,
                        header: Some(Arc::clone(&header)),
                        qpos: e.qpos,
                        indel: e.indel,
                        level: 0,
                        is_del: e.is_del,
                        is_refskip: e.is_refskip,
                        is_head: e.is_head,
                        is_tail: e.is_tail,
                    });
                }
                out
            },
            |entries| {
                entries
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, &e.bam, min_bq))
                    .map(|e| PyPileupRead {
                        bam: Arc::clone(&e.bam),
                        header: Some(Arc::clone(&header)),
                        qpos: e.qpos,
                        indel: e.indel,
                        level: 0,
                        is_del: e.is_del,
                        is_refskip: e.is_refskip,
                        is_head: e.is_head,
                        is_tail: e.is_tail,
                    })
                    .collect()
            },
        )
    }

    /// Update the minimum base quality threshold applied by `pileups`, `get_num_aligned`,
    /// and the `get_query_*` / `get_mapping_qualities` methods.
    fn set_min_base_quality(&self, min_base_quality: u8) {
        self.min_base_quality
            .store(min_base_quality, Ordering::Relaxed);
    }

    /// Number of reads in this column passing `min_base_quality` (matches pysam 0.24.1:
    /// equals `len(pileups)` and `len(get_query_sequences())`).
    fn get_num_aligned(&self, py: Python<'_>) -> PyResult<usize> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        if min_bq == 0 {
            return Ok(self.n_raw);
        }
        self.visit_entries(
            py,
            |state| {
                state
                    .plp
                    .entries()
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, state.plp.bam(e.node), min_bq))
                    .count()
            },
            |entries| {
                entries
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, &e.bam, min_bq))
                    .count()
            },
        )
    }

    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        self.get_num_aligned(py)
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
        let ref_seq = self.ref_seq.clone();
        let pos = self.pos;

        let out_list = self.visit_entries(
            py,
            |state| {
                let ref_slice = ref_seq.as_deref().map(Vec::as_slice);
                let mut ins_buf = Vec::new();
                let entries = state.plp.entries();
                let mut out = Vec::with_capacity(entries.len());
                for e in entries {
                    let b = state.plp.bam(e.node);
                    if !passes_min_bq_raw(e.qpos, b, min_bq) {
                        continue;
                    }
                    out.push(format_query_base(
                        b,
                        e.qpos,
                        e.indel,
                        e.cigar_ind,
                        e.is_del,
                        e.is_refskip,
                        e.is_head,
                        e.is_tail,
                        pos,
                        ref_slice,
                        mark_matches,
                        mark_ends,
                        add_indels,
                        &mut ins_buf,
                    ));
                }
                out
            },
            |entries| {
                let ref_slice = ref_seq.as_deref().map(Vec::as_slice);
                let mut ins_buf = Vec::new();
                let mut out = Vec::with_capacity(entries.len());
                for read in entries {
                    if !passes_min_bq_raw(read.qpos, &read.bam, min_bq) {
                        continue;
                    }
                    out.push(format_query_base(
                        &read.bam,
                        read.qpos,
                        read.indel,
                        read.cigar_ind,
                        read.is_del,
                        read.is_refskip,
                        read.is_head,
                        read.is_tail,
                        pos,
                        ref_slice,
                        mark_matches,
                        mark_ends,
                        add_indels,
                        &mut ins_buf,
                    ));
                }
                out
            },
        )?;

        // Match pysam 0.24.1 quirk: returns `""` (empty str) when 0 bases pass min_base_quality.
        if out_list.is_empty() {
            Ok(PyString::new(py, "").into_any().unbind())
        } else {
            Ok(PyList::new(py, out_list)?.into_any().unbind())
        }
    }

    fn get_query_qualities(&self, py: Python<'_>) -> PyResult<Vec<i32>> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.visit_entries(
            py,
            |state| {
                state
                    .plp
                    .entries()
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, state.plp.bam(e.node), min_bq))
                    .map(|e| {
                        let b = state.plp.bam(e.node);
                        if e.qpos < 0 || (e.qpos as usize) >= b.l_qseq() {
                            0
                        } else {
                            i32::from(b.qual_at(e.qpos as usize))
                        }
                    })
                    .collect()
            },
            |entries| {
                entries
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, &e.bam, min_bq))
                    .map(|e| {
                        let b = &e.bam;
                        if e.qpos < 0 || (e.qpos as usize) >= b.l_qseq() {
                            0
                        } else {
                            i32::from(b.qual_at(e.qpos as usize))
                        }
                    })
                    .collect()
            },
        )
    }

    fn get_mapping_qualities(&self, py: Python<'_>) -> PyResult<Vec<i32>> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.visit_entries(
            py,
            |state| {
                state
                    .plp
                    .entries()
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, state.plp.bam(e.node), min_bq))
                    .map(|e| i32::from(state.plp.bam(e.node).mapq()))
                    .collect()
            },
            |entries| {
                entries
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, &e.bam, min_bq))
                    .map(|e| i32::from(e.bam.mapq()))
                    .collect()
            },
        )
    }

    fn get_query_names(&self, py: Python<'_>) -> PyResult<Vec<String>> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.visit_entries(
            py,
            |state| {
                state
                    .plp
                    .entries()
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, state.plp.bam(e.node), min_bq))
                    .map(|e| String::from_utf8_lossy(state.plp.bam(e.node).qname()).into_owned())
                    .collect()
            },
            |entries| {
                entries
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, &e.bam, min_bq))
                    .map(|e| String::from_utf8_lossy(e.bam.qname()).into_owned())
                    .collect()
            },
        )
    }

    fn get_query_positions(&self, py: Python<'_>) -> PyResult<Vec<usize>> {
        let min_bq = self.min_base_quality.load(Ordering::Relaxed);
        self.visit_entries(
            py,
            |state| {
                state
                    .plp
                    .entries()
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, state.plp.bam(e.node), min_bq))
                    .map(|e| e.qpos.max(0) as usize)
                    .collect()
            },
            |entries| {
                entries
                    .iter()
                    .filter(|e| passes_min_bq_raw(e.qpos, &e.bam, min_bq))
                    .map(|e| e.qpos.max(0) as usize)
                    .collect()
            },
        )
    }

    fn __str__(&self, py: Python<'_>) -> PyResult<String> {
        let mut lines = Vec::with_capacity(self.n_raw + 1);
        lines.push(format!("{}\t{}\t{}", self.tid, self.pos, self.n_raw));
        for pr in self.pileups(py)? {
            lines.push(pr.__str__());
        }
        Ok(lines.join("\n"))
    }

    fn __repr__(&self) -> String {
        format!(
            "PileupColumn(reference_name={:?}, pos={}, nsegments={})",
            self.reference_name, self.pos, self.n_raw,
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

/// Record source feeding `Plp::auto`: synchronous `RawBamQuery` for local indexed BAMs
/// (zero extra reader thread, zero header re-parse, raw-byte pre-filtering), falling back to
/// `samx_core::pileup::input::Input` for CRAM, SAM, SAM.gz, remote URLs, and unindexed scans.
enum PileupSource {
    General(Input),
    RawBam(SendRawBamQuery),
}

impl PileupSource {
    #[inline]
    fn next_filtered(&mut self, b: &mut Bam, cfg: &FilterConfig) -> io::Result<bool> {
        match self {
            PileupSource::General(input) => loop {
                if !input.next(b)? {
                    return Ok(false);
                }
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
            },
            PileupSource::RawBam(query) => loop {
                if !query.0.read_record(&mut b.data)? {
                    return Ok(false);
                }
                let raw = RawRecord(&b.data);
                let flag = i32::from(raw.flag());
                if raw.tid() < 0 || (flag & i32::from(BAM_FUNMAP)) != 0 {
                    continue;
                }
                if cfg.flag_require != 0 && (cfg.flag_require & flag) == 0 {
                    continue;
                }
                if cfg.flag_filter != 0 && (cfg.flag_filter & flag) != 0 {
                    continue;
                }
                if i32::from(raw.mapq()) < cfg.min_mapping_quality {
                    continue;
                }
                if cfg.ignore_orphans
                    && (raw.flag() & BAM_FPAIRED) != 0
                    && (raw.flag() & BAM_FPROPER_PAIR) == 0
                {
                    continue;
                }
                b.parse()?;
                return Ok(true);
            },
        }
    }
}

/// Lightweight per-node identity stored inside `Plp` (reset to `id = 0` by `Plp` whenever a new
/// read enters the slot).
#[derive(Default, Clone, Copy)]
struct NodeMeta {
    id: u64,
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

/// Previous column held for 1 iteration step so streaming `for col in it:` loops never allocate
/// `Vec<ColEntry>` or bump `Arc<Bam>` refcounts, while `list(it)` / retained columns materialize
/// transparently into owned `ColEntry`s.
struct PendingCol {
    weak: Weak<Mutex<ColStorage>>,
    entries: Vec<(Entry, u64)>,
    epoch: u64,
}

struct PileupState {
    source: PileupSource,
    plp: Plp<NodeMeta>,
    baq: Baq,
    refs: Option<RefCache>,
    header: Arc<Header>,
    last_tid: i32,
    last_ref_name: Arc<str>,
    empty_ref_name: Arc<str>,
    cfg: FilterConfig,
    ignore_overlaps: bool,
    /// `(tid, beg, end)` when a region query is active.
    region_bounds: Option<(i32, i64, i64)>,
    truncate: bool,
    done: bool,
    /// Monotonic column generation counter (starts at 0; first column is 1).
    epoch: u64,
    /// Monotonic read snapshot ID (starts at 1; 0 means uncached in `NodeMeta`).
    next_bam_id: u64,
    /// Cached `Arc<Bam>` per `Plp` node slot, cloned once per unique read (not per column).
    live_bams: Vec<Option<(u64, Arc<Bam>)>>,
    /// Displaced `(id, Arc<Bam>)` snapshots kept alive for 1 step so `prev_col` can resolve them.
    retired_bams: Vec<(u64, Arc<Bam>)>,
    /// Live column at `self.epoch`.
    curr_col: Option<Weak<Mutex<ColStorage>>>,
    /// Previous column at `self.epoch - 1`.
    prev_col: Option<PendingCol>,
    /// Recycled buffer for `PendingCol::entries` (0 mallocs per streaming column).
    spare_entries: Vec<(Entry, u64)>,
}

impl PileupState {
    fn ref_name_for(&mut self, tid: i32) -> Arc<str> {
        if tid == self.last_tid {
            return Arc::clone(&self.last_ref_name);
        }
        let name = if tid >= 0 {
            self.header
                .parsed()
                .reference_sequences()
                .get_index(tid as usize)
                .map(|(k, _)| Arc::<str>::from(String::from_utf8_lossy(k.as_slice())))
                .unwrap_or_else(|| Arc::clone(&self.empty_ref_name))
        } else {
            Arc::clone(&self.empty_ref_name)
        };
        self.last_tid = tid;
        self.last_ref_name = Arc::clone(&name);
        name
    }

    /// Ensure `self.live_bams[node]` matches `self.plp.bam(node)` and return its `(id, Arc<Bam>)`.
    fn sync_live_node(&mut self, node: u32) -> (u64, Arc<Bam>) {
        let idx = node as usize;
        if idx >= self.live_bams.len() {
            self.live_bams.resize_with(idx + 1, || None);
        }
        let ignore_overlaps = self.ignore_overlaps;
        let (live, meta) = self.plp.bam_data_mut(node);
        if meta.id != 0
            && let Some((cached_id, existing)) = self.live_bams[idx].as_ref()
            && *cached_id == meta.id
        {
            if meta.finalized || existing.qual() == live.qual() {
                return (*cached_id, Arc::clone(existing));
            }
            // `tweak_overlap_quality` modified this read's qualities; retire old snapshot
            // and finalize (a read is removed from the overlap table once tweaked).
            let old = self.live_bams[idx].take();
            if let Some(prev) = old {
                self.retired_bams.push(prev);
            }
            let new_id = self.next_bam_id;
            self.next_bam_id += 1;
            let fresh = Arc::new(live.clone());
            meta.id = new_id;
            meta.finalized = true;
            self.live_bams[idx] = Some((new_id, Arc::clone(&fresh)));
            return (new_id, fresh);
        }
        // New read entered this slot; preserve any displaced snapshot for `prev_col`.
        if let Some(prev) = self.live_bams[idx].take() {
            self.retired_bams.push(prev);
        }
        let new_id = self.next_bam_id;
        self.next_bam_id += 1;
        let fresh = Arc::new(live.clone());
        meta.id = new_id;
        meta.finalized = !ignore_overlaps || !node_might_be_tweaked_later(live);
        self.live_bams[idx] = Some((new_id, Arc::clone(&fresh)));
        (new_id, fresh)
    }

    /// Lightweight version of `sync_live_node` returning only the snapshot `id` without bumping
    /// `Arc<Bam>` refcounts (used when demoting `curr_col` -> `prev_col`).
    #[inline]
    fn sync_live_node_id(&mut self, node: u32) -> u64 {
        let idx = node as usize;
        if idx < self.live_bams.len() {
            let (live, meta) = self.plp.bam_data_mut(node);
            if meta.id != 0
                && let Some((cached_id, existing)) = self.live_bams[idx].as_ref()
                && *cached_id == meta.id
                && (meta.finalized || existing.qual() == live.qual())
            {
                return *cached_id;
            }
        }
        self.sync_live_node(node).0
    }

    fn resolve_bam(&self, node: u32, bam_id: u64) -> Option<Arc<Bam>> {
        if let Some(Some((id, arc))) = self.live_bams.get(node as usize)
            && *id == bam_id
        {
            return Some(Arc::clone(arc));
        }
        self.retired_bams
            .iter()
            .rev()
            .find(|(id, _)| *id == bam_id)
            .map(|(_, arc)| Arc::clone(arc))
    }

    fn materialize_prev_col(&mut self) {
        let Some(mut prev) = self.prev_col.take() else {
            return;
        };
        if let Some(storage_arc) = prev.weak.upgrade() {
            let mut owned = Vec::with_capacity(prev.entries.len());
            for &(e, bam_id) in &prev.entries {
                if let Some(bam) = self.resolve_bam(e.node, bam_id) {
                    owned.push(ColEntry {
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
            }
            if let Ok(mut guard) = storage_arc.lock()
                && matches!(*guard, ColStorage::Linked { .. })
            {
                *guard = ColStorage::Owned(owned);
            }
        }
        prev.entries.clear();
        self.spare_entries = prev.entries;
    }

    fn demote_curr_col_to_prev(&mut self) {
        // First settle any existing `prev_col` (either dropped -> 0 work, or retained -> owned).
        self.materialize_prev_col();
        self.retired_bams.clear();

        let Some(curr_weak) = self.curr_col.take() else {
            return;
        };
        if curr_weak.strong_count() == 0 {
            return;
        }
        let n = self.plp.entries().len();
        let mut buf = std::mem::take(&mut self.spare_entries);
        buf.clear();
        buf.reserve(n);
        for i in 0..n {
            let e = self.plp.entries()[i];
            let bam_id = self.sync_live_node_id(e.node);
            buf.push((e, bam_id));
        }
        self.prev_col = Some(PendingCol {
            weak: curr_weak,
            entries: buf,
            epoch: self.epoch,
        });
    }

    /// Materialize both `prev_col` and `curr_col` when the iterator reaches EOF so retained
    /// columns remain valid forever.
    fn finalize_all(&mut self) {
        self.demote_curr_col_to_prev();
        self.materialize_prev_col();
        self.retired_bams.clear();
    }

    fn next_column(
        &mut self,
        self_weak: &Weak<Mutex<Option<PileupState>>>,
    ) -> Result<Option<PyPileupColumn>, PileupErr> {
        if self.done {
            return Ok(None);
        }
        // Snapshot/demote previous column BEFORE `Plp::auto` mutates `self.plp`.
        self.demote_curr_col_to_prev();

        loop {
            let source = &mut self.source;
            let refs = &mut self.refs;
            let header = &self.header;
            let baq = &mut self.baq;
            let cfg = &self.cfg;
            let mut read_err: Option<std::io::Error> = None;

            let step = self.plp.auto(&mut |b: &mut Bam| -> Result<bool, ()> {
                loop {
                    match source.next_filtered(b, cfg) {
                        Ok(false) => return Ok(false),
                        Ok(true) => {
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
                                    let q =
                                        baq::cap_mapq(b, rs.as_slice(), cfg.adjust_capq_threshold);
                                    if q < 0 {
                                        continue;
                                    }
                                    if i32::from(b.mapq()) > q {
                                        b.set_mapq(q as u8);
                                    }
                                    if i32::from(b.mapq()) < cfg.min_mapping_quality {
                                        continue;
                                    }
                                }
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
                    self.finalize_all();
                    return Ok(None);
                }
                Err(e) => {
                    self.done = true;
                    self.finalize_all();
                    if let Some(ioe) = read_err {
                        return Err(PileupErr::Io(ioe));
                    }
                    return Err(PileupErr::Runtime(e.to_string()));
                }
            };

            if self.truncate
                && let Some((rt, rb, re)) = self.region_bounds
                && (tid != rt || pos < rb || pos >= re)
            {
                continue;
            }

            let ref_name = self.ref_name_for(tid);
            let ref_seq = self.refs.as_mut().and_then(|rc| rc.get(&self.header, tid));
            let n_raw = self.plp.entries().len();

            self.epoch += 1;
            let epoch = self.epoch;
            let storage = Arc::new(Mutex::new(ColStorage::Linked {
                state: Weak::clone(self_weak),
                epoch,
            }));
            self.curr_col = Some(Arc::downgrade(&storage));

            return Ok(Some(PyPileupColumn {
                tid,
                reference_name: ref_name,
                pos,
                n_raw,
                header: Arc::clone(&self.header),
                ref_seq,
                min_base_quality: AtomicU8::new(self.cfg.min_base_quality),
                storage,
            }));
        }
    }
}

enum PileupErr {
    Io(std::io::Error),
    Runtime(String),
}

impl PileupErr {
    fn into_pyerr(self) -> PyErr {
        match self {
            Self::Io(e) => io_err(e),
            Self::Runtime(msg) => PyRuntimeError::new_err(msg),
        }
    }
}

/// Iterator yielding `PileupColumn` objects (`pysam.IteratorColumn`).
#[pyclass(name = "IteratorColumn", module = "pysamx")]
pub struct PyIteratorColumn {
    pub(crate) owner: Option<Py<PyAlignmentFile>>,
    state: Arc<Mutex<Option<PileupState>>>,
    has_reference: bool,
}

impl Drop for PyIteratorColumn {
    fn drop(&mut self) {
        let finalize = || {
            if let Ok(mut guard) = self.state.lock() {
                if let Some(state) = guard.as_mut() {
                    state.finalize_all();
                }
                *guard = None;
            }
        };
        // Detach before acquiring `self.state` so deallocation under `_Py_DecRefShared`
        // cannot block a 3.14t stop-the-world GC pause waiting on another thread.
        if Python::try_attach(|py| py.detach(finalize)).is_none() {
            finalize();
        }
    }
}

#[pymethods]
impl PyIteratorColumn {
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        if let Some(owner) = &self.owner {
            visit.call(owner)?;
        }
        Ok(())
    }

    fn __clear__(&mut self, py: Python<'_>) {
        py.detach(|| {
            let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(state) = guard.as_mut() {
                state.finalize_all();
            }
            *guard = None;
        });
        self.owner = None;
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<PyPileupColumn>> {
        if self
            .owner
            .as_ref()
            .is_some_and(|owner| owner.borrow(py).is_closed())
        {
            return Err(PyValueError::new_err("I/O operation on closed file"));
        }
        let res: Result<Option<PyPileupColumn>, PileupErr> = py.detach(|| {
            let mut guard = self
                .state
                .lock()
                .map_err(|_| PileupErr::Runtime("pileup iterator lock poisoned".into()))?;
            let weak = Arc::downgrade(&self.state);
            let Some(state) = guard.as_mut() else {
                return Ok(None);
            };
            let next = state.next_column(&weak)?;
            if next.is_none() {
                *guard = None;
            }
            Ok(next)
        });
        res.map_err(PileupErr::into_pyerr)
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
        OpenError::Index => PyValueError::new_err(format!(
            "fetch/pileup called on file without index: '{path}'"
        )),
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

#[allow(clippy::type_complexity)]
fn resolve_region(
    header: &Header,
    contig: Option<&str>,
    start: Option<i64>,
    stop: Option<i64>,
    region_str: Option<&str>,
) -> PyResult<Option<Result<(i32, i64, i64), ()>>> {
    let refs = header.parsed().reference_sequences();
    if let Some(reg) = region_str
        && !reg.is_empty()
    {
        let parsed =
            region::parse(reg, header).map_err(|e| PyValueError::new_err(e.to_string()))?;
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
    if let (Some(s), Some(e)) = (start, stop)
        && e < s
    {
        return Err(PyValueError::new_err(format!(
            "invalid region: stop ({e}) < start ({s})"
        )));
    }
    if end <= beg || beg >= ref_len {
        return Ok(Some(Err(())));
    }
    Ok(Some(Ok((tid as i32, beg, end))))
}

/// Fast-path check for whether `start`/`stop` specify a short region (`<= 500 kb`).
fn is_short_region(start: Option<i64>, stop: Option<i64>, region: Option<&str>) -> bool {
    if let (Some(s), Some(e)) = (start, stop) {
        return e >= s && (e - s) <= SHORT_REGION_SINGLE_THREAD_BP;
    }
    if let Some(reg) = region
        && let Some((_, coords)) = reg.rsplit_once(':')
        && let Some((s, e)) = coords.split_once('-')
    {
        let s_clean: String = s.chars().filter(|c| *c != ',').collect();
        let e_clean: String = e.chars().filter(|c| *c != ',').collect();
        if let (Ok(sv), Ok(ev)) = (s_clean.parse::<i64>(), e_clean.parse::<i64>()) {
            return ev >= sv && (ev - sv) <= SHORT_REGION_SINGLE_THREAD_BP;
        }
    }
    false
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
    open_pileup_impl(
        py,
        filename,
        None,
        None,
        false,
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

/// Fast path for `AlignmentFile.pileup(...)` that reuses the already-parsed `Arc<Header>` and
/// cached BAM index (when available), avoiding header re-parsing, `.bai` reloads, and background
/// reader thread startup on local indexed BAM queries.
#[allow(clippy::too_many_arguments)]
pub(crate) fn open_pileup_with_header(
    py: Python<'_>,
    filename: &str,
    known_header: Arc<Header>,
    known_bam_index: Option<&dyn BinningIndex>,
    is_bam: bool,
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
    open_pileup_impl(
        py,
        filename,
        Some(known_header),
        known_bam_index,
        is_bam,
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

#[allow(clippy::too_many_arguments)]
fn open_pileup_impl(
    py: Python<'_>,
    filename: &str,
    known_header: Option<Arc<Header>>,
    known_bam_index: Option<&dyn BinningIndex>,
    is_bam: bool,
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

    let remote = is_url(filename);
    let has_region_arg = contig.is_some() || region.is_some_and(|r| !r.is_empty());

    // Fast path: local indexed BAM with known header -> synchronous RawBamQuery directly on
    // index chunks (no header re-read, no OS reader thread, no BGZF thread-pool startup on short
    // windows, and raw-byte pre-filtering before Bam::parse).
    let (source, header, region_bounds) = if is_bam
        && !remote
        && has_region_arg
        && let Some(header) = known_header
    {
        let bounds = match resolve_region(&header, contig, start, stop, region)? {
            None => None,
            Some(Err(())) => {
                return Ok(PyIteratorColumn {
                    owner: None,
                    state: Arc::new(Mutex::new(None)),
                    has_reference: use_ref,
                });
            }
            Some(Ok(b)) => Some(b),
        };
        if let Some((tid, beg, end)) = bounds {
            let loaded_index;
            let idx_ref: &dyn BinningIndex = match known_bam_index {
                Some(idx) => idx,
                None => {
                    loaded_index = catch_index(|| load_bam_index(filename, index_filename))
                        .map_err(|e| {
                            if e.kind() == std::io::ErrorKind::InvalidData {
                                io_err(e)
                            } else {
                                PyValueError::new_err(format!(
                                    "fetch/pileup called on file without index: '{filename}'"
                                ))
                            }
                        })?;
                    loaded_index.as_ref()
                }
            };
            let chunks =
                catch_index(|| query_chunks(idx_ref, tid as usize, beg as u64, end as u64))
                    .map_err(io_err)?;
            let bgzf_threads = if (end - beg) <= SHORT_REGION_SINGLE_THREAD_BP {
                0
            } else {
                threads.saturating_sub(1)
            };
            let query =
                RawBamQuery::new(filename, bgzf_threads, chunks, tid, beg, end).map_err(io_err)?;
            (
                PileupSource::RawBam(SendRawBamQuery(query)),
                header,
                Some((tid, beg, end)),
            )
        } else {
            // Region "." (Region::All) -> stream whole file via general `Input`.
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
            let mut input = py
                .detach(|| {
                    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        Input::open(filename, index_filename, false, &input_opts)
                    }))
                    .unwrap_or_else(|_| Err(OpenError::Open("corrupt or invalid index".into())))
                })
                .map_err(|e| open_err(filename, e))?;
            input.stream_all();
            (PileupSource::General(input), header, None)
        }
    } else {
        let ref_for_cram = reference_filename
            .map(PathBuf::from)
            .or_else(|| fasta_path.as_ref().map(PathBuf::from));
        let bgzf_threads = if !remote && has_region_arg && is_short_region(start, stop, region) {
            0
        } else {
            threads.saturating_sub(1)
        };
        let input_opts = InputOpts {
            reference: ref_for_cram,
            threads: bgzf_threads,
            decode_md: false,
            shared_reference: false,
            filter: None,
        };
        let mut input = py
            .detach(|| {
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    Input::open(filename, index_filename, has_region_arg, &input_opts)
                }))
                .unwrap_or_else(|_| Err(OpenError::Open("corrupt or invalid index".into())))
            })
            .map_err(|e| open_err(filename, e))?;
        let header = known_header.unwrap_or_else(|| Arc::new(input.header.clone()));

        let bounds = match resolve_region(&header, contig, start, stop, region)? {
            None => None,
            Some(Err(())) => {
                return Ok(PyIteratorColumn {
                    owner: None,
                    state: Arc::new(Mutex::new(None)),
                    has_reference: use_ref,
                });
            }
            Some(Ok(b)) => Some(b),
        };

        if let Some((tid, beg, end)) = bounds {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                input.query(tid, beg, end);
            }))
            .map_err(|_| PyValueError::new_err("corrupt or invalid index"))?;
        } else {
            input.stream_all();
        }
        (PileupSource::General(input), header, bounds)
    };

    let refs = if use_ref {
        let fa_path = fasta_path.as_deref().expect("checked use_ref");
        let fai = py
            .detach(|| Faidx::load3(fa_path, None, None, FaFormat::Fasta))
            .map_err(|()| PyOSError::new_err(format!("failed to load FASTA file '{fa_path}'")))?;
        Some(RefCache::new(fai))
    } else {
        None
    };

    let mut plp: Plp<NodeMeta> = Plp::new();
    if ignore_overlaps {
        plp.init_overlaps();
    }
    let maxcnt = if max_depth <= 0 { i32::MAX } else { max_depth };
    plp.set_maxcnt(maxcnt);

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

    let empty_ref_name = Arc::<str>::from("");

    Ok(PyIteratorColumn {
        owner: None,
        state: Arc::new(Mutex::new(Some(PileupState {
            source,
            plp,
            baq: Baq::default(),
            refs,
            header,
            last_tid: -2,
            last_ref_name: Arc::clone(&empty_ref_name),
            empty_ref_name,
            cfg,
            ignore_overlaps,
            region_bounds,
            truncate,
            done: false,
            epoch: 0,
            next_bam_id: 1,
            live_bams: Vec::new(),
            retired_bams: Vec::new(),
            curr_col: None,
            prev_col: None,
            spare_entries: Vec::new(),
        }))),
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
    stepper="samtools",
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
