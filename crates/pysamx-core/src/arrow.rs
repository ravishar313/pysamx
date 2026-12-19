//! Zero-copy Apache Arrow C Data Interface builders (Phase 2B).
//!
//! Implements the stable Apache Arrow C Data Interface (`ArrowSchema`, `ArrowArray`,
//! `ArrowArrayStream`) directly in Rust with zero extra Cargo dependencies so both
//! `polars.from_arrow(stream)` and `pyarrow.table(stream)` / `RecordBatchReader.from_stream`
//! consume batches directly from Rust-allocated buffers without copying.

use std::ffi::{CStr, CString, c_char, c_int, c_void};
use std::io;
use std::ptr;

use samx_core::pileup::bam::{BAM_FUNMAP, Bam, SEQ_NT16_STR};
use samx_core::rawbam::{RawRecord, cigar_rlen};

/// Arrow schema flag indicating a field may contain null values.
pub const ARROW_FLAG_NULLABLE: i64 = 2;

const CIGAR_OPS: &[u8; 10] = b"MIDNSHP=XB";

const FMT_STRUCT: &[u8] = b"+s\0";
const FMT_UTF8: &[u8] = b"u\0";
const FMT_UINT8: &[u8] = b"C\0";
const FMT_UINT16: &[u8] = b"S\0";
const FMT_INT32: &[u8] = b"i\0";
const FMT_INT64: &[u8] = b"l\0";

// ---------------------------------------------------------------------------
// Stable Apache Arrow C Data Interface structs
// ---------------------------------------------------------------------------

#[repr(C)]
pub struct ArrowSchema {
    pub format: *const c_char,
    pub name: *const c_char,
    pub metadata: *const c_char,
    pub flags: i64,
    pub n_children: i64,
    pub children: *mut *mut ArrowSchema,
    pub dictionary: *mut ArrowSchema,
    pub release: Option<unsafe extern "C" fn(*mut ArrowSchema)>,
    pub private_data: *mut c_void,
}

#[repr(C)]
pub struct ArrowArray {
    pub length: i64,
    pub null_count: i64,
    pub offset: i64,
    pub n_buffers: i64,
    pub n_children: i64,
    pub buffers: *mut *const c_void,
    pub children: *mut *mut ArrowArray,
    pub dictionary: *mut ArrowArray,
    pub release: Option<unsafe extern "C" fn(*mut ArrowArray)>,
    pub private_data: *mut c_void,
}

#[repr(C)]
pub struct ArrowArrayStream {
    pub get_schema: Option<unsafe extern "C" fn(*mut ArrowArrayStream, *mut ArrowSchema) -> c_int>,
    pub get_next: Option<unsafe extern "C" fn(*mut ArrowArrayStream, *mut ArrowArray) -> c_int>,
    pub get_last_error: Option<unsafe extern "C" fn(*mut ArrowArrayStream) -> *const c_char>,
    pub release: Option<unsafe extern "C" fn(*mut ArrowArrayStream)>,
    pub private_data: *mut c_void,
}

// SAFETY: All backing pointers inside exported Arrow structs are owned allocations freed exclusively
// by the corresponding `release` callback.
unsafe impl Send for ArrowSchema {}
unsafe impl Send for ArrowArray {}
unsafe impl Send for ArrowArrayStream {}

// ---------------------------------------------------------------------------
// Schema definition & column metadata
// ---------------------------------------------------------------------------

/// Core alignment columns supported by zero-copy Arrow export.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ArrowColumn {
    Qname,
    Flag,
    Rname,
    Tid,
    Pos,
    End,
    Mapq,
    Cigar,
    Rnext,
    Pnext,
    Tlen,
    Seq,
    Qual,
}

/// Default column order matching standard SAM/BAM record fields.
pub const DEFAULT_COLUMNS: &[ArrowColumn] = &[
    ArrowColumn::Qname,
    ArrowColumn::Flag,
    ArrowColumn::Rname,
    ArrowColumn::Tid,
    ArrowColumn::Pos,
    ArrowColumn::End,
    ArrowColumn::Mapq,
    ArrowColumn::Cigar,
    ArrowColumn::Rnext,
    ArrowColumn::Pnext,
    ArrowColumn::Tlen,
    ArrowColumn::Seq,
    ArrowColumn::Qual,
];

impl ArrowColumn {
    /// Parse a column name into an [`ArrowColumn`].
    pub fn from_name(name: &str) -> Result<Self, String> {
        match name {
            "qname" => Ok(Self::Qname),
            "flag" => Ok(Self::Flag),
            "rname" => Ok(Self::Rname),
            "tid" => Ok(Self::Tid),
            "pos" => Ok(Self::Pos),
            "end" => Ok(Self::End),
            "mapq" => Ok(Self::Mapq),
            "cigar" => Ok(Self::Cigar),
            "rnext" => Ok(Self::Rnext),
            "pnext" => Ok(Self::Pnext),
            "tlen" => Ok(Self::Tlen),
            "seq" => Ok(Self::Seq),
            "qual" => Ok(Self::Qual),
            other => Err(format!(
                "unknown Arrow column {other:?}; valid columns: \
                 qname, flag, rname, tid, pos, end, mapq, cigar, rnext, pnext, tlen, seq, qual"
            )),
        }
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::Qname => "qname",
            Self::Flag => "flag",
            Self::Rname => "rname",
            Self::Tid => "tid",
            Self::Pos => "pos",
            Self::End => "end",
            Self::Mapq => "mapq",
            Self::Cigar => "cigar",
            Self::Rnext => "rnext",
            Self::Pnext => "pnext",
            Self::Tlen => "tlen",
            Self::Seq => "seq",
            Self::Qual => "qual",
        }
    }

    const fn arrow_format(self) -> &'static [u8] {
        match self {
            Self::Qname | Self::Rname | Self::Cigar | Self::Rnext | Self::Seq | Self::Qual => {
                FMT_UTF8
            }
            Self::Flag => FMT_UINT16,
            Self::Tid => FMT_INT32,
            Self::Pos | Self::End | Self::Pnext | Self::Tlen => FMT_INT64,
            Self::Mapq => FMT_UINT8,
        }
    }

    const fn is_nullable(self) -> bool {
        matches!(
            self,
            Self::Rname | Self::End | Self::Cigar | Self::Rnext | Self::Seq | Self::Qual
        )
    }
}

/// Resolve an optional list of column names, defaulting to [`DEFAULT_COLUMNS`].
pub fn resolve_columns(names: Option<&[String]>) -> Result<Vec<ArrowColumn>, String> {
    let Some(names) = names else {
        return Ok(DEFAULT_COLUMNS.to_vec());
    };
    if names.is_empty() {
        return Err("columns must not be empty".to_string());
    }
    let mut cols = Vec::with_capacity(names.len());
    for n in names {
        cols.push(ArrowColumn::from_name(n)?);
    }
    Ok(cols)
}

// ---------------------------------------------------------------------------
// Column builders (backing Rust Vec buffers exported zero-copy)
// ---------------------------------------------------------------------------

struct ValidityBuilder {
    bytes: Vec<u8>,
    null_count: i64,
    len: usize,
}

impl ValidityBuilder {
    fn with_capacity(rows: usize) -> Self {
        Self {
            bytes: Vec::with_capacity(rows.min(65_536).div_ceil(8)),
            null_count: 0,
            len: 0,
        }
    }

    #[inline]
    fn push(&mut self, valid: bool) {
        let bit = self.len & 7;
        if bit == 0 {
            self.bytes.push(0);
        }
        if valid {
            if let Some(last) = self.bytes.last_mut() {
                *last |= 1u8 << bit;
            }
        } else {
            self.null_count += 1;
        }
        self.len += 1;
    }

    fn finish(self) -> (Option<Vec<u8>>, i64) {
        if self.null_count == 0 {
            (None, 0)
        } else {
            (Some(self.bytes), self.null_count)
        }
    }
}

struct Utf8Column {
    validity: Option<ValidityBuilder>,
    offsets: Vec<i32>,
    data: Vec<u8>,
}

impl Utf8Column {
    fn new(nullable: bool, cap: usize) -> Self {
        let mut offsets = Vec::with_capacity(cap.min(65_536).saturating_add(1));
        offsets.push(0);
        Self {
            validity: nullable.then(|| ValidityBuilder::with_capacity(cap)),
            offsets,
            data: Vec::new(),
        }
    }

    #[inline]
    fn push_bytes(&mut self, bytes: &[u8]) -> io::Result<()> {
        let next_len = self.data.len().checked_add(bytes.len()).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "Arrow utf8 buffer overflow")
        })?;
        if next_len > i32::MAX as usize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Arrow utf8 batch exceeds 2 GiB offset limit; reduce batch_size",
            ));
        }
        if let Some(v) = &mut self.validity {
            v.push(true);
        }
        self.data.extend_from_slice(bytes);
        self.offsets.push(next_len as i32);
        Ok(())
    }

    #[inline]
    fn push_str_lossy(&mut self, bytes: &[u8]) -> io::Result<()> {
        if std::str::from_utf8(bytes).is_ok() {
            self.push_bytes(bytes)
        } else {
            let s = String::from_utf8_lossy(bytes);
            self.push_bytes(s.as_bytes())
        }
    }

    #[inline]
    fn push_null(&mut self) {
        if let Some(v) = &mut self.validity {
            v.push(false);
        }
        let cur = *self.offsets.last().unwrap_or(&0);
        self.offsets.push(cur);
    }

    fn finish(self, rows: usize) -> ColumnData {
        let (validity, null_count) = match self.validity {
            Some(v) => v.finish(),
            None => (None, 0),
        };
        ColumnData::Utf8 {
            len: rows,
            null_count,
            validity,
            offsets: self.offsets,
            data: self.data,
        }
    }
}

enum ColumnBuilder {
    Qname(Utf8Column),
    Flag(Vec<u16>),
    Rname(Utf8Column),
    Tid(Vec<i32>),
    Pos(Vec<i64>),
    End {
        validity: ValidityBuilder,
        values: Vec<i64>,
    },
    Mapq(Vec<u8>),
    Cigar(Utf8Column),
    Rnext(Utf8Column),
    Pnext(Vec<i64>),
    Tlen(Vec<i64>),
    Seq(Utf8Column),
    Qual(Utf8Column),
}

impl ColumnBuilder {
    fn new(col: ArrowColumn, cap: usize) -> Self {
        let cap = cap.min(65_536);
        match col {
            ArrowColumn::Qname => Self::Qname(Utf8Column::new(false, cap)),
            ArrowColumn::Flag => Self::Flag(Vec::with_capacity(cap)),
            ArrowColumn::Rname => Self::Rname(Utf8Column::new(true, cap)),
            ArrowColumn::Tid => Self::Tid(Vec::with_capacity(cap)),
            ArrowColumn::Pos => Self::Pos(Vec::with_capacity(cap)),
            ArrowColumn::End => Self::End {
                validity: ValidityBuilder::with_capacity(cap),
                values: Vec::with_capacity(cap),
            },
            ArrowColumn::Mapq => Self::Mapq(Vec::with_capacity(cap)),
            ArrowColumn::Cigar => Self::Cigar(Utf8Column::new(true, cap)),
            ArrowColumn::Rnext => Self::Rnext(Utf8Column::new(true, cap)),
            ArrowColumn::Pnext => Self::Pnext(Vec::with_capacity(cap)),
            ArrowColumn::Tlen => Self::Tlen(Vec::with_capacity(cap)),
            ArrowColumn::Seq => Self::Seq(Utf8Column::new(true, cap)),
            ArrowColumn::Qual => Self::Qual(Utf8Column::new(true, cap)),
        }
    }

    fn utf8(&self) -> Option<&Utf8Column> {
        match self {
            Self::Qname(c)
            | Self::Rname(c)
            | Self::Cigar(c)
            | Self::Rnext(c)
            | Self::Seq(c)
            | Self::Qual(c) => Some(c),
            _ => None,
        }
    }

    fn reserve_row(&mut self, bytes: usize) -> io::Result<()> {
        fn reserve<T>(v: &mut Vec<T>, n: usize) -> io::Result<()> {
            v.try_reserve(n).map_err(io::Error::other)
        }
        fn validity(v: &mut ValidityBuilder) -> io::Result<()> {
            reserve(&mut v.bytes, 1)
        }
        match self {
            Self::Qname(c)
            | Self::Rname(c)
            | Self::Cigar(c)
            | Self::Rnext(c)
            | Self::Seq(c)
            | Self::Qual(c) => {
                reserve(&mut c.data, bytes)?;
                reserve(&mut c.offsets, 1)?;
                if let Some(v) = &mut c.validity {
                    validity(v)?;
                }
                Ok(())
            }
            Self::Flag(v) => reserve(v, 1),
            Self::Tid(v) => reserve(v, 1),
            Self::Pos(v) | Self::Pnext(v) | Self::Tlen(v) => reserve(v, 1),
            Self::Mapq(v) => reserve(v, 1),
            Self::End {
                validity: v,
                values,
            } => {
                validity(v)?;
                reserve(values, 1)
            }
        }
    }

    fn finish(self, rows: usize) -> ColumnData {
        match self {
            Self::Qname(c)
            | Self::Rname(c)
            | Self::Cigar(c)
            | Self::Rnext(c)
            | Self::Seq(c)
            | Self::Qual(c) => c.finish(rows),
            Self::Flag(v) => ColumnData::U16 { len: rows, data: v },
            Self::Tid(v) => ColumnData::I32 { len: rows, data: v },
            Self::Pos(v) | Self::Pnext(v) | Self::Tlen(v) => ColumnData::I64 {
                len: rows,
                null_count: 0,
                validity: None,
                data: v,
            },
            Self::End { validity, values } => {
                let (val_buf, null_count) = validity.finish();
                ColumnData::I64 {
                    len: rows,
                    null_count,
                    validity: val_buf,
                    data: values,
                }
            }
            Self::Mapq(v) => ColumnData::U8 { len: rows, data: v },
        }
    }
}

/// Finalized columnar batch ready to move zero-copy into an [`ArrowArray`].
pub enum ColumnData {
    Utf8 {
        len: usize,
        null_count: i64,
        validity: Option<Vec<u8>>,
        offsets: Vec<i32>,
        data: Vec<u8>,
    },
    U8 {
        len: usize,
        data: Vec<u8>,
    },
    U16 {
        len: usize,
        data: Vec<u16>,
    },
    I32 {
        len: usize,
        data: Vec<i32>,
    },
    I64 {
        len: usize,
        null_count: i64,
        validity: Option<Vec<u8>>,
        data: Vec<i64>,
    },
}

/// One finalized record batch of alignment columns.
pub struct ArrowBatch {
    pub num_rows: usize,
    pub columns: Vec<ColumnData>,
}

/// Trait implemented by streaming batch readers backing an [`ArrowArrayStream`].
pub trait BatchProducer: Send {
    fn next_batch(&mut self) -> io::Result<Option<ArrowBatch>>;
}

/// Accumulates BAM records (raw bytes or decoded `Bam`) into columnar Arrow buffers.
pub struct RecordBatchBuilder {
    columns: Vec<ArrowColumn>,
    builders: Vec<ColumnBuilder>,
    ref_names: Vec<Vec<u8>>,
    rows: usize,
    capacity: usize,
    scratch: Vec<u8>,
}

impl RecordBatchBuilder {
    pub fn new(columns: Vec<ArrowColumn>, ref_names: Vec<Vec<u8>>, capacity: usize) -> Self {
        let cap = capacity.max(1);
        let builders = columns
            .iter()
            .map(|&c| ColumnBuilder::new(c, cap))
            .collect();
        Self {
            columns,
            builders,
            ref_names,
            rows: 0,
            capacity: cap,
            scratch: Vec::with_capacity(256),
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.rows
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.rows == 0
    }

    #[inline]
    pub fn is_full(&self) -> bool {
        self.rows >= self.capacity
            || self
                .builders
                .iter()
                .any(|b| b.utf8().is_some_and(|c| c.data.len() >= 128 * 1024 * 1024))
    }

    fn row_sizes(
        &self,
        qname: &[u8],
        tid: i32,
        mtid: i32,
        seq: usize,
        cigar: usize,
        qual: usize,
    ) -> Vec<usize> {
        let text_len = |v: &[u8]| String::from_utf8_lossy(v).len();
        let ref_len = |id: i32| {
            usize::try_from(id)
                .ok()
                .and_then(|i| self.ref_names.get(i))
                .map_or(0, |n| text_len(n))
        };
        self.columns
            .iter()
            .map(|c| match c {
                ArrowColumn::Qname => text_len(qname),
                ArrowColumn::Rname => ref_len(tid),
                ArrowColumn::Rnext => ref_len(mtid),
                ArrowColumn::Seq => seq,
                ArrowColumn::Cigar => cigar.saturating_mul(11),
                ArrowColumn::Qual => qual,
                _ => 0,
            })
            .collect()
    }

    fn exceeds_offsets(&self, sizes: &[usize]) -> bool {
        self.builders.iter().zip(sizes).any(|(b, n)| {
            b.utf8().is_some_and(|c| {
                c.data
                    .len()
                    .checked_add(*n)
                    .is_none_or(|len| len > i32::MAX as usize)
            })
        })
    }

    fn prepare_row(&mut self, sizes: &[usize]) -> io::Result<()> {
        if self.exceeds_offsets(sizes) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Arrow utf8 offset limit exceeded",
            ));
        }
        for (b, n) in self.builders.iter_mut().zip(sizes) {
            b.reserve_row(*n)?;
        }
        self.scratch
            .try_reserve(sizes.iter().copied().max().unwrap_or(0))
            .map_err(io::Error::other)?;
        Ok(())
    }

    pub fn would_overflow_raw(&self, buf: &[u8]) -> bool {
        let raw = RawRecord(buf);
        self.exceeds_offsets(&self.row_sizes(
            raw.qname(),
            raw.tid(),
            raw.mtid(),
            raw.l_qseq(),
            usize::from(u16::from_le_bytes([buf[12], buf[13]])),
            raw.qual().len(),
        ))
    }

    pub fn would_overflow_bam(&self, bam: &Bam) -> bool {
        self.exceeds_offsets(&self.row_sizes(
            bam.qname(),
            bam.tid(),
            bam.mtid(),
            bam.l_qseq(),
            bam.cigar.len(),
            bam.qual().len(),
        ))
    }

    /// Append an undecoded raw BAM record (zero `Bam` allocation).
    pub fn push_raw(&mut self, buf: &[u8]) -> io::Result<()> {
        let raw = RawRecord(buf);
        let tid = raw.tid();
        let pos = raw.pos();
        let flag = raw.flag();
        let mapq = raw.mapq();
        let mtid = raw.mtid();
        let mpos = raw.mpos();
        let tlen = i64::from(i32::from_le_bytes([buf[28], buf[29], buf[30], buf[31]]));
        let l_qseq = raw.l_qseq();

        let needs_cigar = self
            .columns
            .iter()
            .any(|c| matches!(c, ArrowColumn::End | ArrowColumn::Cigar));
        let cigar_bytes = if needs_cigar { raw.cigar()? } else { &[] };

        let l_qname = usize::from(buf[8]);
        let n_cigar = usize::from(u16::from_le_bytes([buf[12], buf[13]]));
        let seq_start = 32 + l_qname + 4 * n_cigar;
        let seq_packed = buf
            .get(seq_start..seq_start + l_qseq.div_ceil(2))
            .unwrap_or(&[]);

        let sizes = self.row_sizes(raw.qname(), tid, mtid, l_qseq, n_cigar, raw.qual().len());
        self.prepare_row(&sizes)?;
        for builder in &mut self.builders {
            match builder {
                ColumnBuilder::Qname(c) => c.push_str_lossy(raw.qname())?,
                ColumnBuilder::Flag(v) => v.push(flag),
                ColumnBuilder::Rname(c) => {
                    if tid >= 0 {
                        if let Some(rn) = self.ref_names.get(tid as usize) {
                            c.push_str_lossy(rn)?;
                        } else {
                            c.push_null();
                        }
                    } else {
                        c.push_null();
                    }
                }
                ColumnBuilder::Tid(v) => v.push(tid),
                ColumnBuilder::Pos(v) => v.push(pos),
                ColumnBuilder::End { validity, values } => {
                    if flag & BAM_FUNMAP == 0 && !cigar_bytes.is_empty() && pos >= 0 {
                        let rlen = cigar_rlen(cigar_bytes);
                        if rlen > 0 {
                            validity.push(true);
                            values.push(pos.saturating_add(rlen));
                        } else {
                            validity.push(false);
                            values.push(0);
                        }
                    } else {
                        validity.push(false);
                        values.push(0);
                    }
                }
                ColumnBuilder::Mapq(v) => v.push(mapq),
                ColumnBuilder::Cigar(c) => {
                    if cigar_bytes.is_empty() {
                        c.push_null();
                    } else {
                        format_cigar_le_bytes(cigar_bytes, &mut self.scratch);
                        c.push_bytes(&self.scratch)?;
                    }
                }
                ColumnBuilder::Rnext(c) => {
                    if mtid >= 0 {
                        if let Some(rn) = self.ref_names.get(mtid as usize) {
                            c.push_str_lossy(rn)?;
                        } else {
                            c.push_null();
                        }
                    } else {
                        c.push_null();
                    }
                }
                ColumnBuilder::Pnext(v) => v.push(mpos),
                ColumnBuilder::Tlen(v) => v.push(tlen),
                ColumnBuilder::Seq(c) => {
                    if l_qseq == 0 {
                        c.push_null();
                    } else {
                        decode_seq_packed(seq_packed, l_qseq, &mut self.scratch);
                        c.push_bytes(&self.scratch)?;
                    }
                }
                ColumnBuilder::Qual(c) => {
                    let quals = raw.qual();
                    if quals.is_empty() || quals[0] == 0xff {
                        c.push_null();
                    } else {
                        encode_qual_ascii(quals, &mut self.scratch);
                        c.push_bytes(&self.scratch)?;
                    }
                }
            }
        }
        self.rows += 1;
        Ok(())
    }

    /// Append a decoded [`Bam`] record (used for SAM/CRAM fallbacks and >32-bit positions).
    pub fn push_bam(&mut self, bam: &Bam) -> io::Result<()> {
        let tid = bam.tid();
        let pos = bam.pos();
        let flag = bam.flag();
        let mapq = bam.mapq();
        let mtid = bam.mtid();
        let mpos = bam.mpos();
        let tlen = bam.isize();
        let l_qseq = bam.l_qseq();

        let sizes = self.row_sizes(
            bam.qname(),
            tid,
            mtid,
            l_qseq,
            bam.cigar.len(),
            bam.qual().len(),
        );
        self.prepare_row(&sizes)?;
        for builder in &mut self.builders {
            match builder {
                ColumnBuilder::Qname(c) => c.push_str_lossy(bam.qname())?,
                ColumnBuilder::Flag(v) => v.push(flag),
                ColumnBuilder::Rname(c) => {
                    if tid >= 0 {
                        if let Some(rn) = self.ref_names.get(tid as usize) {
                            c.push_str_lossy(rn)?;
                        } else {
                            c.push_null();
                        }
                    } else {
                        c.push_null();
                    }
                }
                ColumnBuilder::Tid(v) => v.push(tid),
                ColumnBuilder::Pos(v) => v.push(pos),
                ColumnBuilder::End { validity, values } => {
                    if flag & BAM_FUNMAP == 0 && !bam.cigar.is_empty() && pos >= 0 {
                        let rlen = bam.rlen();
                        if rlen > 0 {
                            validity.push(true);
                            values.push(pos.saturating_add(rlen));
                        } else {
                            validity.push(false);
                            values.push(0);
                        }
                    } else {
                        validity.push(false);
                        values.push(0);
                    }
                }
                ColumnBuilder::Mapq(v) => v.push(mapq),
                ColumnBuilder::Cigar(c) => {
                    if bam.cigar.is_empty() {
                        c.push_null();
                    } else {
                        format_cigar_words(&bam.cigar, &mut self.scratch);
                        c.push_bytes(&self.scratch)?;
                    }
                }
                ColumnBuilder::Rnext(c) => {
                    if mtid >= 0 {
                        if let Some(rn) = self.ref_names.get(mtid as usize) {
                            c.push_str_lossy(rn)?;
                        } else {
                            c.push_null();
                        }
                    } else {
                        c.push_null();
                    }
                }
                ColumnBuilder::Pnext(v) => v.push(mpos),
                ColumnBuilder::Tlen(v) => v.push(tlen),
                ColumnBuilder::Seq(c) => {
                    if l_qseq == 0 {
                        c.push_null();
                    } else {
                        decode_seq_packed(bam.seq(), l_qseq, &mut self.scratch);
                        c.push_bytes(&self.scratch)?;
                    }
                }
                ColumnBuilder::Qual(c) => {
                    let quals = bam.qual();
                    if quals.is_empty() || quals[0] == 0xff {
                        c.push_null();
                    } else {
                        encode_qual_ascii(quals, &mut self.scratch);
                        c.push_bytes(&self.scratch)?;
                    }
                }
            }
        }
        self.rows += 1;
        Ok(())
    }

    /// Take the accumulated batch and reset builders for the next batch.
    pub fn flush(&mut self) -> ArrowBatch {
        let num_rows = self.rows;
        self.rows = 0;
        let cap = self.capacity;
        let fresh: Vec<ColumnBuilder> = self
            .columns
            .iter()
            .map(|&c| ColumnBuilder::new(c, cap))
            .collect();
        let old = std::mem::replace(&mut self.builders, fresh);
        let columns = old.into_iter().map(|b| b.finish(num_rows)).collect();
        ArrowBatch { num_rows, columns }
    }
}

#[inline]
fn write_u32_decimal(mut n: u32, out: &mut Vec<u8>) {
    let mut tmp = [0u8; 10];
    let mut i = tmp.len();
    loop {
        i -= 1;
        tmp[i] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    out.extend_from_slice(&tmp[i..]);
}

#[inline]
fn format_cigar_le_bytes(cigar: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(cigar.len());
    for chunk in cigar.as_chunks::<4>().0 {
        let word = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
        let op = (word & 0xf) as usize;
        if op < CIGAR_OPS.len() {
            write_u32_decimal(word >> 4, out);
            out.push(CIGAR_OPS[op]);
        }
    }
}

#[inline]
fn format_cigar_words(cigar: &[u32], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(cigar.len() * 4);
    for &word in cigar {
        let op = (word & 0xf) as usize;
        if op < CIGAR_OPS.len() {
            write_u32_decimal(word >> 4, out);
            out.push(CIGAR_OPS[op]);
        }
    }
}

#[inline]
fn decode_seq_packed(packed: &[u8], l_qseq: usize, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(l_qseq);
    let pairs = l_qseq / 2;
    for &b in packed.iter().take(pairs) {
        out.push(SEQ_NT16_STR[((b >> 4) & 0xf) as usize]);
        out.push(SEQ_NT16_STR[(b & 0xf) as usize]);
    }
    if l_qseq & 1 == 1
        && let Some(&b) = packed.get(pairs)
    {
        out.push(SEQ_NT16_STR[((b >> 4) & 0xf) as usize]);
    }
}

#[inline]
fn encode_qual_ascii(quals: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(quals.len());
    for &q in quals {
        out.push(q.min(93) + 33);
    }
}

// ---------------------------------------------------------------------------
// ArrowSchema / ArrowArray construction and release callbacks
// ---------------------------------------------------------------------------

struct SchemaPrivate {
    _name: CString,
    _children_ptrs: Box<[*mut ArrowSchema]>,
}

unsafe fn release_schema_impl(schema: *mut ArrowSchema) {
    if schema.is_null() {
        return;
    }
    unsafe {
        let s = &mut *schema;
        if s.release.is_none() {
            return;
        }
        s.release = None;
        if !s.children.is_null() && s.n_children > 0 {
            let slice = std::slice::from_raw_parts_mut(s.children, s.n_children as usize);
            for child_ptr in slice {
                if !child_ptr.is_null() {
                    if let Some(rel) = (**child_ptr).release {
                        rel(*child_ptr);
                    }
                    drop(Box::from_raw(*child_ptr));
                    *child_ptr = ptr::null_mut();
                }
            }
        }
        if !s.private_data.is_null() {
            drop(Box::from_raw(s.private_data as *mut SchemaPrivate));
            s.private_data = ptr::null_mut();
        }
        s.children = ptr::null_mut();
        s.n_children = 0;
    }
}

fn build_leaf_schema(col: ArrowColumn) -> ArrowSchema {
    let name = CString::new(col.name()).expect("column names have no NUL");
    let name_ptr = name.as_ptr();
    let priv_data = Box::new(SchemaPrivate {
        _name: name,
        _children_ptrs: Box::new([]),
    });
    ArrowSchema {
        format: col.arrow_format().as_ptr() as *const c_char,
        name: name_ptr,
        metadata: ptr::null(),
        flags: if col.is_nullable() {
            ARROW_FLAG_NULLABLE
        } else {
            0
        },
        n_children: 0,
        children: ptr::null_mut(),
        dictionary: ptr::null_mut(),
        release: Some(release_schema),
        private_data: Box::into_raw(priv_data) as *mut c_void,
    }
}

pub fn build_struct_schema(columns: &[ArrowColumn]) -> ArrowSchema {
    let mut children_vec: Vec<*mut ArrowSchema> = columns
        .iter()
        .map(|&col| Box::into_raw(Box::new(build_leaf_schema(col))))
        .collect();
    let n_children = children_vec.len() as i64;
    let mut children_box = children_vec.drain(..).collect::<Box<[*mut ArrowSchema]>>();
    let children_ptr = if children_box.is_empty() {
        ptr::null_mut()
    } else {
        children_box.as_mut_ptr()
    };
    let name = CString::new("").expect("empty CString");
    let name_ptr = name.as_ptr();
    let priv_data = Box::new(SchemaPrivate {
        _name: name,
        _children_ptrs: children_box,
    });
    ArrowSchema {
        format: FMT_STRUCT.as_ptr() as *const c_char,
        name: name_ptr,
        metadata: ptr::null(),
        flags: 0,
        n_children,
        children: children_ptr,
        dictionary: ptr::null_mut(),
        release: Some(release_schema),
        private_data: Box::into_raw(priv_data) as *mut c_void,
    }
}

#[allow(dead_code)]
enum ArrayOwner {
    Struct {
        children_ptrs: Box<[*mut ArrowArray]>,
        buffers: Box<[*const c_void]>,
    },
    Utf8 {
        validity: Option<Vec<u8>>,
        offsets: Vec<i32>,
        data: Vec<u8>,
        buffers: Box<[*const c_void]>,
    },
    U8 {
        data: Vec<u8>,
        buffers: Box<[*const c_void]>,
    },
    U16 {
        data: Vec<u16>,
        buffers: Box<[*const c_void]>,
    },
    I32 {
        data: Vec<i32>,
        buffers: Box<[*const c_void]>,
    },
    I64 {
        validity: Option<Vec<u8>>,
        data: Vec<i64>,
        buffers: Box<[*const c_void]>,
    },
}

unsafe fn release_array_impl(array: *mut ArrowArray) {
    if array.is_null() {
        return;
    }
    unsafe {
        let a = &mut *array;
        if a.release.is_none() {
            return;
        }
        a.release = None;
        if !a.children.is_null() && a.n_children > 0 {
            let slice = std::slice::from_raw_parts_mut(a.children, a.n_children as usize);
            for child_ptr in slice {
                if !child_ptr.is_null() {
                    if let Some(rel) = (**child_ptr).release {
                        rel(*child_ptr);
                    }
                    drop(Box::from_raw(*child_ptr));
                    *child_ptr = ptr::null_mut();
                }
            }
        }
        if !a.private_data.is_null() {
            drop(Box::from_raw(a.private_data as *mut ArrayOwner));
            a.private_data = ptr::null_mut();
        }
        a.buffers = ptr::null_mut();
        a.children = ptr::null_mut();
        a.n_buffers = 0;
        a.n_children = 0;
    }
}

fn column_to_array(col: ColumnData) -> ArrowArray {
    match col {
        ColumnData::Utf8 {
            len,
            null_count,
            validity,
            offsets,
            data,
        } => {
            let val_ptr = validity
                .as_ref()
                .map_or(ptr::null(), |v| v.as_ptr() as *const c_void);
            let off_ptr = offsets.as_ptr() as *const c_void;
            let data_ptr = data.as_ptr() as *const c_void;
            let mut buffers: Box<[*const c_void]> = Box::new([val_ptr, off_ptr, data_ptr]);
            let buffers_ptr = buffers.as_mut_ptr();
            let owner = Box::new(ArrayOwner::Utf8 {
                validity,
                offsets,
                data,
                buffers,
            });
            ArrowArray {
                length: len as i64,
                null_count,
                offset: 0,
                n_buffers: 3,
                n_children: 0,
                buffers: buffers_ptr,
                children: ptr::null_mut(),
                dictionary: ptr::null_mut(),
                release: Some(release_array),
                private_data: Box::into_raw(owner) as *mut c_void,
            }
        }
        ColumnData::U8 { len, data } => {
            let data_ptr = data.as_ptr() as *const c_void;
            let mut buffers: Box<[*const c_void]> = Box::new([ptr::null(), data_ptr]);
            let buffers_ptr = buffers.as_mut_ptr();
            let owner = Box::new(ArrayOwner::U8 { data, buffers });
            ArrowArray {
                length: len as i64,
                null_count: 0,
                offset: 0,
                n_buffers: 2,
                n_children: 0,
                buffers: buffers_ptr,
                children: ptr::null_mut(),
                dictionary: ptr::null_mut(),
                release: Some(release_array),
                private_data: Box::into_raw(owner) as *mut c_void,
            }
        }
        ColumnData::U16 { len, data } => {
            let data_ptr = data.as_ptr() as *const c_void;
            let mut buffers: Box<[*const c_void]> = Box::new([ptr::null(), data_ptr]);
            let buffers_ptr = buffers.as_mut_ptr();
            let owner = Box::new(ArrayOwner::U16 { data, buffers });
            ArrowArray {
                length: len as i64,
                null_count: 0,
                offset: 0,
                n_buffers: 2,
                n_children: 0,
                buffers: buffers_ptr,
                children: ptr::null_mut(),
                dictionary: ptr::null_mut(),
                release: Some(release_array),
                private_data: Box::into_raw(owner) as *mut c_void,
            }
        }
        ColumnData::I32 { len, data } => {
            let data_ptr = data.as_ptr() as *const c_void;
            let mut buffers: Box<[*const c_void]> = Box::new([ptr::null(), data_ptr]);
            let buffers_ptr = buffers.as_mut_ptr();
            let owner = Box::new(ArrayOwner::I32 { data, buffers });
            ArrowArray {
                length: len as i64,
                null_count: 0,
                offset: 0,
                n_buffers: 2,
                n_children: 0,
                buffers: buffers_ptr,
                children: ptr::null_mut(),
                dictionary: ptr::null_mut(),
                release: Some(release_array),
                private_data: Box::into_raw(owner) as *mut c_void,
            }
        }
        ColumnData::I64 {
            len,
            null_count,
            validity,
            data,
        } => {
            let val_ptr = validity
                .as_ref()
                .map_or(ptr::null(), |v| v.as_ptr() as *const c_void);
            let data_ptr = data.as_ptr() as *const c_void;
            let mut buffers: Box<[*const c_void]> = Box::new([val_ptr, data_ptr]);
            let buffers_ptr = buffers.as_mut_ptr();
            let owner = Box::new(ArrayOwner::I64 {
                validity,
                data,
                buffers,
            });
            ArrowArray {
                length: len as i64,
                null_count,
                offset: 0,
                n_buffers: 2,
                n_children: 0,
                buffers: buffers_ptr,
                children: ptr::null_mut(),
                dictionary: ptr::null_mut(),
                release: Some(release_array),
                private_data: Box::into_raw(owner) as *mut c_void,
            }
        }
    }
}

pub fn batch_to_arrow_array(batch: ArrowBatch) -> ArrowArray {
    let mut children_vec: Vec<*mut ArrowArray> = batch
        .columns
        .into_iter()
        .map(|col| Box::into_raw(Box::new(column_to_array(col))))
        .collect();
    let n_children = children_vec.len() as i64;
    let mut children_box = children_vec.drain(..).collect::<Box<[*mut ArrowArray]>>();
    let children_ptr = if children_box.is_empty() {
        ptr::null_mut()
    } else {
        children_box.as_mut_ptr()
    };
    let mut buffers: Box<[*const c_void]> = Box::new([ptr::null()]);
    let buffers_ptr = buffers.as_mut_ptr();
    let owner = Box::new(ArrayOwner::Struct {
        children_ptrs: children_box,
        buffers,
    });
    ArrowArray {
        length: batch.num_rows as i64,
        null_count: 0,
        offset: 0,
        n_buffers: 1,
        n_children,
        buffers: buffers_ptr,
        children: children_ptr,
        dictionary: ptr::null_mut(),
        release: Some(release_array),
        private_data: Box::into_raw(owner) as *mut c_void,
    }
}

// ---------------------------------------------------------------------------
// ArrowArrayStream construction and callbacks
// ---------------------------------------------------------------------------

struct StreamPrivate {
    columns: Vec<ArrowColumn>,
    producer: Box<dyn BatchProducer>,
    last_error: Option<CString>,
    panicked: bool,
}

const ERR_IO: c_int = 5; // POSIX EIO

fn empty_arrow_array() -> ArrowArray {
    ArrowArray {
        length: 0,
        null_count: 0,
        offset: 0,
        n_buffers: 0,
        n_children: 0,
        buffers: ptr::null_mut(),
        children: ptr::null_mut(),
        dictionary: ptr::null_mut(),
        release: None,
        private_data: ptr::null_mut(),
    }
}

unsafe fn stream_get_schema_impl(stream: *mut ArrowArrayStream, out: *mut ArrowSchema) -> c_int {
    if stream.is_null() || out.is_null() {
        return ERR_IO;
    }
    unsafe {
        let priv_ptr = (*stream).private_data as *mut StreamPrivate;
        if priv_ptr.is_null() {
            return ERR_IO;
        }
        let state = &mut *priv_ptr;
        state.last_error = None;
        *out = build_struct_schema(&state.columns);
        0
    }
}

unsafe fn stream_get_next_impl(stream: *mut ArrowArrayStream, out: *mut ArrowArray) -> c_int {
    if stream.is_null() || out.is_null() {
        return ERR_IO;
    }
    unsafe {
        let priv_ptr = (*stream).private_data as *mut StreamPrivate;
        if priv_ptr.is_null() {
            *out = empty_arrow_array();
            return ERR_IO;
        }
        let state = &mut *priv_ptr;
        if state.panicked {
            *out = empty_arrow_array();
            return ERR_IO;
        }
        state.last_error = None;
        match state.producer.next_batch() {
            Ok(Some(batch)) => {
                *out = batch_to_arrow_array(batch);
                0
            }
            Ok(None) => {
                *out = empty_arrow_array();
                0
            }
            Err(e) => {
                let msg = e.to_string().replace('\0', " ");
                state.last_error = CString::new(msg).ok();
                *out = empty_arrow_array();
                ERR_IO
            }
        }
    }
}

unsafe fn stream_get_last_error_impl(stream: *mut ArrowArrayStream) -> *const c_char {
    if stream.is_null() {
        return ptr::null();
    }
    unsafe {
        let priv_ptr = (*stream).private_data as *const StreamPrivate;
        if priv_ptr.is_null() {
            return ptr::null();
        }
        if (*priv_ptr).panicked {
            return c"Rust panic in Arrow stream callback".as_ptr();
        }
        match &(*priv_ptr).last_error {
            Some(c) => c.as_ptr(),
            None => ptr::null(),
        }
    }
}

unsafe fn stream_release_impl(stream: *mut ArrowArrayStream) {
    if stream.is_null() {
        return;
    }
    unsafe {
        let s = &mut *stream;
        if s.release.is_none() {
            return;
        }
        s.release = None;
        if !s.private_data.is_null() {
            let private = std::mem::replace(&mut s.private_data, ptr::null_mut());
            drop(Box::from_raw(private as *mut StreamPrivate));
        }
    }
}

/// Build an owned [`ArrowArrayStream`] from a column list and a Rust batch producer.
pub fn build_arrow_stream(
    columns: Vec<ArrowColumn>,
    producer: Box<dyn BatchProducer>,
) -> ArrowArrayStream {
    let priv_data = Box::new(StreamPrivate {
        columns,
        producer,
        last_error: None,
        panicked: false,
    });
    ArrowArrayStream {
        get_schema: Some(stream_get_schema),
        get_next: Some(stream_get_next),
        get_last_error: Some(stream_get_last_error),
        release: Some(stream_release),
        private_data: Box::into_raw(priv_data) as *mut c_void,
    }
}

/// Release and deallocate a heap-boxed [`ArrowArrayStream`] pointer (for `PyCapsule` destructor).
///
/// # Safety
/// `ptr` must have been created by `Box::into_raw(Box::new(stream))` and must not be freed again.
pub unsafe fn drop_boxed_arrow_stream(ptr: *mut ArrowArrayStream) {
    if ptr.is_null() {
        return;
    }
    unsafe {
        if let Some(rel) = (*ptr).release {
            rel(ptr);
        }
        drop(Box::from_raw(ptr));
    }
}

/// Helper for tests / diagnostics to inspect a C string pointer safely.
pub fn schema_format_str(schema: &ArrowSchema) -> Option<&str> {
    if schema.format.is_null() {
        None
    } else {
        unsafe { CStr::from_ptr(schema.format).to_str().ok() }
    }
}

unsafe extern "C" fn release_schema(schema: *mut ArrowSchema) {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| unsafe {
        release_schema_impl(schema)
    }))
    .unwrap_or(())
}

unsafe extern "C" fn release_array(array: *mut ArrowArray) {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| unsafe {
        release_array_impl(array)
    }))
    .unwrap_or(())
}

unsafe extern "C" fn stream_release(stream: *mut ArrowArrayStream) {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| unsafe {
        stream_release_impl(stream)
    }))
    .unwrap_or(())
}

unsafe extern "C" fn stream_get_schema(
    stream: *mut ArrowArrayStream,
    out: *mut ArrowSchema,
) -> c_int {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| unsafe {
        stream_get_schema_impl(stream, out)
    })) {
        Ok(code) => code,
        Err(_) => {
            unsafe {
                if !out.is_null() {
                    *out = std::mem::zeroed();
                }
                if !stream.is_null() && !(*stream).private_data.is_null() {
                    (*((*stream).private_data as *mut StreamPrivate)).panicked = true;
                }
            }
            ERR_IO
        }
    }
}

unsafe extern "C" fn stream_get_next(stream: *mut ArrowArrayStream, out: *mut ArrowArray) -> c_int {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| unsafe {
        stream_get_next_impl(stream, out)
    })) {
        Ok(code) => code,
        Err(_) => {
            unsafe {
                if !out.is_null() {
                    *out = empty_arrow_array();
                }
                if !stream.is_null() && !(*stream).private_data.is_null() {
                    (*((*stream).private_data as *mut StreamPrivate)).panicked = true;
                }
            }
            ERR_IO
        }
    }
}

unsafe extern "C" fn stream_get_last_error(stream: *mut ArrowArrayStream) -> *const c_char {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| unsafe {
        stream_get_last_error_impl(stream)
    }))
    .unwrap_or(c"Rust panic in Arrow stream callback".as_ptr())
}

#[cfg(test)]
mod tests {
    use super::*;

    struct VecProducer(Vec<ArrowBatch>);

    impl BatchProducer for VecProducer {
        fn next_batch(&mut self) -> io::Result<Option<ArrowBatch>> {
            if self.0.is_empty() {
                Ok(None)
            } else {
                Ok(Some(self.0.remove(0)))
            }
        }
    }

    #[test]
    fn qualities_are_printable_utf8() {
        let mut out = Vec::new();
        encode_qual_ascii(&(0..=255).collect::<Vec<u8>>(), &mut out);
        assert!(std::str::from_utf8(&out).is_ok());
        assert!(out.iter().all(|b| (33..=126).contains(b)));
        assert_eq!(out[200], b'~');
    }

    #[test]
    fn ffi_producer_panic_returns_error_and_releases() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        struct Panics(Arc<AtomicUsize>);
        impl BatchProducer for Panics {
            fn next_batch(&mut self) -> io::Result<Option<ArrowBatch>> {
                panic!("producer panic")
            }
        }
        impl Drop for Panics {
            fn drop(&mut self) {
                self.0.fetch_add(1, Ordering::SeqCst);
            }
        }
        let drops = Arc::new(AtomicUsize::new(0));
        let mut stream = build_arrow_stream(
            vec![ArrowColumn::Qual],
            Box::new(Panics(Arc::clone(&drops))),
        );
        unsafe {
            let mut out = empty_arrow_array();
            assert_eq!(stream.get_next.unwrap()(&mut stream, &mut out), ERR_IO);
            assert!(out.release.is_none());
            assert!(!stream.get_last_error.unwrap()(&mut stream).is_null());
            stream.release.unwrap()(&mut stream);
            assert!(stream.private_data.is_null());
        }
        assert_eq!(drops.load(Ordering::SeqCst), 1);
    }

    #[test]
    fn huge_batch_capacity_does_not_preallocate_the_requested_limit() {
        let mut builder = RecordBatchBuilder::new(
            vec![ArrowColumn::Qname, ArrowColumn::Flag, ArrowColumn::End],
            vec![],
            usize::MAX,
        );
        assert_eq!(builder.capacity, usize::MAX);
        let ColumnBuilder::Qname(utf8) = &builder.builders[0] else {
            unreachable!()
        };
        assert!(utf8.offsets.capacity() <= 65_537);
        let ColumnBuilder::Flag(flags) = &builder.builders[1] else {
            unreachable!()
        };
        assert!(flags.capacity() <= 65_536);
        let ColumnBuilder::End { validity, values } = &builder.builders[2] else {
            unreachable!()
        };
        assert!(validity.bytes.capacity() <= 8_192);
        assert!(values.capacity() <= 65_536);
        assert!(ValidityBuilder::with_capacity(usize::MAX).bytes.capacity() <= 8_192);
        assert!(Utf8Column::new(true, usize::MAX).offsets.capacity() <= 65_537);
        builder.prepare_row(&[2, 0, 0]).unwrap();
    }

    #[test]
    fn offset_check_does_not_mutate_columns() {
        let mut builder =
            RecordBatchBuilder::new(vec![ArrowColumn::Flag, ArrowColumn::Qual], vec![], 4);
        let before = builder.len();
        assert!(builder.prepare_row(&[0, i32::MAX as usize + 1]).is_err());
        assert_eq!(builder.len(), before);
        match &builder.builders[0] {
            ColumnBuilder::Flag(v) => assert!(v.is_empty()),
            _ => unreachable!(),
        }
        match &builder.builders[1] {
            ColumnBuilder::Qual(c) => assert_eq!(c.offsets, [0]),
            _ => unreachable!(),
        }
    }

    #[test]
    fn schema_and_stream_roundtrip() {
        let cols = vec![ArrowColumn::Qname, ArrowColumn::Flag, ArrowColumn::End];
        let mut builder = RecordBatchBuilder::new(cols.clone(), vec![b"chr1".to_vec()], 8);
        let mut b = Bam::default();
        // Minimal valid unmapped BAM record (32-byte core + "r1\0")
        let mut data = vec![0u8; 35];
        data[0..4].copy_from_slice(&(-1i32).to_le_bytes());
        data[4..8].copy_from_slice(&(-1i32).to_le_bytes());
        data[8] = 3; // l_read_name
        data[14..16].copy_from_slice(&4u16.to_le_bytes()); // FUNMAP
        data[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        data[24..28].copy_from_slice(&(-1i32).to_le_bytes());
        data[32..35].copy_from_slice(b"r1\0");
        b.load(data).unwrap();
        builder.push_bam(&b).unwrap();
        let batch = builder.flush();

        let stream = Box::into_raw(Box::new(build_arrow_stream(
            cols,
            Box::new(VecProducer(vec![batch])),
        )));
        unsafe {
            let mut schema = std::mem::zeroed::<ArrowSchema>();
            let rc = ((*stream).get_schema.unwrap())(stream, &mut schema);
            assert_eq!(rc, 0);
            assert_eq!(schema_format_str(&schema), Some("+s"));
            assert_eq!(schema.n_children, 3);
            let child0 = *schema.children.add(0);
            assert_eq!(schema_format_str(&*child0), Some("u"));
            assert_eq!((*child0).flags, 0);
            let child2 = *schema.children.add(2);
            assert_eq!(schema_format_str(&*child2), Some("l"));
            assert_eq!((*child2).flags, ARROW_FLAG_NULLABLE);
            (schema.release.unwrap())(&mut schema);

            let mut arr = empty_arrow_array();
            assert_eq!(((*stream).get_next.unwrap())(stream, &mut arr), 0);
            assert_eq!(arr.length, 1);
            assert_eq!(arr.n_children, 3);
            let end_col = *arr.children.add(2);
            assert_eq!((*end_col).null_count, 1);
            (arr.release.unwrap())(&mut arr);

            let mut eof = empty_arrow_array();
            assert_eq!(((*stream).get_next.unwrap())(stream, &mut eof), 0);
            assert!(eof.release.is_none());

            drop_boxed_arrow_stream(stream);
        }
    }
}
