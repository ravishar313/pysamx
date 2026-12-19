//! Contiguous coverage and pileup matrix builders for NumPy interop (Phase 2B).
//!
//! Produces row-major contiguous `Vec<u32>` matrices exported zero-copy via NumPy's
//! `__array_interface__` (version 3) protocol with zero extra Cargo dependencies.

use std::io;

use samx_core::pileup::bam::{BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CMATCH, BAM_CREF_SKIP, Bam};
use samx_core::rawbam::RawRecord;

/// Contiguous row-major `(rows, cols)` `u32` matrix suitable for zero-copy NumPy interop.
#[derive(Clone, Debug)]
pub struct U32Matrix {
    data: Vec<u32>,
    rows: usize,
    cols: usize,
}

impl U32Matrix {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self::try_zeros(rows, cols).expect("U32Matrix allocation failed")
    }

    pub fn try_zeros(rows: usize, cols: usize) -> io::Result<Self> {
        let total = rows
            .checked_mul(cols)
            .ok_or_else(|| io::Error::other("U32Matrix dimensions overflow"))?;
        let mut data = Vec::new();
        data.try_reserve_exact(total).map_err(io::Error::other)?;
        data.resize(total, 0);
        Ok(Self { data, rows, cols })
    }

    #[inline]
    pub fn rows(&self) -> usize {
        self.rows
    }

    #[inline]
    pub fn cols(&self) -> usize {
        self.cols
    }

    #[inline]
    pub fn as_slice(&self) -> &[u32] {
        &self.data
    }

    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [u32] {
        &mut self.data
    }

    #[inline]
    pub fn as_ptr(&self) -> *const u32 {
        self.data.as_ptr()
    }

    #[inline]
    pub fn row(&self, r: usize) -> &[u32] {
        let start = r * self.cols;
        &self.data[start..start + self.cols]
    }

    #[inline]
    pub fn row_mut(&mut self, r: usize) -> &mut [u32] {
        let start = r * self.cols;
        &mut self.data[start..start + self.cols]
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> u32 {
        self.data[r * self.cols + c]
    }

    #[inline]
    pub fn inc(&mut self, r: usize, c: usize) {
        let slot = &mut self.data[r * self.cols + c];
        *slot = slot.saturating_add(1);
    }
}

#[inline]
fn raw_seqi(packed: &[u8], i: usize) -> u8 {
    match packed.get(i >> 1) {
        Some(&b) => (b >> ((!i & 1) << 2)) & 0xf,
        None => 0,
    }
}

#[inline]
fn base_row_acgt(code: u8) -> Option<usize> {
    match code {
        1 => Some(0), // A
        2 => Some(1), // C
        4 => Some(2), // G
        8 => Some(3), // T
        _ => None,
    }
}

#[inline]
fn base_row_acgtn(code: u8) -> usize {
    match code {
        1 => 0, // A
        2 => 1, // C
        4 => 2, // G
        8 => 3, // T
        _ => 4, // N / IUPAC / =
    }
}

/// Accumulates exact `(4, length)` A/C/G/T base counts matching `AlignmentFile.count_coverage`.
pub struct CoverageAccumulator {
    beg: i64,
    end: i64,
    win_len: usize,
    quality_threshold: u8,
    flag_filter: u16,
    matrix: U32Matrix,
}

impl CoverageAccumulator {
    pub fn new(beg: i64, end: i64, quality_threshold: u8, flag_filter: u16) -> Self {
        Self::try_new(beg, end, quality_threshold, flag_filter).expect("matrix allocation failed")
    }

    pub fn try_new(
        beg: i64,
        end: i64,
        quality_threshold: u8,
        flag_filter: u16,
    ) -> io::Result<Self> {
        let win_len = (end - beg).max(0) as usize;
        Ok(Self {
            beg,
            end,
            win_len,
            quality_threshold,
            flag_filter,
            matrix: U32Matrix::try_zeros(4, win_len)?,
        })
    }

    /// Accumulate directly from an undecoded raw BAM record (zero heap allocation).
    pub fn push_raw(&mut self, buf: &[u8]) -> io::Result<()> {
        if self.win_len == 0 {
            return Ok(());
        }
        let raw = RawRecord(buf);
        if raw.flag() & self.flag_filter != 0 {
            return Ok(());
        }
        let mut rpos = raw.pos();
        let mut qpos = 0usize;
        let cigar = raw.cigar()?;
        let quals = raw.qual();
        let l_qname = usize::from(buf[8]);
        let n_cigar = usize::from(u16::from_le_bytes([buf[12], buf[13]]));
        let l_qseq = raw.l_qseq();
        let seq_start = 32 + l_qname + 4 * n_cigar;
        let seq_packed = buf
            .get(seq_start..seq_start + l_qseq.div_ceil(2))
            .unwrap_or(&[]);

        for chunk in cigar.as_chunks::<4>().0 {
            let cw = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
            let op = cw & 0xf;
            let len = (cw >> 4) as usize;
            match op {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    for k in 0..len {
                        let rp = rpos + k as i64;
                        if rp >= self.beg && rp < self.end {
                            let qp = qpos + k;
                            let q_ok = if self.quality_threshold == 0 {
                                true
                            } else {
                                quals
                                    .get(qp)
                                    .is_some_and(|&qv| qv >= self.quality_threshold)
                            };
                            if q_ok && let Some(row) = base_row_acgt(raw_seqi(seq_packed, qp)) {
                                self.matrix.inc(row, (rp - self.beg) as usize);
                            }
                        }
                    }
                    rpos += len as i64;
                    qpos += len;
                }
                1 | 4 => qpos += len, // I, S
                BAM_CDEL | BAM_CREF_SKIP => rpos += len as i64,
                _ => {} // H, P
            }
        }
        Ok(())
    }

    /// Accumulate from a decoded [`Bam`] record (for SAM/CRAM fallback).
    pub fn push_bam(&mut self, bam: &Bam) {
        if self.win_len == 0 || (bam.flag() & self.flag_filter) != 0 {
            return;
        }
        let mut rpos = bam.pos();
        let mut qpos = 0usize;
        let quals = bam.qual();
        for &cw in &bam.cigar {
            let op = cw & 0xf;
            let len = (cw >> 4) as usize;
            match op {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    for k in 0..len {
                        let rp = rpos + k as i64;
                        if rp >= self.beg && rp < self.end {
                            let qp = qpos + k;
                            let q_ok = if self.quality_threshold == 0 {
                                true
                            } else {
                                quals
                                    .get(qp)
                                    .is_some_and(|&qv| qv >= self.quality_threshold)
                            };
                            if q_ok && let Some(row) = base_row_acgt(bam.seqi(qp)) {
                                self.matrix.inc(row, (rp - self.beg) as usize);
                            }
                        }
                    }
                    rpos += len as i64;
                    qpos += len;
                }
                1 | 4 => qpos += len,
                BAM_CDEL | BAM_CREF_SKIP => rpos += len as i64,
                _ => {}
            }
        }
    }

    pub fn finish(self) -> U32Matrix {
        self.matrix
    }
}

/// Accumulates direct `(6, length)` pileup matrices (rows: A, C, G, T, N, DEL) per position.
pub struct PileupMatrixAccumulator {
    beg: i64,
    end: i64,
    win_len: usize,
    min_base_quality: u8,
    min_mapping_quality: u8,
    flag_filter: u16,
    matrix: U32Matrix,
}

impl PileupMatrixAccumulator {
    pub fn new(
        beg: i64,
        end: i64,
        min_base_quality: u8,
        min_mapping_quality: u8,
        flag_filter: u16,
    ) -> Self {
        Self::try_new(beg, end, min_base_quality, min_mapping_quality, flag_filter)
            .expect("matrix allocation failed")
    }

    pub fn try_new(
        beg: i64,
        end: i64,
        min_base_quality: u8,
        min_mapping_quality: u8,
        flag_filter: u16,
    ) -> io::Result<Self> {
        let win_len = (end - beg).max(0) as usize;
        Ok(Self {
            beg,
            end,
            win_len,
            min_base_quality,
            min_mapping_quality,
            flag_filter,
            matrix: U32Matrix::try_zeros(6, win_len)?,
        })
    }

    /// Accumulate directly from an undecoded raw BAM record without constructing pileup columns.
    pub fn push_raw(&mut self, buf: &[u8]) -> io::Result<()> {
        if self.win_len == 0 {
            return Ok(());
        }
        let raw = RawRecord(buf);
        if raw.flag() & self.flag_filter != 0 || raw.mapq() < self.min_mapping_quality {
            return Ok(());
        }
        let mut rpos = raw.pos();
        let mut qpos = 0usize;
        let cigar = raw.cigar()?;
        let quals = raw.qual();
        let l_qname = usize::from(buf[8]);
        let n_cigar = usize::from(u16::from_le_bytes([buf[12], buf[13]]));
        let l_qseq = raw.l_qseq();
        let seq_start = 32 + l_qname + 4 * n_cigar;
        let seq_packed = buf
            .get(seq_start..seq_start + l_qseq.div_ceil(2))
            .unwrap_or(&[]);

        for chunk in cigar.as_chunks::<4>().0 {
            let cw = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
            let op = cw & 0xf;
            let len = (cw >> 4) as usize;
            match op {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    for k in 0..len {
                        let rp = rpos + k as i64;
                        if rp >= self.beg && rp < self.end {
                            let qp = qpos + k;
                            let q_ok = if self.min_base_quality == 0 {
                                true
                            } else {
                                quals.get(qp).is_some_and(|&qv| qv >= self.min_base_quality)
                            };
                            if q_ok {
                                let row = base_row_acgtn(raw_seqi(seq_packed, qp));
                                self.matrix.inc(row, (rp - self.beg) as usize);
                            }
                        }
                    }
                    rpos += len as i64;
                    qpos += len;
                }
                BAM_CDEL => {
                    for k in 0..len {
                        let rp = rpos + k as i64;
                        if rp >= self.beg && rp < self.end {
                            self.matrix.inc(5, (rp - self.beg) as usize);
                        }
                    }
                    rpos += len as i64;
                }
                1 | 4 => qpos += len,
                BAM_CREF_SKIP => rpos += len as i64,
                _ => {}
            }
        }
        Ok(())
    }

    /// Accumulate from a decoded [`Bam`] record (for SAM/CRAM fallback).
    pub fn push_bam(&mut self, bam: &Bam) {
        if self.win_len == 0
            || (bam.flag() & self.flag_filter) != 0
            || bam.mapq() < self.min_mapping_quality
        {
            return;
        }
        let mut rpos = bam.pos();
        let mut qpos = 0usize;
        let quals = bam.qual();
        for &cw in &bam.cigar {
            let op = cw & 0xf;
            let len = (cw >> 4) as usize;
            match op {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    for k in 0..len {
                        let rp = rpos + k as i64;
                        if rp >= self.beg && rp < self.end {
                            let qp = qpos + k;
                            let q_ok = if self.min_base_quality == 0 {
                                true
                            } else {
                                quals.get(qp).is_some_and(|&qv| qv >= self.min_base_quality)
                            };
                            if q_ok {
                                let row = base_row_acgtn(bam.seqi(qp));
                                self.matrix.inc(row, (rp - self.beg) as usize);
                            }
                        }
                    }
                    rpos += len as i64;
                    qpos += len;
                }
                BAM_CDEL => {
                    for k in 0..len {
                        let rp = rpos + k as i64;
                        if rp >= self.beg && rp < self.end {
                            self.matrix.inc(5, (rp - self.beg) as usize);
                        }
                    }
                    rpos += len as i64;
                }
                1 | 4 => qpos += len,
                BAM_CREF_SKIP => rpos += len as i64,
                _ => {}
            }
        }
    }

    pub fn finish(self) -> U32Matrix {
        self.matrix
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use samx_core::pileup::bam::SEQ_NT16_TABLE;

    fn make_bam(pos: i32, mapq: u8, flag: u16, cigar: &[u32], seq: &[u8], qual: &[u8]) -> Vec<u8> {
        let mut packed = vec![0u8; seq.len().div_ceil(2)];
        for (i, &b) in seq.iter().enumerate() {
            packed[i >> 1] |= SEQ_NT16_TABLE[b as usize] << ((!i & 1) << 2);
        }
        let mut data = Vec::new();
        data.extend_from_slice(&0i32.to_le_bytes());
        data.extend_from_slice(&pos.to_le_bytes());
        data.push(2); // "r\0"
        data.push(mapq);
        data.extend_from_slice(&0u16.to_le_bytes());
        data.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        data.extend_from_slice(&flag.to_le_bytes());
        data.extend_from_slice(&(seq.len() as i32).to_le_bytes());
        data.extend_from_slice(&(-1i32).to_le_bytes());
        data.extend_from_slice(&(-1i32).to_le_bytes());
        data.extend_from_slice(&0i32.to_le_bytes());
        data.extend_from_slice(b"r\0");
        for &c in cigar {
            data.extend_from_slice(&c.to_le_bytes());
        }
        data.extend_from_slice(&packed);
        data.extend_from_slice(qual);
        data
    }

    #[test]
    fn coverage_and_pileup_counts_match() {
        // 2M 1D 2M over ACGT starting at pos 10: pos 10=A, 11=C, 12=DEL, 13=G, 14=T
        let cigar = [(2u32 << 4), (1u32 << 4) | 2, (2u32 << 4)];
        let raw = make_bam(10, 30, 0, &cigar, b"ACGT", &[30, 10, 40, 25]);
        let mut cov = CoverageAccumulator::new(10, 15, 15, 0x704);
        cov.push_raw(&raw).unwrap();
        let m = cov.finish();
        assert_eq!(m.rows(), 4);
        assert_eq!(m.cols(), 5);
        assert_eq!(m.row(0), &[1, 0, 0, 0, 0]); // A at 10 (q=30)
        assert_eq!(m.row(1), &[0, 0, 0, 0, 0]); // C at 11 filtered (q=10 < 15)
        assert_eq!(m.row(2), &[0, 0, 0, 1, 0]); // G at 13 (q=40)
        assert_eq!(m.row(3), &[0, 0, 0, 0, 1]); // T at 14 (q=25)

        let mut plp = PileupMatrixAccumulator::new(10, 15, 15, 20, 0x704);
        plp.push_raw(&raw).unwrap();
        let pm = plp.finish();
        assert_eq!(pm.rows(), 6);
        assert_eq!(pm.cols(), 5);
        assert_eq!(pm.row(0), &[1, 0, 0, 0, 0]);
        assert_eq!(pm.row(5), &[0, 0, 1, 0, 0]); // DEL at 12
    }
}
