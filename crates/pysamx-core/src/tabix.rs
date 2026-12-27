//! Tabix (`.tbi` / `.csi`) indexed tabular readers, index builders, and row parsers.

use std::cell::Cell;
use std::collections::{HashMap, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Arc, Mutex, Once};

use noodles::bcf;
use noodles::bgzf;
use noodles::core::Position;
use noodles::csi;
use noodles::csi::binning_index::index::Header as IndexHeader;
use noodles::csi::binning_index::index::header::format::CoordinateSystem;
use noodles::csi::binning_index::index::header::{Format as IndexFormat, ReferenceSequenceNames};
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::csi::binning_index::index::reference_sequence::index::BinnedIndex;
use noodles::csi::binning_index::{BinningIndex, ReferenceSequence};
use noodles::tabix;
use samx_core::bgzf_out::BgzfWriter;

use crate::io_bridge::SeekableInput;

/// Maximum coordinate supported by TBI / default CSI (2^29 - 1).
const DEFAULT_MIN_SHIFT: i32 = 14;
const DEFAULT_DEPTH: i32 = 5;
const MAX_DEPTH: i32 = 9;
const BGZF_HEADER_LEN: usize = 18;
const BGZF_MAX_BLOCK_SIZE: usize = 65_536;
const BGZF_CACHE_BLOCKS: usize = 64;

/// RAII wrapper around `libdeflate_decompressor` guarded by `Mutex` inside `BgzfBlockCache`.
struct LibdeflateDecompressor(*mut libdeflate_sys::libdeflate_decompressor);

// SAFETY: libdeflate_decompressor holds only independent scratch memory with no thread affinity;
// all access is serialized through the enclosing Mutex.
unsafe impl Send for LibdeflateDecompressor {}

impl LibdeflateDecompressor {
    fn new() -> io::Result<Self> {
        // SAFETY: plain allocator call; null return is checked immediately.
        let ptr = unsafe { libdeflate_sys::libdeflate_alloc_decompressor() };
        if ptr.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::OutOfMemory,
                "libdeflate_alloc_decompressor failed",
            ));
        }
        Ok(Self(ptr))
    }

    fn deflate_decompress(&mut self, input: &[u8], out: &mut [u8]) -> io::Result<usize> {
        let mut actual = 0usize;
        // SAFETY: `input` and `out` are valid live slices; libdeflate writes at most `out.len()`
        // bytes and stores the actual uncompressed size in `actual`.
        let rc = unsafe {
            libdeflate_sys::libdeflate_deflate_decompress(
                self.0,
                input.as_ptr().cast(),
                input.len(),
                out.as_mut_ptr().cast(),
                out.len(),
                &mut actual,
            )
        };
        if rc == libdeflate_sys::libdeflate_result_LIBDEFLATE_SUCCESS {
            Ok(actual)
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("corrupt BGZF deflate stream (libdeflate error {rc})"),
            ))
        }
    }
}

impl Drop for LibdeflateDecompressor {
    fn drop(&mut self) {
        // SAFETY: pointer was allocated by `libdeflate_alloc_decompressor` and never freed.
        unsafe { libdeflate_sys::libdeflate_free_decompressor(self.0) };
    }
}

struct CachedBgzfBlock {
    cpos: u64,
    next_cpos: u64,
    data: Arc<[u8]>,
}

struct BgzfCacheState {
    file: File,
    file_pos: u64,
    decompressor: LibdeflateDecompressor,
    raw_buf: Vec<u8>,
    blocks: VecDeque<Arc<CachedBgzfBlock>>,
}

/// Bounded LRU cache of decompressed BGZF blocks shared across `TabixFile.fetch()` calls.
struct BgzfBlockCache {
    state: Mutex<BgzfCacheState>,
}

impl BgzfBlockCache {
    fn new(file: File) -> io::Result<Self> {
        Ok(Self {
            state: Mutex::new(BgzfCacheState {
                file,
                file_pos: 0,
                decompressor: LibdeflateDecompressor::new()?,
                raw_buf: vec![0u8; BGZF_MAX_BLOCK_SIZE],
                blocks: VecDeque::with_capacity(BGZF_CACHE_BLOCKS),
            }),
        })
    }

    fn get_block(&self, cpos: u64) -> io::Result<Option<Arc<CachedBgzfBlock>>> {
        let mut guard = self
            .state
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let st = &mut *guard;
        if let Some(pos) = st.blocks.iter().position(|b| b.cpos == cpos) {
            let blk = st.blocks.remove(pos).unwrap();
            st.blocks.push_back(Arc::clone(&blk));
            return Ok(Some(blk));
        }

        if st.file_pos != cpos {
            st.file.seek(SeekFrom::Start(cpos))?;
            st.file_pos = cpos;
        }

        // Read the 12-byte RFC 1952 header + XLEN.
        let mut hdr = [0u8; 12];
        let mut got = 0;
        while got < hdr.len() {
            match st.file.read(&mut hdr[got..]) {
                Ok(0) => break,
                Ok(n) => got += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        st.file_pos += got as u64;
        if got == 0 {
            return Ok(None);
        }
        if got < hdr.len() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BGZF block header",
            ));
        }
        let flg = hdr[3];
        if hdr[0] != 31 || hdr[1] != 139 || hdr[2] != 8 || (flg & 4) == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF block header",
            ));
        }
        let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
        if 12 + xlen + 8 > BGZF_MAX_BLOCK_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF XLEN",
            ));
        }
        st.raw_buf[..12].copy_from_slice(&hdr);
        st.file.read_exact(&mut st.raw_buf[12..12 + xlen])?;
        st.file_pos += xlen as u64;

        // Parse extra subfields for BC (BSIZE).
        let mut bsize: Option<usize> = None;
        let mut off = 12usize;
        let extra_end = 12 + xlen;
        while off + 4 <= extra_end {
            let si1 = st.raw_buf[off];
            let si2 = st.raw_buf[off + 1];
            let slen = u16::from_le_bytes([st.raw_buf[off + 2], st.raw_buf[off + 3]]) as usize;
            off += 4;
            if off + slen > extra_end {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "truncated BGZF extra subfield",
                ));
            }
            if si1 == b'B' && si2 == b'C' && slen == 2 {
                bsize =
                    Some(u16::from_le_bytes([st.raw_buf[off], st.raw_buf[off + 1]]) as usize + 1);
            }
            off += slen;
        }
        let Some(bsize) = bsize else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "missing BGZF BC subfield",
            ));
        };
        if bsize < extra_end + 8 || bsize > BGZF_MAX_BLOCK_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF BSIZE",
            ));
        }
        st.file.read_exact(&mut st.raw_buf[extra_end..bsize])?;
        st.file_pos += (bsize - extra_end) as u64;

        // Skip optional RFC 1952 FNAME/FCOMMENT/FHCRC fields if present.
        let mut deflate_start = extra_end;
        let payload_end = bsize - 8;
        if (flg & 8) != 0 {
            let Some(rel) = memchr::memchr(0, &st.raw_buf[deflate_start..payload_end]) else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "unterminated BGZF FNAME",
                ));
            };
            deflate_start += rel + 1;
        }
        if (flg & 16) != 0 {
            let Some(rel) = memchr::memchr(0, &st.raw_buf[deflate_start..payload_end]) else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "unterminated BGZF FCOMMENT",
                ));
            };
            deflate_start += rel + 1;
        }
        if (flg & 2) != 0 {
            deflate_start = deflate_start
                .checked_add(2)
                .filter(|&p| p <= payload_end)
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "truncated BGZF FHCRC")
                })?;
        }

        let expected_crc = u32::from_le_bytes([
            st.raw_buf[payload_end],
            st.raw_buf[payload_end + 1],
            st.raw_buf[payload_end + 2],
            st.raw_buf[payload_end + 3],
        ]);
        let expected_isize = u32::from_le_bytes([
            st.raw_buf[payload_end + 4],
            st.raw_buf[payload_end + 5],
            st.raw_buf[payload_end + 6],
            st.raw_buf[payload_end + 7],
        ]) as usize;
        if expected_isize > BGZF_MAX_BLOCK_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF ISIZE exceeds 64 KiB",
            ));
        }

        let mut out = vec![0u8; expected_isize];
        let actual = st
            .decompressor
            .deflate_decompress(&st.raw_buf[deflate_start..payload_end], &mut out)?;
        if actual != expected_isize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF ISIZE mismatch",
            ));
        }
        // SAFETY: `out` is a live buffer of length `out.len()`.
        let actual_crc =
            unsafe { libdeflate_sys::libdeflate_crc32(0, out.as_ptr().cast(), out.len()) };
        if actual_crc != expected_crc {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF CRC32 mismatch",
            ));
        }

        let blk = Arc::new(CachedBgzfBlock {
            cpos,
            next_cpos: cpos + bsize as u64,
            data: Arc::from(out),
        });
        if st.blocks.len() == BGZF_CACHE_BLOCKS {
            st.blocks.pop_front();
        }
        st.blocks.push_back(Arc::clone(&blk));
        Ok(Some(blk))
    }
}

struct CachedBgzfReader {
    cache: Arc<BgzfBlockCache>,
    cur_block: Option<Arc<CachedBgzfBlock>>,
    cur_cpos: u64,
    cur_upos: usize,
    eof_position: Option<u64>,
}

impl CachedBgzfReader {
    fn new(cache: Arc<BgzfBlockCache>) -> Self {
        Self {
            cache,
            cur_block: None,
            cur_cpos: 0,
            cur_upos: 0,
            eof_position: None,
        }
    }

    #[inline]
    fn virtual_position(&self) -> u64 {
        if let Some(eof) = self.eof_position {
            return eof;
        }
        if let Some(ref blk) = self.cur_block {
            if self.cur_upos < blk.data.len() {
                (blk.cpos << 16) | (self.cur_upos as u64)
            } else {
                blk.next_cpos << 16
            }
        } else {
            (self.cur_cpos << 16) | (self.cur_upos as u64)
        }
    }

    fn seek(&mut self, vpos: bgzf::VirtualPosition) -> io::Result<()> {
        let raw = u64::from(vpos);
        let target_cpos = raw >> 16;
        let target_upos = (raw & 0xffff) as usize;
        self.eof_position = None;
        if let Some(ref blk) = self.cur_block
            && blk.cpos == target_cpos
        {
            if target_upos > blk.data.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid BGZF uncompressed offset",
                ));
            }
            self.cur_upos = target_upos;
            return Ok(());
        }
        match self.cache.get_block(target_cpos)? {
            Some(blk) => {
                if target_upos > blk.data.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "invalid BGZF uncompressed offset",
                    ));
                }
                self.cur_block = if blk.data.is_empty() { None } else { Some(blk) };
                self.cur_cpos = target_cpos;
                self.cur_upos = target_upos;
                Ok(())
            }
            None => {
                if target_upos != 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "invalid BGZF virtual position past EOF",
                    ));
                }
                self.cur_block = None;
                self.cur_cpos = target_cpos;
                self.cur_upos = 0;
                Ok(())
            }
        }
    }

    fn ensure_available(&mut self) -> io::Result<bool> {
        if self.eof_position.is_some() {
            return Ok(false);
        }
        loop {
            if let Some(ref blk) = self.cur_block {
                if self.cur_upos < blk.data.len() {
                    return Ok(true);
                }
                self.cur_cpos = blk.next_cpos;
                self.cur_upos = 0;
                self.cur_block = None;
            }
            let before_cpos = self.cur_cpos;
            match self.cache.get_block(before_cpos)? {
                None => {
                    self.eof_position = Some(before_cpos << 16);
                    return Ok(false);
                }
                Some(blk) => {
                    if blk.data.is_empty() {
                        // Preserve htslib's EOF tell() position at the start of the trailing
                        // empty BGZF EOF block while still advancing past interior empty blocks.
                        let next_cpos = blk.next_cpos;
                        match self.cache.get_block(next_cpos)? {
                            None => {
                                self.eof_position = Some(before_cpos << 16);
                                return Ok(false);
                            }
                            Some(next_blk) => {
                                self.cur_cpos = next_blk.cpos;
                                self.cur_upos = 0;
                                self.cur_block = Some(next_blk);
                            }
                        }
                    } else {
                        if self.cur_upos > blk.data.len() {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "invalid BGZF uncompressed offset",
                            ));
                        }
                        self.cur_block = Some(blk);
                    }
                }
            }
        }
    }

    /// Read the next line (with trailing `\r\n` stripped). Fast path returns an in-block
    /// `(start, end)` range with zero copy; lines crossing a block boundary copy into `buf`.
    fn read_line_span(&mut self, buf: &mut Vec<u8>) -> io::Result<Option<LineSpan>> {
        if !self.ensure_available()? {
            return Ok(None);
        }
        let blk = self.cur_block.as_ref().unwrap();
        let rem = &blk.data[self.cur_upos..];
        if let Some(nl) = memchr::memchr(b'\n', rem) {
            let start = self.cur_upos;
            let mut end = start + nl;
            self.cur_upos = start + nl + 1;
            if end > start && blk.data[end - 1] == b'\r' {
                end -= 1;
            }
            return Ok(Some(LineSpan::InBlock(start, end)));
        }

        buf.clear();
        buf.extend_from_slice(rem);
        self.cur_upos = blk.data.len();
        loop {
            if !self.ensure_available()? {
                break;
            }
            let blk = self.cur_block.as_ref().unwrap();
            let rem = &blk.data[self.cur_upos..];
            if let Some(nl) = memchr::memchr(b'\n', rem) {
                buf.extend_from_slice(&rem[..nl]);
                self.cur_upos += nl + 1;
                break;
            }
            buf.extend_from_slice(rem);
            self.cur_upos = blk.data.len();
        }
        strip_line_ending(buf);
        Ok(Some(LineSpan::Buffered))
    }
}

#[derive(Clone, Copy)]
enum LineSpan {
    InBlock(usize, usize),
    Buffered,
}

enum TabixReader {
    Cached(CachedBgzfReader),
    Remote {
        reader: bgzf::io::Reader<SeekableInput>,
        eof_position: Option<u64>,
    },
}

impl TabixReader {
    #[inline]
    fn virtual_position(&self) -> u64 {
        match self {
            Self::Cached(r) => r.virtual_position(),
            Self::Remote {
                reader,
                eof_position,
            } => eof_position.unwrap_or_else(|| u64::from(reader.virtual_position())),
        }
    }

    fn seek(&mut self, vpos: bgzf::VirtualPosition) -> io::Result<()> {
        match self {
            Self::Cached(r) => r.seek(vpos),
            Self::Remote {
                reader,
                eof_position,
            } => {
                reader.seek(vpos)?;
                *eof_position = None;
                Ok(())
            }
        }
    }

    fn read_line_span(&mut self, buf: &mut Vec<u8>) -> io::Result<Option<LineSpan>> {
        match self {
            Self::Cached(r) => r.read_line_span(buf),
            Self::Remote {
                reader,
                eof_position,
            } => {
                buf.clear();
                let n = read_tabix_line(reader, buf, eof_position)?;
                if n == 0 {
                    Ok(None)
                } else {
                    strip_line_ending(buf);
                    Ok(Some(LineSpan::Buffered))
                }
            }
        }
    }

    #[inline]
    fn span_slice<'a>(&'a self, span: LineSpan, buf: &'a [u8]) -> &'a [u8] {
        match span {
            LineSpan::InBlock(s, e) => match self {
                Self::Cached(r) => &r.cur_block.as_ref().unwrap().data[s..e],
                Self::Remote { .. } => unreachable!(),
            },
            LineSpan::Buffered => buf,
        }
    }
}

fn open_input(path: &str) -> io::Result<SeekableInput> {
    if samx_core::remote::is_url(path) {
        samx_core::io::open_stream(path).map(SeekableInput::Stream)
    } else {
        File::open(path).map(SeekableInput::File)
    }
}

fn read_all_bytes(path: &str) -> io::Result<Vec<u8>> {
    let mut r = open_input(path)?;
    let mut buf = Vec::new();
    r.read_to_end(&mut buf)?;
    Ok(buf)
}

fn is_bgzf_reader<R: Read>(r: &mut R) -> io::Result<bool> {
    let mut h = [0u8; BGZF_HEADER_LEN];
    let mut got = 0;
    while got < BGZF_HEADER_LEN {
        match r.read(&mut h[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    if got < 2 {
        return Ok(false);
    }
    // Plain gzip starts with 1f 8b; BGZF adds FEXTRA + XLEN==6 + "BC" + SLEN==2.
    Ok(got == BGZF_HEADER_LEN
        && h[0] == 31
        && h[1] == 139
        && h[2] == 8
        && (h[3] & 4) != 0
        && u16::from_le_bytes([h[10], h[11]]) == 6
        && h[12] == b'B'
        && h[13] == b'C'
        && u16::from_le_bytes([h[14], h[15]]) == 2)
}

/// Check whether the file at `path` begins with a valid BGZF header (RFC 1952 + `BC` extra field).
pub fn is_bgzf_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    is_bgzf_reader(&mut f)
}

fn is_bgzf_input(path: &str) -> io::Result<bool> {
    let mut r = open_input(path)?;
    is_bgzf_reader(&mut r)
}

fn is_bcf_bgzf_file(path: &Path) -> io::Result<bool> {
    let mut r = bgzf::io::Reader::new(File::open(path)?);
    let mut h = [0u8; 4];
    let mut got = 0;
    while got < h.len() {
        match r.read(&mut h[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(got == 4 && &h[..3] == b"BCF" && h[3] == 2)
}

/// Check whether the file at `path` is plain gzip (not BGZF).
fn is_plain_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut h = [0u8; 2];
    let n = f.read(&mut h)?;
    if n < 2 || h != [31, 139] {
        return Ok(false);
    }
    Ok(!is_bgzf_file(path)?)
}

/// BGZF-compress `filename_in` to `filename_out` using `samx_core::bgzf_out::BgzfWriter`.
pub fn tabix_compress(filename_in: &Path, filename_out: &Path, force: bool) -> io::Result<()> {
    if !filename_in.exists() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("no such file or directory: '{}'", filename_in.display()),
        ));
    }
    if !force && filename_out.exists() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "file '{}' already exists (use force=True to overwrite)",
                filename_out.display()
            ),
        ));
    }
    let mut reader = BufReader::with_capacity(64 * 1024, File::open(filename_in)?);
    let out_file = File::create(filename_out)?;
    let mut writer = BgzfWriter::new(Box::new(out_file), -1, 1);
    let mut buf = vec![0u8; 64 * 1024];
    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        writer.write(&buf[..n])?;
    }
    writer.finish()?;
    Ok(())
}

/// Options for [`tabix_index`].
#[derive(Clone, Debug)]
pub struct TabixIndexOptions {
    pub force: bool,
    pub seq_col: Option<usize>,
    pub start_col: Option<usize>,
    pub end_col: Option<usize>,
    pub preset: Option<String>,
    pub meta_char: u8,
    pub line_skip: u32,
    pub zerobased: bool,
    pub min_shift: i32,
    pub index_path: Option<String>,
    pub keep_original: bool,
    pub csi: bool,
}

impl Default for TabixIndexOptions {
    fn default() -> Self {
        Self {
            force: false,
            seq_col: None,
            start_col: None,
            end_col: None,
            preset: None,
            meta_char: b'#',
            line_skip: 0,
            zerobased: false,
            min_shift: -1,
            index_path: None,
            keep_original: false,
            csi: false,
        }
    }
}

/// Parsed tabix header metadata.
#[derive(Clone, Debug)]
pub struct TabixMeta {
    pub format: IndexFormat,
    pub seq_col: usize,
    pub start_col: usize,
    pub end_col: Option<usize>,
    pub meta_char: u8,
    pub line_skip: u32,
    pub is_zerobased: bool,
}

impl TabixMeta {
    fn from_index_header(h: &IndexHeader) -> Self {
        let format = h.format();
        let is_zerobased = matches!(format, IndexFormat::Generic(CoordinateSystem::Bed));
        Self {
            format,
            seq_col: h.reference_sequence_name_index(),
            start_col: h.start_position_index(),
            end_col: h.end_position_index(),
            meta_char: h.line_comment_prefix(),
            line_skip: h.line_skip_count(),
            is_zerobased,
        }
    }

    fn to_index_header(&self, names: ReferenceSequenceNames) -> IndexHeader {
        IndexHeader::builder()
            .set_format(self.format)
            .set_reference_sequence_name_index(self.seq_col)
            .set_start_position_index(self.start_col)
            .set_end_position_index(self.end_col)
            .set_line_comment_prefix(self.meta_char)
            .set_line_skip_count(self.line_skip)
            .set_reference_sequence_names(names)
            .build()
    }

    /// Return `true` if `line` (without trailing newline) is a comment/meta line.
    #[inline]
    pub fn is_meta_line(&self, line: &[u8]) -> bool {
        self.meta_char != 0 && line.first() == Some(&self.meta_char)
    }

    /// Parse `(contig_bytes, beg_0based, end_0based_excl)` from a record line (without trailing `\r\n`).
    #[inline]
    pub fn parse_interval<'a>(&self, line: &'a [u8]) -> io::Result<(&'a [u8], i64, i64)> {
        // Fast path for standard BED (col 0 = contig, col 1 = start, col 2 = end).
        if self.format == IndexFormat::Generic(CoordinateSystem::Bed)
            && self.seq_col == 0
            && self.start_col == 1
            && self.end_col == Some(2)
        {
            let t1 = memchr::memchr(b'\t', line).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "missing start column")
            })?;
            let contig = &line[..t1];
            let rest1 = &line[t1 + 1..];
            let (raw_start, rest2) = match memchr::memchr(b'\t', rest1) {
                Some(t2) => (&rest1[..t2], Some(&rest1[t2 + 1..])),
                None => (rest1, None),
            };
            let beg = parse_i64_ascii(raw_start)?;
            let end = if let Some(r2) = rest2 {
                let raw_end = match memchr::memchr(b'\t', r2) {
                    Some(t3) => &r2[..t3],
                    None => r2,
                };
                let ev = parse_i64_ascii(raw_end)?;
                if ev > beg { ev } else { beg + 1 }
            } else {
                beg + 1
            };
            return Ok((contig, beg, end));
        }

        let mut contig: Option<&'a [u8]> = None;
        let mut raw_start: Option<&'a [u8]> = None;
        let mut raw_end: Option<&'a [u8]> = None;
        let mut raw_ref: Option<&'a [u8]> = None;
        let mut raw_cigar: Option<&'a [u8]> = None;
        let mut raw_info: Option<&'a [u8]> = None;

        let need_vcf = self.format == IndexFormat::Vcf;
        let need_sam = self.format == IndexFormat::Sam;

        let mut max_col = self.seq_col.max(self.start_col);
        if let Some(ec) = self.end_col {
            max_col = max_col.max(ec);
        }
        if need_vcf {
            max_col = max_col.max(7); // INFO col
        }
        if need_sam {
            max_col = max_col.max(5); // CIGAR col
        }

        for (i, field) in line.split(|&b| b == b'\t').enumerate() {
            if i == self.seq_col {
                contig = Some(field);
            }
            if i == self.start_col {
                raw_start = Some(field);
            }
            if self.end_col == Some(i) {
                raw_end = Some(field);
            }
            if need_vcf {
                if i == 3 {
                    raw_ref = Some(field);
                } else if i == 7 {
                    raw_info = Some(field);
                }
            } else if need_sam && i == 5 {
                raw_cigar = Some(field);
            }
            if i >= max_col {
                break;
            }
        }

        let contig = contig
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing contig column"))?;
        let start_val =
            parse_i64_ascii(raw_start.ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "missing start column")
            })?)?;

        match self.format {
            IndexFormat::Vcf => {
                // VCF POS is 1-based; convert to 0-based [beg, end).
                let beg = (start_val - 1).max(-1);
                let end = if let Some(info) = raw_info {
                    parse_vcf_info_end(info)
                        .filter(|&e| e > beg)
                        .unwrap_or_else(|| {
                            let rlen = raw_ref.map_or(1, |r| r.len().max(1) as i64);
                            beg + rlen
                        })
                } else {
                    let rlen = raw_ref.map_or(1, |r| r.len().max(1) as i64);
                    beg + rlen
                };
                Ok((contig, beg, end.max(beg + 1)))
            }
            IndexFormat::Sam => {
                let beg = start_val - 1;
                let rlen = raw_cigar.map_or(1, cigar_ref_len).max(1);
                Ok((contig, beg, beg + rlen))
            }
            IndexFormat::Generic(CoordinateSystem::Bed) => {
                // 0-based half-open [beg, end).
                let beg = start_val;
                let end = if let Some(e) = raw_end {
                    let ev = parse_i64_ascii(e)?;
                    if ev > beg { ev } else { beg + 1 }
                } else {
                    beg + 1
                };
                Ok((contig, beg, end))
            }
            IndexFormat::Generic(CoordinateSystem::Gff) => {
                // 1-based inclusive [start, end] -> 0-based half-open [start - 1, end).
                let beg = start_val - 1;
                let end = if let Some(e) = raw_end {
                    let ev = parse_i64_ascii(e)?;
                    if ev >= start_val { ev } else { beg + 1 }
                } else {
                    beg + 1
                };
                Ok((contig, beg, end))
            }
        }
    }
}

#[inline]
fn parse_i64_ascii(bytes: &[u8]) -> io::Result<i64> {
    if !bytes.is_empty() && bytes.len() <= 18 {
        let mut acc: i64 = 0;
        let mut ok = true;
        for &b in bytes {
            let d = b.wrapping_sub(b'0');
            if d > 9 {
                ok = false;
                break;
            }
            acc = acc * 10 + i64::from(d);
        }
        if ok {
            return Ok(acc);
        }
    }
    let s = std::str::from_utf8(bytes)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 coordinate"))?;
    s.trim().parse::<i64>().map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid integer coordinate {s:?}: {e}"),
        )
    })
}

fn parse_vcf_info_end(info: &[u8]) -> Option<i64> {
    for part in info.split(|&b| b == b';') {
        if let Some(rest) = part.strip_prefix(b"END=")
            && let Ok(s) = std::str::from_utf8(rest)
            && let Ok(v) = s.parse::<i64>()
        {
            return Some(v);
        }
    }
    None
}

fn cigar_ref_len(cigar: &[u8]) -> i64 {
    if cigar.is_empty() || cigar == b"*" {
        return 1;
    }
    let mut total = 0i64;
    let mut num = 0i64;
    for &b in cigar {
        if b.is_ascii_digit() {
            num = num * 10 + i64::from(b - b'0');
        } else {
            if matches!(b, b'M' | b'D' | b'N' | b'=' | b'X') {
                total += num;
            }
            num = 0;
        }
    }
    total.max(1)
}

fn strip_line_ending(buf: &mut Vec<u8>) {
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    if buf.last() == Some(&b'\r') {
        buf.pop();
    }
}

fn resolve_index_meta(opts: &TabixIndexOptions) -> io::Result<TabixMeta> {
    if let Some(ref preset) = opts.preset {
        let meta = match preset.as_str() {
            "gff" => TabixMeta {
                format: IndexFormat::Generic(CoordinateSystem::Gff),
                seq_col: 0,
                start_col: 3,
                end_col: Some(4),
                meta_char: b'#',
                line_skip: opts.line_skip,
                is_zerobased: false,
            },
            "bed" => TabixMeta {
                format: IndexFormat::Generic(CoordinateSystem::Bed),
                seq_col: 0,
                start_col: 1,
                end_col: Some(2),
                meta_char: b'#',
                line_skip: opts.line_skip,
                is_zerobased: true,
            },
            "sam" => TabixMeta {
                format: IndexFormat::Sam,
                seq_col: 2,
                start_col: 3,
                end_col: None,
                meta_char: b'@',
                line_skip: opts.line_skip,
                is_zerobased: false,
            },
            "vcf" => TabixMeta {
                format: IndexFormat::Vcf,
                seq_col: 0,
                start_col: 1,
                end_col: None,
                meta_char: b'#',
                line_skip: opts.line_skip,
                is_zerobased: false,
            },
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "unknown tabix preset {other:?}; expected 'gff', 'bed', 'sam', 'vcf', or 'bcf'"
                    ),
                ));
            }
        };
        Ok(meta)
    } else {
        let (Some(seq_col), Some(start_col)) = (opts.seq_col, opts.start_col) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "neither preset nor seq_col/start_col were given",
            ));
        };
        let end_col = opts.end_col.or(Some(start_col));
        let coord = if opts.zerobased {
            CoordinateSystem::Bed
        } else {
            CoordinateSystem::Gff
        };
        Ok(TabixMeta {
            format: IndexFormat::Generic(coord),
            seq_col,
            start_col,
            end_col,
            meta_char: opts.meta_char,
            line_skip: opts.line_skip,
            is_zerobased: opts.zerobased,
        })
    }
}

fn index_bcf(bgzf_path: &Path, index_path: &Path, opt_min_shift: i32) -> io::Result<()> {
    let mut reader = bcf::io::Reader::new(File::open(bgzf_path)?);
    let header = reader.read_header()?;
    let mut n_refs = header.contigs().len();

    let mut max_end: usize = 0;
    let mut record = bcf::Record::default();

    loop {
        if reader.read_record(&mut record)? == 0 {
            break;
        }
        let tid = record.reference_sequence_id()?;
        if tid + 1 > n_refs {
            n_refs = tid + 1;
        }
        let Some(start) = record.variant_start().transpose()? else {
            continue;
        };
        let end = record.end()?.max(start);
        let e1 = usize::from(end);
        if e1 > max_end {
            max_end = e1;
        }
    }

    let mut min_shift = if opt_min_shift > 0 {
        opt_min_shift
    } else {
        DEFAULT_MIN_SHIFT
    };
    if min_shift > 30 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("min_shift {min_shift} is too large"),
        ));
    }
    let mut depth = DEFAULT_DEPTH;
    let max_needed = (max_end as i64) + 256;
    while depth < MAX_DEPTH && max_needed > (1i64 << (min_shift + depth * 3)) {
        depth += 1;
    }
    while max_needed > (1i64 << (min_shift + depth * 3)) && min_shift < 30 {
        min_shift += 1;
    }

    let mut indexer = csi::binning_index::Indexer::<BinnedIndex>::new(min_shift as u8, depth as u8)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid CSI parameters min_shift={min_shift}, depth={depth}"),
            )
        })?;
    let mut reader = bcf::io::Reader::new(File::open(bgzf_path)?);
    let _ = reader.read_header()?;
    loop {
        let start_vpos = reader.get_ref().virtual_position();
        if reader.read_record(&mut record)? == 0 {
            break;
        }
        let end_vpos = reader.get_ref().virtual_position();
        let tid = record.reference_sequence_id()?;
        let Some(start) = record.variant_start().transpose()? else {
            continue;
        };
        let end = record.end()?.max(start);
        indexer
            .add_record(
                Some((tid, start, end, true)),
                Chunk::new(start_vpos, end_vpos),
            )
            .map_err(|err| io::Error::new(io::ErrorKind::InvalidData, err))?;
    }
    let idx = indexer.build(n_refs);
    csi::fs::write(index_path, &idx)?;
    Ok(())
}

/// Build a `.tbi` or `.csi` index for `filename`, BGZF-compressing uncompressed input to `.gz`.
///
/// Returns the path to the BGZF-compressed data file.
pub fn tabix_index(filename: &Path, opts: &TabixIndexOptions) -> io::Result<String> {
    if !filename.exists() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("no such file or directory: '{}'", filename.display()),
        ));
    }

    let already_bgzf = is_bgzf_file(filename)?;
    if !already_bgzf && is_plain_gzip_file(filename)? {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("'{}' is gzip-compressed but not BGZF", filename.display()),
        ));
    }

    let is_bcf = opts.preset.as_deref() == Some("bcf")
        || (opts.preset.as_deref() == Some("vcf") && already_bgzf && is_bcf_bgzf_file(filename)?);
    if is_bcf {
        if !already_bgzf || !is_bcf_bgzf_file(filename)? {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("'{}' is not a BGZF-compressed BCF file", filename.display()),
            ));
        }
        // BCF always produces a `.csi` index regardless of `csi=False`.
        let index_path = if let Some(ref p) = opts.index_path {
            Path::new(p).to_path_buf()
        } else {
            Path::new(&format!("{}.csi", filename.display())).to_path_buf()
        };
        if !opts.force && index_path.exists() {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!(
                    "index file '{}' already exists (use force=True to overwrite)",
                    index_path.display()
                ),
            ));
        }
        index_bcf(filename, &index_path, opts.min_shift)?;
        return Ok(filename.to_string_lossy().into_owned());
    }

    let meta = resolve_index_meta(opts)?;

    let bgzf_path = if already_bgzf {
        filename.to_path_buf()
    } else {
        Path::new(&format!("{}.gz", filename.display())).to_path_buf()
    };

    let use_csi = opts.csi || opts.min_shift > 0;
    let index_path = if let Some(ref p) = opts.index_path {
        Path::new(p).to_path_buf()
    } else if use_csi {
        Path::new(&format!("{}.csi", bgzf_path.display())).to_path_buf()
    } else {
        Path::new(&format!("{}.tbi", bgzf_path.display())).to_path_buf()
    };

    if !opts.force && index_path.exists() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "index file '{}' already exists (use force=True to overwrite)",
                index_path.display()
            ),
        ));
    }

    // CSI needs the maximum coordinate to choose its depth. A bounded first pass
    // measures it; the second pass feeds each record directly into the indexer.
    let mut min_shift = if opts.min_shift > 0 {
        opts.min_shift
    } else {
        DEFAULT_MIN_SHIFT
    };
    if use_csi && min_shift > 30 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "min_shift is too large",
        ));
    }
    if !already_bgzf {
        tabix_compress(filename, &bgzf_path, opts.force)?;
    }
    let mut max_end = 0i64;
    if use_csi {
        let mut reader = bgzf::io::Reader::new(File::open(&bgzf_path)?);
        let mut line = Vec::new();
        let mut lineno = 0u64;
        while reader.read_until(b'\n', &mut line)? != 0 {
            lineno += 1;
            strip_line_ending(&mut line);
            if lineno > u64::from(meta.line_skip) && !line.is_empty() && !meta.is_meta_line(&line) {
                let (_, beg, end) = meta.parse_interval(&line)?;
                max_end = max_end.max(end.max(beg.saturating_add(1)));
            }
            line.clear();
        }
    }
    let mut depth = DEFAULT_DEPTH;
    let max_needed = max_end.saturating_add(256);
    while depth < MAX_DEPTH && max_needed > (1i64 << (min_shift + depth * 3)) {
        depth += 1;
    }
    while max_needed > (1i64 << (min_shift + depth * 3)) && min_shift < 30 {
        min_shift += 1;
    }
    let mut csi_indexer = if use_csi {
        Some(
            csi::binning_index::Indexer::<BinnedIndex>::new(min_shift as u8, depth as u8)
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid CSI parameters")
                })?,
        )
    } else {
        None
    };
    let mut tbi_indexer = tabix::index::Indexer::default();
    tbi_indexer.set_header(meta.to_index_header(ReferenceSequenceNames::new()));
    let mut reader = bgzf::io::Reader::new(File::open(&bgzf_path)?);
    let mut line_buf = Vec::with_capacity(4096);
    let mut lineno = 0u64;
    let mut names = ReferenceSequenceNames::new();

    loop {
        let start_vpos = reader.virtual_position();
        line_buf.clear();
        let n = reader.read_until(b'\n', &mut line_buf)?;
        if n == 0 {
            break;
        }
        let end_vpos = reader.virtual_position();
        lineno += 1;

        if lineno <= u64::from(meta.line_skip) {
            continue;
        }
        strip_line_ending(&mut line_buf);
        if line_buf.is_empty() || meta.is_meta_line(&line_buf) {
            continue;
        }

        let (contig_bytes, beg0, end0_excl) = meta.parse_interval(&line_buf).map_err(|e| {
            io::Error::new(io::ErrorKind::InvalidData, format!("line {lineno}: {e}"))
        })?;
        let contig_str = std::str::from_utf8(contig_bytes).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("line {lineno}: non-UTF8 contig name"),
            )
        })?;

        // Convert 0-based [beg0, end0_excl) to 1-based inclusive Position [start, end] for noodles.
        let s1 = usize::try_from((beg0 + 1).max(1)).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("line {lineno}: start position out of range"),
            )
        })?;
        let e1 = usize::try_from(end0_excl.max(beg0 + 1).max(1)).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("line {lineno}: end position out of range"),
            )
        })?;
        let start_pos =
            Position::try_from(s1).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let end_pos =
            Position::try_from(e1).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        let (tid, _) = names.insert_full(contig_str.to_string().into());
        let chunk = Chunk::new(start_vpos, end_vpos);
        if let Some(indexer) = &mut csi_indexer {
            indexer
                .add_record(Some((tid, start_pos, end_pos, true)), chunk)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        } else {
            tbi_indexer.add_record(contig_str, start_pos, end_pos, chunk)?;
        }
    }

    if let Some(indexer) = csi_indexer {
        let idx = indexer
            .set_header(meta.to_index_header(names.clone()))
            .build(names.len());
        csi::fs::write(&index_path, &idx)?;
    } else {
        let idx = tbi_indexer.build();
        // Sort each reference sequence's bins by ID for byte-exact htslib TBI output.
        let mut sorted_refs = Vec::with_capacity(idx.reference_sequences().len());
        for rs in idx.reference_sequences() {
            let mut bins = rs.bins().clone();
            bins.sort_keys();
            sorted_refs.push(csi::binning_index::index::ReferenceSequence::new(
                bins,
                rs.index().clone(),
                rs.metadata().cloned(),
            ));
        }
        let mut builder = tabix::Index::builder()
            .set_min_shift(idx.min_shift())
            .set_depth(idx.depth())
            .set_reference_sequences(sorted_refs);
        if let Some(h) = idx.header() {
            builder = builder.set_header(h.clone());
        }
        if let Some(c) = idx.unplaced_unmapped_record_count() {
            builder = builder.set_unplaced_unmapped_record_count(c);
        }
        let sorted_idx = builder.build();
        tabix::fs::write(&index_path, &sorted_idx)?;
    }

    if !already_bgzf && !opts.keep_original {
        let _ = fs::remove_file(filename);
    }

    Ok(bgzf_path.to_string_lossy().into_owned())
}

enum LoadedIndex {
    Tbi(tabix::Index),
    Csi(csi::Index),
}

thread_local! {
    static SUPPRESS_INDEX_PANIC_HOOK: Cell<usize> = const { Cell::new(0) };
}

static PANIC_HOOK_ONCE: Once = Once::new();

fn install_silent_index_panic_hook() {
    PANIC_HOOK_ONCE.call_once(|| {
        let prev = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| {
            if SUPPRESS_INDEX_PANIC_HOOK.with(|c| c.get() == 0) {
                prev(info);
            }
        }));
    });
}

/// Contain panics inside third-party index decoders/queries without printing
/// panic backtraces to stderr on expected corrupt-index inputs.
pub fn catch_index_silent<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    struct Guard;
    impl Drop for Guard {
        fn drop(&mut self) {
            SUPPRESS_INDEX_PANIC_HOOK.with(|c| c.set(c.get().saturating_sub(1)));
        }
    }
    install_silent_index_panic_hook();
    SUPPRESS_INDEX_PANIC_HOOK.with(|c| c.set(c.get() + 1));
    let _guard = Guard;
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).unwrap_or_else(|_| {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "corrupt or invalid index",
        ))
    })
}

fn catch_index<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    catch_index_silent(f)
}

/// Pre-validate binary `.tbi` / `.csi` counts against remaining uncompressed
/// bytes so corrupt files with inflated `n_bin`/`n_chunk`/`n_intv` fail fast
/// instead of triggering multi-GB `IndexMap::with_capacity` allocations inside
/// `noodles-csi` / `noodles-tabix`.
pub fn validate_tbi_csi_bytes(raw_bytes: &[u8]) -> io::Result<()> {
    const MAX_INDEX_BYTES: u64 = 512 * 1024 * 1024;
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "corrupt or invalid index");

    let decompressed: Vec<u8>;
    let data: &[u8] = if raw_bytes.starts_with(&[0x1f, 0x8b]) {
        let mut buf = Vec::new();
        flate2::read::MultiGzDecoder::new(Cursor::new(raw_bytes))
            .take(MAX_INDEX_BYTES + 1)
            .read_to_end(&mut buf)
            .map_err(|_| invalid())?;
        if buf.len() as u64 > MAX_INDEX_BYTES {
            return Err(invalid());
        }
        decompressed = buf;
        &decompressed
    } else {
        raw_bytes
    };

    if data.len() < 4 {
        return Err(invalid());
    }
    let mut off = 4usize;
    let read_i32 = |data: &[u8], off: &mut usize| -> io::Result<i32> {
        let end = off.checked_add(4).ok_or_else(invalid)?;
        let slice = data.get(*off..end).ok_or_else(invalid)?;
        *off = end;
        Ok(i32::from_le_bytes([slice[0], slice[1], slice[2], slice[3]]))
    };
    let check_skip = |data: &[u8], off: &mut usize, n: usize| -> io::Result<()> {
        let end = off.checked_add(n).ok_or_else(invalid)?;
        if end > data.len() {
            return Err(invalid());
        }
        *off = end;
        Ok(())
    };

    match &data[..4] {
        b"TBI\x01" => {
            let n_ref = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
            // format, col_seq, col_beg, col_end, meta, skip (6 x i32 = 24 bytes)
            check_skip(data, &mut off, 24)?;
            let l_nm = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
            check_skip(data, &mut off, l_nm)?;
            // Each reference needs at least n_bin (4) + n_intv (4) = 8 bytes.
            if n_ref
                .checked_mul(8)
                .is_none_or(|need| need > data.len() - off)
            {
                return Err(invalid());
            }
            for _ in 0..n_ref {
                let n_bin = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                // Each bin needs at least bin (4) + n_chunk (4) = 8 bytes.
                if n_bin
                    .checked_mul(8)
                    .is_none_or(|need| need > data.len() - off)
                {
                    return Err(invalid());
                }
                for _ in 0..n_bin {
                    check_skip(data, &mut off, 4)?; // bin id
                    let n_chunk =
                        usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                    let chunk_bytes = n_chunk.checked_mul(16).ok_or_else(invalid)?;
                    check_skip(data, &mut off, chunk_bytes)?;
                }
                let n_intv = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                let intv_bytes = n_intv.checked_mul(8).ok_or_else(invalid)?;
                check_skip(data, &mut off, intv_bytes)?;
            }
            Ok(())
        }
        b"CSI\x01" => {
            let min_shift = read_i32(data, &mut off)?;
            let depth = read_i32(data, &mut off)?;
            if !(0..=30).contains(&min_shift) || !(0..=30).contains(&depth) {
                return Err(invalid());
            }
            let l_aux = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
            let aux_start = off;
            check_skip(data, &mut off, l_aux)?;
            if l_aux > 0 {
                if l_aux < 28 {
                    return Err(invalid());
                }
                let mut aux_off = aux_start + 24;
                let l_nm = usize::try_from(read_i32(data, &mut aux_off)?).map_err(|_| invalid())?;
                if l_nm.checked_add(28) != Some(l_aux) {
                    return Err(invalid());
                }
            }
            let n_ref = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
            // Each reference needs at least n_bin (4 bytes).
            if n_ref
                .checked_mul(4)
                .is_none_or(|need| need > data.len() - off)
            {
                return Err(invalid());
            }
            for _ in 0..n_ref {
                let n_bin = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                // Each CSI bin needs at least bin (4) + loffset (8) + n_chunk (4) = 16 bytes.
                if n_bin
                    .checked_mul(16)
                    .is_none_or(|need| need > data.len() - off)
                {
                    return Err(invalid());
                }
                for _ in 0..n_bin {
                    check_skip(data, &mut off, 12)?; // bin (4) + loffset (8)
                    let n_chunk =
                        usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                    let chunk_bytes = n_chunk.checked_mul(16).ok_or_else(invalid)?;
                    check_skip(data, &mut off, chunk_bytes)?;
                }
            }
            Ok(())
        }
        b"BAI\x01" => {
            let n_ref = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
            if n_ref
                .checked_mul(8)
                .is_none_or(|need| need > data.len() - off)
            {
                return Err(invalid());
            }
            for _ in 0..n_ref {
                let n_bin = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                if n_bin
                    .checked_mul(8)
                    .is_none_or(|need| need > data.len() - off)
                {
                    return Err(invalid());
                }
                for _ in 0..n_bin {
                    check_skip(data, &mut off, 4)?; // bin id
                    let n_chunk =
                        usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                    let chunk_bytes = n_chunk.checked_mul(16).ok_or_else(invalid)?;
                    check_skip(data, &mut off, chunk_bytes)?;
                }
                let n_intv = usize::try_from(read_i32(data, &mut off)?).map_err(|_| invalid())?;
                let intv_bytes = n_intv.checked_mul(8).ok_or_else(invalid)?;
                check_skip(data, &mut off, intv_bytes)?;
            }
            Ok(())
        }
        _ => Err(invalid()),
    }
}

impl LoadedIndex {
    fn header(&self) -> Option<&IndexHeader> {
        match self {
            Self::Tbi(i) => i.header(),
            Self::Csi(i) => i.header(),
        }
    }

    fn query(
        &self,
        tid: usize,
        interval: noodles::core::region::Interval,
    ) -> io::Result<Vec<Chunk>> {
        // noodles 0.64 accepts inclusive positions through 2^(min_shift +
        // 3*depth). Clamp only the index lookup, keeping the user's end in
        // TabixRecordIter for exact record-level overlap filtering.
        let shift = match self {
            Self::Tbi(_) => 29,
            Self::Csi(i) => u32::from(i.min_shift()) + 3 * u32::from(i.depth()),
        };
        let max = 1usize.checked_shl(shift).unwrap_or(usize::MAX);
        let start = interval.start().unwrap_or(Position::MIN);
        if usize::from(start) > max {
            return Ok(Vec::new());
        }
        let end = interval.end().map(usize::from).unwrap_or(max).min(max);
        let end =
            Position::try_from(end).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        let interval = noodles::core::region::Interval::from(start..=end);
        let mut chunks = catch_index(|| match self {
            Self::Tbi(i) => i.query(tid, interval),
            Self::Csi(i) => i.query(tid, interval),
        })?;
        // noodles-csi's `optimize_chunks` drops chunks with `end <= min_offset` but does not
        // clamp `start` to the TBI linear-index `min_offset`, causing parent-bin chunks to
        // rescan from the first boundary-crossing record. For TBI, every record overlapping
        // `[start, end]` is guaranteed to begin at or after `min_offset` (matching htslib).
        if let Self::Tbi(tbi) = self
            && let Some(rs) = tbi.reference_sequences().get(tid)
        {
            let min_offset = rs.min_offset(14, 5, start);
            if u64::from(min_offset) > 0 {
                for chunk in &mut chunks {
                    if chunk.start() < min_offset {
                        *chunk = Chunk::new(min_offset, chunk.end());
                    }
                }
            }
        }
        Ok(chunks)
    }
}

/// Core Send+Sync handle for an indexed Tabix file (`.tbi` or `.csi`).
pub struct TabixHandle {
    path: String,
    index_path: String,
    meta: TabixMeta,
    contigs: Vec<String>,
    contig_ids: HashMap<String, usize>,
    index: Arc<LoadedIndex>,
    bgzf_cache: Option<Arc<BgzfBlockCache>>,
    is_legacy_tbi: bool,
}

impl TabixHandle {
    pub fn open(filename: &Path, index_override: Option<&Path>) -> io::Result<Self> {
        let path_str = filename.to_string_lossy().into_owned();
        let is_remote = samx_core::remote::is_url(&path_str);
        if !is_remote && !filename.exists() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("could not open tabix file '{}'", filename.display()),
            ));
        }

        let (index_display, idx_bytes, force_csi) = if let Some(p) = index_override {
            let idx_str = p.to_string_lossy().into_owned();
            let idx_remote = samx_core::remote::is_url(&idx_str);
            if !idx_remote && !p.exists() {
                return Err(io::Error::new(
                    io::ErrorKind::NotFound,
                    format!("could not open index file '{}'", p.display()),
                ));
            }
            let is_csi = p
                .extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("csi"));
            let bytes = read_all_bytes(&idx_str).map_err(|e| {
                io::Error::new(
                    e.kind(),
                    format!("could not open index file '{idx_str}': {e}"),
                )
            })?;
            (idx_str, bytes, is_csi)
        } else {
            let tbi_str = format!("{path_str}.tbi");
            let csi_str = format!("{path_str}.csi");
            if is_remote {
                match read_all_bytes(&tbi_str) {
                    Ok(bytes) => (tbi_str, bytes, false),
                    Err(_) => {
                        let bytes = read_all_bytes(&csi_str).map_err(|_| {
                            io::Error::new(
                                io::ErrorKind::NotFound,
                                format!("could not retrieve index file for '{path_str}'"),
                            )
                        })?;
                        (csi_str, bytes, true)
                    }
                }
            } else {
                let tbi = Path::new(&tbi_str);
                let csi_p = Path::new(&csi_str);
                if tbi.exists() {
                    let bytes = fs::read(tbi)?;
                    (tbi_str, bytes, false)
                } else if csi_p.exists() {
                    let bytes = fs::read(csi_p)?;
                    (csi_str, bytes, true)
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::NotFound,
                        format!("could not retrieve index file for '{}'", filename.display()),
                    ));
                }
            }
        };

        validate_tbi_csi_bytes(&idx_bytes)?;
        let index = catch_index(|| {
            if force_csi {
                match csi::io::Reader::new(Cursor::new(&idx_bytes)).read_index() {
                    Ok(idx) => Ok(LoadedIndex::Csi(idx)),
                    Err(_) => tabix::io::Reader::new(Cursor::new(&idx_bytes))
                        .read_index()
                        .map(LoadedIndex::Tbi),
                }
            } else {
                match tabix::io::Reader::new(Cursor::new(&idx_bytes)).read_index() {
                    Ok(idx) => Ok(LoadedIndex::Tbi(idx)),
                    Err(_) => csi::io::Reader::new(Cursor::new(&idx_bytes))
                        .read_index()
                        .map(LoadedIndex::Csi),
                }
            }
        })?;

        let header = index.header().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("index '{index_display}' is missing a tabix header"),
            )
        })?;
        let meta = TabixMeta::from_index_header(header);

        let mut contigs = Vec::with_capacity(header.reference_sequence_names().len());
        let mut contig_ids = HashMap::with_capacity(header.reference_sequence_names().len());
        for (i, name) in header.reference_sequence_names().iter().enumerate() {
            let s = String::from_utf8_lossy(name.as_ref()).into_owned();
            contig_ids.insert(s.clone(), i);
            contigs.push(s);
        }

        // Pre-1.0 tabix indices (e.g. 0.2.3, 0.2.6) omit the metadata pseudo-bin (37450)
        // on all reference sequences; htslib's `tbx_itr_queryi(HTS_IDX_START)` rejects them.
        let is_legacy_tbi = match &index {
            LoadedIndex::Tbi(tbi) => {
                !contigs.is_empty()
                    && tbi
                        .reference_sequences()
                        .iter()
                        .all(|rs| rs.metadata().is_none())
            }
            LoadedIndex::Csi(_) => false,
        };

        // Verify data file is BGZF readable and retain a shared cached handle for local files.
        let bgzf_cache = if is_remote {
            if !is_bgzf_input(&path_str)? {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("'{path_str}' is not BGZF compressed"),
                ));
            }
            None
        } else {
            let mut f = File::open(&path_str)?;
            if !is_bgzf_reader(&mut f)? {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("'{path_str}' is not BGZF compressed"),
                ));
            }
            f.seek(SeekFrom::Start(0))?;
            Some(Arc::new(BgzfBlockCache::new(f)?))
        };

        Ok(Self {
            path: path_str,
            index_path: index_display,
            meta,
            contigs,
            contig_ids,
            index: Arc::new(index),
            bgzf_cache,
            is_legacy_tbi,
        })
    }

    fn open_reader(&self) -> io::Result<TabixReader> {
        if let Some(ref cache) = self.bgzf_cache {
            Ok(TabixReader::Cached(CachedBgzfReader::new(Arc::clone(
                cache,
            ))))
        } else {
            Ok(TabixReader::Remote {
                reader: bgzf::io::Reader::new(open_input(&self.path)?),
                eof_position: None,
            })
        }
    }

    pub fn path(&self) -> &str {
        &self.path
    }

    pub fn index_path(&self) -> &str {
        &self.index_path
    }

    pub fn meta(&self) -> &TabixMeta {
        &self.meta
    }

    pub fn contigs(&self) -> &[String] {
        &self.contigs
    }

    pub fn has_contig(&self, name: &str) -> bool {
        self.contig_ids.contains_key(name)
    }

    /// Read leading comment/meta lines matching `meta_char` without trailing `\r\n`
    /// (matches `pysam.TabixFile.header`, which stops at the first non-meta line).
    pub fn read_header_lines(&self) -> io::Result<Vec<Vec<u8>>> {
        let mut reader = self.open_reader()?;
        let mut out = Vec::new();
        let mut buf = Vec::with_capacity(1024);
        while let Some(span) = reader.read_line_span(&mut buf)? {
            let line = reader.span_slice(span, &buf);
            if self.meta.is_meta_line(line) {
                out.push(line.to_vec());
            } else {
                break;
            }
        }
        Ok(out)
    }

    /// Parse a htslib/pysam region string (`contig`, `contig:start`, `contig:start-end`)
    /// into `(contig_name, start_0based, end_0based_excl)`.
    pub fn parse_region(&self, region: &str) -> io::Result<(String, i64, Option<i64>)> {
        // If entire string matches a contig name (supports colons in contig names).
        if self.contig_ids.contains_key(region) {
            return Ok((region.to_string(), 0, None));
        }
        let (name, rest) = if let Some(s) = region.strip_prefix('{') {
            let (n, r) = s.split_once('}').ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("could not parse region '{region}'"),
                )
            })?;
            let r = r.strip_prefix(':').unwrap_or("");
            (n, r)
        } else if let Some((n, r)) = region.rsplit_once(':') {
            (n, r)
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("could not create iterator for region '{region}'"),
            ));
        };

        if !self.contig_ids.contains_key(name) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("could not create iterator for region '{region}'"),
            ));
        }
        if rest.is_empty() {
            return Ok((name.to_string(), 0, None));
        }
        let cleaned = rest.replace(',', "");
        if let Some((a, b)) = cleaned.split_once('-') {
            let s1 = a.parse::<i64>().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid region '{region}'"),
                )
            })?;
            let e1 = if b.is_empty() {
                None
            } else {
                Some(b.parse::<i64>().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid region '{region}'"),
                    )
                })?)
            };
            if s1 < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid region '{region}'"),
                ));
            }
            if let Some(ev) = e1
                && ev < s1
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid region '{region}'"),
                ));
            }
            Ok((name.to_string(), (s1 - 1).max(0), e1))
        } else {
            let s1 = cleaned.parse::<i64>().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid region '{region}'"),
                )
            })?;
            if s1 < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid region '{region}'"),
                ));
            }
            Ok((name.to_string(), (s1 - 1).max(0), None))
        }
    }

    /// Create a streaming iterator over all non-header records or a 0-based half-open region.
    pub fn iter_records(
        &self,
        reference: Option<&str>,
        start: Option<i64>,
        end: Option<i64>,
    ) -> io::Result<TabixRecordIter> {
        let Some(contig) = reference else {
            if self.is_legacy_tbi {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "could not create iterator, possible tabix version mismatch",
                ));
            }
            let reader = self.open_reader()?;
            return Ok(TabixRecordIter {
                reader,
                meta: self.meta.clone(),
                mode: IterMode::FullScan { lineno: 0 },
                buf: Vec::with_capacity(256),
            });
        };

        let s = start.unwrap_or(0);
        if s < 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("start out of range ({s})"),
            ));
        }
        if let Some(e) = end {
            if e < s {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid coordinates: start ({s}) > stop ({e})"),
                ));
            }
            if e < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("end out of range ({e})"),
                ));
            }
        }

        let Some(&tid) = self.contig_ids.get(contig) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("could not create iterator for region '{contig}'"),
            ));
        };

        let reader = self.open_reader()?;

        // Empty half-open interval [s, s).
        if end == Some(s) {
            return Ok(TabixRecordIter {
                reader,
                meta: self.meta.clone(),
                mode: IterMode::Done,
                buf: Vec::new(),
            });
        }

        // Convert 0-based half-open [s, end) to 1-based inclusive noodles Interval.
        let s1 = usize::try_from(s)
            .ok()
            .and_then(|s| s.checked_add(1))
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("start out of range ({s})"),
                )
            })?;
        let lo = Position::try_from(s1)
            .map_err(|err| io::Error::new(io::ErrorKind::InvalidInput, err))?;
        let interval = match end {
            Some(e) => {
                let e1 = usize::try_from(e).map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("end out of range ({e})"),
                    )
                })?;
                let hi = Position::try_from(e1)
                    .map_err(|err| io::Error::new(io::ErrorKind::InvalidInput, err))?;
                noodles::core::region::Interval::from(lo..=hi)
            }
            None => noodles::core::region::Interval::from(lo..),
        };

        let chunks = self.index.query(tid, interval)?;

        Ok(TabixRecordIter {
            reader,
            meta: self.meta.clone(),
            mode: IterMode::Region {
                target_contig: contig.as_bytes().to_vec(),
                query_start: s,
                query_end: end,
                chunks,
                chunk_idx: 0,
                seeked: false,
            },
            buf: Vec::with_capacity(256),
        })
    }
}

enum IterMode {
    FullScan {
        lineno: u64,
    },
    Region {
        target_contig: Vec<u8>,
        query_start: i64,
        query_end: Option<i64>,
        chunks: Vec<Chunk>,
        chunk_idx: usize,
        seeked: bool,
    },
    Done,
}

/// Streaming line iterator over a `TabixHandle`.
pub struct TabixRecordIter {
    reader: TabixReader,
    meta: TabixMeta,
    mode: IterMode,
    buf: Vec<u8>,
}

// Retain the position immediately before an empty BGZF EOF block. htslib's
// tell() reports that offset, whereas noodles advances past the EOF marker.
fn read_tabix_line(
    reader: &mut bgzf::io::Reader<SeekableInput>,
    buf: &mut Vec<u8>,
    eof_position: &mut Option<u64>,
) -> io::Result<usize> {
    if eof_position.is_some() {
        return Ok(0);
    }
    let initial_len = buf.len();
    loop {
        let before = u64::from(reader.virtual_position());
        let available = reader.fill_buf()?;
        if available.is_empty() {
            *eof_position = Some(before);
            break;
        }
        let newline = memchr::memchr(b'\n', available);
        let n = newline.map_or(available.len(), |i| i + 1);
        buf.extend_from_slice(&available[..n]);
        reader.consume(n);
        if newline.is_some() {
            break;
        }
    }
    Ok(buf.len() - initial_len)
}

impl TabixRecordIter {
    /// Current BGZF virtual offset, including the position after exhaustion.
    pub fn tell(&self) -> u64 {
        self.reader.virtual_position()
    }

    /// Resume an unfiltered scan at a BGZF virtual offset.
    pub fn seek(&mut self, offset: u64) -> io::Result<()> {
        self.reader.seek(bgzf::VirtualPosition::from(offset))?;
        self.mode = IterMode::FullScan { lineno: 0 };
        self.buf.clear();
        Ok(())
    }

    fn next_line_span(&mut self) -> io::Result<Option<LineSpan>> {
        loop {
            match &mut self.mode {
                IterMode::Done => return Ok(None),
                IterMode::FullScan { lineno } => {
                    let Some(span) = self.reader.read_line_span(&mut self.buf)? else {
                        self.mode = IterMode::Done;
                        return Ok(None);
                    };
                    *lineno += 1;
                    let line = self.reader.span_slice(span, &self.buf);
                    if *lineno <= u64::from(self.meta.line_skip)
                        || line.is_empty()
                        || self.meta.is_meta_line(line)
                    {
                        continue;
                    }
                    return Ok(Some(span));
                }
                IterMode::Region {
                    target_contig,
                    query_start,
                    query_end,
                    chunks,
                    chunk_idx,
                    seeked,
                } => {
                    if *chunk_idx >= chunks.len() {
                        self.mode = IterMode::Done;
                        return Ok(None);
                    }
                    let chunk = chunks[*chunk_idx];
                    if !*seeked {
                        self.reader.seek(chunk.start())?;
                        *seeked = true;
                    }
                    if self.reader.virtual_position() >= u64::from(chunk.end()) {
                        *chunk_idx += 1;
                        *seeked = false;
                        continue;
                    }
                    let Some(span) = self.reader.read_line_span(&mut self.buf)? else {
                        *chunk_idx += 1;
                        *seeked = false;
                        continue;
                    };
                    let line = self.reader.span_slice(span, &self.buf);
                    if line.is_empty() || self.meta.is_meta_line(line) {
                        continue;
                    }
                    let Ok((contig, beg, end)) = self.meta.parse_interval(line) else {
                        continue;
                    };
                    if contig != target_contig.as_slice() {
                        continue;
                    }
                    if end <= *query_start {
                        continue;
                    }
                    if let Some(qe) = *query_end
                        && beg >= qe
                    {
                        // Records are coordinate-sorted within a contig; past qe we can finish.
                        self.mode = IterMode::Done;
                        return Ok(None);
                    }
                    return Ok(Some(span));
                }
            }
        }
    }

    /// Advance to the next record line as a zero-copy slice (without trailing `\r\n`).
    pub fn next_line_ref(&mut self) -> io::Result<Option<&[u8]>> {
        let Some(span) = self.next_line_span()? else {
            return Ok(None);
        };
        Ok(Some(self.reader.span_slice(span, &self.buf)))
    }

    /// Advance to the next record line (without trailing `\r\n`).
    pub fn next_line(&mut self) -> io::Result<Option<Vec<u8>>> {
        Ok(self.next_line_ref()?.map(<[u8]>::to_vec))
    }
}

/// Split a raw tab-delimited line into owned UTF-8/lossy string fields.
pub fn split_fields(line: &[u8], encoding: &str) -> Vec<String> {
    let _ = encoding;
    line.split(|&b| b == b'\t')
        .map(|f| String::from_utf8_lossy(f).into_owned())
        .collect()
}

/// Parse GTF attribute string (`key "value"; key2 value2;`) into ordered `(key, value)` pairs.
pub fn parse_gtf_attributes(attrs: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for entry in attrs.split(';') {
        let entry = entry.trim();
        if entry.is_empty() {
            continue;
        }
        let Some((k, rest)) = entry.split_once(char::is_whitespace) else {
            continue;
        };
        let mut v = rest.trim();
        if v.len() >= 2 && v.starts_with('"') && v.ends_with('"') {
            v = &v[1..v.len() - 1];
        }
        out.push((k.to_string(), v.to_string()));
    }
    out
}

/// Parse GFF3 attribute string (`key=value;key2=value2`) into ordered `(key, value)` pairs.
pub fn parse_gff3_attributes(attrs: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    if attrs == "." {
        return out;
    }
    for entry in attrs.split(';') {
        let entry = entry.trim();
        if entry.is_empty() {
            continue;
        }
        if let Some((k, v)) = entry.split_once('=') {
            out.push((k.trim().to_string(), v.trim().to_string()));
        }
    }
    out
}
