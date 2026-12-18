//! Stream I/O abstractions for in-memory buffers (`BytesIO`) and Python file-like objects.
//!
//! Everything in this module is `Send` so PyO3 wrappers compiled with `#[pymodule(gil_used = false)]`
//! can guard open streams with a `std::sync::Mutex` safely across Python threads.

use std::fs::File;
use std::io::{self, BufRead, Cursor, Read, Seek, SeekFrom, Write};
use std::sync::{Arc, Mutex};

use noodles::bgzf;

/// How many bytes magic-byte format detection inspects (mirrors htslib's `hts_detect_format2`).
pub const SNIFF_BYTES: usize = 1024;

/// htslib `check_header`: `Some(true)` for a BGZF block header, `Some(false)` for plain gzip,
/// `None` when not gzip at all.
pub fn bgzf_check_header(h: &[u8]) -> Option<bool> {
    if h.len() < 3 || h[0] != 31 || h[1] != 139 || h[2] != 8 {
        return None;
    }
    Some(
        h.len() >= 18
            && h[3] & 4 != 0
            && u16::from_le_bytes([h[10], h[11]]) == 6
            && h[12] == b'B'
            && h[13] == b'C'
            && u16::from_le_bytes([h[14], h[15]]) == 2,
    )
}

/// Format detected from leading magic bytes of an alignment stream.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StreamFormat {
    Empty,
    Sam,
    /// BGZF-compressed SAM.
    SamGz,
    Bam,
    Cram,
    /// Plain (non-BGZF) gzip stream.
    PlainGzip,
}

impl StreamFormat {
    pub fn as_hts_name(self) -> &'static str {
        match self {
            Self::Bam => "BAM",
            Self::Cram => "CRAM",
            Self::Sam | Self::SamGz | Self::Empty | Self::PlainGzip => "SAM",
        }
    }

    pub fn is_bgzf(self) -> bool {
        matches!(self, Self::Bam | Self::SamGz)
    }
}

/// Detect alignment format from leading uncompressed or compressed bytes.
pub fn sniff_format(head: &[u8]) -> StreamFormat {
    if head.is_empty() {
        return StreamFormat::Empty;
    }
    if head.starts_with(b"CRAM") {
        return StreamFormat::Cram;
    }
    if head.starts_with(b"BAM\x01") {
        return StreamFormat::Bam;
    }
    match bgzf_check_header(head) {
        Some(false) => StreamFormat::PlainGzip,
        Some(true) => {
            // Inflate the first BGZF block header bytes if available to distinguish BAM vs SAM.gz.
            let mut r = bgzf::io::Reader::new(Cursor::new(head));
            let mut peek = [0u8; 4];
            let mut got = 0usize;
            while got < 4 {
                match r.read(&mut peek[got..]) {
                    Ok(0) => break,
                    Ok(n) => got += n,
                    Err(_) => break,
                }
            }
            if got >= 4 && &peek == b"BAM\x01" {
                StreamFormat::Bam
            } else {
                // If the first block was truncated inside `head`, callers should use `sniff_reader`.
                StreamFormat::SamGz
            }
        }
        None => StreamFormat::Sam,
    }
}

/// Sniff format from a seekable reader and rewind it back to its original offset.
pub fn sniff_reader<R: Read + Seek>(r: &mut R) -> io::Result<StreamFormat> {
    let origin = r.stream_position()?;
    let mut head = [0u8; SNIFF_BYTES];
    let mut filled = 0usize;
    while filled < head.len() {
        match r.read(&mut head[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    let head = &head[..filled];
    let fmt = if head.is_empty() {
        StreamFormat::Empty
    } else if head.starts_with(b"CRAM") {
        StreamFormat::Cram
    } else if head.starts_with(b"BAM\x01") {
        StreamFormat::Bam
    } else {
        match bgzf_check_header(head) {
            Some(false) => StreamFormat::PlainGzip,
            Some(true) => {
                // Rewind to `origin` so BGZF inflation can read the full first block even if it
                // is larger than `SNIFF_BYTES`.
                r.seek(SeekFrom::Start(origin))?;
                let mut bgzf_reader = bgzf::io::Reader::new(&mut *r);
                let mut peek = [0u8; 4];
                let mut got = 0usize;
                while got < 4 {
                    match bgzf_reader.read(&mut peek[got..]) {
                        Ok(0) => break,
                        Ok(n) => got += n,
                        Err(_) => break,
                    }
                }
                if got >= 4 && &peek == b"BAM\x01" {
                    StreamFormat::Bam
                } else {
                    StreamFormat::SamGz
                }
            }
            None => StreamFormat::Sam,
        }
    };
    r.seek(SeekFrom::Start(origin))?;
    Ok(fmt)
}

/// Thread-safe in-memory buffer shared across handles/iterators (backs `io.BytesIO` fast paths
/// and `multiple_iterators=True` snapshots).
#[derive(Clone, Debug, Default)]
pub struct SharedBuffer {
    inner: Arc<Mutex<Cursor<Vec<u8>>>>,
}

impl SharedBuffer {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_vec(bytes: Vec<u8>) -> Self {
        Self {
            inner: Arc::new(Mutex::new(Cursor::new(bytes))),
        }
    }

    pub fn from_vec_at(bytes: Vec<u8>, pos: u64) -> Self {
        let mut cur = Cursor::new(bytes);
        cur.set_position(pos);
        Self {
            inner: Arc::new(Mutex::new(cur)),
        }
    }

    /// Return a new independent cursor viewing the same immutable bytes (cloned snapshot if
    /// mutated later).
    pub fn independent_cursor(&self, pos: u64) -> Cursor<Vec<u8>> {
        let guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        let mut cur = Cursor::new(guard.get_ref().clone());
        cur.set_position(pos);
        cur
    }

    pub fn snapshot(&self) -> Vec<u8> {
        let guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        guard.get_ref().clone()
    }

    pub fn position(&self) -> u64 {
        let guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        guard.position()
    }

    pub fn set_position(&self, pos: u64) {
        let mut guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        guard.set_position(pos);
    }

    pub fn len(&self) -> usize {
        let guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        guard.get_ref().len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl Read for SharedBuffer {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        guard.read(buf)
    }
}

impl Write for SharedBuffer {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        guard.write(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Seek for SharedBuffer {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let mut guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        guard.seek(pos)
    }
}

/// Marker supertrait for `Send` seekable readers.
pub trait ReadSeekSend: Read + Seek + Send {}
impl<T: Read + Seek + Send> ReadSeekSend for T {}

/// Unified `Send` seekable reader supporting local files, remote `ByteStream`s, in-memory
/// buffers, and custom callbacks (such as Python file-like objects).
pub enum SeekableInput {
    File(File),
    Stream(samx_core::io::ByteStream),
    Buffer(Cursor<Vec<u8>>),
    Shared(SharedBuffer),
    Custom(Box<dyn ReadSeekSend>),
    /// Forward-only stream whose leading bytes were buffered during format sniffing
    /// (e.g. `htsget://`, non-Range HTTP servers, or pipes).
    Prefixed(Box<PrefixReader<SeekableInput>>),
}

impl SeekableInput {
    /// Sniff format and return a reader positioned back at the logical start.
    /// Uses `seek` when supported; falls back to buffering the leading bytes (or the first
    /// BGZF block) for non-seekable streams such as `htsget://` or pipes.
    pub fn sniff_and_rewind(mut self) -> io::Result<(StreamFormat, Self)> {
        let origin = self.stream_position().ok();
        let mut head = Vec::with_capacity(SNIFF_BYTES);
        let mut chunk = [0u8; 18];
        let mut got = 0usize;
        while got < chunk.len() {
            match self.read(&mut chunk[got..]) {
                Ok(0) => break,
                Ok(n) => got += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        head.extend_from_slice(&chunk[..got]);
        if bgzf_check_header(&head) == Some(true) {
            let bsize = usize::from(u16::from_le_bytes([head[16], head[17]])) + 1;
            if bsize > head.len() {
                let start = head.len();
                head.resize(bsize, 0);
                let mut filled = start;
                while filled < bsize {
                    match self.read(&mut head[filled..]) {
                        Ok(0) => {
                            head.truncate(filled);
                            break;
                        }
                        Ok(n) => filled += n,
                        Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                        Err(e) => return Err(e),
                    }
                }
            }
        }
        let fmt = sniff_format(&head);
        if let Some(pos) = origin {
            if self.seek(SeekFrom::Start(pos)).is_ok() {
                return Ok((fmt, self));
            }
        }
        Ok((fmt, Self::Prefixed(Box::new(PrefixReader::new(head, self)))))
    }
}

impl Read for SeekableInput {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::File(f) => f.read(buf),
            Self::Stream(s) => s.read(buf),
            Self::Buffer(c) => c.read(buf),
            Self::Shared(b) => b.read(buf),
            Self::Custom(r) => r.read(buf),
            Self::Prefixed(p) => p.read(buf),
        }
    }
}

impl Seek for SeekableInput {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        match self {
            Self::File(f) => f.seek(pos),
            Self::Stream(s) => s.seek(pos),
            Self::Buffer(c) => c.seek(pos),
            Self::Shared(b) => b.seek(pos),
            Self::Custom(r) => r.seek(pos),
            Self::Prefixed(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "stream is not seekable",
            )),
        }
    }
}

/// A reader that yields already-peeked prefix bytes before draining `inner`.
pub struct PrefixReader<R> {
    prefix: Cursor<Vec<u8>>,
    inner: R,
}

impl<R: Read> PrefixReader<R> {
    pub fn new(prefix: Vec<u8>, inner: R) -> Self {
        Self {
            prefix: Cursor::new(prefix),
            inner,
        }
    }

    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R: Read> Read for PrefixReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.prefix.read(buf)?;
        if n > 0 {
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

impl<R: BufRead> BufRead for PrefixReader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let rem = self.prefix.fill_buf()?;
        if !rem.is_empty() {
            return Ok(rem);
        }
        self.inner.fill_buf()
    }

    fn consume(&mut self, amt: usize) {
        let rem = self.prefix.get_ref().len() - self.prefix.position() as usize;
        if amt <= rem {
            self.prefix.consume(amt);
        } else {
            self.prefix.consume(rem);
            self.inner.consume(amt - rem);
        }
    }
}

/// A `Send` `Write` adapter that forwards writes and flushes to caller-supplied closures.
pub struct CallbackWriter<W, F> {
    on_write: W,
    on_flush: F,
}

impl<W, F> CallbackWriter<W, F>
where
    W: FnMut(&[u8]) -> io::Result<usize> + Send,
    F: FnMut() -> io::Result<()> + Send,
{
    pub fn new(on_write: W, on_flush: F) -> Self {
        Self { on_write, on_flush }
    }
}

impl<W, F> Write for CallbackWriter<W, F>
where
    W: FnMut(&[u8]) -> io::Result<usize> + Send,
    F: FnMut() -> io::Result<()> + Send,
{
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        (self.on_write)(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        (self.on_flush)()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_buffer_roundtrip_and_snapshot() {
        let mut buf = SharedBuffer::new();
        buf.write_all(b"hello world").unwrap();
        assert_eq!(buf.len(), 11);
        assert_eq!(buf.position(), 11);

        let mut cur = buf.independent_cursor(0);
        let mut out = String::new();
        cur.read_to_string(&mut out).unwrap();
        assert_eq!(out, "hello world");

        buf.seek(SeekFrom::Start(6)).unwrap();
        let mut tail = String::new();
        buf.read_to_string(&mut tail).unwrap();
        assert_eq!(tail, "world");
    }

    #[test]
    fn sniff_basic_formats() {
        assert_eq!(sniff_format(b""), StreamFormat::Empty);
        assert_eq!(sniff_format(b"CRAM\x03\x01"), StreamFormat::Cram);
        assert_eq!(sniff_format(b"BAM\x01"), StreamFormat::Bam);
        assert_eq!(sniff_format(b"@HD\tVN:1.6\n"), StreamFormat::Sam);
        assert_eq!(
            sniff_format(&[0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0]),
            StreamFormat::PlainGzip
        );
    }

    #[test]
    fn sniff_reader_distinguishes_bam_and_sam_gz() {
        let bam_gz = samx_core::index::bgzf_compress(b"BAM\x01\x00\x00\x00\x00").unwrap();
        let mut cur = Cursor::new(bam_gz);
        assert_eq!(sniff_reader(&mut cur).unwrap(), StreamFormat::Bam);
        assert_eq!(cur.position(), 0);

        let sam_gz = samx_core::index::bgzf_compress(b"@HD\tVN:1.6\n").unwrap();
        let mut cur2 = Cursor::new(sam_gz);
        assert_eq!(sniff_reader(&mut cur2).unwrap(), StreamFormat::SamGz);
        assert_eq!(cur2.position(), 0);
    }

    #[test]
    fn prefix_reader_prepends_bytes() {
        let mut r = PrefixReader::new(b"AB".to_vec(), Cursor::new(b"CDE".to_vec()));
        let mut out = Vec::new();
        r.read_to_end(&mut out).unwrap();
        assert_eq!(out, b"ABCDE");
    }

    #[test]
    fn callback_writer_invokes_closures() {
        let store = Arc::new(Mutex::new(Vec::<u8>::new()));
        let flushed = Arc::new(Mutex::new(0usize));
        let s2 = Arc::clone(&store);
        let f2 = Arc::clone(&flushed);
        let mut w = CallbackWriter::new(
            move |b| {
                s2.lock().unwrap().extend_from_slice(b);
                Ok(b.len())
            },
            move || {
                *f2.lock().unwrap() += 1;
                Ok(())
            },
        );
        w.write_all(b"abc").unwrap();
        w.flush().unwrap();
        assert_eq!(&*store.lock().unwrap(), b"abc");
        assert_eq!(*flushed.lock().unwrap(), 1);
    }
}
