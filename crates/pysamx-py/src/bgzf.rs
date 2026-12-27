//! `BGZFile` PyO3 binding (Phase 1D).
//!
//! Writes via `samx_core::bgzf_out::BgzfWriter` and reads with exact htslib
//! `bgzf_tell` / `bgzf_seek` / `bgzf_getline` virtual-offset semantics
//! (note: `samx_core::index::bgzf` is `pub(crate)`, so the reader uses
//! `flate2::Decompress` + `samx_core::index::crc32`).

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

use flate2::read::MultiGzDecoder;
use flate2::{Decompress, FlushDecompress};
use pyo3::exceptions::{PyAttributeError, PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyBytes};
use samx_core::bgzf_out::{BLOCK_SIZE, BgzfWriter};

use crate::shared::io_err;

const BLOCK_HEADER_LENGTH: usize = 18;
const MAX_BLOCK_SIZE: usize = 0x10000;

fn extract_path(obj: &Bound<'_, PyAny>) -> PyResult<String> {
    if let Ok(s) = obj.extract::<String>() {
        return Ok(s);
    }
    if let Ok(b) = obj.cast::<PyBytes>() {
        return String::from_utf8(b.as_bytes().to_vec())
            .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
    }
    let py = obj.py();
    let fspath = py.import("os")?.call_method1("fspath", (obj,))?;
    if let Ok(s) = fspath.extract::<String>() {
        return Ok(s);
    }
    if let Ok(b) = fspath.cast::<PyBytes>() {
        return String::from_utf8(b.as_bytes().to_vec())
            .map_err(|e| PyValueError::new_err(format!("invalid UTF-8 path: {e}")));
    }
    Err(PyValueError::new_err(
        "path must be str, bytes, or os.PathLike",
    ))
}

fn closed_err() -> PyErr {
    PyValueError::new_err("I/O operation on closed file")
}

fn read_full(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

fn is_bgzf_header(h: &[u8; BLOCK_HEADER_LENGTH]) -> bool {
    h[0] == 31
        && h[1] == 139
        && h[2] == 8
        && (h[3] & 4) != 0
        && u16::from_le_bytes([h[10], h[11]]) == 6
        && h[12] == b'B'
        && h[13] == b'C'
        && u16::from_le_bytes([h[14], h[15]]) == 2
}

/// BGZF reader with exact htslib `bgzf_tell` / `bgzf_seek` / `bgzf_getline` semantics.
struct BgzfReadStream {
    file: File,
    gzip: Option<Box<BufReader<MultiGzDecoder<File>>>>,
    htell: u64,
    block_address: u64,
    block_offset: usize,
    block_length: usize,
    data: Box<[u8; MAX_BLOCK_SIZE]>,
    cblock: Box<[u8; MAX_BLOCK_SIZE]>,
    decomp: Decompress,
}

impl BgzfReadStream {
    fn new(mut file: File) -> io::Result<Self> {
        let mut header = [0; BLOCK_HEADER_LENGTH];
        let n = read_full(&mut file, &mut header)?;
        file.seek(SeekFrom::Start(0))?;
        let gzip = if n >= 2 && header[..2] == [31, 139] && !is_bgzf_header(&header) {
            Some(Box::new(BufReader::new(MultiGzDecoder::new(
                file.try_clone()?,
            ))))
        } else {
            None
        };
        Ok(Self {
            file,
            gzip,
            htell: 0,
            block_address: 0,
            block_offset: 0,
            block_length: 0,
            data: Box::new([0u8; MAX_BLOCK_SIZE]),
            cblock: Box::new([0u8; MAX_BLOCK_SIZE]),
            decomp: Decompress::new(false),
        })
    }

    fn tell(&self) -> u64 {
        if self.gzip.is_some() {
            self.htell
        } else {
            (self.block_address << 16) | (self.block_offset as u64 & 0xffff)
        }
    }

    fn read_block(&mut self) -> io::Result<()> {
        loop {
            let block_address = self.htell;
            let mut header = [0u8; BLOCK_HEADER_LENGTH];
            let count = read_full(&mut self.file, &mut header)?;
            if count == 0 {
                self.block_offset = 0;
                self.block_length = 0;
                return Ok(());
            }
            if count != BLOCK_HEADER_LENGTH || !is_bgzf_header(&header) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BGZF header at offset {block_address}"),
                ));
            }
            let block_length = u16::from_le_bytes([header[16], header[17]]) as usize + 1;
            if block_length < BLOCK_HEADER_LENGTH + 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BGZF block length at offset {block_address}"),
                ));
            }
            let remaining = block_length - BLOCK_HEADER_LENGTH;
            let got = read_full(&mut self.file, &mut self.cblock[..remaining])?;
            if got != remaining {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("truncated BGZF block at offset {block_address}"),
                ));
            }
            self.htell += block_length as u64;

            let expected_crc = u32::from_le_bytes([
                self.cblock[remaining - 8],
                self.cblock[remaining - 7],
                self.cblock[remaining - 6],
                self.cblock[remaining - 5],
            ]);
            let expected_len = u32::from_le_bytes([
                self.cblock[remaining - 4],
                self.cblock[remaining - 3],
                self.cblock[remaining - 2],
                self.cblock[remaining - 1],
            ]) as usize;

            let payload = &self.cblock[..remaining - 8];
            self.decomp.reset(false);
            self.decomp
                .decompress(payload, &mut self.data[..], FlushDecompress::Finish)
                .map_err(|e| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("BGZF inflate failed at offset {block_address}: {e}"),
                    )
                })?;
            let out_len = self.decomp.total_out() as usize;
            if out_len != expected_len
                || samx_core::index::crc32(&self.data[..out_len]) != expected_crc
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("BGZF CRC32/length mismatch at offset {block_address}"),
                ));
            }
            if out_len != 0 {
                self.block_offset = 0;
                self.block_address = block_address;
                self.block_length = out_len;
                return Ok(());
            }
            // Skip empty blocks (e.g. EOF marker).
        }
    }

    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if let Some(reader) = &mut self.gzip {
            let n = reader.read(buf)?;
            self.htell += n as u64;
            return Ok(n);
        }
        let mut done = 0;
        while done < buf.len() {
            let mut available = self.block_length - self.block_offset;
            if available == 0 {
                self.read_block()?;
                available = self.block_length - self.block_offset;
                if available == 0 {
                    break;
                }
            }
            let n = (buf.len() - done).min(available);
            buf[done..done + n]
                .copy_from_slice(&self.data[self.block_offset..self.block_offset + n]);
            self.block_offset += n;
            done += n;
            if self.block_offset == self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            }
        }
        Ok(done)
    }

    fn getline(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        line.clear();
        if let Some(reader) = &mut self.gzip {
            let n = reader.read_until(b'\n', line)?;
            self.htell += n as u64;
            if line.last() == Some(&b'\n') {
                line.pop();
            }
            if line.last() == Some(&b'\r') {
                line.pop();
            }
            return Ok(n != 0);
        }
        let mut any = false;
        loop {
            if self.block_offset >= self.block_length {
                self.read_block()?;
                if self.block_length == 0 {
                    break;
                }
            }
            any = true;
            let avail = &self.data[self.block_offset..self.block_length];
            let (take, found) = match avail.iter().position(|&b| b == b'\n') {
                Some(i) => (i, true),
                None => (avail.len(), false),
            };
            line.extend_from_slice(&avail[..take]);
            self.block_offset += take + usize::from(found);
            if self.block_offset >= self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            }
            if found {
                break;
            }
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        Ok(any)
    }

    fn seek_virtual(&mut self, voffset: u64) -> io::Result<()> {
        if self.gzip.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "seek is not supported on plain gzip",
            ));
        }
        let address = voffset >> 16;
        let offset = (voffset & 0xffff) as usize;
        self.file.seek(SeekFrom::Start(address))?;
        self.htell = address;
        self.block_address = address;
        self.block_offset = 0;
        self.block_length = 0;
        if offset > 0 {
            self.read_block()?;
            if offset > self.block_length {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("offset {offset} is past the end of the block at {address}"),
                ));
            }
            if offset == self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            } else {
                self.block_offset = offset;
            }
        }
        Ok(())
    }
}

/// `Write` wrapper that tracks compressed byte count written by `BgzfWriter`
/// so `tell()` returns the exact htslib BGZF virtual offset `(caddr << 16) | block_off`.
struct CountingWriter {
    file: File,
    written: Arc<AtomicU64>,
}

impl Write for CountingWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.file.write(buf)?;
        self.written.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

enum BgzfMode {
    Read,
    Write(i32),
}

fn parse_mode(mode: &str) -> PyResult<BgzfMode> {
    match mode {
        "r" | "rb" => Ok(BgzfMode::Read),
        "w" | "wb" => Ok(BgzfMode::Write(-1)),
        _ => {
            let rest = mode.strip_prefix("wb").or_else(|| mode.strip_prefix('w'));
            if let Some(digit) = rest
                && digit.len() == 1
            {
                let b = digit.as_bytes()[0];
                if b.is_ascii_digit() {
                    return Ok(BgzfMode::Write(i32::from(b - b'0')));
                }
            }
            Err(PyValueError::new_err(format!("invalid mode: {mode:?}")))
        }
    }
}

enum BgzfInner {
    Read {
        reader: BgzfReadStream,
        line_buf: Vec<u8>,
    },
    Write {
        writer: Option<BgzfWriter>,
        caddr: Arc<AtomicU64>,
        pending: usize,
    },
}

impl Drop for BgzfInner {
    fn drop(&mut self) {
        if let BgzfInner::Write { writer, .. } = self
            && let Some(w) = writer.take()
        {
            let _ = w.finish();
        }
    }
}

fn validate_gzi(path: &str) -> io::Result<()> {
    let mut file = BufReader::new(File::open(path)?);
    let length = file.get_ref().metadata()?.len();
    let mut word = [0; 8];
    file.read_exact(&mut word)?;
    let count = u64::from_le_bytes(word);
    if count.checked_mul(16).and_then(|n| n.checked_add(8)) != Some(length) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid .gzi index length",
        ));
    }
    let mut previous = (0, 0);
    for _ in 0..count {
        file.read_exact(&mut word)?;
        let compressed = u64::from_le_bytes(word);
        file.read_exact(&mut word)?;
        let uncompressed = u64::from_le_bytes(word);
        if compressed <= previous.0 || uncompressed <= previous.1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid .gzi offsets",
            ));
        }
        previous = (compressed, uncompressed);
    }
    Ok(())
}

fn write_gzi(data_path: &str, index_path: &str) -> io::Result<()> {
    let mut input = File::open(data_path)?;
    let mut output = File::create(index_path)?;
    output.write_all(&0u64.to_le_bytes())?;
    let mut compressed = 0u64;
    let mut uncompressed = 0u64;
    let mut count = 0u64;
    let mut header = [0; BLOCK_HEADER_LENGTH];
    while read_full(&mut input, &mut header)? != 0 {
        if !is_bgzf_header(&header) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF header",
            ));
        }
        let length = u64::from(u16::from_le_bytes([header[16], header[17]])) + 1;
        if length < 26 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF block length",
            ));
        }
        input.seek(SeekFrom::Start(compressed + length - 4))?;
        let mut size = [0; 4];
        input.read_exact(&mut size)?;
        let size = u64::from(u32::from_le_bytes(size));
        if compressed != 0 && size != 0 {
            output.write_all(&compressed.to_le_bytes())?;
            output.write_all(&uncompressed.to_le_bytes())?;
            count += 1;
        }
        compressed += length;
        uncompressed += size;
    }
    output.seek(SeekFrom::Start(0))?;
    output.write_all(&count.to_le_bytes())
}

fn finalize_bgzf_inner(
    inner: &Mutex<Option<BgzfInner>>,
    filename: &str,
    index_path: Option<&str>,
) -> io::Result<()> {
    let mut state = {
        let mut guard = inner.lock().unwrap_or_else(|p| p.into_inner());
        guard.take()
    };
    if let Some(BgzfInner::Write { ref mut writer, .. }) = state
        && let Some(w) = writer.take()
    {
        w.finish()?;
        if let Some(index) = index_path {
            write_gzi(filename, index)?;
        }
    }
    Ok(())
}

#[pyclass(name = "BGZFile", module = "pysamx", subclass)]
pub struct PyBGZFile {
    filename: String,
    index_path: Option<String>,
    inner: Arc<Mutex<Option<BgzfInner>>>,
    writer_reg_id: AtomicU64,
}

impl Drop for PyBGZFile {
    fn drop(&mut self) {
        let _ = self.close();
    }
}

#[pymethods]
impl PyBGZFile {
    #[new]
    #[pyo3(signature = (filename, mode="r", index=None))]
    fn new(
        filename: &Bound<'_, PyAny>,
        mode: &str,
        index: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Self> {
        let path = extract_path(filename)?;
        let index_path = index.map(extract_path).transpose()?;
        if index_path.as_deref() == Some(path.as_str()) {
            return Err(PyValueError::new_err(
                "index and data filenames must differ",
            ));
        }
        let parsed = parse_mode(mode)?;

        let is_write = matches!(parsed, BgzfMode::Write(_));
        let state = match parsed {
            BgzfMode::Read => {
                if let Some(ref index) = index_path {
                    validate_gzi(index).map_err(io_err)?;
                }
                let file = File::open(&path).map_err(io_err)?;
                BgzfInner::Read {
                    reader: BgzfReadStream::new(file).map_err(io_err)?,
                    line_buf: Vec::new(),
                }
            }
            BgzfMode::Write(level) => {
                let file = File::create(&path).map_err(io_err)?;
                let caddr = Arc::new(AtomicU64::new(0));
                let cw = CountingWriter {
                    file,
                    written: Arc::clone(&caddr),
                };
                let writer = BgzfWriter::new(Box::new(cw), level, 1);
                BgzfInner::Write {
                    writer: Some(writer),
                    caddr,
                    pending: 0,
                }
            }
        };

        let inner = Arc::new(Mutex::new(Some(state)));
        let writer_reg_id = if is_write {
            let weak = Arc::downgrade(&inner);
            let fname = path.clone();
            let idx = index_path.clone();
            crate::shared::register_open_writer(Box::new(move |_py| {
                if let Some(arc) = weak.upgrade() {
                    let _ = finalize_bgzf_inner(&arc, &fname, idx.as_deref());
                }
            }))
        } else {
            0
        };

        Ok(Self {
            filename: path,
            index_path,
            inner,
            writer_reg_id: AtomicU64::new(writer_reg_id),
        })
    }

    #[getter]
    fn filename(&self) -> &str {
        &self.filename
    }

    #[getter]
    fn name<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, self.filename.as_bytes())
    }

    fn readable(&self) -> PyResult<bool> {
        let guard = self.inner.lock().unwrap_or_else(|p| p.into_inner());
        match guard.as_ref() {
            None => Err(PyValueError::new_err("readable() on closed BGZFile object")),
            Some(state) => Ok(matches!(state, BgzfInner::Read { .. })),
        }
    }

    fn writable(&self) -> bool {
        let guard = self.inner.lock().unwrap_or_else(|p| p.into_inner());
        matches!(guard.as_ref(), Some(BgzfInner::Write { .. }))
    }

    fn seekable(&self) -> bool {
        true
    }

    fn rewind(&self) -> PyResult<()> {
        self.seek(0, 0).map(|_| ())
    }

    fn fileno(&self) -> PyResult<i32> {
        Err(PyAttributeError::new_err("fileno"))
    }

    #[pyo3(signature = (size=-1))]
    fn read1<'py>(&self, py: Python<'py>, size: i64) -> PyResult<Bound<'py, PyBytes>> {
        self.read(
            py,
            if size < 0 {
                MAX_BLOCK_SIZE as i64
            } else {
                size
            },
        )
    }

    #[getter]
    fn closed(&self) -> bool {
        self.inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .is_none()
    }

    fn is_open(&self) -> bool {
        !self.closed()
    }

    #[pyo3(signature = (size=-1))]
    fn read<'py>(&self, py: Python<'py>, size: i64) -> PyResult<Bound<'py, PyBytes>> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let state = guard.as_mut().ok_or_else(closed_err)?;
        let BgzfInner::Read { reader, .. } = state else {
            return Err(PyOSError::new_err("BGZFile is not open for reading"));
        };
        if size == 0 {
            return Ok(PyBytes::new(py, b""));
        }
        let want = if size < 0 {
            usize::MAX
        } else {
            usize::try_from(size).unwrap_or(usize::MAX)
        };
        let mut out = Vec::with_capacity(want.min(1024 * 1024));
        let mut chunk = [0u8; 65536];
        while out.len() < want {
            let n = (want - out.len()).min(chunk.len());
            let got = reader.read(&mut chunk[..n]).map_err(io_err)?;
            if got == 0 {
                break;
            }
            out.extend_from_slice(&chunk[..got]);
        }
        Ok(PyBytes::new(py, &out))
    }

    #[pyo3(signature = (size=-1))]
    fn readline<'py>(&self, py: Python<'py>, size: i64) -> PyResult<Bound<'py, PyBytes>> {
        let _ = size;
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let state = guard.as_mut().ok_or_else(closed_err)?;
        let BgzfInner::Read { reader, line_buf } = state else {
            return Err(PyOSError::new_err("BGZFile is not open for reading"));
        };
        let got = reader.getline(line_buf).map_err(io_err)?;
        if !got {
            return Ok(PyBytes::new(py, b""));
        }
        Ok(PyBytes::new(py, line_buf))
    }

    fn write(&self, data: &[u8]) -> PyResult<usize> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let state = guard.as_mut().ok_or_else(closed_err)?;
        let BgzfInner::Write {
            writer, pending, ..
        } = state
        else {
            return Err(PyOSError::new_err("BGZFile is not open for writing"));
        };
        let w = writer.as_mut().ok_or_else(closed_err)?;
        w.write(data).map_err(io_err)?;
        *pending = (*pending + data.len()) % BLOCK_SIZE;
        Ok(data.len())
    }

    fn tell(&self) -> PyResult<u64> {
        let guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let state = guard.as_ref().ok_or_else(closed_err)?;
        match state {
            BgzfInner::Read { reader, .. } => Ok(reader.tell()),
            BgzfInner::Write { caddr, pending, .. } => {
                Ok((caddr.load(Ordering::Relaxed) << 16) | (*pending as u64))
            }
        }
    }

    #[pyo3(signature = (offset, whence=0))]
    fn seek(&self, offset: i64, whence: i32) -> PyResult<i64> {
        if whence != 0 {
            return Err(PyValueError::new_err("Seek from end not supported"));
        }
        let offset = u64::try_from(offset)
            .map_err(|_| PyOSError::new_err("Error seeking BGZFFile object"))?;
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let state = guard.as_mut().ok_or_else(closed_err)?;
        let BgzfInner::Read { reader, .. } = state else {
            return Err(PyOSError::new_err(
                "seek not supported on write-only BGZFile",
            ));
        };
        reader.seek_virtual(offset).map_err(io_err)?;
        Ok(0)
    }

    fn flush(&self) -> PyResult<()> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let state = guard.as_mut().ok_or_else(closed_err)?;
        match state {
            BgzfInner::Read { .. } => Ok(()),
            BgzfInner::Write {
                writer, pending, ..
            } => {
                let w = writer.as_mut().ok_or_else(closed_err)?;
                w.flush().map_err(io_err)?;
                *pending = 0;
                Ok(())
            }
        }
    }

    fn close(&self) -> PyResult<()> {
        let reg_id = self.writer_reg_id.swap(0, Ordering::AcqRel);
        crate::shared::unregister_open_writer(reg_id);
        finalize_bgzf_inner(&self.inner, &self.filename, self.index_path.as_deref()).map_err(io_err)
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __exit__(
        &self,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_val: Option<&Bound<'_, PyAny>>,
        _exc_tb: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<bool> {
        self.close()?;
        Ok(false)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyBytes>>> {
        let mut guard = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let state = guard.as_mut().ok_or_else(closed_err)?;
        let BgzfInner::Read { reader, line_buf } = state else {
            return Err(PyOSError::new_err("BGZFile is not open for reading"));
        };
        if reader.getline(line_buf).map_err(io_err)? {
            Ok(Some(PyBytes::new(py, line_buf)))
        } else {
            Ok(None)
        }
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyBGZFile>()?;
    Ok(())
}
