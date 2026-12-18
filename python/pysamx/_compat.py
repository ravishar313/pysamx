"""Compatibility helpers matching pysam's top-level utility functions and config module."""

from __future__ import annotations

import array
from collections.abc import Iterable, Iterator, Sequence
from enum import IntEnum, IntFlag
import gzip
import os
from types import ModuleType
from typing import Any

from pysamx import _pysamx  # type: ignore[attr-defined]


class CIGAR_OPS(IntEnum):
    """SAM/BAM CIGAR operation codes matching `pysam.CIGAR_OPS`."""

    CMATCH = 0
    CINS = 1
    CDEL = 2
    CREF_SKIP = 3
    CSOFT_CLIP = 4
    CHARD_CLIP = 5
    CPAD = 6
    CEQUAL = 7
    CDIFF = 8
    CBACK = 9


class SAM_FLAGS(IntFlag):
    """SAM/BAM alignment flag bits matching `pysam.SAM_FLAGS`."""

    FPAIRED = 1
    FPROPER_PAIR = 2
    FUNMAP = 4
    FMUNMAP = 8
    FREVERSE = 16
    FMREVERSE = 32
    FREAD1 = 64
    FREAD2 = 128
    FSECONDARY = 256
    FQCFAIL = 512
    FDUP = 1024
    FSUPPLEMENTARY = 2048


# `pysam.config` compatibility namespace
config = ModuleType("pysam.config")
config.HTSLIB = "samx-core"  # type: ignore[attr-defined]
config.ENABLE_GCS = 1  # type: ignore[attr-defined]
config.ENABLE_PLUGINS = 0  # type: ignore[attr-defined]
config.ENABLE_S3 = 1  # type: ignore[attr-defined]
config.HAVE_COMMONCRYPTO = 0  # type: ignore[attr-defined]
config.HAVE_HMAC = 0  # type: ignore[attr-defined]
config.HAVE_LIBBZ2 = 1  # type: ignore[attr-defined]
config.HAVE_LIBCURL = 1  # type: ignore[attr-defined]
config.HAVE_LIBDEFLATE = 1  # type: ignore[attr-defined]
config.HAVE_LIBLZMA = 1  # type: ignore[attr-defined]
config.HAVE_MMAP = 1  # type: ignore[attr-defined]

_RC_FROM = "ACGTRYMKWSBDHVNacgtrymkwsbdhvn"
_RC_TO = "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn"
_RC_TABLE = str.maketrans(_RC_FROM, _RC_TO)
_RC_BYTES_TABLE = bytes.maketrans(_RC_FROM.encode("ascii"), _RC_TO.encode("ascii"))


def qualitystring_to_array(
    input_str: str | bytes | None,
    offset: int = 33,
) -> array.array[int] | None:
    """Convert an ASCII Phred quality string into `array.array('B', ...)` (or `None`)."""
    if input_str is None:
        return None
    raw = input_str.encode("ascii") if isinstance(input_str, str) else bytes(input_str)
    if offset == 0:
        return array.array("B", raw)
    return array.array("B", (b - offset for b in raw))


def qualities_to_qualitystring(
    qualities: Sequence[int] | None,
    offset: int = 33,
) -> str | None:
    """Convert a sequence/array of integer Phred quality scores into a SAM ASCII string."""
    if qualities is None:
        return None
    if isinstance(qualities, array.array) and qualities.typecode != "B":
        raise ValueError(
            f"Buffer dtype mismatch, expected 'const unsigned char' but got '{qualities.typecode}'"
        )
    return bytes(q + offset for q in qualities).decode("ascii")


def array_to_qualitystring(
    qualities: array.array[int] | None,
    offset: int = 33,
) -> str | None:
    """Convert an `array.array('B', ...)` of Phred quality scores into a SAM ASCII string."""
    if qualities is None:
        return None
    if not isinstance(qualities, array.array):
        raise TypeError(
            f"Argument 'qualities' has incorrect type (expected array.array, got {type(qualities).__name__})"
        )
    if qualities.typecode != "B":
        raise ValueError(
            f"Buffer dtype mismatch, expected 'const unsigned char' but got '{qualities.typecode}'"
        )
    return bytes(q + offset for q in qualities).decode("ascii")


def reverse_complement(seq: str | bytes | bytearray) -> str | bytes | bytearray:
    """Return the IUPAC reverse complement of a nucleotide sequence, preserving input type."""
    if isinstance(seq, bytes):
        return seq.translate(_RC_BYTES_TABLE)[::-1]
    if isinstance(seq, bytearray):
        return seq.translate(_RC_BYTES_TABLE)[::-1]
    return str(seq).translate(_RC_TABLE)[::-1]


def reverse_complement_inplace(seq: bytearray) -> None:
    """Reverse-complement a `bytearray` sequence in place."""
    if not isinstance(seq, bytearray):
        raise TypeError(
            f"Argument 'seq' has incorrect type (expected bytearray, got {type(seq).__name__})"
        )
    seq[:] = seq.translate(_RC_BYTES_TABLE)[::-1]


class GZIterator(Iterator[str]):
    """Iterate over lines of a gzip-compressed or plain text file, stripping line endings."""

    def __init__(
        self,
        filename: str | bytes | os.PathLike[str] | os.PathLike[bytes],
        buffer_size: int = 65536,
        encoding: str = "ascii",
    ) -> None:
        self._encoding = encoding
        with open(filename, "rb") as probe:
            magic = probe.read(2)
        self._fh: Any
        if magic == b"\x1f\x8b":
            self._fh = gzip.open(filename, "rb")
        else:
            self._fh = open(filename, "rb", buffering=buffer_size)

    def __iter__(self) -> GZIterator:
        return self

    def __next__(self) -> str:
        line = self._fh.readline()
        if not line:
            self._fh.close()
            raise StopIteration
        return line.decode(self._encoding).rstrip("\r\n")


class tabix_generic_iterator(Iterator[Any]):
    """Iterate over lines of any file-like object, skipping `#` comments and parsing rows."""

    def __init__(self, infile: Iterable[str | bytes], parser: Any, encoding: str = "ascii") -> None:
        self._iter = iter(infile)
        self._parser = parser
        self._encoding = encoding

    def __iter__(self) -> tabix_generic_iterator:
        return self

    def __next__(self) -> Any:
        for raw in self._iter:
            line = raw.decode(self._encoding) if isinstance(raw, (bytes, bytearray)) else str(raw)
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            return _pysamx.parse_tabix_line(line, self._parser)
        raise StopIteration


tabix_file_iterator = tabix_generic_iterator


def tabix_iterator(
    infile: Iterable[str | bytes],
    parser: Any,
    encoding: str = "ascii",
) -> tabix_generic_iterator:
    """Return an iterator parsing all non-comment records from `infile` with `parser`."""
    return tabix_generic_iterator(infile, parser, encoding=encoding)
