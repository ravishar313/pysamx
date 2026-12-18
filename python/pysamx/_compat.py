"""Compatibility helpers matching pysam's top-level utility functions and config module."""

from __future__ import annotations

import array
from collections.abc import Iterable, Iterator, Sequence
from types import ModuleType
from typing import Any

from pysamx import _pysamx  # type: ignore[attr-defined]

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

_RC_TABLE = str.maketrans(
    "ACGTRYMKWSBDHVNacgtrymkwsbdhvn",
    "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn",
)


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
    return bytes(q + offset for q in qualities).decode("ascii")


array_to_qualitystring = qualities_to_qualitystring


def reverse_complement(seq: str | bytes) -> str:
    """Return the IUPAC reverse complement of a nucleotide sequence."""
    s = seq.decode("ascii") if isinstance(seq, (bytes, bytearray)) else str(seq)
    return s.translate(_RC_TABLE)[::-1]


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
