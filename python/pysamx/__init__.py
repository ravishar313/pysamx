"""pysamx: Fast, memory-safe Rust/PyO3 drop-in replacement for pysam built on samx-core."""

from __future__ import annotations

from pysamx import _pysamx
from pysamx._cli import SAMTOOLS_COMMANDS, SamtoolsError, find_samx_binary
from pysamx._shim import install_as_pysam, uninstall_as_pysam

__version__: str = _pysamx.version()
__samtools_version__: str = _pysamx.samtools_version()
__htslib_version__: str = _pysamx.htslib_version()

get_verbosity = _pysamx.get_verbosity
set_verbosity = _pysamx.set_verbosity

# Core Rust/PyO3 classes
AlignmentHeader = _pysamx.AlignmentHeader
AlignedSegment = _pysamx.AlignedSegment
AlignmentFile = _pysamx.AlignmentFile
IteratorRow = _pysamx.AlignmentIterator
AlignmentIterator = _pysamx.AlignmentIterator
PileupColumn = _pysamx.PileupColumn
PileupRead = _pysamx.PileupRead
IteratorColumn = _pysamx.IteratorColumn
FastaFile = _pysamx.FastaFile
FastxFile = _pysamx.FastxFile
FastqProxy = _pysamx.FastqProxy
BGZFile = _pysamx.BGZFile

# Standard pysam legacy aliases
Samfile = AlignmentFile
Fastafile = FastaFile
FastxRecord = FastqProxy

# CIGAR operation constants (match pysam / htslib)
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

# SAM bitwise flag constants (match pysam / htslib)
FPAIRED = 0x1
FPROPER_PAIR = 0x2
FUNMAP = 0x4
FMUNMAP = 0x8
FREVERSE = 0x10
FMREVERSE = 0x20
FREAD1 = 0x40
FREAD2 = 0x80
FSECONDARY = 0x100
FQCFAIL = 0x200
FDUP = 0x400
FSUPPLEMENTARY = 0x800

# Export all 40+3 samtools CLI command wrappers at top level (pysam.view, pysam.sort, ...)
globals().update(SAMTOOLS_COMMANDS)

__all__ = [
    "__version__",
    "__samtools_version__",
    "__htslib_version__",
    "get_verbosity",
    "set_verbosity",
    "install_as_pysam",
    "uninstall_as_pysam",
    "SamtoolsError",
    "find_samx_binary",
    "AlignmentHeader",
    "AlignedSegment",
    "AlignmentFile",
    "Samfile",
    "AlignmentIterator",
    "IteratorRow",
    "PileupColumn",
    "PileupRead",
    "IteratorColumn",
    "FastaFile",
    "Fastafile",
    "FastxFile",
    "FastqProxy",
    "FastxRecord",
    "BGZFile",
    "CMATCH",
    "CINS",
    "CDEL",
    "CREF_SKIP",
    "CSOFT_CLIP",
    "CHARD_CLIP",
    "CPAD",
    "CEQUAL",
    "CDIFF",
    "CBACK",
    "FPAIRED",
    "FPROPER_PAIR",
    "FUNMAP",
    "FMUNMAP",
    "FREVERSE",
    "FMREVERSE",
    "FREAD1",
    "FREAD2",
    "FSECONDARY",
    "FQCFAIL",
    "FDUP",
    "FSUPPLEMENTARY",
    *SAMTOOLS_COMMANDS.keys(),
]
