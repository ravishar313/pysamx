"""Fast, memory-safe Rust/PyO3 replacement for pysam built on samx-core."""

from __future__ import annotations

import atexit as _atexit

from pysamx import _pysamx
from pysamx._cli import (
    SAMTOOLS_COMMANDS,
    PysamDispatcher,
    SamtoolsError,
    find_samx_binary,
)
from pysamx._compat import (
    CIGAR_OPS,
    SAM_FLAGS,
    GZIterator,
    IndexStats,
    array_to_qualitystring,
    config,
    get_encoding_error_handler,
    parse_region,
    qualities_to_qualitystring,
    qualitystring_to_array,
    reverse_complement,
    reverse_complement_inplace,
    set_encoding_error_handler,
    tabix_file_iterator,
    tabix_generic_iterator,
    tabix_iterator,
)
from pysamx._shim import install_as_pysam, uninstall_as_pysam

_atexit.register(_pysamx._flush_open_writers)

__version__: str = _pysamx.version()
__samtools_version__: str = _pysamx.samtools_version()
__htslib_version__: str = _pysamx.htslib_version()

get_verbosity = _pysamx.get_verbosity
set_verbosity = _pysamx.set_verbosity

# Core alignment & sequence classes (Phase 1)
AlignmentHeader = _pysamx.AlignmentHeader
AlignedSegment = _pysamx.AlignedSegment
AlignmentFile = _pysamx.AlignmentFile
IndexedReads = _pysamx.IndexedReads
IteratorRow = _pysamx.AlignmentIterator
AlignmentIterator = _pysamx.AlignmentIterator
PileupColumn = _pysamx.PileupColumn
PileupRead = _pysamx.PileupRead
IteratorColumn = _pysamx.IteratorColumn
pileup_file = _pysamx.pileup_file
FastaFile = _pysamx.FastaFile
FastxFile = _pysamx.FastxFile
FastqProxy = _pysamx.FastqProxy
BGZFile = _pysamx.BGZFile

# Tabix classes, row parsers & helpers (Phase 2A)
TabixFile = _pysamx.TabixFile
TabixIterator = _pysamx.TabixIterator
TupleProxy = _pysamx.TupleProxy
BedProxy = _pysamx.BedProxy
GTFProxy = _pysamx.GTFProxy
GFF3Proxy = _pysamx.GFF3Proxy
VCFProxy = _pysamx.VCFProxy
asTuple = _pysamx.asTuple
asBed = _pysamx.asBed
asGTF = _pysamx.asGTF
asGFF3 = _pysamx.asGFF3
asVCF = _pysamx.asVCF
tabix_compress = _pysamx.tabix_compress
tabix_index = _pysamx.tabix_index

# Additive Rust fast paths: Arrow C Data Interface, NumPy matrices, pushed-down filters & BED (Phase 2B)
ArrowBatchStream = _pysamx.ArrowBatchStream
U32MatrixBuffer = _pysamx.U32MatrixBuffer
fetch_arrow_file = _pysamx.fetch_arrow_file
count_coverage_numpy_file = _pysamx.count_coverage_numpy_file
pileup_numpy_file = _pysamx.pileup_numpy_file
fetch_filtered_file = _pysamx.fetch_filtered_file
fetch_regions_file = _pysamx.fetch_regions_file

# VariantFile / VCF / BCF classes (Phase 3)
VariantFile = _pysamx.VariantFile
VariantFileIterator = _pysamx.VariantFileIterator
VariantHeader = _pysamx.VariantHeader
VariantHeaderContig = _pysamx.VariantHeaderContig
VariantHeaderContigs = _pysamx.VariantHeaderContigs
VariantHeaderFilter = _pysamx.VariantHeaderFilter
VariantHeaderFilters = _pysamx.VariantHeaderFilters
VariantHeaderInfoEntry = _pysamx.VariantHeaderInfoEntry
VariantHeaderInfo = _pysamx.VariantHeaderInfo
VariantHeaderFormatEntry = _pysamx.VariantHeaderFormatEntry
VariantHeaderFormats = _pysamx.VariantHeaderFormats
VariantHeaderSamples = _pysamx.VariantHeaderSamples
VariantRecord = _pysamx.VariantRecord
VariantRecordFilter = _pysamx.VariantRecordFilter
VariantRecordInfo = _pysamx.VariantRecordInfo
VariantRecordFormat = _pysamx.VariantRecordFormat
VariantRecordSample = _pysamx.VariantRecordSample
VariantRecordSamples = _pysamx.VariantRecordSamples

# Standard pysam legacy aliases
AlignedRead = AlignedSegment
HTSFile = _pysamx.HTSFile
Samfile = AlignmentFile
Fastafile = FastaFile
FastqFile = FastxFile
Fastqfile = FastxFile
FastxRecord = _pysamx.FastxRecord
Tabixfile = TabixFile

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
    "AlignedRead",
    "HTSFile",
    "IndexStats",
    "parse_region",
    "get_encoding_error_handler",
    "set_encoding_error_handler",
    "PysamDispatcher",
    "SamtoolsError",
    "find_samx_binary",
    "AlignmentHeader",
    "AlignedSegment",
    "AlignmentFile",
    "IndexedReads",
    "Samfile",
    "AlignmentIterator",
    "IteratorRow",
    "PileupColumn",
    "PileupRead",
    "IteratorColumn",
    "pileup_file",
    "FastaFile",
    "Fastafile",
    "FastxFile",
    "FastqFile",
    "Fastqfile",
    "FastqProxy",
    "FastxRecord",
    "BGZFile",
    "config",
    "qualitystring_to_array",
    "qualities_to_qualitystring",
    "array_to_qualitystring",
    "reverse_complement",
    "reverse_complement_inplace",
    "CIGAR_OPS",
    "SAM_FLAGS",
    "GZIterator",
    "tabix_iterator",
    "tabix_file_iterator",
    "tabix_generic_iterator",
    "TabixFile",
    "Tabixfile",
    "TabixIterator",
    "TupleProxy",
    "BedProxy",
    "GTFProxy",
    "GFF3Proxy",
    "VCFProxy",
    "asTuple",
    "asBed",
    "asGTF",
    "asGFF3",
    "asVCF",
    "tabix_compress",
    "tabix_index",
    "ArrowBatchStream",
    "U32MatrixBuffer",
    "fetch_arrow_file",
    "count_coverage_numpy_file",
    "pileup_numpy_file",
    "fetch_filtered_file",
    "fetch_regions_file",
    "VariantFile",
    "VariantFileIterator",
    "VariantHeader",
    "VariantHeaderContig",
    "VariantHeaderContigs",
    "VariantHeaderFilter",
    "VariantHeaderFilters",
    "VariantHeaderInfoEntry",
    "VariantHeaderInfo",
    "VariantHeaderFormatEntry",
    "VariantHeaderFormats",
    "VariantHeaderSamples",
    "VariantRecord",
    "VariantRecordFilter",
    "VariantRecordInfo",
    "VariantRecordFormat",
    "VariantRecordSample",
    "VariantRecordSamples",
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

# Newer extension builds expose header records. Keep base-wheel imports valid.
if (_header_record := getattr(_pysamx, "VariantHeaderRecord", None)) is not None:
    VariantHeaderRecord = _header_record
    __all__.append("VariantHeaderRecord")
