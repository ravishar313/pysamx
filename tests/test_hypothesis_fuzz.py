"""Hypothesis property-based fuzz tests and memory-leak soak tests for pysamx."""

from __future__ import annotations

import array
import gc
import io
import math
import pickle
import random
import sys
import tempfile
import tracemalloc
from pathlib import Path
from typing import Any

try:
    import resource
except ImportError:  # Windows
    resource = None  # type: ignore[assignment]

from hypothesis import HealthCheck, given, settings, strategies as st

from pysamx import AlignedSegment, AlignmentFile, AlignmentHeader, BGZFile, FastaFile

# ---------------------------------------------------------------------------
# Helpers & strategies
# ---------------------------------------------------------------------------

_QUERY_OPS = {0, 1, 4, 7, 8}  # M, I, S, =, X
_PRINTABLE_NO_WS = "".join(chr(c) for c in range(33, 127))
_QNAME_ALPHABET = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.:-#"
_DNA_ALPHABET = "ACGTNacgtn"
_SEQ_ALPHABET = "ACGTN"

_BASE_HEADER = AlignmentHeader.from_dict(
    {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 2_000_000},
            {"SN": "chr2", "LN": 1_000_000},
        ],
    }
)


def _cigar_and_seq() -> st.SearchStrategy[tuple[list[tuple[int, int]], str]]:
    """Generate a SAM-valid CIGAR tuple list and matching-length DNA sequence."""

    @st.composite
    def _build(draw: st.DrawFn) -> tuple[list[tuple[int, int]], str]:
        lead_h = draw(st.integers(min_value=0, max_value=5))
        lead_s = draw(st.integers(min_value=0, max_value=5))
        body_ops = draw(
            st.lists(
                st.tuples(
                    st.sampled_from([0, 1, 2, 3, 7, 8]),  # M, I, D, N, =, X
                    st.integers(min_value=1, max_value=12),
                ),
                min_size=1,
                max_size=6,
            )
        )
        trail_s = draw(st.integers(min_value=0, max_value=5))
        trail_h = draw(st.integers(min_value=0, max_value=5))

        tuples: list[tuple[int, int]] = []
        if lead_h:
            tuples.append((5, lead_h))
        if lead_s:
            tuples.append((4, lead_s))
        # Ensure at least one query-consuming op exists so SEQ is non-empty.
        has_query = lead_s > 0 or trail_s > 0 or any(op in _QUERY_OPS for op, _ in body_ops)
        if not has_query:
            body_ops.append((0, draw(st.integers(min_value=1, max_value=8))))
        tuples.extend(body_ops)
        if trail_s:
            tuples.append((4, trail_s))
        if trail_h:
            tuples.append((5, trail_h))

        qlen = sum(ln for op, ln in tuples if op in _QUERY_OPS)
        seq = draw(st.text(alphabet=_SEQ_ALPHABET, min_size=qlen, max_size=qlen))
        return tuples, seq

    return _build()


def _tags_strategy() -> st.SearchStrategy[list[tuple[str, Any, str]]]:
    """Generate a diverse set of valid SAM/BAM auxiliary tags (A, i, f, Z, B)."""

    @st.composite
    def _build(draw: st.DrawFn) -> list[tuple[str, Any, str]]:
        tags: list[tuple[str, Any, str]] = []
        if draw(st.booleans()):
            tags.append(("XA", draw(st.sampled_from(list(_PRINTABLE_NO_WS))), "A"))
        if draw(st.booleans()):
            tags.append(("Xi", draw(st.integers(min_value=-(2**31), max_value=2**31 - 1)), "i"))
        if draw(st.booleans()):
            fval = draw(
                st.floats(
                    min_value=-1e4,
                    max_value=1e4,
                    allow_nan=False,
                    allow_infinity=False,
                    width=32,
                )
            )
            tags.append(("Xf", fval, "f"))
        if draw(st.booleans()):
            tags.append(
                (
                    "XZ",
                    draw(st.text(alphabet=_PRINTABLE_NO_WS, min_size=0, max_size=24)),
                    "Z",
                )
            )
        if draw(st.booleans()):
            bkind = draw(st.sampled_from(["Bi", "BC", "Bf"]))
            if bkind == "Bi":
                vals = draw(st.lists(st.integers(min_value=-(2**30), max_value=2**30), min_size=1, max_size=6))
                tags.append(("XB", array.array("i", vals), "Bi"))
            elif bkind == "BC":
                vals = draw(st.lists(st.integers(min_value=0, max_value=255), min_size=1, max_size=6))
                tags.append(("XB", array.array("B", vals), "BC"))
            else:
                vals = draw(
                    st.lists(
                        st.floats(min_value=-1e3, max_value=1e3, allow_nan=False, allow_infinity=False, width=32),
                        min_size=1,
                        max_size=6,
                    )
                )
                tags.append(("XB", array.array("f", vals), "Bf"))
        return tags

    return _build()


def _assert_tag_eq(actual: Any, expected: Any, vtype: str, *, sam_text: bool) -> None:
    if vtype == "f":
        tol_rel, tol_abs = (1e-4, 1e-4) if sam_text else (1e-6, 1e-6)
        assert math.isclose(actual, expected, rel_tol=tol_rel, abs_tol=tol_abs), (
            f"float tag mismatch: actual={actual!r} expected={expected!r}"
        )
    elif vtype == "Bf":
        tol_rel, tol_abs = (1e-4, 1e-4) if sam_text else (1e-6, 1e-6)
        assert len(actual) == len(expected)
        for a, e in zip(actual, expected):
            assert math.isclose(a, e, rel_tol=tol_rel, abs_tol=tol_abs), (
                f"Bf tag element mismatch: actual={a!r} expected={e!r}"
            )
    elif vtype.startswith("B"):
        assert list(actual) == list(expected)
    else:
        assert actual == expected


def _assert_segments_equivalent(
    actual: AlignedSegment,
    expected: AlignedSegment,
    tags: list[tuple[str, Any, str]],
    *,
    sam_text: bool = False,
) -> None:
    assert actual.query_name == expected.query_name
    assert actual.flag == expected.flag
    assert actual.reference_id == expected.reference_id
    assert actual.reference_start == expected.reference_start
    assert actual.mapping_quality == expected.mapping_quality
    assert actual.cigartuples == expected.cigartuples
    assert actual.query_sequence == expected.query_sequence
    # SAM spec ambiguity: a 1-bp read with Phred 9 (`chr(9+33) == '*'`) serializes as
    # `QUAL=*` in SAM text, which every SAM parser (including htslib/pysam) reads as missing.
    if not (
        sam_text
        and expected.query_sequence is not None
        and len(expected.query_sequence) == 1
        and expected.query_qualities == array.array("B", [9])
    ):
        assert actual.query_qualities == expected.query_qualities
    assert actual.next_reference_id == expected.next_reference_id
    assert actual.next_reference_start == expected.next_reference_start
    assert actual.template_length == expected.template_length

    for name, val, vtype in tags:
        assert actual.has_tag(name), f"missing tag {name}"
        _assert_tag_eq(actual.get_tag(name), val, vtype, sam_text=sam_text)


# ---------------------------------------------------------------------------
# Property tests: AlignedSegment roundtrips
# ---------------------------------------------------------------------------


@settings(max_examples=100, deadline=None, suppress_health_check=[HealthCheck.too_slow])
@given(
    qname=st.text(alphabet=_QNAME_ALPHABET, min_size=1, max_size=40).filter(
        lambda s: not s.startswith("@") and s != "*"
    ),
    flag=st.integers(min_value=0, max_value=0xFFF),
    tid=st.integers(min_value=0, max_value=1),
    pos=st.integers(min_value=0, max_value=500_000),
    mapq=st.integers(min_value=0, max_value=255),
    cigar_seq=_cigar_and_seq(),
    has_qual=st.booleans(),
    qual_seed=st.lists(st.integers(min_value=0, max_value=93), min_size=1, max_size=128),
    tags=_tags_strategy(),
)
def test_aligned_segment_roundtrips(
    qname: str,
    flag: int,
    tid: int,
    pos: int,
    mapq: int,
    cigar_seq: tuple[list[tuple[int, int]], str],
    has_qual: bool,
    qual_seed: list[int],
    tags: list[tuple[str, Any, str]],
) -> None:
    cigartuples, seq = cigar_seq

    seg = AlignedSegment(_BASE_HEADER)
    seg.query_name = qname
    seg.flag = flag
    seg.reference_id = tid
    seg.reference_start = pos
    seg.mapping_quality = mapq
    seg.cigartuples = cigartuples
    seg.query_sequence = seq
    if has_qual:
        quals = [qual_seed[i % len(qual_seed)] for i in range(len(seq))]
        seg.query_qualities = array.array("B", quals)
    else:
        seg.query_qualities = None

    for name, val, vtype in tags:
        seg.set_tag(name, val, value_type=vtype)

    # 1. SAM to_string() / fromstring() roundtrip
    sam_line = seg.to_string()
    seg_sam = AlignedSegment.fromstring(sam_line, _BASE_HEADER)
    _assert_segments_equivalent(seg_sam, seg, tags, sam_text=True)

    # 2. to_dict() / from_dict() roundtrip
    seg_dict = AlignedSegment.from_dict(seg.to_dict(), _BASE_HEADER)
    _assert_segments_equivalent(seg_dict, seg, tags, sam_text=True)

    # 3. pickle roundtrip
    seg_pkl = pickle.loads(pickle.dumps(seg, protocol=pickle.HIGHEST_PROTOCOL))
    _assert_segments_equivalent(seg_pkl, seg, tags, sam_text=False)

    # 4. BAM file roundtrip
    with tempfile.TemporaryDirectory(prefix="pysamx_hyp_bam_") as td:
        bam_path = Path(td) / "rt.bam"
        with AlignmentFile(bam_path, "wb", header=_BASE_HEADER) as w:
            w.write(seg)
        with AlignmentFile(bam_path, "rb") as r:
            recs = list(r)
        assert len(recs) == 1
        _assert_segments_equivalent(recs[0], seg, tags, sam_text=False)

    # 5. BytesIO BAM roundtrip
    bio = io.BytesIO()
    with AlignmentFile(bio, "wb", header=_BASE_HEADER) as w:
        w.write(seg)
    bio.seek(0)
    with AlignmentFile(bio, "rb") as r:
        recs_mem = list(r)
    assert len(recs_mem) == 1
    _assert_segments_equivalent(recs_mem[0], seg, tags, sam_text=False)


# ---------------------------------------------------------------------------
# Property tests: BGZFile multi-block write/read/tell/seek roundtrips
# ---------------------------------------------------------------------------


@settings(max_examples=100, deadline=None, suppress_health_check=[HealthCheck.too_slow])
@given(
    chunks=st.lists(
        st.binary(min_size=1, max_size=40_000),
        min_size=2,
        max_size=6,
    ),
    flush_mask=st.lists(st.booleans(), min_size=6, max_size=6),
    seed=st.integers(min_value=0, max_value=10_000),
)
def test_bgzfile_multiblock_roundtrip_tell_seek(
    chunks: list[bytes],
    flush_mask: list[bool],
    seed: int,
) -> None:
    expected = b"".join(chunks)
    with tempfile.TemporaryDirectory(prefix="pysamx_hyp_bgz_") as td:
        path = Path(td) / "multi.bgz"
        with BGZFile(path, "wb") as w:
            for idx, chunk in enumerate(chunks):
                written = w.write(chunk)
                assert written == len(chunk)
                if flush_mask[idx % len(flush_mask)]:
                    w.flush()

        # Full sequential read matches original bytes exactly.
        with BGZFile(path, "rb") as r:
            assert r.read() == expected

        # Record virtual offsets across block boundaries using tell(), then seek randomly.
        offsets: list[tuple[int, bytes]] = []
        with BGZFile(path, "rb") as r:
            for chunk in chunks:
                voff = r.tell()
                data = r.read(len(chunk))
                assert data == chunk
                offsets.append((voff, chunk))
            # EOF read returns empty bytes.
            assert r.read(16) == b""

            rng = random.Random(seed)
            order = list(range(len(offsets)))
            rng.shuffle(order)
            for idx in order:
                voff, chunk = offsets[idx]
                r.seek(voff)
                assert r.tell() == voff
                assert r.read(len(chunk)) == chunk


# ---------------------------------------------------------------------------
# Property tests: FastaFile slice equivalence
# ---------------------------------------------------------------------------


def _build_fasta_fixture(base_dir: Path) -> tuple[Path, dict[str, str]]:
    rng = random.Random(2025)
    seqs = {
        "chr1": "".join(rng.choice(_DNA_ALPHABET) for _ in range(1_234)),
        "chr2": "".join(rng.choice(_DNA_ALPHABET) for _ in range(517)),
        "chrM": "".join(rng.choice(_DNA_ALPHABET) for _ in range(199)),
    }
    fa_path = base_dir / "ref.fa"
    with open(fa_path, "w", encoding="ascii") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")
    return fa_path, seqs


@settings(max_examples=100, deadline=None)
@given(
    contig=st.sampled_from(["chr1", "chr2", "chrM"]),
    start=st.one_of(st.none(), st.integers(min_value=0, max_value=1_500)),
    end=st.one_of(st.none(), st.integers(min_value=0, max_value=1_500)),
)
def test_fasta_fetch_matches_python_slice(
    contig: str,
    start: int | None,
    end: int | None,
) -> None:
    if start is not None and end is not None and end < start:
        start, end = end, start

    with tempfile.TemporaryDirectory(prefix="pysamx_hyp_fa_") as td:
        fa_path, raw = _build_fasta_fixture(Path(td))
        expected = raw[contig][start:end]
        with FastaFile(fa_path) as fa:
            assert fa.fetch(contig, start, end) == expected
            if start is not None and end is not None and start < end and start < len(raw[contig]):
                region_str = f"{contig}:{start + 1}-{end}"
                assert fa.fetch(region=region_str) == expected


# ---------------------------------------------------------------------------
# Memory-leak soak test
# ---------------------------------------------------------------------------


def _current_rss_bytes() -> int:
    statm = Path("/proc/self/statm")
    if statm.is_file():
        rss_pages = int(statm.read_text(encoding="ascii").split()[1])
        return rss_pages * 4096
    if sys.platform == "win32":
        import ctypes

        class _PMC(ctypes.Structure):
            _fields_ = [
                ("cb", ctypes.c_ulong),
                ("PageFaultCount", ctypes.c_ulong),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        k32 = ctypes.windll.kernel32  # type: ignore[attr-defined]
        psapi = ctypes.windll.psapi  # type: ignore[attr-defined]
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        psapi.GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ulong]
        psapi.GetProcessMemoryInfo.restype = ctypes.c_int
        pmc = _PMC()
        pmc.cb = ctypes.sizeof(_PMC)
        hproc = k32.GetCurrentProcess()
        if psapi.GetProcessMemoryInfo(hproc, ctypes.byref(pmc), pmc.cb):
            return int(pmc.WorkingSetSize)
        return 0
    assert resource is not None
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(ru if sys.platform == "darwin" else ru * 1024)


def _soak_batch(bam_path: str, n_handles: int) -> int:
    total_records = 0
    for _ in range(n_handles):
        with AlignmentFile(bam_path, "rb", threads=1) as f:
            for rec in f:
                _ = rec.reference_start
                total_records += 1
    return total_records


def test_no_memory_leak_soak() -> None:
    """Open/iterate/close 2,000 handles streaming 200,000 records with bounded RSS and zero Python leaks."""
    n_handles = 2_000
    recs_per_handle = 100

    with tempfile.TemporaryDirectory(prefix="pysamx_soak_") as td:
        bam_path = str(Path(td) / "soak.bam")
        with AlignmentFile(bam_path, "wb", header=_BASE_HEADER) as w:
            for i in range(recs_per_handle):
                s = AlignedSegment(_BASE_HEADER)
                s.query_name = f"soak_{i}"
                s.flag = 0
                s.reference_id = 0
                s.reference_start = i * 10
                s.mapping_quality = 60
                s.cigartuples = [(0, 20)]
                s.query_sequence = "ACGT" * 5
                s.query_qualities = array.array("B", [30] * 20)
                s.set_tag("NM", i % 5)
                s.set_tag("RG", "rg1")
                w.write(s)

        # Warm up caches/allocators before establishing baseline.
        _soak_batch(bam_path, 50)
        gc.collect()

        rss_before = _current_rss_bytes()
        tracemalloc.start()

        half = n_handles // 2
        total_records = _soak_batch(bam_path, half)

        # Measure steady-state delta across the second 1,000 handles / 100,000 records.
        gc.collect()
        traced_before, _ = tracemalloc.get_traced_memory()
        snap_before = tracemalloc.take_snapshot()

        total_records += _soak_batch(bam_path, n_handles - half)

        gc.collect()
        snap_after = tracemalloc.take_snapshot()
        traced_after, _ = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        rss_after = _current_rss_bytes()

        assert total_records == n_handles * recs_per_handle

        rss_growth_mib = (rss_after - rss_before) / (1024.0 * 1024.0)
        assert rss_growth_mib < 15.0, f"RSS grew by {rss_growth_mib:.2f} MiB (limit 15 MiB)"

        # Assert zero steady-state allocation growth in pysamx or `_soak_batch`.
        soak_start = _soak_batch.__code__.co_firstlineno
        soak_lines = set(range(soak_start, soak_start + 12))
        diffs = snap_after.compare_to(snap_before, "lineno")
        py_growth = sum(
            d.size_diff
            for d in diffs
            if d.size_diff > 0
            and (
                "/python/pysamx/" in str(d.traceback)
                or (
                    "test_hypothesis_fuzz.py" in str(d.traceback)
                    and d.traceback[0].lineno in soak_lines
                )
            )
        )
        assert py_growth == 0, (
            f"tracemalloc detected {py_growth} bytes growth in pysamx/_soak_batch "
            f"(total traced delta={traced_after - traced_before} B): "
            f"{[str(d) for d in diffs if d.size_diff > 0][:5]}"
        )
