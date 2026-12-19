"""Tests for Phase 2B additive Rust fast paths:
- Zero-copy Arrow C Data Interface (Polars + PyArrow)
- Direct NumPy coverage (4, L) and pileup (6, L) matrices
- Pushed-down Rust filtered fetch
- Sorted, deduplicated multi-region / BED fetch
- Concurrent multi-thread safety
"""

from __future__ import annotations

import concurrent.futures
import gc
from pathlib import Path

import numpy as np
import polars as pl
import pyarrow as pa
import pysamx
import pytest
from pysamx import _pysamx

DATA = Path(__file__).parent / "data" / "small"
SMALL_BAM = DATA / "mpileup" / "small.bam"
MPILEUP3_BAM = DATA / "mpileup" / "mpileup.3.bam"
SORTED_BAM = DATA / "view" / "sorted.bam"
EMBED2_CRAM = DATA / "cramr" / "embed2.cram"

ALL_FIXTURES = [SMALL_BAM, MPILEUP3_BAM, SORTED_BAM, EMBED2_CRAM]


def _read_expected(path: Path, contig=None, start=None, stop=None, region=None):
    with pysamx.AlignmentFile(str(path), "r") as af:
        if region is not None or contig is not None:
            it = af.fetch(contig=contig, start=start, stop=stop, region=region)
        else:
            it = af.fetch(until_eof=True)
        return list(it)


def _first_contig(path: Path) -> tuple[str, int]:
    with pysamx.AlignmentFile(str(path), "r") as af:
        return af.references[0], af.lengths[0]


def _expected_rows(reads):
    rows = []
    for r in reads:
        qual = None
        if r.query_qualities is not None and len(r.query_qualities) > 0:
            qual = "".join(chr(q + 33) for q in r.query_qualities)
        rows.append(
            {
                "qname": r.query_name or "",
                "flag": r.flag,
                "rname": r.reference_name if r.reference_id >= 0 else None,
                "tid": r.reference_id,
                "pos": r.reference_start,
                "end": r.reference_end,
                "mapq": r.mapping_quality,
                "cigar": r.cigarstring,
                "rnext": r.next_reference_name if r.next_reference_id >= 0 else None,
                "pnext": r.next_reference_start,
                "tlen": r.template_length,
                "seq": r.query_sequence,
                "qual": qual,
            }
        )
    return rows


def _manual_pileup_matrix(
    path: Path,
    contig: str,
    start: int,
    stop: int,
    min_base_quality: int = 0,
    min_mapping_quality: int = 0,
    flag_filter: int = 0x704,
) -> np.ndarray:
    length = max(0, stop - start)
    mat = np.zeros((6, length), dtype=np.uint32)
    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}
    with pysamx.AlignmentFile(str(path), "r") as af:
        for r in af.fetch(contig, start, stop):
            if (r.flag & flag_filter) != 0 or r.mapping_quality < min_mapping_quality:
                continue
            cigar = r.cigartuples
            if not cigar:
                continue
            seq = r.query_sequence or ""
            quals = r.query_qualities
            rpos = r.reference_start
            qpos = 0
            for op, op_len in cigar:
                if op in (0, 7, 8):  # M, =, X
                    for k in range(op_len):
                        rp = rpos + k
                        if start <= rp < stop:
                            qp = qpos + k
                            if min_base_quality > 0:
                                if (
                                    quals is None
                                    or qp >= len(quals)
                                    or quals[qp] < min_base_quality
                                ):
                                    continue
                            ch = seq[qp].upper() if qp < len(seq) else "N"
                            row = base_map.get(ch, 4)
                            mat[row, rp - start] += 1
                    rpos += op_len
                    qpos += op_len
                elif op == 2:  # D
                    for k in range(op_len):
                        rp = rpos + k
                        if start <= rp < stop:
                            mat[5, rp - start] += 1
                    rpos += op_len
                elif op in (1, 4):  # I, S
                    qpos += op_len
                elif op == 3:  # N (refskip)
                    rpos += op_len
    return mat


# ---------------------------------------------------------------------------
# 1. Arrow C Data Interface (Polars + PyArrow zero-copy)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("fixture", ALL_FIXTURES, ids=lambda p: p.name)
def test_arrow_matches_alignment_file_pyarrow_and_polars(fixture: Path):
    expected = _expected_rows(_read_expected(fixture))

    # PyArrow Table via RecordBatchReader.from_stream
    stream_pa = _pysamx.fetch_arrow_file(fixture, batch_size=7, threads=2)
    reader = pa.RecordBatchReader.from_stream(stream_pa)
    tbl = reader.read_all()

    assert tbl.schema.field("qname").type == pa.utf8()
    assert tbl.schema.field("flag").type == pa.uint16()
    assert tbl.schema.field("rname").type == pa.utf8()
    assert tbl.schema.field("tid").type == pa.int32()
    assert tbl.schema.field("pos").type == pa.int64()
    assert tbl.schema.field("end").type == pa.int64()
    assert tbl.schema.field("mapq").type == pa.uint8()
    assert tbl.schema.field("cigar").type == pa.utf8()
    assert tbl.schema.field("rnext").type == pa.utf8()
    assert tbl.schema.field("pnext").type == pa.int64()
    assert tbl.schema.field("tlen").type == pa.int64()
    assert tbl.schema.field("seq").type == pa.utf8()
    assert tbl.schema.field("qual").type == pa.utf8()

    assert tbl.num_rows == len(expected)
    assert tbl.to_pylist() == expected

    # PyArrow table() direct consumer
    tbl_direct = pa.table(_pysamx.fetch_arrow_file(str(fixture), batch_size=5))
    assert tbl_direct.to_pylist() == expected

    # Polars DataFrame direct zero-copy consumer (__arrow_c_stream__)
    df = pl.DataFrame(_pysamx.fetch_arrow_file(fixture, batch_size=5))
    assert isinstance(df, pl.DataFrame)
    assert df.height == len(expected)
    assert df.schema["flag"] == pl.UInt16
    assert df.schema["tid"] == pl.Int32
    assert df.schema["pos"] == pl.Int64
    assert df.schema["end"] == pl.Int64
    assert df.schema["mapq"] == pl.UInt8
    assert df.schema["pnext"] == pl.Int64
    assert df.schema["tlen"] == pl.Int64
    assert df.to_dicts() == expected

    # Polars from_arrow consumer (returns Series[struct] in Polars 2.x for generic PyCapsule streams)
    polars_obj = pl.from_arrow(_pysamx.fetch_arrow_file(fixture, batch_size=5))
    df_from_arrow = (
        polars_obj.struct.unnest() if isinstance(polars_obj, pl.Series) else polars_obj
    )
    assert df_from_arrow.equals(df)


def test_arrow_column_subset_and_filters():
    contig, length = _first_contig(SORTED_BAM)
    stop = min(length, 5000)
    expected = [
        r
        for r in _read_expected(SORTED_BAM, contig=contig, start=0, stop=stop)
        if r.mapping_quality >= 20 and (r.flag & 0x704) == 0
    ]
    cols = ["qname", "flag", "pos", "end", "mapq"]
    stream = _pysamx.fetch_arrow_file(
        SORTED_BAM,
        contig=contig,
        start=0,
        stop=stop,
        columns=cols,
        batch_size=3,
        min_mapq=20,
        exclude_flags=0x704,
    )
    assert stream.columns == cols
    tbl = pa.table(stream)
    assert tbl.column_names == cols
    assert tbl["qname"].to_pylist() == [r.query_name or "" for r in expected]
    assert tbl["flag"].to_pylist() == [r.flag for r in expected]
    assert tbl["pos"].to_pylist() == [r.reference_start for r in expected]
    assert tbl["end"].to_pylist() == [r.reference_end for r in expected]
    assert tbl["mapq"].to_pylist() == [r.mapping_quality for r in expected]


def test_arrow_stream_edge_cases():
    contig, _ = _first_contig(SORTED_BAM)
    # Empty interval yields 0 rows with valid schema
    tbl = pa.table(
        _pysamx.fetch_arrow_file(SORTED_BAM, contig=contig, start=10, stop=10)
    )
    assert tbl.num_rows == 0
    assert len(tbl.column_names) == 13

    # Consuming a stream twice raises ValueError
    stream = _pysamx.fetch_arrow_file(SMALL_BAM)
    _ = pa.table(stream)
    with pytest.raises(ValueError, match="already been consumed"):
        pa.table(stream)

    # Unconsumed stream cleans up cleanly on GC
    unconsumed = _pysamx.fetch_arrow_file(SMALL_BAM)
    _cap = unconsumed.__arrow_c_stream__()
    del _cap, unconsumed
    gc.collect()

    # Invalid column raises ValueError
    with pytest.raises(ValueError, match="unknown Arrow column"):
        _pysamx.fetch_arrow_file(SMALL_BAM, columns=["does_not_exist"])

    # Invalid batch_size raises ValueError
    with pytest.raises(ValueError, match="batch_size"):
        _pysamx.fetch_arrow_file(SMALL_BAM, batch_size=0)


def test_arrow_filter_expr():
    expected = [r for r in _read_expected(SORTED_BAM) if r.mapping_quality >= 30]
    df = pl.DataFrame(_pysamx.fetch_arrow_file(SORTED_BAM, expr="mapq >= 30"))
    assert df["qname"].to_list() == [r.query_name or "" for r in expected]


# ---------------------------------------------------------------------------
# 2. NumPy Coverage & Pileup Matrices
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("fixture", ALL_FIXTURES, ids=lambda p: p.name)
def test_count_coverage_numpy_exact(fixture: Path):
    contig, length = _first_contig(fixture)
    start = 0
    stop = min(length, 2000)

    for qthresh in (0, 15, 30):
        with pysamx.AlignmentFile(str(fixture), "r") as af:
            a, c, g, t = af.count_coverage(
                contig, start, stop, quality_threshold=qthresh
            )
        expected = np.stack(
            [np.asarray(x, dtype=np.uint32) for x in (a, c, g, t)], axis=0
        )

        got = _pysamx.count_coverage_numpy_file(
            fixture,
            contig=contig,
            start=start,
            stop=stop,
            quality_threshold=qthresh,
            flag_filter=0x704,
            threads=2,
        )
        assert isinstance(got, np.ndarray)
        assert got.dtype == np.uint32
        assert got.shape == (4, stop - start)
        assert got.flags.c_contiguous
        np.testing.assert_array_equal(got, expected)


@pytest.mark.parametrize("fixture", ALL_FIXTURES, ids=lambda p: p.name)
def test_pileup_numpy_exact(fixture: Path):
    contig, length = _first_contig(fixture)
    start = 0
    stop = min(length, 2000)

    for min_bq, min_mq in ((0, 0), (15, 0), (10, 20)):
        expected = _manual_pileup_matrix(
            fixture,
            contig,
            start,
            stop,
            min_base_quality=min_bq,
            min_mapping_quality=min_mq,
            flag_filter=0x704,
        )
        got = _pysamx.pileup_numpy_file(
            fixture,
            contig=contig,
            start=start,
            stop=stop,
            min_base_quality=min_bq,
            min_mapping_quality=min_mq,
            flag_filter=0x704,
            threads=2,
        )
        assert isinstance(got, np.ndarray)
        assert got.dtype == np.uint32
        assert got.shape == (6, stop - start)
        assert got.flags.c_contiguous
        np.testing.assert_array_equal(got, expected)


def test_numpy_region_syntax_and_zero_copy_lifetime():
    contig, length = _first_contig(SMALL_BAM)
    stop = min(length, 100)
    region = f"{contig}:1-{stop}"
    cov = _pysamx.count_coverage_numpy_file(
        SMALL_BAM, region=region, quality_threshold=0
    )
    plp = _pysamx.pileup_numpy_file(SMALL_BAM, region=region, min_base_quality=0)
    assert cov.shape == (4, stop)
    assert plp.shape == (6, stop)
    np.testing.assert_array_equal(cov, plp[:4])

    # Keep numpy array alive after GC; underlying Rust buffer must stay valid
    snapshot = cov.copy()
    assert cov.base is not None
    gc.collect()
    np.testing.assert_array_equal(cov, snapshot)

    # Empty interval
    empty_cov = _pysamx.count_coverage_numpy_file(
        SMALL_BAM, contig=contig, start=5, stop=5
    )
    assert empty_cov.shape == (4, 0)
    assert empty_cov.dtype == np.uint32

    empty_plp = _pysamx.pileup_numpy_file(SMALL_BAM, contig=contig, start=5, stop=5)
    assert empty_plp.shape == (6, 0)
    assert empty_plp.dtype == np.uint32

    # Missing contig/region raises ValueError
    with pytest.raises(ValueError):
        _pysamx.count_coverage_numpy_file(SMALL_BAM)
    with pytest.raises(ValueError):
        _pysamx.pileup_numpy_file(SMALL_BAM)


# ---------------------------------------------------------------------------
# 3. Pushed-down Rust Filtered Fetch
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("fixture", ALL_FIXTURES, ids=lambda p: p.name)
def test_fetch_filtered_matches_python(fixture: Path):
    all_reads = _read_expected(fixture)
    min_mapq = 20
    exclude_flags = 0x704
    require_flags = 0x10

    for excl, req in ((0x704, 0), (0, require_flags), (exclude_flags, require_flags)):
        expected = [
            (r.query_name, r.flag, r.reference_start, r.mapping_quality)
            for r in all_reads
            if r.mapping_quality >= min_mapq
            and (r.flag & excl) == 0
            and (r.flag & req) == req
        ]
        got = _pysamx.fetch_filtered_file(
            fixture,
            min_mapq=min_mapq,
            exclude_flags=excl,
            require_flags=req,
            threads=2,
        )
        actual = [
            (r.query_name, r.flag, r.reference_start, r.mapping_quality) for r in got
        ]
        assert actual == expected


def test_fetch_filtered_region_and_expr():
    contig, length = _first_contig(SORTED_BAM)
    stop = min(length, 5000)
    expected = [
        (r.query_name, r.flag, r.reference_start)
        for r in _read_expected(SORTED_BAM, contig=contig, start=0, stop=stop)
        if r.mapping_quality >= 10 and (r.flag & 0x4) == 0
    ]
    got = _pysamx.fetch_filtered_file(
        SORTED_BAM,
        contig=contig,
        start=0,
        stop=stop,
        min_mapq=10,
        expr="!(flag & 4)",
    )
    assert [(r.query_name, r.flag, r.reference_start) for r in got] == expected


# ---------------------------------------------------------------------------
# 4. Sorted Multi-Region / BED Fetch (Overlap Deduplication)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "fixture", [SMALL_BAM, MPILEUP3_BAM, SORTED_BAM, EMBED2_CRAM], ids=lambda p: p.name
)
def test_fetch_regions_deduplicates_overlaps(fixture: Path, tmp_path: Path):
    contig, length = _first_contig(fixture)
    mid = max(1, min(length, 1000) // 2)
    hi = max(mid + 1, min(length, 1000))

    # Deliberately overlapping intervals (both tuples and region strings)
    tuples = [(contig, 0, mid + 200), (contig, max(0, mid - 200), hi)]
    reg_strs = [f"{contig}:1-{mid + 200}", f"{contig}:{max(1, mid - 200) + 1}-{hi}"]

    expected_union = _read_expected(fixture, contig=contig, start=0, stop=hi)
    expected_keys = [
        (r.query_name, r.flag, r.reference_id, r.reference_start, r.cigarstring)
        for r in expected_union
    ]

    got_tuples = _pysamx.fetch_regions_file(fixture, tuples, threads=2)
    got_strs = _pysamx.fetch_regions_file(fixture, reg_strs, threads=2)

    keys_tuples = [
        (r.query_name, r.flag, r.reference_id, r.reference_start, r.cigarstring)
        for r in got_tuples
    ]
    keys_strs = [
        (r.query_name, r.flag, r.reference_id, r.reference_start, r.cigarstring)
        for r in got_strs
    ]
    assert keys_tuples == expected_keys
    assert keys_strs == expected_keys

    # BED file (with comments, track header, blank line, overlapping rows, zero-length row)
    bed = tmp_path / "regions.bed"
    bed.write_text(
        f"# header comment\n"
        f"track name=test\n"
        f"\n"
        f"{contig}\t0\t{mid + 200}\n"
        f"{contig}\t{max(0, mid - 200)}\t{hi}\n"
        f"{contig}\t10\t10\n"
    )
    got_bed = _pysamx.fetch_regions_file(fixture, bed)
    keys_bed = [
        (r.query_name, r.flag, r.reference_id, r.reference_start, r.cigarstring)
        for r in got_bed
    ]
    assert keys_bed == expected_keys

    # Combined with pushed-down filter
    got_bed_filt = _pysamx.fetch_regions_file(
        fixture, str(bed), min_mapq=20, exclude_flags=0x4
    )
    expected_filt = [
        (r.query_name, r.flag, r.reference_id, r.reference_start, r.cigarstring)
        for r in expected_union
        if r.mapping_quality >= 20 and (r.flag & 0x4) == 0
    ]
    assert [
        (r.query_name, r.flag, r.reference_id, r.reference_start, r.cigarstring)
        for r in got_bed_filt
    ] == expected_filt


# ---------------------------------------------------------------------------
# 5. Concurrent Multi-Thread Safety
# ---------------------------------------------------------------------------


def test_concurrent_fastpaths_thread_safe():
    contig, length = _first_contig(SORTED_BAM)
    stop = min(length, 2000)

    def worker(i: int):
        df = pl.DataFrame(
            _pysamx.fetch_arrow_file(
                SORTED_BAM, contig=contig, start=0, stop=stop, batch_size=4
            )
        )
        cov = _pysamx.count_coverage_numpy_file(
            SORTED_BAM, contig=contig, start=0, stop=stop
        )
        plp = _pysamx.pileup_numpy_file(SORTED_BAM, contig=contig, start=0, stop=stop)
        filt = _pysamx.fetch_filtered_file(
            SORTED_BAM, contig=contig, start=0, stop=stop, min_mapq=20
        )
        regs = _pysamx.fetch_regions_file(
            SORTED_BAM,
            [(contig, 0, stop // 2 + 100), (contig, max(0, stop // 2 - 100), stop)],
        )
        return (df.height, int(cov.sum()), int(plp.sum()), len(filt), len(regs))

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        results = list(ex.map(worker, range(12)))

    assert len(set(results)) == 1


@pytest.mark.parametrize("fixture", ALL_FIXTURES, ids=lambda p: p.name)
def test_fastpaths_against_native_pysam(fixture: Path):
    """Compare to an independent implementation whenever the oracle is installed."""
    oracle = pytest.importorskip("pysam")
    if oracle.AlignmentFile is pysamx.AlignmentFile:
        pytest.skip("pysam is currently shimmed; independent oracle unavailable")
    contig, length = _first_contig(fixture)
    stop = min(length, 2000)
    with oracle.AlignmentFile(str(fixture), "r", threads=1) as af:
        expected = af.count_coverage(contig, 0, stop, quality_threshold=15)
    got = pysamx.count_coverage_numpy_file(fixture, contig=contig, start=0, stop=stop)
    np.testing.assert_array_equal(got, np.asarray(expected, dtype=np.uint32))
    with oracle.AlignmentFile(str(fixture), "r", threads=1) as af:
        expected_reads = [
            r for r in af if r.mapping_quality >= 20 and not r.flag & 0x704
        ]
    got_reads = pysamx.fetch_filtered_file(fixture, min_mapq=20, exclude_flags=0x704)
    key = lambda r: (
        r.reference_id,
        r.reference_start,
        r.flag,
        r.query_name,
        r.cigarstring,
    )
    assert [key(r) for r in got_reads] == [key(r) for r in expected_reads]
    regions = [(contig, 0, stop), (contig, stop // 2, stop)]
    with oracle.AlignmentFile(str(fixture), "r", threads=1) as af:
        seen = {}
        for c, start, end in regions:
            for r in af.fetch(c, start, end):
                seen.setdefault(
                    (r.reference_id, r.reference_start, r.flag, r.query_name), r
                )
    expected_union = sorted(
        seen.values(), key=lambda r: (r.reference_id, r.reference_start)
    )
    assert [key(r) for r in pysamx.fetch_regions_file(fixture, regions, threads=1)] == [
        key(r) for r in expected_union
    ]
