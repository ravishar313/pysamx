"""Unit and integration tests for Phase 1C pileup bindings."""

from __future__ import annotations

from pathlib import Path

import pytest

import pysamx

MPILEUP_DATA = Path(__file__).resolve().parent / "data" / "small" / "mpileup"
SMALL_BAM = str(MPILEUP_DATA / "small.bam")
MPILEUP1_BAM = str(MPILEUP_DATA / "mpileup.1.bam")
OVERLAP_BAM = str(MPILEUP_DATA / "overlap.bam")
MP_N_SAM = str(MPILEUP_DATA / "mp_N.sam")
REF_FA = str(MPILEUP_DATA / "mpileup.ref.fa")


def _pileup(*args, **kwargs):
    return pysamx._pysamx.pileup_file(*args, **kwargs)


def test_indexed_region_truncate() -> None:
    cols_trunc = list(_pileup(SMALL_BAM, contig="17", start=10, stop=25, truncate=True))
    assert [c.pos for c in cols_trunc] == list(range(10, 25))
    assert all(c.reference_pos == c.pos for c in cols_trunc)
    assert all(c.reference_id == 0 and c.tid == 0 for c in cols_trunc)
    assert all(c.reference_name == "17" for c in cols_trunc)

    cols_full = list(_pileup(SMALL_BAM, contig="17", start=10, stop=25, truncate=False))
    assert cols_full[0].pos < 10
    assert cols_full[-1].pos >= 25


def test_region_string_and_synonyms() -> None:
    by_region = [(c.pos, c.n) for c in _pileup(SMALL_BAM, region="17:11-20", truncate=True)]
    by_syn = [
        (c.pos, c.n)
        for c in _pileup(SMALL_BAM, reference="17", start=10, end=20, truncate=True)
    ]
    assert by_region == by_syn
    assert len(by_region) == 10


def test_whole_file_sam_and_bam() -> None:
    cols_bam = list(_pileup(SMALL_BAM, stepper="all", min_base_quality=0))
    assert len(cols_bam) > 1000
    assert cols_bam[0].pos == 0

    cols_sam = list(_pileup(MP_N_SAM, stepper="all", min_base_quality=0))
    assert len(cols_sam) > 0
    assert any(r.is_refskip and r.query_position is None for c in cols_sam for r in c.pileups)


def test_pileup_read_fields_and_deletions() -> None:
    cols = list(
        _pileup(
            SMALL_BAM,
            contig="17",
            start=602,
            stop=604,
            truncate=True,
            stepper="samtools",
            fastafile=REF_FA,
            min_base_quality=0,
        )
    )
    assert len(cols) == 2
    c_before, c_del = cols
    assert any(r.indel < 0 for r in c_before.pileups)
    del_seqs = c_before.get_query_sequences(mark_matches=True, mark_ends=True, add_indels=True)
    assert any("-" in s for s in del_seqs)

    del_reads = [r for r in c_del.pileups if r.is_del]
    assert del_reads
    for dr in del_reads:
        assert dr.query_position is None
        assert dr.query_position_or_next >= 0
        assert dr.is_refskip == 0 and type(dr.is_refskip) is int
        assert dr.is_del == 1 and type(dr.is_del) is int
    assert "" in c_del.get_query_sequences(False, False, False)
    assert "*" in c_del.get_query_sequences(False, False, True)


def test_set_min_base_quality_in_place() -> None:
    cols = list(
        _pileup(
            SMALL_BAM,
            contig="17",
            start=27,
            stop=28,
            truncate=True,
            stepper="all",
            min_base_quality=0,
        )
    )
    assert len(cols) == 1
    c = cols[0]
    raw_n = c.n
    assert raw_n == c.nsegments == 9
    assert c.get_num_aligned() == 9

    c.set_min_base_quality(40)
    assert c.n == raw_n
    assert c.get_num_aligned() == 2
    assert len(c.pileups) == 2
    assert len(c.get_query_sequences()) == 2
    assert len(c.get_query_qualities()) == 2
    assert len(c.get_mapping_qualities()) == 2
    assert len(c.get_query_names()) == 2
    assert len(c.get_query_positions()) == 2
    assert all(q >= 40 for q in c.get_query_qualities())

    # Restoring lower threshold exposes all entries again.
    c.set_min_base_quality(0)
    assert c.get_num_aligned() == raw_n

    # Empty filtered column matches pysam 0.24.1 quirk (`""` for get_query_sequences).
    c.set_min_base_quality(250)
    assert c.get_num_aligned() == 0
    assert c.get_query_sequences() == ""
    assert c.get_query_qualities() == []


def test_overlap_detection() -> None:
    c_on = [c for c in _pileup(OVERLAP_BAM, stepper="all", ignore_overlaps=True, min_base_quality=0) if c.pos == 128814160]
    c_off = [c for c in _pileup(OVERLAP_BAM, stepper="all", ignore_overlaps=False, min_base_quality=0) if c.pos == 128814160]
    assert len(c_on) == 1 and len(c_off) == 1
    assert c_on[0].get_query_qualities() == [0, 200]
    assert c_off[0].get_query_qualities() == [255, 255]


def test_baq_and_redo_baq() -> None:
    c_baq = list(
        _pileup(
            SMALL_BAM,
            contig="17",
            start=0,
            stop=1,
            truncate=True,
            stepper="samtools",
            fastafile=REF_FA,
            compute_baq=True,
            min_base_quality=0,
        )
    )
    c_nobaq = list(
        _pileup(
            SMALL_BAM,
            contig="17",
            start=0,
            stop=1,
            truncate=True,
            stepper="samtools",
            fastafile=REF_FA,
            compute_baq=False,
            min_base_quality=0,
        )
    )
    c_redo = list(
        _pileup(
            SMALL_BAM,
            contig="17",
            start=0,
            stop=1,
            truncate=True,
            stepper="samtools",
            fastafile=REF_FA,
            compute_baq=True,
            redo_baq=True,
            min_base_quality=0,
        )
    )
    assert c_baq[0].get_query_qualities() == [0, 0, 0, 0, 0]
    assert c_nobaq[0].get_query_qualities() == [41, 40, 41, 38, 42]
    assert c_redo[0].get_query_qualities() == [0, 0, 0, 0, 0]


def test_stepper_filters_and_errors() -> None:
    with pytest.raises(ValueError, match="unknown stepper"):
        _pileup(SMALL_BAM, stepper="bogus")

    with pytest.raises(ValueError, match="without index"):
        _pileup(MP_N_SAM, contig="1", start=0, stop=5)

    with pytest.raises(ValueError, match="invalid contig"):
        _pileup(SMALL_BAM, contig="does_not_exist", start=0, stop=5)

    with pytest.raises(ValueError, match="stop"):
        _pileup(SMALL_BAM, contig="17", start=20, stop=10)

    n_all = sum(c.n for c in _pileup(SMALL_BAM, contig="17", start=0, stop=100, truncate=True, stepper="all"))
    n_ff = sum(
        c.n
        for c in _pileup(
            SMALL_BAM, contig="17", start=0, stop=100, truncate=True, stepper="all", flag_filter=0x714
        )
    )
    assert 0 < n_ff < n_all

    n_req = sum(
        c.n
        for c in _pileup(
            SMALL_BAM, contig="17", start=0, stop=100, truncate=True, stepper="samtools", flag_require=0x10
        )
    )
    assert n_req == 0

    cols_mq = list(
        _pileup(
            SMALL_BAM,
            contig="17",
            start=0,
            stop=20,
            truncate=True,
            stepper="samtools",
            min_mapping_quality=50,
            min_base_quality=0,
        )
    )
    assert all(q >= 50 for c in cols_mq for q in c.get_mapping_qualities())


def test_column_persists_after_iterator_finishes() -> None:
    it = _pileup(SMALL_BAM, contig="17", start=0, stop=5, truncate=True)
    cols = list(it)
    assert len(cols) == 5
    # Must remain valid after iterator exhaustion (unlike pysam).
    assert cols[0].pos == 0
    assert len(cols[0].pileups) == cols[0].n
    assert cols[0].pileups[0].alignment is not None


def test_mpileup1_query_sequences_indels_and_ends() -> None:
    cols = list(
        _pileup(
            MPILEUP1_BAM,
            contig="17",
            start=0,
            stop=200,
            truncate=True,
            stepper="samtools",
            fastafile=REF_FA,
            min_base_quality=13,
        )
    )
    assert len(cols) == 200
    assert any("^" in s for c in cols for s in c.get_query_sequences(True, True, True))
    assert any("." in s or "," in s for c in cols for s in c.get_query_sequences(True, False, False))
