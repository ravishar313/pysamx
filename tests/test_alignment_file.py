"""Unit and integration tests for `pysamx._pysamx.AlignmentFile` (Phase 1B)."""

from __future__ import annotations

import array
import io
from collections import Counter
from pathlib import Path

import pytest
from pysamx._pysamx import AlignedSegment, AlignmentFile, AlignmentHeader

DATA_DIR = Path(__file__).resolve().parent / "data" / "small"
SORTED_BAM = DATA_DIR / "view" / "sorted.bam"
MIX_SAM = DATA_DIR / "view" / "mix.sam"
SORTED_SAM_GZ = DATA_DIR / "view" / "sorted.sam.gz"
BIG_CIGAR_BAM = DATA_DIR / "view" / "big_cigar.bam"
CRAM_EMBED = DATA_DIR / "cramr" / "embed2.cram"
CRAM_EXT = DATA_DIR / "cramr" / "ext.cram"
CRAM_REF = DATA_DIR / "cramr" / "ref.fa"
MPILEUP_BAM = DATA_DIR / "mpileup" / "mpileup.3.bam"
MPILEUP_CRAM = DATA_DIR / "mpileup" / "mpileup.3.cram"
MPILEUP_SAM_GZ = DATA_DIR / "mpileup" / "mpileup.3.sam.gz"
MPILEUP_REF = DATA_DIR / "mpileup" / "mpileup.ref.fa"


def test_bam_properties_and_references() -> None:
    with AlignmentFile(SORTED_BAM, "rb", threads=1) as af:
        assert bool(af.is_open) is True
        assert af.is_open() is True
        assert af.is_open == True  # noqa: E712
        assert af.closed is False
        assert af.is_bam is True
        assert af.is_cram is False
        assert af.is_sam is False
        assert af.is_read is True
        assert af.is_write is False
        assert af.filename == str(SORTED_BAM).encode("utf-8")
        assert af.mode == b"rb"
        assert af.category == "ALIGNMENTS"
        assert af.format == "BAM"
        assert af.compression == "BGZF"
        assert "BAM" in af.description
        assert isinstance(af.header, AlignmentHeader)
        assert af.references == ("ref1", "ref2")
        assert af.lengths == (1000, 500)
        assert af.nreferences == 2
        assert af.get_tid("ref1") == 0
        assert af.get_tid("ref2") == 1
        assert af.get_tid("nope") == -1
        assert af.get_reference_name(0) == "ref1"
        assert af.get_reference_name(1) == "ref2"
        assert af.get_reference_length("ref1") == 1000
        assert af.is_valid_reference_name("ref1") is True
        assert af.is_valid_reference_name("nope") is False
        assert af.has_index() is True
        assert af.check_index() is True
        assert af.mapped == 9
        assert af.unmapped == 2
        assert af.nocoordinate == 2

        with pytest.raises(KeyError):
            af.get_reference_length("nope")
        with pytest.raises(ValueError):
            af.get_reference_name(999)

    assert bool(af.is_open) is False
    assert af.is_open() is False
    assert af.is_open == False  # noqa: E712
    assert af.closed is True


def test_get_index_statistics() -> None:
    with AlignmentFile(SORTED_BAM, "rb") as af:
        stats = af.get_index_statistics()
        assert len(stats) == 2
        assert stats[0].contig == "ref1"
        assert stats[0].mapped == 5
        assert stats[0].unmapped == 0
        assert stats[0].total == 5
        assert stats[0] == ("ref1", 5, 0, 5)
        assert stats[1].contig == "ref2"
        assert stats[1].mapped == 4
        assert stats[1].unmapped == 0
        assert stats[1].total == 4


def test_auto_detect_sam_bam_cram_and_sam_gz() -> None:
    with AlignmentFile(SORTED_BAM, "r") as af:
        assert af.is_bam is True
        bam_reads = list(af)
    with AlignmentFile(MIX_SAM, "r") as af:
        assert af.is_sam is True
        assert af.format == "SAM"
        assert af.compression == "NONE"
        sam_reads = list(af)
    with AlignmentFile(SORTED_SAM_GZ, "r") as af:
        assert af.is_sam is True
        assert af.compression == "BGZF"
        samgz_reads = list(af)
    with AlignmentFile(CRAM_EMBED, "r") as af:
        assert af.is_cram is True
        assert af.format == "CRAM"
        assert af.compression == "CUSTOM"
        cram_reads = list(af)

    assert len(bam_reads) == 11
    assert all(isinstance(r, AlignedSegment) for r in bam_reads)
    assert len(sam_reads) == len(bam_reads)
    assert len(samgz_reads) == len(bam_reads)
    assert len(cram_reads) > 0


def test_cross_read_bam_cram_sam_gz() -> None:
    with AlignmentFile(MPILEUP_BAM, "rb") as bam:
        bam_count = sum(1 for _ in bam)
    with AlignmentFile(MPILEUP_CRAM, "rc", reference_filename=str(MPILEUP_REF)) as cram:
        cram_count = sum(1 for _ in cram)
    with AlignmentFile(MPILEUP_SAM_GZ, "r") as samgz:
        samgz_count = sum(1 for _ in samgz)
    assert bam_count > 0
    assert cram_count == bam_count
    assert samgz_count == bam_count


def test_indexed_fetch_region_unmapped_and_multiple_iterators() -> None:
    with AlignmentFile(SORTED_BAM, "rb") as af:
        r1 = list(af.fetch("ref1"))
        r2 = list(af.fetch(contig="ref2"))
        unmapped = list(af.fetch("*"))
        all_eof = list(af.fetch(until_eof=True))
        assert len(r1) == 5
        assert len(r2) == 4
        assert len(unmapped) == 2
        assert len(all_eof) == 11

        # 0-based half-open [start, stop) vs 1-based inclusive region string
        span_0 = list(af.fetch("ref1", 0, 500))
        span_1 = list(af.fetch(region="ref1:1-500"))
        assert len(span_0) == len(span_1)

        # tid and reference/end aliases
        assert len(list(af.fetch(tid=0))) == 5
        assert len(list(af.fetch(reference="ref1", start=0, end=500))) == len(span_0)

        # Nested loops with multiple_iterators=True must not clobber each other
        outer_count = 0
        inner_total = 0
        for _ in af.fetch("ref1", multiple_iterators=True):
            outer_count += 1
            for _ in af.fetch("ref2", multiple_iterators=True):
                inner_total += 1
        assert outer_count == 5
        assert inner_total == 20

        # Empty range & unknown contig
        assert list(af.fetch("ref1", 10, 10)) == []
        with pytest.raises(ValueError):
            af.fetch("DOES_NOT_EXIST")

    # Indexed CRAM fetch
    with AlignmentFile(CRAM_EMBED, "rc") as cf:
        assert cf.has_index() is True
        c_all = list(cf.fetch(until_eof=True))
        c_chr1 = list(cf.fetch(cf.references[0]))
        assert len(c_all) > 0
        assert len(c_chr1) > 0


def test_head_count_and_count_coverage() -> None:
    with AlignmentFile(SORTED_BAM, "rb") as af:
        first_three = list(af.head(3))
        assert len(first_three) == 3

        assert af.count(until_eof=True, read_callback="all") == 7
        af.reset()
        assert af.count(until_eof=True, read_callback="nofilter") == 11
        af.reset()
        assert af.count(until_eof=True, read_callback=lambda _r: True) == 11
        af.reset()
        assert af.count(until_eof=True, read_callback=lambda _r: False) == 0

        assert af.count("ref1", read_callback="all") == 5
        assert af.count("ref1", read_callback="nofilter") == 5

    with AlignmentFile(MPILEUP_BAM, "rb") as af:
        ref = af.references[0]
        cov = af.count_coverage(ref, 0, 50, quality_threshold=0)
        assert len(cov) == 4
        assert all(isinstance(arr, array.array) and arr.typecode == "L" for arr in cov)
        assert all(len(arr) == 50 for arr in cov)
        assert sum(sum(arr) for arr in cov) > 0

        cov_q = af.count_coverage(ref, 0, 50, quality_threshold=40)
        assert sum(sum(arr) for arr in cov_q) <= sum(sum(arr) for arr in cov)


def test_find_introns(tmp_path: Path) -> None:
    path = tmp_path / "spliced.sam"
    path.write_text(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"
        "a\t0\tchr1\t11\t60\t5M10N5M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
        "b\t0\tchr1\t11\t60\t5M10N5M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
        "c\t0\tchr1\t51\t60\t3M7N7M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
    )
    with AlignmentFile(path, "r") as af:
        introns = af.find_introns(af.fetch(until_eof=True))
    assert isinstance(introns, dict)
    assert introns == Counter({(15, 25): 2, (53, 60): 1})


def test_tell_seek_and_reset_bam_and_sam() -> None:
    with AlignmentFile(SORTED_BAM, "rb") as af:
        start_pos = af.tell()
        first = next(af)
        after_first = af.tell()
        assert after_first > start_pos
        second = next(af)
        af.seek(after_first)
        second_again = next(af)
        assert af.tell() > after_first
        af.reset()
        assert af.tell() == start_pos
        first_again = next(af)
        assert (second_again.query_name, second_again.reference_start) == (
            second.query_name,
            second.reference_start,
        )
        assert (first_again.query_name, first_again.reference_start) == (
            first.query_name,
            first.reference_start,
        )

    with AlignmentFile(MIX_SAM, "r") as sf:
        start_pos = sf.tell()
        first_sam = next(sf)
        after_first = sf.tell()
        second_sam = next(sf)
        sf.seek(after_first)
        recovered = next(sf)
        assert (recovered.query_name, recovered.reference_start) == (
            second_sam.query_name,
            second_sam.reference_start,
        )
        assert sf.tell() > start_pos
        sf.reset()
        assert sf.tell() == start_pos
        recovered_first = next(sf)
        assert (recovered_first.query_name, recovered_first.reference_start) == (
            first_sam.query_name,
            first_sam.reference_start,
        )
        assert len(list(sf)) == 10


def _record_content(read, canonical_cigar=False):
    cigar = read.cigartuples
    if canonical_cigar and cigar:
        # CRAM losslessly coalesces adjacent operations of the same type.
        merged = []
        for op, length in cigar:
            if merged and merged[-1][0] == op:
                merged[-1] = (op, merged[-1][1] + length)
            else:
                merged.append((op, length))
        cigar = merged
    return (
        read.query_name,
        read.flag,
        read.reference_id,
        read.reference_start,
        read.mapping_quality,
        cigar,
        read.next_reference_id,
        read.next_reference_start,
        read.template_length,
        read.query_sequence,
        list(read.query_qualities) if read.query_qualities is not None else None,
        sorted(read.get_tags()),
    )


def test_bam_sam_cram_write_roundtrip(tmp_path: Path) -> None:
    with AlignmentFile(SORTED_BAM, "rb") as src:
        header = src.header
        reads = list(src)

    # Compressed BAM, uncompressed BAM (wbu), explicit level (wb1)
    for mode, name in [("wb", "out.bam"), ("wbu", "out_u.bam"), ("wb1", "out_1.bam")]:
        out_path = tmp_path / name
        with AlignmentFile(out_path, mode, header=header) as out:
            for r in reads:
                written = out.write(r)
                assert written > 0
        with AlignmentFile(out_path, "rb") as check:
            assert check.references == ("ref1", "ref2")
            assert [_record_content(r) for r in check] == [
                _record_content(r) for r in reads
            ]

    # SAM write using template (and bytes path)
    sam_out = tmp_path / "out.sam"
    with AlignmentFile(SORTED_BAM, "rb") as tpl:
        with AlignmentFile(bytes(sam_out), "wh", template=tpl) as out:
            for r in reads:
                assert out.write(r) > 0
    with AlignmentFile(sam_out, "r") as check:
        assert [_record_content(r) for r in check] == [
            _record_content(r) for r in reads
        ]

    # BAM write using reference_names + reference_lengths
    ref_out = tmp_path / "refs.bam"
    with AlignmentFile(
        ref_out, "wb", reference_names=("ref1", "ref2"), reference_lengths=(1000, 500)
    ) as out:
        for r in reads:
            assert out.write(r) > 0
    with AlignmentFile(ref_out, "rb") as check:
        assert check.references == ("ref1", "ref2")
        assert check.lengths == (1000, 500)
        assert [_record_content(r) for r in check] == [
            _record_content(r) for r in reads
        ]

    # CRAM write + read roundtrip with reference FASTA
    with AlignmentFile(CRAM_EXT, "rc", reference_filename=str(CRAM_REF)) as src:
        cram_header = src.header
        cram_reads = list(src)
    cram_out = tmp_path / "out.cram"
    with AlignmentFile(
        cram_out,
        "wc",
        header=cram_header,
        reference_filename=str(CRAM_REF),
    ) as out:
        for r in cram_reads:
            assert out.write(r) > 0
    with AlignmentFile(cram_out, "rc", reference_filename=str(CRAM_REF)) as check:
        assert [_record_content(r, canonical_cigar=True) for r in check] == [
            _record_content(r, canonical_cigar=True) for r in cram_reads
        ]


def test_bytesio_bam_and_sam_roundtrip() -> None:
    with AlignmentFile(SORTED_BAM, "rb") as src:
        header = src.header
        reads = list(src)

    # In-memory BAM roundtrip
    bio = io.BytesIO()
    with AlignmentFile(bio, "wb", header=header) as out:
        for r in reads:
            out.write(r)
        out.flush()
    assert len(bio.getvalue()) > 0
    bio.seek(0)
    with AlignmentFile(bio, "rb") as reader:
        assert reader.filename is None
        assert reader.is_bam is True
        assert reader.references == ("ref1", "ref2")
        roundtrip_reads = list(reader)
        assert [_record_content(r) for r in roundtrip_reads] == [
            _record_content(r) for r in reads
        ]
        reader.reset()
        assert len(list(reader.head(4))) == 4
        assert reader.count(until_eof=True, read_callback="nofilter") == len(reads)

    # In-memory SAM roundtrip
    sio = io.BytesIO()
    with AlignmentFile(sio, "w", header=header) as out:
        for r in reads:
            out.write(r)
    sio.seek(0)
    with AlignmentFile(sio, "r") as reader:
        assert reader.is_sam is True
        assert [_record_content(r) for r in reader] == [
            _record_content(r) for r in reads
        ]


def test_closed_handle_and_require_index_errors(tmp_path: Path) -> None:
    af = AlignmentFile(SORTED_BAM, "rb")
    it = af.fetch(until_eof=True)
    af.close()
    # Double close is idempotent
    af.close()

    with pytest.raises(ValueError, match="closed"):
        next(af)
    with pytest.raises(ValueError, match="closed"):
        next(it)
    with pytest.raises(ValueError, match="closed"):
        af.fetch(until_eof=True)
    with pytest.raises(ValueError, match="closed"):
        af.tell()
    with pytest.raises(ValueError, match="closed"):
        af.seek(0)
    with pytest.raises(ValueError, match="closed"):
        af.reset()
    with pytest.raises(ValueError, match="closed"):
        af.flush()

    # Copy BAM without index and verify require_index=True fails cleanly
    unindexed = tmp_path / "unindexed.bam"
    unindexed.write_bytes(SORTED_BAM.read_bytes())
    with pytest.raises(FileNotFoundError):
        AlignmentFile(unindexed, "rb", require_index=True)
    with AlignmentFile(unindexed, "rb") as uf:
        assert uf.has_index() is False
        with pytest.raises(ValueError):
            uf.check_index()
        with pytest.raises(ValueError):
            uf.fetch("ref1")


def test_big_cigar_bam_reads_cleanly() -> None:
    if not BIG_CIGAR_BAM.exists():
        pytest.skip("big_cigar.bam fixture absent")
    with AlignmentFile(BIG_CIGAR_BAM, "rb") as af:
        reads = list(af)
    assert len(reads) > 0


def test_format_options_kwarg_accepted() -> None:
    # Matches deepTools bamHandler.openBam(format_options=[b"required_fields=0x1FF"]),
    # float fetch coordinates, and infer_query_length(always=...).
    with AlignmentFile(
        SORTED_BAM, "rb", format_options=[b"required_fields=0x1FF"]
    ) as af:
        reads = list(af.fetch(af.references[0], 0.0, 1000.0))
        assert len(reads) > 0
        assert reads[0].infer_query_length(always=False) == reads[0].infer_query_length()
        assert reads[0].infer_query_length(always=True) == reads[0].infer_read_length()
        with pytest.raises(ValueError):
            af.fetch(af.references[0], float("nan"), 100)  # type: ignore[arg-type]
        with pytest.raises(OverflowError):
            af.fetch(af.references[0], float("inf"), 100)  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            af.fetch(af.references[0], "bad", 100)  # type: ignore[arg-type]
    with AlignmentFile(SORTED_BAM, "rb", format_options=None) as af:
        assert len(list(af)) > 0
    with pytest.raises(TypeError):
        AlignmentFile(SORTED_BAM, "rb", format_options=[123])  # type: ignore[list-item]
