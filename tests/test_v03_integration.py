"""Integrated v0.2/v0.3 surface tests: AlignmentFile fast-path methods, top-level exports,
submodule shims, and pathlib.Path zero-leak check."""

from __future__ import annotations

import array
import gc
import io
import os
import pickle
import shutil
import sys
import tracemalloc
from pathlib import Path

import numpy as np
import polars as pl
import pytest

import pysamx

DATA_DIR = Path(__file__).resolve().parent / "data" / "small"
SMALL_BAM = DATA_DIR / "mpileup" / "small.bam"


def test_top_level_exports_and_shim_submodules() -> None:
    for sym in (
        "AlignmentFile",
        "AlignedSegment",
        "AlignmentHeader",
        "PileupColumn",
        "PileupRead",
        "FastaFile",
        "FastxFile",
        "BGZFile",
        "TabixFile",
        "Tabixfile",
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
        "VariantHeader",
        "VariantRecord",
    ):
        assert hasattr(pysamx, sym), f"missing top-level export: {sym}"

    pysamx.install_as_pysam()
    try:
        import pysam
        import pysam.libcalignedsegment
        import pysam.libcalignmentfile
        import pysam.libcbcf
        import pysam.libctabix
        import pysam.utils

        assert pysam.AlignmentFile is pysamx.AlignmentFile
        assert pysam.libcalignmentfile.AlignmentFile is pysamx.AlignmentFile
        assert pysam.libcalignedsegment.AlignedSegment is pysamx.AlignedSegment
        assert pysam.libctabix.TabixFile is pysamx.TabixFile
        assert pysam.libcbcf.VariantFile is pysamx.VariantFile
        assert pysam.utils.SamtoolsError is pysamx.SamtoolsError
    finally:
        pysamx.uninstall_as_pysam()


def test_alignment_file_fastpath_methods(tmp_path: Path) -> None:
    with pysamx.AlignmentFile(SMALL_BAM, "rb") as bam:
        # 1. fetch(..., min_mapq, exclude_flags, require_flags, expr) returns AlignmentIterator
        it = bam.fetch("17", 0, 200, min_mapq=30, exclude_flags=0x900)
        assert isinstance(it, pysamx.AlignmentIterator)
        filtered = list(it)
        expected = [
            r
            for r in bam.fetch("17", 0, 200)
            if r.mapping_quality >= 30 and (r.flag & 0x900) == 0
        ]
        assert [r.query_name for r in filtered] == [r.query_name for r in expected]

        # Expression filter on AlignmentFile.fetch
        expr_reads = list(bam.fetch("17", 0, 200, expr="mapq >= 30 && rlen >= 50"))
        assert all(r.mapping_quality >= 30 and (r.reference_length or 0) >= 50 for r in expr_reads)

        # 2. fetch_arrow() -> zero-copy Polars DataFrame
        stream = bam.fetch_arrow("17", 0, 200, columns=["qname", "pos", "mapq", "flag"])
        assert isinstance(stream, pysamx.ArrowBatchStream)
        df = pl.DataFrame(stream)
        assert df.columns == ["qname", "pos", "mapq", "flag"]
        assert df.height == len(list(bam.fetch("17", 0, 200)))

        # 3. count_coverage(..., as_numpy=True) matches standard 4-tuple
        a, c, g, t = bam.count_coverage("17", 0, 200, quality_threshold=15)
        mat = bam.count_coverage("17", 0, 200, quality_threshold=15, as_numpy=True)
        assert mat.shape == (4, 200)
        assert mat.dtype == np.uint32
        assert np.array_equal(mat[0], np.asarray(a, dtype=np.uint32))
        assert np.array_equal(mat[1], np.asarray(c, dtype=np.uint32))
        assert np.array_equal(mat[2], np.asarray(g, dtype=np.uint32))
        assert np.array_equal(mat[3], np.asarray(t, dtype=np.uint32))

        # Also works via region= without positional contig
        mat_reg = bam.count_coverage(region="17:1-200", quality_threshold=15, as_numpy=True)
        assert np.array_equal(mat_reg, mat)

        # 4. pileup_numpy()
        plp = bam.pileup_numpy("17", 0, 200, min_base_quality=15)
        assert plp.shape == (6, 200)
        assert plp.dtype == np.uint32
        assert np.array_equal(plp[:4], mat)

        # 5. fetch_regions() with overlapping tuples & BED file deduplicates reads
        bed = tmp_path / "wins.bed"
        bed.write_text("17\t0\t100\n17\t50\t200\n", encoding="utf-8")
        reg_reads = bam.fetch_regions(bed)
        tup_reads = bam.fetch_regions([("17", 0, 100), ("17", 50, 200)])
        single = list(bam.fetch("17", 0, 200))
        assert [r.query_name for r in reg_reads] == [r.query_name for r in single]
        assert [r.query_name for r in tup_reads] == [r.query_name for r in single]

    # Filtered fetch also works on BytesIO streams
    raw = SMALL_BAM.read_bytes()
    with pysamx.AlignmentFile(io.BytesIO(raw), "rb") as mem:
        mem_filtered = list(mem.fetch(until_eof=True, min_mapq=30))
        assert all(r.mapping_quality >= 30 for r in mem_filtered)
        assert len(mem_filtered) > 0


def test_pathlib_open_close_no_tracemalloc_growth() -> None:
    """Verify AlignmentFile(pathlib.Path(...)) has zero steady-state Python memory growth."""
    gc.collect()
    for _ in range(50):
        with pysamx.AlignmentFile(SMALL_BAM, "rb", threads=1):
            pass

    gc.collect()
    tracemalloc.start()
    try:
        snap1 = tracemalloc.take_snapshot()
        for _ in range(500):
            with pysamx.AlignmentFile(SMALL_BAM, "rb", threads=1):
                pass
        gc.collect()
        snap2 = tracemalloc.take_snapshot()
        for _ in range(500):
            with pysamx.AlignmentFile(SMALL_BAM, "rb", threads=1):
                pass
        gc.collect()
        snap3 = tracemalloc.take_snapshot()
    finally:
        tracemalloc.stop()

    delta_steady = sum(s.size_diff for s in snap3.compare_to(snap2, "lineno"))
    # Allow tiny noise (< 4 KiB) from Python GC internals; previously grew linearly per call.
    assert delta_steady < 4096, f"steady-state tracemalloc grew by {delta_steady} B"


def test_upstream_compat_helpers(tmp_path: Path) -> None:
    """Cover fd/file-object opening, legacy aliases, compat helpers, FastqProxy pickle,
    GTF/GFF3 to_dict, and VariantHeader convenience helpers."""
    # 1. Binary Python file object (all OSes) + Unix OS fd & text-mode file object
    with open(SMALL_BAM, "rb") as bin_fh:
        with pysamx.AlignmentFile(bin_fh, "rb") as by_bin:
            bin_reads = list(by_bin.fetch(until_eof=True))
    assert len(bin_reads) > 0

    if sys.platform != "win32":
        fd = os.open(SMALL_BAM, os.O_RDONLY)
        try:
            with pysamx.AlignmentFile(fd, "rb") as by_fd:
                fd_reads = list(by_fd.fetch(until_eof=True))
        finally:
            os.close(fd)
        assert len(fd_reads) == len(bin_reads)

        with open(SMALL_BAM, "r") as text_fh:
            with pysamx.AlignmentFile(text_fh, "rb") as by_fh:
                fh_reads = list(by_fh.fetch(until_eof=True))
        assert len(fh_reads) == len(bin_reads)

    # 2. filename= kwarg, legacy properties/aliases, AlignmentHeader mapping methods,
    #    AlignedSegment tags/opt/setTag/get_aligned_pairs(with_cigar=True)
    with pysamx.AlignmentFile(filename=SMALL_BAM, mode="rb") as bam:
        assert not bam.is_remote
        assert "@SQ" in bam.text
        assert bam.gettid("17") == 0
        assert bam.getrname(0) == "17"
        hdr = bam.header
        assert hdr.as_dict() == hdr.to_dict()
        assert "SQ" in list(hdr.keys())
        assert hdr.get("SQ") == hdr["SQ"]
        assert dict(hdr.items())["SQ"] == hdr["SQ"]
        assert len(list(hdr.values())) == len(hdr)

        first = next(bam.fetch("17", 0, 200))
        first.setTag("XY", 42)
        assert first.opt("XY") == 42
        tags_list = first.tags
        assert ("XY", 42) in tags_list
        first.tags = [("XZ", "hi")]
        assert first.opt("XZ") == "hi"
        pairs_with_cigar = first.get_aligned_pairs(with_cigar=True)
        assert len(pairs_with_cigar) > 0
        assert all(len(p) == 3 for p in pairs_with_cigar)

    # 3. Top-level compat utilities
    assert pysamx.config.HTSLIB == "samx-core"
    qarr = pysamx.qualitystring_to_array("IIHH")
    assert qarr == array.array("B", [40, 40, 39, 39])
    assert pysamx.qualities_to_qualitystring(qarr) == "IIHH"
    assert pysamx.array_to_qualitystring(qarr) == "IIHH"
    assert pysamx.reverse_complement("ACGTN") == "NACGT"

    # 4. FastxRecord construction & pickle roundtrip + FastqProxy direct-init guard + FastqFile alias
    assert pysamx.FastqFile is pysamx.FastxFile
    with pytest.raises(ValueError):
        pysamx.FastqProxy()
    entry = pysamx.FastxRecord("read1", "ACGT", "comment", "IIII")
    restored = pickle.loads(pickle.dumps(entry))
    assert (restored.name, restored.sequence, restored.comment, restored.quality) == (
        "read1",
        "ACGT",
        "comment",
        "IIII",
    )

    # 5. tabix_iterator + GTF/GFF3 to_dict()
    gtf_lines = [
        "#comment\n",
        'chr1\tsrc\texon\t10\t50\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
    ]
    rows = list(pysamx.tabix_iterator(gtf_lines, pysamx.asGTF()))
    assert len(rows) == 1
    assert rows[0].to_dict() == {"gene_id": "G1", "transcript_id": "T1"}

    gff_lines = ["chr1\tsrc\tgene\t10\t50\t.\t+\t.\tID=G1;Name=foo\n"]
    gff_rows = list(pysamx.tabix_iterator(gff_lines, pysamx.asGFF3()))
    assert len(gff_rows) == 1
    assert gff_rows[0].to_dict() == {"ID": "G1", "Name": "foo"}

    # 6. VariantHeader.add_samples, VariantHeaderContigs.add(name), VariantFile.version/is_remote
    vh = pysamx.VariantHeader()
    vh.contigs.add("chrUn")
    assert "chrUn" in vh.contigs
    vh.add_samples("S1", "S2")
    assert list(vh.samples) == ["S1", "S2"]
    vcf_path = tmp_path / "mini.vcf"
    with pysamx.VariantFile(vcf_path, "w", header=vh) as vf:
        assert not vf.is_remote
        assert vh.version.startswith("VCFv")
        assert isinstance(vf.version, tuple) and len(vf.version) == 2
        assert vh.version == f"VCFv{vf.version[0]}.{vf.version[1]}"


def test_cross_platform_unicode_spaces_and_crlf(tmp_path: Path) -> None:
    """Verify spaces, non-ASCII Unicode paths, and CRLF text inputs work on Windows/macOS/Linux."""
    uni_dir = tmp_path / "dir with spaces ü 出力"
    uni_dir.mkdir(parents=True)
    bam_copy = uni_dir / "sample ü.bam"
    bai_copy = uni_dir / "sample ü.bam.bai"
    shutil.copyfile(SMALL_BAM, bam_copy)
    shutil.copyfile(Path(str(SMALL_BAM) + ".bai"), bai_copy)

    with pysamx.AlignmentFile(bam_copy, "rb") as bam:
        assert bam.has_index()
        assert not bam.is_remote
        reads = list(bam.fetch("17", 10, 80))
        assert len(reads) > 0
        df = pl.DataFrame(bam.fetch_arrow("17", 10, 80, columns=["qname", "pos", "mapq"]))
        assert df.height == len(reads)
        cov = bam.count_coverage("17", 10, 80, as_numpy=True)
        assert cov.shape == (4, 70)

    # CRLF FASTA, BED+Tabix, and VCF under Unicode directory
    fa_path = uni_dir / "ref.fa"
    fa_path.write_bytes(b">chr1\r\nACGTACGTAC\r\nGTTAGCTA\r\n")
    with pysamx.FastaFile(fa_path) as fa:
        assert fa.fetch("chr1", 0, 18) == "ACGTACGTACGTTAGCTA"

    bed_path = uni_dir / "regs.bed"
    bed_path.write_bytes(b"chr1\t10\t20\tfeat1\r\nchr1\t30\t40\tfeat2\r\n")
    gz_bed = pysamx.tabix_index(str(bed_path), preset="bed", force=True)
    with pysamx.TabixFile(gz_bed) as tbx:
        rows = list(tbx.fetch("chr1", 0, 50, parser=pysamx.asBed()))
        assert [(r.contig, r.start, r.end, r.name) for r in rows] == [
            ("chr1", 10, 20, "feat1"),
            ("chr1", 30, 40, "feat2"),
        ]

    vcf_path = uni_dir / "crlf.vcf"
    vcf_path.write_bytes(
        b"##fileformat=VCFv4.2\r\n"
        b"##contig=<ID=chr1,length=1000>\r\n"
        b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\r\n"
        b"chr1\t100\t.\tA\tG\t50\tPASS\t.\r\n"
    )
    with pysamx.VariantFile(vcf_path, "r") as vf:
        recs = list(vf)
        assert len(recs) == 1
        assert (recs[0].chrom, recs[0].pos, recs[0].ref, recs[0].alts) == ("chr1", 100, "A", ("G",))
