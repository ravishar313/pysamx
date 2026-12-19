"""Regression tests for every bug uncovered by the Claude Fable 5.2 audit."""

from __future__ import annotations

import array
import gc
import io
import os
import subprocess
import sys
import threading
import weakref
from collections import Counter
from pathlib import Path

import pytest

import pysamx


def _base_header() -> pysamx.AlignmentHeader:
    return pysamx.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": 10000}],
        }
    )


def test_c1_unclosed_alignment_writer_flushes_on_drop(tmp_path: Path) -> None:
    """Dropping a write-mode AlignmentFile without close() must finish BGZF and keep all records."""
    hdr = _base_header()
    out_path = tmp_path / "unclosed.bam"
    out = pysamx.AlignmentFile(out_path, "wb", header=hdr)
    for i in range(1000):
        seg = pysamx.AlignedSegment(hdr)
        seg.query_name = f"r{i}"
        seg.flag = 0
        seg.reference_id = 0
        seg.reference_start = i * 5
        seg.mapping_quality = 60
        seg.cigartuples = [(0, 10)]
        seg.query_sequence = "ACGTACGTAC"
        seg.query_qualities = array.array("B", [30] * 10)
        out.write(seg)
    del out
    gc.collect()

    assert out_path.stat().st_size > 500
    with pysamx.AlignmentFile(out_path, "rb") as inp:
        recs = list(inp)
    assert len(recs) == 1000
    assert recs[0].query_name == "r0"
    assert recs[-1].query_name == "r999"


def test_c2_vcf_text_roundtrip_preserves_iupac_percent_utf8_and_trailing_missing(
    tmp_path: Path,
) -> None:
    """VCF read/write must not rewrite IUPAC REF, percent-encode %, mangle UTF-8, or drop trailing dots."""
    src_vcf = tmp_path / "in.vcf"
    out_vcf = tmp_path / "out.vcf"
    vcf_body = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=10000>\n"
        '##INFO=<ID=NOTE,Number=1,Type=String,Description="Note">\n'
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t10\t.\tR\tA\t.\tPASS\tNOTE=50%;CSQ=y|Mün\tGT:DP:FT\t0/0:61:.\n"
        "chr1\t20\t.\tM\tC\t.\tPASS\tNOTE=a%3Db\tGT:DP:FT\t0|1/2:25:PASS\n"
    )
    src_vcf.write_text(vcf_body, encoding="utf-8")

    with pysamx.VariantFile(src_vcf, "r") as vf:
        recs = list(vf)
        hdr = vf.header.copy()

    assert recs[0].ref == "R"
    assert recs[1].ref == "M"
    assert recs[0].info["NOTE"] == "50%"
    assert recs[1].info["NOTE"] == "a%3Db"
    assert recs[1].samples["S1"].phased is False  # 0|1/2 is mixed, not phased

    with pysamx.VariantFile(out_vcf, "w", header=hdr) as w:
        for r in recs:
            w.write(r)

    written_lines = [
        line for line in out_vcf.read_text(encoding="utf-8").splitlines() if not line.startswith("#")
    ]
    assert len(written_lines) == 2
    assert written_lines[0].split("\t")[3] == "R"
    assert written_lines[1].split("\t")[3] == "M"
    assert "NOTE=50%" in written_lines[0]
    assert "%25" not in written_lines[0]
    assert "Mün" in written_lines[0]
    assert "%C3%BC" not in written_lines[0]
    assert "NOTE=a%3Db" in written_lines[1]
    assert written_lines[0].endswith("\t0/0:61:.")
    assert str(recs[0]).rstrip("\n") == written_lines[0]
    assert str(recs[1]).rstrip("\n") == written_lines[1]


def test_h1_no_single_thread_mutex_hang_on_python_callbacks(tmp_path: Path) -> None:
    """Running Python iterables/callbacks referencing the same record/proxy must never deadlock."""
    vcf_path = tmp_path / "h1.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t10\t.\tA\tG\t.\tPASS\tDP=5\tGT:AD\t0/1:2,3\n",
        encoding="utf-8",
    )
    with pysamx.VariantFile(vcf_path, "r") as vf:
        rec = next(vf)
        rec.samples["S1"]["AD"] = (rec.info["DP"] + i for i in range(2))
        assert rec.samples["S1"]["AD"] == (5, 6)

    # GTFProxy custom __str__ reading back from proxy
    row = next(
        pysamx.tabix_iterator(
            ['chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "G1";\n'],
            pysamx.asGTF(),
        )
    )

    class _ReentrantStr:
        def __str__(self) -> str:
            return f"v_{row.contig}"

    row.setAttribute("note", _ReentrantStr())
    assert "v_chr1" in str(row)


def test_h2_no_gil_mutex_deadlock_with_file_like_and_poller_thread(tmp_path: Path) -> None:
    """Reading/writing via Python file-like wrapper while another thread polls .closed must not hang."""
    hdr = _base_header()
    bam_path = tmp_path / "h2.bam"
    with pysamx.AlignmentFile(bam_path, "wb", header=hdr) as w:
        for i in range(500):
            s = pysamx.AlignedSegment(hdr)
            s.query_name = f"r{i}"
            s.reference_id = 0
            s.reference_start = i * 4
            s.cigartuples = [(0, 10)]
            s.query_sequence = "ACGTACGTAC"
            s.query_qualities = array.array("B", [30] * 10)
            w.write(s)

    class _SlowFile:
        def __init__(self, inner: io.BytesIO) -> None:
            self._inner = inner

        def read(self, n: int = -1) -> bytes:
            return self._inner.read(n)

        def write(self, b: bytes) -> int:
            return self._inner.write(b)

        def flush(self) -> None:
            self._inner.flush()

        def seek(self, off: int, whence: int = 0) -> int:
            return self._inner.seek(off, whence)

        def tell(self) -> int:
            return self._inner.tell()

    stop = threading.Event()
    raw = bam_path.read_bytes()
    with pysamx.AlignmentFile(_SlowFile(io.BytesIO(raw)), "rb", threads=1) as af:
        t = threading.Thread(
            target=lambda: [af.closed for _ in iter(lambda: stop.is_set(), True)],
            daemon=True,
        )
        t.start()
        try:
            assert sum(1 for _ in af) == 500
        finally:
            stop.set()
            t.join(timeout=5.0)
            assert not t.is_alive()

    # VariantFile file-like + poller thread
    vcf_bytes = (
        b"##fileformat=VCFv4.2\n"
        b"##contig=<ID=chr1,length=10000>\n"
        b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + b"".join(f"chr1\t{i + 1}\t.\tA\tG\t.\tPASS\t.\n".encode() for i in range(200))
    )
    stop2 = threading.Event()
    with pysamx.VariantFile(_SlowFile(io.BytesIO(vcf_bytes)), "r") as vf:
        t2 = threading.Thread(
            target=lambda: [vf.closed for _ in iter(lambda: stop2.is_set(), True)],
            daemon=True,
        )
        t2.start()
        try:
            assert sum(1 for _ in vf) == 200
        finally:
            stop2.set()
            t2.join(timeout=5.0)
            assert not t2.is_alive()


def test_h3_h6_m3_m9_variant_file_fetch_stdio_end_and_sample_checks(tmp_path: Path) -> None:
    """Verify VariantFile.fetch reset/errors/colon-contigs, '-' stdio, auto INFO/END, and sample checks."""
    vcf_path = tmp_path / "fetch.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        "##contig=<ID=HLA-A*01:01,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\n"
        "chr1\t200\t.\tC\tT\t.\tPASS\t.\n"
        "chr1\t300\t.\tG\tA\t.\tPASS\t.\n"
        "HLA-A*01:01\t50\t.\tT\tC\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    gz_path = pysamx.tabix_index(str(vcf_path), preset="vcf", force=True)

    with pysamx.VariantFile(gz_path, "r") as vf:
        _ = next(vf)
        # Argument-less fetch must rewind to data start and yield all 4 records
        assert len(list(vf.fetch())) == 4
        assert len(list(vf.fetch())) == 4
        # Unknown contig raises ValueError
        with pytest.raises(ValueError):
            list(vf.fetch("chrMissing"))
        # Negative start raises ValueError
        with pytest.raises(ValueError):
            list(vf.fetch("chr1", -5, 100))
        # Open-ended region chr1:200 returns positions 200 and 300
        assert [r.pos for r in vf.fetch(region="chr1:200")] == [200, 300]
        # Colon-containing contig matches exact header contig
        assert [r.pos for r in vf.fetch(region="HLA-A*01:01")] == [50]

    # H6: '-' writes to stdout and does NOT create a literal file named '-'
    sub_dir = tmp_path / "stdio_cwd"
    sub_dir.mkdir()
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import pysamx\n"
                "h = pysamx.VariantHeader()\n"
                "h.contigs.add('chr1', 1000)\n"
                "with pysamx.VariantFile('-', 'w', header=h) as out:\n"
                "    out.write(out.new_record(contig='chr1', start=9, stop=10, alleles=('A', 'G')))\n"
            ),
        ],
        cwd=sub_dir,
        capture_output=True,
        text=True,
        check=True,
    )
    assert not (sub_dir / "-").exists()
    assert "chr1\t10\t.\tA\tG" in proc.stdout

    # M3: new_record(stop=...) auto-adds INFO/END so BCF write succeeds
    bcf_path = tmp_path / "end_auto.bcf"
    vh = pysamx.VariantHeader()
    vh.contigs.add("chr1", 1000)
    vh.add_line('##ALT=<ID=DEL,Description="Deletion">')
    with pysamx.VariantFile(bcf_path, "wb", header=vh) as out:
        rec = out.new_record(contig="chr1", start=99, stop=250, alleles=("A", "<DEL>"))
        out.write(rec)
    with pysamx.VariantFile(bcf_path, "r") as inp:
        r0 = next(inp)
        assert (r0.start, r0.stop) == (99, 250)

    # M9: sample-count mismatch on write raises ValueError
    vh_two = pysamx.VariantHeader()
    vh_two.contigs.add("chr1", 1000)
    vh_two.add_samples("S1", "S2")
    vh_one = pysamx.VariantHeader()
    vh_one.contigs.add("chr1", 1000)
    vh_one.add_samples("S1")
    with pysamx.VariantFile(tmp_path / "mismatch.vcf", "w", header=vh_two) as out:
        bad_rec = vh_one.new_record(contig="chr1", start=10, stop=11, alleles=("A", "T"))
        with pytest.raises(ValueError):
            out.write(bad_rec)


def test_h5_arrow_high_quality_is_valid_utf8(tmp_path: Path) -> None:
    """BAM quality bytes >= 95 must produce valid UTF-8 in Arrow qual column."""
    pa = pytest.importorskip("pyarrow")
    hdr = _base_header()
    bam_path = tmp_path / "hiq.bam"
    with pysamx.AlignmentFile(bam_path, "wb", header=hdr) as w:
        s = pysamx.AlignedSegment(hdr)
        s.query_name = "hiq"
        s.reference_id = 0
        s.reference_start = 10
        s.cigartuples = [(0, 4)]
        s.query_sequence = "ACGT"
        s.query_qualities = array.array("B", [200, 150, 95, 30])
        w.write(s)

    with pysamx.AlignmentFile(bam_path, "rb") as af:
        tbl = pa.table(af.fetch_arrow(columns=["qname", "qual"]))
    qual_val = tbl.column("qual")[0].as_py()
    assert isinstance(qual_val, str)
    assert len(qual_val) == 4
    qual_val.encode("utf-8")


def test_m1_m2_m6_m12_segment_gtf_gc_and_subclassing(tmp_path: Path) -> None:
    """Verify CIGAR-less segment, set_query_sequence, GTF bounds/quoting, GC cycles, and subclassing."""
    # M1: CIGAR-less unmapped read returns full length/seq
    s = pysamx.AlignedSegment()
    s.flag = 4
    s.query_sequence = "ACGTACGTAC"
    s.query_qualities = array.array("B", [30] * 10)
    assert s.query_length == 10
    assert s.query_alignment_length == 10
    assert s.query_alignment_sequence == "ACGTACGTAC"
    assert s.get_overlap(0, 100) is None
    assert s.get_reference_positions(full_length=True) == []

    # M2: setting same-length query_sequence clears qualities
    s.query_sequence = "TTTTTTTTTT"
    assert s.query_qualities is None

    # M12: GTFProxy bounds & quoted semicolon
    short = pysamx.GTFProxy("chr1\tsrc")
    with pytest.raises((IndexError, ValueError)):
        short.start = 5

    quoted = next(
        pysamx.tabix_iterator(
            ['chr1\tsrc\texon\t10\t20\t.\t+\t.\tnote "a;b"; gene_id "G1";\n'],
            pysamx.asGTF(),
        )
    )
    assert quoted.to_dict() == {"note": "a;b", "gene_id": "G1"}

    # M6: GTFProxy <-> attr dict cycle is collected by Python GC
    class _Witness:
        pass

    w = _Witness()
    ref = weakref.ref(w)
    d = quoted.asDict()
    d["self_ref"] = quoted
    d["witness"] = w
    del d, quoted, w
    gc.collect()
    assert ref() is None

    # find_introns returns collections.Counter
    sam_path = tmp_path / "splice.sam"
    sam_path.write_text(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"
        "r1\t0\tchr1\t10\t60\t5M10N5M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
        encoding="utf-8",
    )
    with pysamx.AlignmentFile(sam_path, "r") as sf:
        introns = sf.find_introns(sf)
    assert isinstance(introns, Counter)
    assert introns[(14, 24)] == 1

    # Core classes are subclassable
    class SubAF(pysamx.AlignmentFile):
        pass

    class SubSeg(pysamx.AlignedSegment):
        pass

    class SubVF(pysamx.VariantFile):
        pass

    class SubFA(pysamx.FastaFile):
        pass

    class SubTbx(pysamx.TabixFile):
        pass

    assert issubclass(SubAF, pysamx.AlignmentFile)
    assert issubclass(SubSeg, pysamx.AlignedSegment)
    assert issubclass(SubVF, pysamx.VariantFile)
    assert issubclass(SubFA, pysamx.FastaFile)
    assert issubclass(SubTbx, pysamx.TabixFile)
    sub_seg = SubSeg()
    assert isinstance(sub_seg, pysamx.AlignedSegment)
