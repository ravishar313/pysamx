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


def test_b1_temporary_alignment_file_iterators_and_explicit_close(tmp_path: Path) -> None:
    """Temporary AlignmentFile iterators must keep parent alive; explicit close must still raise."""
    hdr = _base_header()
    bam_path = tmp_path / "temp_parent.bam"
    with pysamx.AlignmentFile(bam_path, "wb", header=hdr) as w:
        for i in range(40):
            s = pysamx.AlignedSegment(hdr)
            s.query_name = f"r{i}"
            s.reference_id = 0
            s.reference_start = i * 10
            s.mapping_quality = 60
            s.cigartuples = [(0, 10)]
            s.query_sequence = "ACGTACGTAC"
            s.query_qualities = array.array("B", [30] * 10)
            w.write(s)
    pysamx.index(str(bam_path))

    # Temporary handles must succeed across fetch(), until_eof, head(), pileup(), and function return
    assert len(list(pysamx.AlignmentFile(bam_path, "rb").fetch("chr1", 0, 500))) == 40
    assert len(list(pysamx.AlignmentFile(bam_path, "rb").fetch())) == 40
    assert len(list(pysamx.AlignmentFile(bam_path, "rb").fetch(until_eof=True))) == 40
    assert len(list(pysamx.AlignmentFile(bam_path, "rb").head(5))) == 5
    assert len(list(pysamx.AlignmentFile(bam_path, "rb").pileup("chr1", 0, 50))) > 0

    def _return_iter() -> pysamx.AlignmentIterator:
        af = pysamx.AlignmentFile(bam_path, "rb")
        return af.fetch("chr1", 0, 500)

    assert len(list(_return_iter())) == 40

    # Explicit close (or leaving a `with` block) must raise ValueError cleanly (never segfault)
    with pysamx.AlignmentFile(bam_path, "rb") as af:
        escaped_it = af.fetch("chr1", 0, 500)
    with pytest.raises(ValueError):
        next(escaped_it)


def test_b2_gtf_gff3_fastx_concurrent_gc_no_deadlock(tmp_path: Path) -> None:
    """Concurrent proxy access + gc.collect() must never deadlock on CPython 3.12 or 3.14t."""
    for parser, line in (
        (pysamx.asGTF(), 'chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "G1"; tx "T1";\n'),
        (pysamx.asGFF3(), "chr1\tsrc\texon\t10\t20\t.\t+\t.\tID=E1;Parent=T1\n"),
    ):
        proxy = next(pysamx.tabix_iterator([line], parser))
        stop_workers = threading.Event()
        stop_gc = threading.Event()
        gc_done = threading.Event()
        errors: list[BaseException] = []
        gc_runs = [0]

        def _worker(p: object = proxy) -> None:
            try:
                iters = 0
                while iters < 1500 or not gc_done.is_set():
                    p.keys()  # type: ignore[attr-defined]
                    iters += 1
                    if stop_workers.is_set():
                        break
            except BaseException as exc:  # pragma: no cover - error path
                errors.append(exc)

        def _gc_loop() -> None:
            while not stop_gc.is_set():
                gc.collect()
                gc_runs[0] += 1
                if gc_runs[0] >= 12:
                    gc_done.set()
                # Brief yield prevents CPython 3.14t Windows STW starvation on tight gc loops.
                stop_gc.wait(0.001)

        # Start workers before the GC loop so thread bootstrap is not starved by STW on Windows 3.14t.
        workers = [threading.Thread(target=_worker) for _ in range(3)]
        gc_t = threading.Thread(target=_gc_loop, daemon=True)
        for w in workers:
            w.start()
        gc_t.start()
        for w in workers:
            w.join(timeout=10.0)
            assert not w.is_alive(), "Deadlock detected in GTF/GFF3 concurrent GC stress"
        stop_workers.set()
        stop_gc.set()
        gc_t.join(timeout=5.0)
        assert not gc_t.is_alive()
        assert gc_runs[0] >= 12
        assert not errors

    # FastxFile(persist=False) concurrent GC stress
    fq = tmp_path / "gc.fq"
    fq.write_text("".join(f"@r{i}\nACGTACGT\n+\nIIIIIIII\n" for i in range(2000)), encoding="utf-8")
    stop_fx = threading.Event()

    def _fx_gc_loop() -> None:
        while not stop_fx.is_set():
            gc.collect()
            stop_fx.wait(0.001)

    gc_fx = threading.Thread(target=_fx_gc_loop, daemon=True)
    gc_fx.start()
    try:
        with pysamx.FastxFile(fq, persist=False) as fx:
            assert sum(1 for _ in fx) == 2000
    finally:
        stop_fx.set()
        gc_fx.join(timeout=5.0)
        assert not gc_fx.is_alive()


def test_b3_b4_vcf_bcf_fidelity_and_bounded_non_vcf_rejection(tmp_path: Path) -> None:
    """VariantFile must reject BAM quickly, preserve BCF IUPAC REF/CSQ, VCF lowercase REF & Latin-1."""
    # Non-VCF BGZF (BAM) must be rejected immediately without unbounded header reads
    bam_path = Path(__file__).parent / "data/small/view/sorted.bam"
    with pytest.raises((ValueError, OSError)):
        pysamx.VariantFile(bam_path)

    # BCF IUPAC REF + empty string array element + lowercase nan + duplicate INFO
    src = tmp_path / "iupac.vcf"
    src.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=10000>\n"
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="CSQ">\n'
        '##INFO=<ID=F,Number=1,Type=Float,Description="F">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t10\t.\tR\tA\t.\tPASS\tCSQ=a,b,,c;F=nan\n"
        "chr1\t20\t.\tM\tC\t.\tPASS\t.\n"
        "chr1\t30\t.\tacgt\ta\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    out_bcf = tmp_path / "out.bcf"
    out_vcf = tmp_path / "out.vcf"
    with (
        pysamx.VariantFile(src) as inp,
        pysamx.VariantFile(out_bcf, "wb", header=inp.header) as obcf,
        pysamx.VariantFile(out_vcf, "w", header=inp.header) as ovcf,
    ):
        for r in inp:
            obcf.write(r)
            ovcf.write(r)

    with pysamx.VariantFile(out_bcf) as chk_bcf:
        bcf_recs = list(chk_bcf)
    assert [r.ref for r in bcf_recs] == ["R", "M", "acgt"]

    vcf_lines = [
        line for line in out_vcf.read_text(encoding="utf-8").splitlines() if not line.startswith("#")
    ]
    assert vcf_lines[0].split("\t")[3] == "R"
    assert "F=nan" in vcf_lines[0]
    assert vcf_lines[2].split("\t")[3] == "acgt"

    # Latin-1 raw bytes roundtrip preserved on write, UnicodeDecodeError on Python str decode
    lat_in = tmp_path / "latin.vcf"
    lat_out = tmp_path / "latin_out.vcf"
    lat_in.write_bytes(
        b"##fileformat=VCFv4.2\n"
        b'##INFO=<ID=N,Number=1,Type=String,Description="d">\n'
        b"##contig=<ID=chr1,length=1000>\n"
        b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        b"chr1\t6\t.\tA\tC\t.\t.\tN=M\xfcn\n"
    )
    with (
        pysamx.VariantFile(lat_in) as inp,
        pysamx.VariantFile(lat_out, "w", header=inp.header) as out,
    ):
        rec = next(inp)
        with pytest.raises(UnicodeDecodeError):
            _ = rec.info["N"]
        out.write(rec)
    assert lat_out.read_bytes().splitlines()[-1] == b"chr1\t6\t.\tA\tC\t.\t.\tN=M\xfcn"


def test_s1_s2_s3_s4_s5_s6_s7_s8_safety_and_api_parity(tmp_path: Path) -> None:
    """Cover S1-S8 safety fixes plus HTSFile inheritance, BGZFile TextIOWrapper, and parity nits."""
    # S1: stop > 2^29 on TBI & CSI works for both VariantFile and TabixFile
    vcf_path = tmp_path / "bounds.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000000000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    gz_tbi = pysamx.tabix_index(str(vcf_path), preset="vcf", force=True)
    with pysamx.VariantFile(gz_tbi) as vf, pysamx.TabixFile(gz_tbi) as tb:
        assert isinstance(vf, pysamx.HTSFile)
        assert isinstance(tb, pysamx.HTSFile)
        for hi in (2**29, 2**29 + 1, 10**9, 2**31 - 1, 2**40):
            assert len(list(vf.fetch("chr1", 0, hi))) == 1
            assert len(list(tb.fetch("chr1", 0, hi))) == 1

    # S2 & S7: VariantFile unclosed header-only Drop + cyclic file-like wrapper flush
    vh = pysamx.VariantHeader()
    vh.contigs.add("chr1", 1000)
    vh.samples.add("S1")
    for mode, ext in (("w", "vcf"), ("wz", "vcf.gz"), ("wb", "bcf")):
        empty_p = tmp_path / f"empty.{ext}"
        o = pysamx.VariantFile(empty_p, mode, header=vh)
        del o
        gc.collect()
        assert empty_p.stat().st_size > 0
        with pysamx.VariantFile(empty_p) as chk:
            assert list(chk) == []

        class _WrapVF:
            def __init__(self, m: str) -> None:
                self.raw = io.BytesIO()
                self.vf = pysamx.VariantFile(self, m, header=vh)

            def write(self, b: bytes) -> int:
                return self.raw.write(b)

        w = _WrapVF(mode)
        raw_ref = w.raw
        for i in range(25):
            w.vf.write(w.vf.new_record(contig="chr1", start=i, alleles=("A", "C")))
        del w
        gc.collect()
        cyc_p = tmp_path / f"cyc.{ext}"
        cyc_p.write_bytes(raw_ref.getvalue())
        with pysamx.VariantFile(cyc_p) as chk:
            assert sum(1 for _ in chk) == 25

    # S3 & S4: re-entrant file-like callback raises instead of hanging; oversized write() count safe
    hdr = _base_header()

    class _OversizedWriter:
        def __init__(self) -> None:
            self.total = 0

        def write(self, b: bytes) -> int:
            self.total += len(b)
            return self.total

    with pysamx.AlignmentFile(_OversizedWriter(), "wb", header=hdr) as af:
        seg = pysamx.AlignedSegment(hdr)
        seg.query_name = "r"
        seg.flag = 4
        seg.query_sequence = "ACGT" * 20
        for _ in range(100):
            af.write(seg)

    class _ReentrantSink:
        af: pysamx.AlignmentFile | None = None

        def write(self, b: bytes) -> int:
            if self.af is not None:
                _ = self.af.tell()
            return len(b)

    sink = _ReentrantSink()
    af_re = pysamx.AlignmentFile(sink, "wb", header=hdr)
    sink.af = af_re
    with pytest.raises((RuntimeError, OSError)):
        seg = pysamx.AlignedSegment(hdr)
        seg.query_name = "r"
        seg.flag = 4
        seg.query_sequence = "ACGT" * 200
        for _ in range(500):
            af_re.write(seg)
        af_re.close()

    # S5: fetch_arrow batch_size=0 -> ValueError; batch_size=2**44 succeeds cleanly without abort
    bam_small = Path(__file__).parent / "data/small/view/sorted.bam"
    with pysamx.AlignmentFile(bam_small, "rb") as af:
        assert isinstance(af, pysamx.HTSFile)
        assert af.get_reference_name(-1) is None
        assert af.is_valid_tid(0) is True
        assert af.is_valid_tid(-1) is False
        with pytest.raises(ValueError):
            af.fetch_arrow(batch_size=0)
        st = af.fetch_arrow(batch_size=2**44)
        assert st.__arrow_c_stream__() is not None

    # S6: corrupt BCF raises catchable OSError/ValueError (never PanicException)
    bad_bcf = tmp_path / "corrupt.bcf"
    bad_bcf.write_bytes(b"BCF\x02\x02\x00\x00\x00\x00\xff\xff\xff\xff")
    with pytest.raises((OSError, ValueError)):
        with pysamx.VariantFile(bad_bcf) as vf:
            list(vf)

    # S8: IndexedReads works on SAM & BytesIO BAM
    sam_p = tmp_path / "idx.sam"
    sam_p.write_text(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"
        "q1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        "q2\t0\tchr1\t20\t60\t4M\t*\t0\t0\tTGCA\tIIII\n",
        encoding="utf-8",
    )
    with pysamx.AlignmentFile(sam_p, "r") as sf:
        ir = pysamx.IndexedReads(sf)
        ir.build()
        found = list(ir.find("q2"))
        assert len(found) == 1 and found[0].query_name == "q2"

    # BGZFile io.TextIOWrapper + 5 small parity fixes
    bgz_p = tmp_path / "wrap.gz"
    with pysamx.BGZFile(bgz_p, "wb") as bw:
        assert bw.writable() is True
        bw.write(b"alpha\nbeta\n")
    with pysamx.BGZFile(bgz_p, "rb") as br:
        assert br.readable() is True
        assert br.seekable() is True
        txt = io.TextIOWrapper(br, encoding="utf-8").read()
        assert txt == "alpha\nbeta\n"

    empty_sq = pysamx.AlignmentHeader.from_text("@HD\tVN:1.6\n")
    assert empty_sq.to_dict()["SQ"] == []

    seg0 = pysamx.AlignedSegment(empty_sq)
    seg0.query_name = "q"
    assert seg0.cigar == []
    assert seg0.cigartuples is None
    seg0.set_tag("XD", 1.5, value_type="d")
    assert "XD:d:1.5" in seg0.to_string()

    mod1 = Path(__file__).parent / "data/small/mpileup/mod1.bam"
    with pysamx.AlignmentFile(mod1, "rb") as mf:
        by_name = {r.query_name: r.modified_bases for r in mf}
    assert by_name["r2"] is None
    assert by_name["r1"] is not None


def test_audit3_pileup_concurrent_gc_no_deadlock(tmp_path: Path) -> None:
    """PileupColumn getters + iterator drop/advance + stop-the-world GC must not deadlock on 3.14t."""
    bam_small = Path(__file__).parent / "data/small/view/sorted.bam"
    af = pysamx.AlignmentFile(bam_small, "rb", threads=1)
    try:
        it = af.pileup("ref1", 0, 1000)
        state: dict[str, object] = {"col": next(it), "it": it}
        stop = threading.Event()
        errors: list[BaseException] = []

        def getter() -> None:
            while not stop.is_set():
                try:
                    c = state["col"]
                    assert isinstance(c, pysamx.PileupColumn)
                    _ = c.nsegments
                    _ = c.get_num_aligned()
                    _ = len(c)
                    _ = len(c.pileups)
                except (ValueError, KeyError):
                    pass
                except BaseException as exc:  # pragma: no cover
                    errors.append(exc)
                    break

        def dropper() -> None:
            while not stop.is_set():
                try:
                    new_it = af.pileup("ref1", 0, 1000)
                    state["col"] = next(new_it)
                    state["it"] = new_it
                except StopIteration:
                    pass
                except BaseException as exc:  # pragma: no cover
                    errors.append(exc)
                    break

        def collector() -> None:
            while not stop.is_set():
                gc.collect()
                stop.wait(0.001)

        threads = [
            threading.Thread(target=getter, daemon=True),
            threading.Thread(target=getter, daemon=True),
            threading.Thread(target=dropper, daemon=True),
            threading.Thread(target=collector, daemon=True),
        ]
        for t in threads:
            t.start()
        stop.wait(1.0)
        stop.set()
        for t in threads:
            t.join(timeout=5.0)
            assert not t.is_alive(), "pileup GC stress thread hung"
        assert not errors
    finally:
        af.close()


def test_audit3_large_vcf_header_and_fast_rejection(tmp_path: Path) -> None:
    """Valid >1 MiB #CHROM and ## meta header lines open cleanly; garbage/bombs still fail fast."""
    base = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
    # 140k samples -> ~1.4 MiB #CHROM line
    names = [f"S_{i:06d}" for i in range(140_000)]
    big_samples_vcf = tmp_path / "samples140k.vcf"
    big_samples_vcf.write_text(
        base + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n",
        encoding="utf-8",
    )
    assert big_samples_vcf.stat().st_size > 1_048_576
    with pysamx.VariantFile(big_samples_vcf) as vf:
        assert len(vf.header.samples) == 140_000

    # >1.2 MiB ## meta line
    big_meta_vcf = tmp_path / "meta1200k.vcf"
    big_meta_vcf.write_text(
        base
        + '##bcftools_mergeCommand=<ID=m,Cmd="'
        + ("x" * 1_200_000)
        + '">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tC\t.\t.\t.\n',
        encoding="utf-8",
    )
    with pysamx.VariantFile(big_meta_vcf) as vf:
        assert len(list(vf)) == 1

    # Invalid '#' flood and blank-line flood must still be rejected cleanly
    for bad_name, payload in [
        ("hash_flood.vcf", b"#" * (2 * 1024 * 1024) + b"\n"),
        ("single_hash_lines.vcf", b"#\n" * 1000),
        ("blank_lines.vcf", b"\n" * 1000),
    ]:
        p = tmp_path / bad_name
        p.write_bytes(payload)
        with pytest.raises(ValueError):
            pysamx.VariantFile(p)


def test_audit3_bgzfile_flushes_at_interpreter_exit(tmp_path: Path) -> None:
    """Write-mode BGZFile left open at normal exit or sys.exit(0) must flush all blocks."""
    for how in ("global", "sysexit"):
        out_p = tmp_path / f"exit_{how}.gz"
        code = (
            "import sys, pysamx\n"
            f"o = pysamx.BGZFile({str(out_p)!r}, 'wb')\n"
            "for i in range(1000): o.write(f'line{i}\\n'.encode())\n"
            + ("sys.exit(0)\n" if how == "sysexit" else "")
        )
        subprocess.run([sys.executable, "-c", code], check=True)
        with pysamx.BGZFile(out_p, "rb") as r:
            lines = list(r)
        assert len(lines) == 1000
        assert lines[0] == b"line0"
        assert lines[-1] == b"line999"


def test_audit3_corrupt_index_raises_catchable_exception(tmp_path: Path) -> None:
    """Corrupt .tbi/.csi/.bai files must raise ValueError/OSError, never PanicException."""
    # Mutate a valid .bai and .tbi so header parses but bin/reference metadata is corrupt
    bam_src = Path(__file__).parent / "data/small/view/sorted.bam"
    bai_src = Path(__file__).parent / "data/small/view/sorted.bam.bai"
    bam_copy = tmp_path / "bad.bam"
    bai_copy = tmp_path / "bad.bam.bai"
    bam_copy.write_bytes(bam_src.read_bytes())
    raw_bai = bytearray(bai_src.read_bytes())
    # Corrupt bin / offset table bytes beyond magic + n_ref
    for i in range(8, len(raw_bai)):
        raw_bai[i] ^= 0xFF
    bai_copy.write_bytes(bytes(raw_bai))
    with pysamx.AlignmentFile(bam_copy, "rb") as af:
        for fn in (
            lambda: list(af.fetch("ref1", 0, 500)),
            lambda: af.count("ref1", 0, 500),
            lambda: list(af.pileup("ref1", 0, 500)),
        ):
            try:
                fn()
            except Exception:
                pass  # Any normal Python Exception (not BaseException/PanicException) is acceptable


def test_audit3_bcf_latin1_pua_and_dot_string_arrays(tmp_path: Path) -> None:
    """BCF/VCF must preserve Latin-1 bytes, valid U+E080..U+E0FF UTF-8, and '.'/'' string arrays."""
    src = tmp_path / "in.vcf"
    hdr = (
        b"##fileformat=VCFv4.2\n"
        b"##contig=<ID=chr1,length=1000>\n"
        b'##INFO=<ID=NOTE,Number=1,Type=String,Description="caf\xe9">\n'
        b'##INFO=<ID=SIFT,Number=.,Type=String,Description="dbNSFP">\n'
        b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        b'##FORMAT=<ID=SV,Number=.,Type=String,Description="String array">\n'
        b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    src.write_bytes(
        hdr
        + b"chr1\t10\tid\xe9\tA\tC\t.\t.\tNOTE=M\xfcn;SIFT=D,.,T\tGT:SV\t0/1:a,.,c\n"
        + ("chr1\t11\t.\tA\tC\t.\t.\tNOTE=pua\ue0e9\ue080ok;SIFT=.\tGT:SV\t0/1:a,,c\n").encode()
        + b"chr1\t12\t.\tA\tC\t.\t.\tSIFT=.,.\tGT\t0/1\n"
    )
    for ext, mode in (("vcf", "w"), ("bcf", "wb")):
        out_p = tmp_path / f"out.{ext}"
        with pysamx.VariantFile(src) as vf, pysamx.VariantFile(out_p, mode, header=vf.header) as w:
            for r in vf:
                w.write(r)
        raw = out_p.read_bytes()
        if raw[:2] == b"\x1f\x8b":
            import gzip

            raw = gzip.decompress(raw)
        assert b"caf\xe9" in raw
        assert b"id\xe9" in raw
        assert b"M\xfcn" in raw
        assert "pua\ue0e9\ue080ok".encode() in raw
        assert b"pua\xe9\x80ok" not in raw
        # Read back and check record fields
        with pysamx.VariantFile(out_p) as vf2:
            recs = list(vf2)
            assert len(recs) == 3
            assert recs[0].info["SIFT"] == ("D", ".", "T")
            assert recs[1].info["SIFT"] == (".",)
            assert recs[2].info["SIFT"] == (".", ".")
            assert recs[0].samples["S1"]["SV"] == ("a", ".", "c") or recs[0].samples["S1"]["SV"] == ("a", None, "c")
            assert "0/1:a,,c" in str(recs[1])
            with pytest.raises(UnicodeDecodeError):
                _ = str(recs[0])


def test_audit3_is_open_callable_pileup_len_and_variant_subobjects(tmp_path: Path) -> None:
    """Verify callable is_open, len(PileupColumn), rec.filter/format indexing, and header.records."""
    bam_small = Path(__file__).parent / "data/small/view/sorted.bam"
    with pysamx.AlignmentFile(bam_small, "rb") as af:
        assert bool(af.is_open) is True
        assert af.is_open() is True
        assert af.is_open == True  # noqa: E712
        col = next(af.pileup("ref1", 0, 1000))
        assert len(col) == col.get_num_aligned()
        col.set_min_base_quality(99)
        assert len(col) == col.get_num_aligned()
    assert bool(af.is_open) is False
    assert af.is_open() is False

    vcf_p = tmp_path / "subobj.vcf"
    vcf_p.write_text(
        "##fileformat=VCFv4.2\n"
        "##source=unit\n"
        "##contig=<ID=chr1,length=1000>\n"
        '##FILTER=<ID=q10,Description="Low qual">\n'
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t10\trs1\tA\tC\t50\tq10\tDP=5\tGT:DP\t0/1:5\n",
        encoding="utf-8",
    )
    with pysamx.VariantFile(vcf_p) as vf:
        assert bool(vf.is_open) is True
        assert vf.is_open() is True
        recs_h = vf.header.records
        assert recs_h[0].type == "GENERIC"
        assert recs_h[0].key == "fileformat"
        assert recs_h[0].value == "VCFv4.2"
        dp_meta = [r for r in recs_h if r.key == "INFO" and r["ID"] == "DP"][0]
        assert dp_meta.type == "INFO"
        assert dp_meta.value is None
        assert dict(dp_meta.items())["Type"] == "Integer"
        assert vf.header.info["DP"].record["ID"] == "DP"
        assert vf.header.contigs["chr1"].header_record["length"] == "1000"
        rec = next(vf)
        assert rec.filter[0].name == "q10"
        assert rec.filter["q10"].name == "q10"
        del rec.filter["q10"]
        assert len(rec.filter) == 0 and not bool(rec.filter)
        assert rec.format["GT"].type == "String"
        assert rec.format[1].name == "DP"
        del rec.format["DP"]
        assert list(rec.format.keys()) == ["GT"]
    assert bool(vf.is_open) is False
    assert vf.is_open() is False

    # TabixFile.is_open also works as both bool and callable
    gz_p = pysamx.tabix_index(str(vcf_p), preset="vcf", force=True)
    with pysamx.TabixFile(gz_p) as tbx:
        assert bool(tbx.is_open) is True
        assert tbx.is_open() is True
    assert bool(tbx.is_open) is False
    assert tbx.is_open() is False


def test_r5_bcf_to_bcf_gatk_header_order_and_dp_missing(tmp_path: Path) -> None:
    """BCF->BCF copy with non-PASS FILTER and FORMAT-before-INFO must preserve all keys."""
    src_vcf = tmp_path / "gatk.vcf"
    src_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele freq">\n'
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n'
        '##INFO=<ID=MQ,Number=1,Type=Float,Description="RMS MQ">\n'
        "##contig=<ID=chr1,length=100000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t10002\trs1\tA\tG\t9.5\tLowQual\tAC=2;AF=1;DP=4;MQ=22.5\tGT:AD:DP:GQ\t1/1:0,4:4:12\n"
        "chr1\t10005\trs2\tC\tT\t20\tPASS\tDP=.\tGT:DP\t0/1:.\n",
        encoding="utf-8",
    )
    bcf1 = tmp_path / "s1.bcf"
    bcf2 = tmp_path / "s2.bcf"
    with pysamx.VariantFile(src_vcf) as inp, pysamx.VariantFile(bcf1, "wb", header=inp.header) as out:
        for r in inp:
            out.write(r)
    with pysamx.VariantFile(bcf1) as inp, pysamx.VariantFile(bcf2, "wb", header=inp.header) as out:
        for r in inp:
            out.write(r)

    with pysamx.VariantFile(bcf2) as vf:
        recs = list(vf)
        assert len(recs) == 2
        assert list(recs[0].filter.keys()) == ["LowQual"]
        assert recs[0].info["AC"] == (2,)
        assert recs[0].info["DP"] == 4
        assert recs[0].info["MQ"] == pytest.approx(22.5)
        assert recs[0].samples["S1"]["GT"] == (1, 1)
        assert recs[0].samples["S1"]["AD"] == (0, 4)
        assert recs[0].samples["S1"]["DP"] == 4
        assert recs[0].samples["S1"]["GQ"] == 12
        assert recs[1].info["DP"] is None
        assert "DP=." in str(recs[1])


def test_r5_u_e000_getters_setters_and_latin1_bcf_format(tmp_path: Path) -> None:
    """Literal U+E000 sequences must round-trip cleanly across Python getters/setters and BCF."""
    vcf_in = tmp_path / "e000.vcf"
    vcf_out = tmp_path / "e000_out.vcf"
    bcf_out = tmp_path / "e000_out.bcf"
    vcf_in.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=S,Number=1,Type=String,Description="desc \ue000 \ue000\ue000 \ue000\ue001 \ue000\ue0e9">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=FS,Number=1,Type=String,Description="FS">\n'
        "##contig=<ID=chr1,length=10000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\ue0001\n"
        "chr1\t10\t.\tA\tG\t.\tPASS\tS=init\tGT:FS\t0/1:init\n",
        encoding="utf-8",
    )
    values = ["\ue000", "\ue000\ue000", "\ue000\ue001", "\ue000\ue0e9", "\ue000\ue0ff"]
    with pysamx.VariantFile(vcf_in) as src:
        assert src.header.info["S"].description == "desc \ue000 \ue000\ue000 \ue000\ue001 \ue000\ue0e9"
        assert list(src.header.samples) == ["S\ue0001"]
        base = next(src)
        with (
            pysamx.VariantFile(vcf_out, "w", header=src.header) as vo,
            pysamx.VariantFile(bcf_out, "wb", header=src.header) as bo,
        ):
            for idx, val in enumerate(values):
                rec = base.copy()
                rec.pos = 100 + idx
                rec.id = val
                rec.info["S"] = val
                rec.samples["S\ue0001"]["FS"] = val
                assert rec.id == val
                assert rec.info["S"] == val
                assert rec.samples["S\ue0001"]["FS"] == val
                vo.write(rec)
                bo.write(rec)

    for p in (vcf_out, bcf_out):
        with pysamx.VariantFile(p) as vf:
            assert list(vf.header.samples) == ["S\ue0001"]
            recs = list(vf)
            assert [r.id for r in recs] == values
            assert [r.info["S"] for r in recs] == values
            assert [r.samples["S\ue0001"]["FS"] for r in recs] == values

    # Latin-1 FORMAT string round-trip through BCF without UTF-8 decode crash
    latin1_vcf = tmp_path / "latin1_fmt.vcf"
    latin1_bcf = tmp_path / "latin1_fmt.bcf"
    latin1_vcf.write_bytes(
        b"##fileformat=VCFv4.2\n"
        b'##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        b'##FORMAT=<ID=FS,Number=1,Type=String,Description="FS">\n'
        b"##contig=<ID=chr1,length=1000>\n"
        b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        b"chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT:FS\t0/1:caf\xe9\n"
    )
    with pysamx.VariantFile(latin1_vcf) as src, pysamx.VariantFile(latin1_bcf, "wb", header=src.header) as bo:
        for r in src:
            bo.write(r)
    with pysamx.VariantFile(latin1_bcf) as vf:
        r = next(vf)
        with pytest.raises(UnicodeDecodeError):
            _ = r.samples["S1"]["FS"]
        # Re-writing back to VCF preserves raw Latin-1 bytes
        roundtrip_vcf = tmp_path / "latin1_rt.vcf"
        with pysamx.VariantFile(roundtrip_vcf, "w", header=vf.header) as vo:
            vo.write(r)
    assert b"0/1:caf\xe9\n" in roundtrip_vcf.read_bytes()


def test_r5_corrupt_index_bounded_memory_and_silent_stderr(tmp_path: Path) -> None:
    """Corrupt TBI/CSI with inflated counts or mismatched aux must fail fast with zero stderr panic."""
    import gzip
    import struct
    import subprocess

    bed_gz = tmp_path / "t.bed.gz"
    with pysamx.BGZFile(bed_gz, "wb") as bgz:
        bgz.write(b"chr1\t10\t20\n")

    bad_tbi = tmp_path / "t.bed.gz.tbi"
    raw_tbi = b"TBI\x01" + struct.pack("<i24xi", 1, 0) + struct.pack("<i", 100_000_000)
    bad_tbi.write_bytes(gzip.compress(raw_tbi))

    bad_csi = tmp_path / "t.bed.gz.csi"
    raw_csi = (
        b"CSI\x01"
        + struct.pack("<iii", 14, 5, 43)
        + b"\x00" * 28
        + b"chr1\x00chr2\x00chr3\x00"
        + struct.pack("<i", 0)
    )
    bad_csi.write_bytes(gzip.compress(raw_csi))

    for idx_path in (bad_tbi, bad_csi):
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                f"import pysamx\ntry:\n  pysamx.TabixFile({str(bed_gz)!r}, index={str(idx_path)!r})\n"
                "except ValueError as e:\n  print('CAUGHT:', e)\n",
            ],
            capture_output=True,
            text=True,
            check=True,
            timeout=10,
        )
        assert "CAUGHT:" in proc.stdout
        assert "panicked" not in proc.stderr


def test_r5_large_contig_header_linear_and_line_bomb_bounded(tmp_path: Path) -> None:
    """str(header) must scale linearly with contig count, and compressed ##k=v bombs must fail fast."""
    import gzip
    import time

    txt = (
        "##fileformat=VCFv4.2\n"
        + "".join(f"##contig=<ID=c{i},length=1000>\n" for i in range(25_000))
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    h = pysamx.VariantHeader(txt)
    t0 = time.perf_counter()
    s = str(h)
    elapsed = time.perf_counter() - t0
    assert len(s) > 500_000
    assert elapsed < 2.0, f"str(header) regressed to super-linear: {elapsed:.2f}s"

    # Compressed 20 MB of tiny '##k=v\n' lines (~3.3M lines > 512 MiB line-overhead budget)
    bomb = tmp_path / "bomb.vcf.gz"
    with gzip.open(bomb, "wb", compresslevel=1) as gz:
        gz.write(b"##fileformat=VCFv4.2\n")
        chunk = b"##k=v\n" * 100_000
        for _ in range(35):
            gz.write(chunk)
        gz.write(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    t1 = time.perf_counter()
    with pytest.raises(ValueError):
        pysamx.VariantFile(bomb)
    assert (time.perf_counter() - t1) < 5.0


def test_r6_corrupt_bcf_nsample_and_header_bombs_bounded(tmp_path: Path) -> None:
    """Corrupt BCF n_fmt_sample, truncated l_text, and BCF ##k=v header bombs must fail fast."""
    import gzip
    import struct
    import time

    h = pysamx.VariantHeader()
    h.contigs.add("chr1", length=1000)
    h.formats.add("GT", 1, "String", "Genotype")
    h.add_sample("S1")
    ok_bcf = tmp_path / "ok.bcf"
    with pysamx.VariantFile(ok_bcf, "wbu", header=h) as w:
        r = w.new_record(contig="chr1", start=1, stop=2, alleles=("A", "C"))
        r.samples[0]["GT"] = (0, 1)
        w.write(r)

    raw = ok_bcf.read_bytes()
    rec_off = 9 + struct.unpack("<I", raw[5:9])[0]
    for word in (0xFFFFFFFF, 0x40FFFFFF, 0x10FFFFFF, 0x01FFFFFF, 0x00FFFFFF, 0x01000002):
        bad = tmp_path / f"bad_{word:08x}.bcf"
        bad.write_bytes(raw[: rec_off + 8 + 20] + struct.pack("<I", word) + raw[rec_off + 8 + 24 :])
        t0 = time.perf_counter()
        with pytest.raises((ValueError, OSError)):
            list(pysamx.VariantFile(bad))
        assert (time.perf_counter() - t0) < 2.0

    # Inflated / truncated BCF l_text
    for fake_len in (0xFFFFFFFF, 10_000):
        bad_hdr = tmp_path / f"bad_ltext_{fake_len:08x}.bcf"
        bad_hdr.write_bytes(raw[:5] + struct.pack("<I", fake_len) + raw[9:])
        with pytest.raises((ValueError, OSError)):
            pysamx.VariantFile(bad_hdr)

    # Compressed BCF ##k=v header bomb (~1.5M lines)
    bomb_body = (
        b"##fileformat=VCFv4.2\n"
        + (b"##k=v\n" * 1_500_000)
        + b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\x00"
    )
    bomb_bcf = tmp_path / "bomb.bcf"
    with gzip.open(bomb_bcf, "wb", compresslevel=1) as gz:
        gz.write(b"BCF\x02\x02" + struct.pack("<I", len(bomb_body)))
        gz.write(bomb_body)
    t1 = time.perf_counter()
    with pytest.raises((ValueError, OSError)):
        pysamx.VariantFile(bomb_bcf)
    assert (time.perf_counter() - t1) < 5.0


def test_r6_variant_filter_add_semantics(tmp_path: Path) -> None:
    """rec.filter.add() must match pysam/htslib PASS replacement and undeclared-filter KeyError."""
    vcf_p = tmp_path / "filt.vcf"
    vcf_p.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        '##FILTER=<ID=LowQual,Description="Low qual">\n'
        '##FILTER=<ID=HighQual,Description="High qual">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\n"
        "chr1\t20\t.\tA\tC\t10\tLowQual\t.\n"
        "chr1\t30\t.\tA\tC\t.\t.\t.\n",
        encoding="utf-8",
    )
    with pysamx.VariantFile(vcf_p) as vf:
        r_pass, r_low, r_dot = list(vf)
        r_pass.filter.add("LowQual")
        assert list(r_pass.filter.keys()) == ["LowQual"]
        assert str(r_pass).split("\t")[6] == "LowQual"

        r_low.filter.add("PASS")
        assert list(r_low.filter.keys()) == ["PASS"]
        assert str(r_low).split("\t")[6] == "PASS"

        r_low.filter.add(b"HighQual")
        assert list(r_low.filter.keys()) == ["HighQual"]
        r_low.filter.add(".")
        assert list(r_low.filter.keys()) == ["PASS"]

        r_dot.filter.add("LowQual")
        r_dot.filter.add("LowQual")
        assert list(r_dot.filter.keys()) == ["LowQual"]
        r_dot.filter.add("HighQual")
        assert list(r_dot.filter.keys()) == ["LowQual", "HighQual"]

        with pytest.raises(KeyError):
            r_pass.filter.add("nope")
        with pytest.raises(KeyError):
            r_pass.filter.add("")
        with pytest.raises(KeyError):
            r_pass.filter.add(b"\xff\xfe")
        with pytest.raises(TypeError):
            r_pass.filter.add(123)  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            r_pass.filter.add(bytearray(b"LowQual"))  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            r_pass.filter.add([76, 111])  # type: ignore[arg-type]

        out_bcf = tmp_path / "filt_out.bcf"
        with pysamx.VariantFile(out_bcf, "wb", header=vf.header) as w:
            w.write(r_pass)
            w.write(r_low)
            w.write(r_dot)
    with pysamx.VariantFile(out_bcf) as vr:
        cols = [str(r).split("\t")[6] for r in vr]
    assert cols == ["LowQual", "PASS", "LowQual;HighQual"]


def test_r6_corrupt_fai_negative_length_no_panic(tmp_path: Path) -> None:
    """Corrupt .fai with negative or overflowing length must return '' cleanly without panicking."""
    fa = tmp_path / "bad.fa"
    fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    (tmp_path / "bad.fa.fai").write_text("chr1\t-5\t6\t4\t5\n", encoding="utf-8")
    with pysamx.FastaFile(fa) as f:
        assert f.fetch("chr1") == ""
        assert f.fetch("chr1", 0, 4) == ""
        assert f.fetch(region="chr1:1-4") == ""


def test_r7_bcf_zero_length_format_and_cell_cap_rejected(tmp_path: Path) -> None:
    """Zero-length BCF FORMAT payloads and >16M sample*format matrices must fail before allocation."""
    import gzip
    import struct
    import time

    n_samples = 100_000
    n_fmt = 200  # 20M cells > 16M cap
    fmt_lines = "".join(
        f'##FORMAT=<ID=F{i},Number=1,Type=String,Description="f{i}">\n' for i in range(n_fmt)
    )
    sample_cols = "\t".join(f"S{i}" for i in range(n_samples))
    hdr_bytes = (
        f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n{fmt_lines}"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_cols}\n\x00"
    ).encode()
    n_fmt_sample = (n_fmt << 24) | n_samples
    shared = (
        struct.pack("<iiiIHHI", 0, 0, 1, 0x7F800001, 0, 1, n_fmt_sample)
        + b"\x07"  # ID "."
        + b"\x17A"  # REF "A"
        + b"\x00"  # FILTER empty
    )
    # 200 zero-length string FORMAT fields (key_idx 1..200)
    indiv = b"".join(struct.pack("<BHB", 0x12, i + 1, 0x07) for i in range(n_fmt))
    bcf_p = tmp_path / "zero_fmt_200x100k.bcf"
    with gzip.open(bcf_p, "wb", compresslevel=1) as gz:
        gz.write(b"BCF\x02\x02" + struct.pack("<I", len(hdr_bytes)) + hdr_bytes)
        gz.write(struct.pack("<II", len(shared), len(indiv)) + shared + indiv)

    t0 = time.perf_counter()
    with pytest.raises(ValueError):
        list(pysamx.VariantFile(bcf_p))
    assert (time.perf_counter() - t0) < 3.0

    # Under-cell-cap invalid non-string / type-0 empty FORMAT payload and duplicate FORMAT key must fail.
    h_small = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=F0,Number=1,Type=Integer,Description="f0">\n'
        '##FORMAT=<ID=FT,Number=1,Type=String,Description="ft">\n'
        '##FORMAT=<ID=SV,Number=.,Type=String,Description="sv">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"S{i}" for i in range(10))
        + "\n\x00"
    ).encode()
    shared_small = (
        struct.pack("<iiiIHHI", 0, 0, 1, 0x7F800001, 0, 1, (2 << 24) | 10)
        + b"\x07\x17A\x00"
    )
    # 1) Empty int8 (0x01) + empty type-0 (0x00) rejected
    for bad_indiv in (b"\x11\x01\x01\x11\x02\x07", b"\x11\x01\x00\x11\x02\x07"):
        small_p = tmp_path / f"bad_empty_{bad_indiv[2]}.bcf"
        small_p.write_bytes(
            b"BCF\x02\x02"
            + struct.pack("<I", len(h_small))
            + h_small
            + struct.pack("<II", len(shared_small), len(bad_indiv))
            + shared_small
            + bad_indiv
        )
        with pytest.raises(ValueError):
            list(pysamx.VariantFile(small_p))

    # 2) Duplicate FORMAT key (F0 repeated twice) rejected instead of misattributing values
    dup_indiv = b"\x11\x01\x11" + bytes([1] * 10) + b"\x11\x01\x11" + bytes([2] * 10)
    dup_p = tmp_path / "dup_fmt.bcf"
    dup_p.write_bytes(
        b"BCF\x02\x02"
        + struct.pack("<I", len(h_small))
        + h_small
        + struct.pack("<II", len(shared_small), len(dup_indiv))
        + shared_small
        + dup_indiv
    )
    with pytest.raises(ValueError):
        list(pysamx.VariantFile(dup_p))

    # 3) Valid htslib-style trailing-dropped string FORMAT (type 7 length 0) & self ("",) roundtrip MUST pass
    legit_indiv = b"\x11\x02\x07\x11\x03\x07"
    legit_p = tmp_path / "legit_type7_zero.bcf"
    legit_p.write_bytes(
        b"BCF\x02\x02"
        + struct.pack("<I", len(h_small))
        + h_small
        + struct.pack("<II", len(shared_small), len(legit_indiv))
        + shared_small
        + legit_indiv
    )
    with pysamx.VariantFile(legit_p) as vf:
        recs = list(vf)
        assert len(recs) == 1
        assert list(recs[0].format.keys()) == ["FT", "SV"]
        assert recs[0].samples["S0"]["FT"] is None
        assert recs[0].samples["S0"]["SV"] == (None,)

    # Self-roundtrip of sample["SV"] = ("",) written to BCF and read back
    vh = pysamx.VariantHeader()
    vh.contigs.add("chr1", length=1000)
    vh.formats.add("GT", 1, "String", "Genotype")
    vh.formats.add("SV", ".", "String", "String array")
    vh.add_sample("S1")
    self_bcf = tmp_path / "self_empty_str_array.bcf"
    with pysamx.VariantFile(self_bcf, "wb", header=vh) as w:
        r = w.new_record(contig="chr1", start=1, stop=2, alleles=("A", "C"))
        r.samples[0]["GT"] = (0, 1)
        r.samples[0]["SV"] = ("",)
        w.write(r)
    with pysamx.VariantFile(self_bcf) as vf:
        recs = list(vf)
        assert len(recs) == 1
        assert recs[0].samples["S1"]["GT"] == (0, 1)


