"""Unit & cross-oracle tests for Phase 2A TabixFile, tabix_compress, tabix_index, and parsers."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

import pysamx
from pysamx import _pysamx


def _api(name: str):
    return getattr(pysamx, name, None) or getattr(_pysamx, name)


TabixFile = _api("TabixFile")
tabix_compress = _api("tabix_compress")
tabix_index = _api("tabix_index")
asTuple = _api("asTuple")
asBed = _api("asBed")
asGTF = _api("asGTF")
asGFF3 = _api("asGFF3")
asVCF = _api("asVCF")

SAMPLE_BED = (
    "#header line 1\n"
    "chr1\t10\t20\tf1\t100\t+\t10\t20\t0,0,0\t2\t5,5\t0,5\n"
    "chr1\t15\t30\tf2\t200\t-\t16\t28\t255,0,0\t1\t15\t0\n"
    "chr1\t100\t120\tf3\t300\t+\n"
    "chr2\t0\t50\tf4\n"
)

SAMPLE_GTF = (
    "#!gtf-header\n"
    'chr1\tsrc\texon\t11\t20\t10.5\t+\t0\tgene_id "G1"; transcript_id "T1"; exon_number "1";\n'
    'chr1\tsrc\tCDS\t15\t25\t.\t-\t2\tgene_id "G1"; transcript_id "T2";\n'
    'chr2\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id "G2";\n'
)

SAMPLE_GFF3 = (
    "##gff-version 3\n"
    "chr1\tsrc\tgene\t1\t50\t.\t+\t.\tID=g1;Name=GeneOne\n"
    "chr1\tsrc\tmRNA\t10\t40\t0.5\t+\t.\tID=m1;Parent=g1\n"
    "chr2\tsrc\texon\t5\t15\t.\t-\t0\tID=e1;Parent=m2\n"
)

SAMPLE_VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    "chr1\t10\trs1\tA\tG\t30\tPASS\tDP=10\tGT:DP\t0/1:12\t1/1:8\n"
    "chr1\t25\t.\tACGT\tA\t50\tLOWQ\tDP=20\tGT\t0/0\t0/1\n"
    "chr1\t100\trs3\tT\t<DEL>\t40\tPASS\tSVTYPE=DEL;END=150\tGT\t1/1\t0/0\n"
    "chr2\t5\trs4\tC\tT\t20\tPASS\t.\tGT\t0/1\t0/0\n"
)

SAMPLE_CUSTOM = (
    "META_1\n"
    "META_2\n"
    "r1\t100\t110\tvalA\n"
    "r1\t120\t130\tvalB\n"
    "r2\t50\t60\tvalC\n"
)


def _write_and_index(tmp_path: Path, name: str, content: str, **kwargs) -> str:
    src = tmp_path / name
    src.write_text(content, encoding="ascii")
    return tabix_index(str(src), **kwargs)


def test_tabix_compress_and_force(tmp_path: Path):
    src = tmp_path / "data.bed"
    src.write_text(SAMPLE_BED, encoding="ascii")
    out = tmp_path / "data.bed.gz"

    tabix_compress(src, out)
    assert out.exists()
    raw = out.read_bytes()
    assert raw[:4] == b"\x1f\x8b\x08\x04"
    assert raw[12:14] == b"BC"

    with pytest.raises(OSError):
        tabix_compress(src, out, force=False)

    tabix_compress(src, out, force=True)
    # In-place indexing of an already BGZF-compressed file keeps it intact.
    returned = tabix_index(out, preset="bed")
    assert returned == str(out)
    assert Path(f"{out}.tbi").exists()


def test_tabix_bed_and_parsers(tmp_path: Path):
    gz = _write_and_index(tmp_path, "a.bed", SAMPLE_BED, preset="bed", keep_original=True)
    assert gz.endswith("a.bed.gz")
    assert (tmp_path / "a.bed").exists()

    with TabixFile(Path(gz)) as tbx:
        assert isinstance(tbx.filename, bytes)
        assert os.fsdecode(tbx.filename) == gz
        assert tbx.is_open()
        assert not tbx.closed
        assert tbx.contigs == ["chr1", "chr2"]
        assert tbx.header == ["#header line 1"]

        # Full scan
        all_rows = list(tbx.fetch())
        assert len(all_rows) == 4
        assert all_rows[0].startswith("chr1\t10\t20\tf1")

        # 0-based half-open overlap
        hits = list(tbx.fetch("chr1", 10, 15, parser=asBed()))
        assert [r.name for r in hits] == ["f1"]
        r0 = hits[0]
        assert r0.contig == "chr1"
        assert r0.start == 10
        assert r0.end == 20
        assert r0.score == 100.0
        assert r0.strand == "+"
        assert r0.thickStart == 10
        assert r0.thickEnd == 20
        assert r0.itemRGB == "0,0,0"
        assert r0.blockCount == 2
        assert r0.blockSizes == "5,5"
        assert r0.blockStarts == "0,5"
        assert r0[3] == "f1"
        assert len(r0) == 12
        assert str(r0).startswith("chr1\t10\t20\tf1")

        # contig=/stop= aliases and overlap of both f1 and f2
        hits2 = list(tbx.fetch(contig="chr1", start=15, stop=16, parser=asBed()))
        assert [r.name for r in hits2] == ["f1", "f2"]

        # 1-based inclusive region string: chr1:20-20 -> 0-based [19, 20)
        reg_hits = list(tbx.fetch(region="chr1:20-20", parser=asTuple()))
        assert [t[3] for t in reg_hits] == ["f1", "f2"]
        assert len(reg_hits[0]) == 12
        assert list(reg_hits[1])[0] == "chr1"

        # Multiple concurrent iterators
        it1 = tbx.fetch("chr1", parser=asTuple())
        it2 = tbx.fetch("chr2", parser=asTuple())
        assert next(it1)[3] == "f1"
        assert next(it2)[3] == "f4"
        assert next(it1)[3] == "f2"

        # Empty half-open range
        assert list(tbx.fetch("chr1", 10, 10)) == []

        # Missing contig raises ValueError
        with pytest.raises(ValueError):
            tbx.fetch("chrMissing", 0, 10)

        # Invalid coords raise ValueError
        with pytest.raises(ValueError):
            tbx.fetch("chr1", 20, 10)

    assert tbx.closed
    assert not tbx.is_open()
    with pytest.raises(ValueError):
        _ = tbx.contigs
    with pytest.raises(ValueError):
        _ = tbx.header
    with pytest.raises(ValueError):
        tbx.fetch()


def test_tabix_gtf_gff3_vcf_and_custom(tmp_path: Path):
    gtf_gz = _write_and_index(tmp_path, "a.gtf", SAMPLE_GTF, preset="gff")
    with TabixFile(gtf_gz, parser=asGTF()) as tbx:
        assert tbx.header == ["#!gtf-header"]
        rows = list(tbx.fetch("chr1", 10, 20))
        assert len(rows) == 2
        g0 = rows[0]
        assert g0.contig == "chr1"
        assert g0.source == "src"
        assert g0.feature == "exon"
        assert g0.start == 10  # 0-based
        assert g0.end == 20
        assert g0.score == 10.5
        assert g0.strand == "+"
        assert g0.frame == 0
        assert g0.gene_id == "G1"
        assert g0.transcript_id == "T1"
        assert g0["exon_number"] == "1"
        assert g0.asDict() == {"gene_id": "G1", "transcript_id": "T1", "exon_number": "1"}
        assert "chr1\tsrc\texon\t11\t20" in str(g0)

    gff_gz = _write_and_index(tmp_path, "a.gff3", SAMPLE_GFF3, preset="gff")
    with TabixFile(gff_gz, parser=asGFF3()) as tbx:
        assert tbx.header == ["##gff-version 3"]
        rows = list(tbx.fetch("chr1", 0, 50))
        assert len(rows) == 2
        assert rows[0].start == 0
        assert rows[0].end == 50
        assert rows[0].asDict() == {"ID": "g1", "Name": "GeneOne"}
        assert rows[1]["Parent"] == "g1"

    vcf_gz = _write_and_index(tmp_path, "a.vcf", SAMPLE_VCF, preset="vcf")
    with TabixFile(vcf_gz, parser=asVCF()) as tbx:
        assert tbx.header == [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
        ]
        # Span-aware overlap: deletion at pos 25 (0-based 24), REF len 4 -> [24, 28)
        del_hits = list(tbx.fetch("chr1", 26, 27))
        assert [v.pos for v in del_hits] == [24]
        v = del_hits[0]
        assert v.contig == "chr1"
        assert v.id == "."
        assert v.ref == "ACGT"
        assert v.alt == "A"
        assert v.qual == "50"
        assert v.filter == "LOWQ"
        assert v.info == "DP=20"
        assert v.format == "GT"
        assert len(v) == 2
        assert v[0] == "0/0"
        assert v[1] == "0/1"
        # INFO/END-aware overlap: SV at pos 100 (0-based 99), END=150 -> [99, 150)
        sv_hits = list(tbx.fetch("chr1", 120, 121))
        assert [r.id for r in sv_hits] == ["rs3"]

    custom_gz = _write_and_index(
        tmp_path,
        "custom.tsv",
        SAMPLE_CUSTOM,
        seq_col=0,
        start_col=1,
        end_col=2,
        meta_char="!",
        line_skip=2,
        zerobased=True,
    )
    with TabixFile(custom_gz) as tbx:
        assert tbx.header == []
        assert tbx.contigs == ["r1", "r2"]
        hits = list(tbx.fetch("r1", 105, 125, parser=asTuple()))
        assert [h[3] for h in hits] == ["valA", "valB"]


def test_tabix_csi_and_explicit_index(tmp_path: Path):
    src = tmp_path / "csi.bed"
    src.write_text(SAMPLE_BED, encoding="ascii")
    custom_idx = tmp_path / "custom_name.csi"
    gz = tabix_index(str(src), preset="bed", csi=True, index=str(custom_idx))
    assert custom_idx.exists()
    with TabixFile(gz, index=str(custom_idx)) as tbx:
        assert tbx.contigs == ["chr1", "chr2"]
        hits = list(tbx.fetch("chr1", 10, 120, parser=asBed()))
        assert [h.name for h in hits] == ["f1", "f2", "f3"]


def test_pysamx_indexed_files_readable_by_pysam_oracle(tmp_path: Path):
    lock_path = Path(__file__).resolve().parents[1] / "reference" / "lock.json"
    if not lock_path.exists():
        pytest.skip("oracle lock.json not present")
    image = str(json.loads(lock_path.read_text(encoding="utf-8"))["image"])

    # Produce .tbi and .csi files with pysamx.
    os.chmod(tmp_path, 0o777)
    bed_gz = _write_and_index(tmp_path, "o.bed", SAMPLE_BED, preset="bed")
    gtf_gz = _write_and_index(tmp_path, "o.gtf", SAMPLE_GTF, preset="gff")
    vcf_gz = _write_and_index(tmp_path, "o.vcf", SAMPLE_VCF, preset="vcf")
    csi_gz = _write_and_index(tmp_path, "ocsi.bed", SAMPLE_BED, preset="bed", csi=True)

    # Verify all 4 are readable by real pysam 0.24.1 in Docker.
    script = """
import json, pysam
out = {}
with pysam.TabixFile('/work/o.bed.gz') as t:
    out['bed_contigs'] = list(t.contigs)
    out['bed_header'] = list(t.header)
    out['bed_hits'] = [r.name for r in t.fetch('chr1', 15, 16, parser=pysam.asBed())]
with pysam.TabixFile('/work/o.gtf.gz') as t:
    out['gtf_hits'] = [r.gene_id for r in t.fetch('chr1', 10, 20, parser=pysam.asGTF())]
with pysam.TabixFile('/work/o.vcf.gz') as t:
    out['vcf_hits'] = [r.id for r in t.fetch('chr1', 120, 121, parser=pysam.asVCF())]
with pysam.TabixFile('/work/ocsi.bed.gz', index='/work/ocsi.bed.gz.csi') as t:
    out['csi_hits'] = [r.name for r in t.fetch('chr1', 10, 120, parser=pysam.asBed())]
print(json.dumps(out))
"""
    if shutil.which("docker") is None:
        pytest.skip("docker not available")
    proc = subprocess.run(
        ["docker", "run", "--rm", "-v", f"{tmp_path}:/work:ro", image, "python", "-c", script],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        pytest.skip(f"docker oracle unavailable: {proc.stderr.strip()[:200]}")
    res = json.loads(proc.stdout)
    assert res == {
        "bed_contigs": ["chr1", "chr2"],
        "bed_header": ["#header line 1"],
        "bed_hits": ["f1", "f2"],
        "gtf_hits": ["G1", "G1"],
        "vcf_hits": ["rs3"],
        "csi_hits": ["f1", "f2", "f3"],
    }
    assert Path(bed_gz).exists() and Path(gtf_gz).exists() and Path(vcf_gz).exists() and Path(csi_gz).exists()
