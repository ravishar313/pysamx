"""Tests for Phase 3 VariantFile, VariantHeader, VariantRecord, and sub-views."""

from __future__ import annotations

import io
import json
import pickle
import shutil
import subprocess
from pathlib import Path

import pytest

import pysamx
from pysamx import _pysamx

VariantFile = getattr(pysamx, "VariantFile", None) or _pysamx.VariantFile
VariantHeader = getattr(pysamx, "VariantHeader", None) or _pysamx.VariantHeader
VariantRecord = getattr(pysamx, "VariantRecord", None) or _pysamx.VariantRecord

SYNTHETIC_VCF = """##fileformat=VCFv4.2
##source=pysamx-test
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowQual,Description="Low quality">
##FILTER=<ID=FS60,Description="High strand bias">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP membership">
##INFO=<ID=TAG,Number=1,Type=String,Description="String tag">
##INFO=<ID=CH,Number=1,Type=Character,Description="Single char">
##INFO=<ID=ARR,Number=.,Type=Integer,Description="Variable int array">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=GL,Number=G,Type=Float,Description="Genotype likelihoods">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">
##contig=<ID=chr1,length=10000>
##contig=<ID=chr2,length=5000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
chr1\t10\trs1\tA\tG,T\t30.5\tPASS\tDP=50;AF=0.25,0.1;DB;TAG=abc;CH=x;ARR=1,2\tGT:DP:AD:GQ:GL:FT\t0|1:20:10,10,0:99:-5.0,0.0,-3.0:PASS\t./1:15:.,8,7:40:.,.,.:\t1/2:15:0,7,8:50:-1.0,-2.0,-3.0:q10
chr1\t20\t.\tC\t.\t.\tLowQual\tDP=10\tGT:DP\t0/0:10\t./.:.\t0:5
chr1\t500\trs3\tG\tA\t99.0\tPASS\tDP=80;AF=0.5;DB\tGT:DP\t1|1:40\t0/1:20\t0/0:20
chr2\t50\trs2\tACGT\tA\t.\t.\tDP=5;END=53\tGT\t0|1\t0/0\t1/1
"""


def _oracle_image() -> str | None:
    lock = Path(__file__).resolve().parents[1] / "reference" / "lock.json"
    if not lock.exists():
        return None
    if shutil.which("docker") is None:
        return None
    image = json.loads(lock.read_text(encoding="utf-8"))["image"]
    probe = subprocess.run(
        ["docker", "image", "inspect", image],
        capture_output=True,
        check=False,
    )
    return image if probe.returncode == 0 else None


def _run_oracle(image: str, workdir: Path, script: str) -> dict:
    proc = subprocess.run(
        ["docker", "run", "--rm", "-v", f"{workdir}:/work", "-w", "/work", image, "python", "-c", script],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"oracle failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    return json.loads(proc.stdout)


def _write_vcf(tmp_path: Path) -> Path:
    p = tmp_path / "sample.vcf"
    p.write_text(SYNTHETIC_VCF, encoding="utf-8")
    return p


def _summarize_records(records: list) -> list[dict]:
    out = []
    for r in records:
        info = {}
        for k, v in r.info.items():
            if isinstance(v, tuple):
                info[k] = [round(x, 5) if isinstance(x, float) else x for x in v]
            elif isinstance(v, float):
                info[k] = round(v, 5)
            else:
                info[k] = v
        samples = {}
        for name in r.samples.keys():
            s = r.samples[name]
            sdata = {
                "GT": list(s["GT"]) if s.get("GT") is not None else None,
                "phased": s.phased,
                "alleles": list(s.alleles) if s.alleles is not None else None,
            }
            for fk in r.format.keys():
                if fk == "GT":
                    continue
                fv = s.get(fk)
                if isinstance(fv, tuple):
                    sdata[fk] = [round(x, 5) if isinstance(x, float) else x for x in fv]
                elif isinstance(fv, float):
                    sdata[fk] = round(fv, 5)
                else:
                    sdata[fk] = fv
            samples[name] = sdata
        out.append(
            {
                "chrom": r.chrom,
                "pos": r.pos,
                "start": r.start,
                "stop": r.stop,
                "rlen": r.rlen,
                "rid": r.rid,
                "id": r.id,
                "ref": r.ref,
                "alts": list(r.alts) if r.alts is not None else None,
                "alleles": list(r.alleles),
                "qual": round(r.qual, 5) if r.qual is not None else None,
                "filter": list(r.filter.keys()),
                "info": info,
                "samples": samples,
            }
        )
    return out


def test_header_api_and_mutations():
    h = VariantHeader(SYNTHETIC_VCF.split("#CHROM")[0] + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n")
    assert h.version == "VCFv4.2"
    assert list(h.contigs.keys()) == ["chr1", "chr2"]
    assert len(h.contigs) == 2
    assert "chr1" in h.contigs
    assert h.contigs["chr1"].name == "chr1"
    assert h.contigs["chr1"].length == 10000
    assert h.contigs["chr1"].id == 0
    assert h.contigs[1].name == "chr2"

    assert "PASS" in h.filters
    assert h.filters["PASS"].description == "All filters passed"
    assert h.filters["PASS"].id == 0

    assert h.info["DP"].number == 1
    assert h.info["DP"].type == "Integer"
    assert h.info["AF"].number == "A"
    assert h.info["DB"].number == 0
    assert h.info["DB"].type == "Flag"
    assert h.info["ARR"].number == "."

    assert h.formats["AD"].number == "R"
    assert h.formats["GL"].number == "G"
    assert list(h.samples) == ["S1", "S2"]
    assert len(h.samples) == 2
    assert "S1" in h.samples
    assert h.samples[-1] == "S2"

    h2 = h.copy()
    h2.add_line('##INFO=<ID=NEWI,Number=1,Type=String,Description="New info">')
    h2.add_meta("custom", value="hello")
    h2.add_meta("FORMAT", items=[("ID", "NEWF"), ("Number", "1"), ("Type", "Integer"), ("Description", "New fmt")])
    h2.add_sample("S3")
    h2.contigs.add("chr3", 2500)
    h2.filters.add("MyFilt", description="My filter")

    assert "NEWI" in h2.info
    assert "NEWF" in h2.formats
    assert "chr3" in h2.contigs
    assert h2.contigs["chr3"].length == 2500
    assert "MyFilt" in h2.filters
    assert list(h2.samples) == ["S1", "S2", "S3"]
    assert "NEWI" not in h.info  # copy is independent
    assert any("custom=hello" in str(line) for line in h2.records)
    assert "##fileformat=VCFv4.2" in str(h2)


def test_read_vcf_records_and_coercion(tmp_path: Path):
    vcf_path = _write_vcf(tmp_path)
    with VariantFile(vcf_path, "r") as vf:
        assert vf.is_open
        assert not vf.closed
        assert vf.is_vcf
        assert not vf.is_bcf
        assert vf.format == "VCF"
        assert vf.compression == "NONE"
        assert vf.category == "VARIANTS"
        assert vf.filename == bytes(vcf_path)
        recs = list(vf)

    assert vf.closed
    assert not vf.is_open
    with pytest.raises(ValueError):
        next(vf)
    with pytest.raises(ValueError):
        vf.tell()

    assert len(recs) == 4
    r0, r1, _r2, r3 = recs

    assert (r0.chrom, r0.contig, r0.pos, r0.start, r0.stop, r0.rlen, r0.rid) == (
        "chr1",
        "chr1",
        10,
        9,
        10,
        1,
        0,
    )
    assert r0.id == "rs1"
    assert r0.ref == "A"
    assert r0.alts == ("G", "T")
    assert r0.alleles == ("A", "G", "T")
    assert r0.qual == pytest.approx(30.5)
    assert list(r0.filter.keys()) == ["PASS"]
    assert "PASS" in r0.filter

    # INFO exact typed coercion
    assert r0.info["DP"] == 50
    assert isinstance(r0.info["DP"], int)
    assert r0.info["DB"] is True
    assert r0.info["TAG"] == "abc"
    assert r0.info["CH"] == "x"
    assert r0.info["ARR"] == (1, 2)
    assert isinstance(r0.info["AF"], tuple) and len(r0.info["AF"]) == 2
    assert r0.info["AF"][0] == pytest.approx(0.25)
    assert r0.info["AF"][1] == pytest.approx(0.1, rel=1e-6)

    # Missing INFO behavior matching pysam 0.24.1
    assert "DB" not in r1.info
    assert r1.info["DB"] is False
    assert r1.info.get("DB") is False
    assert "AF" not in r1.info
    assert r1.info.get("AF") is None
    assert r1.info.get("AF", 42) == 42
    with pytest.raises(KeyError):
        _ = r1.info["AF"]
    with pytest.raises(ValueError):
        r0.info.get("NOPE")
    with pytest.raises(KeyError):
        _ = r0.info["NOPE"]

    # Missing ID / ALT / QUAL / FILTER
    assert r1.id is None
    assert r1.alts is None
    assert r1.alleles == ("C",)
    assert r1.qual is None
    assert list(r1.filter.keys()) == ["LowQual"]

    # INFO/END drives stop and rlen
    assert (r3.pos, r3.start, r3.stop, r3.rlen) == (50, 49, 53, 4)
    assert list(r3.filter.keys()) == []

    # Sample FORMAT & GT
    s1 = r0.samples["S1"]
    assert s1.name == "S1"
    assert s1["GT"] == (0, 1)
    assert s1.allele_indices == (0, 1)
    assert s1.alleles == ("A", "G")
    assert s1.phased is True
    assert s1["DP"] == 20
    assert s1["AD"] == (10, 10, 0)
    assert s1["GQ"] == 99
    assert s1["FT"] == "PASS"

    s2 = r0.samples["S2"]
    assert s2["GT"] == (None, 1)
    assert s2.phased is False
    assert s2.alleles == (None, "G")
    assert s2["AD"] == (None, 8, 7)
    assert s2["GL"] == (None, None, None)
    assert s2["FT"] is None

    s3 = r0.samples[2]
    assert s3.name == "S3"
    assert s3["GT"] == (1, 2)
    assert s3.phased is False
    assert s3.alleles == ("G", "T")

    # Haploid & all-missing GT
    assert r1.samples["S2"]["GT"] == (None, None)
    assert r1.samples["S2"].phased is False
    assert r1.samples["S3"]["GT"] == (0,)
    assert r1.samples["S3"].phased is True


def test_record_mutations_and_copy(tmp_path: Path):
    vcf_path = _write_vcf(tmp_path)
    with VariantFile(vcf_path, "r") as vf:
        rec = next(vf)

    c = rec.copy()
    c.pos = 15
    assert c.start == 14
    c.start = 19
    assert c.pos == 20
    c.stop = 25
    assert c.rlen == 6
    c.id = "rs999"
    c.ref = "AC"
    c.alts = ("GT",)
    c.qual = 55.25
    c.filter.clear()
    c.filter.add("LowQual")
    c.info["DP"] = 123
    c.info["DB"] = False
    del c.info["TAG"]
    c.samples["S3"].phased = True
    c.samples["S3"]["DP"] = 77
    c.samples["S1"]["GT"] = (1, 1)

    assert c.id == "rs999"
    assert c.alts == ("GT",)
    assert c.qual == pytest.approx(55.25)
    assert list(c.filter.keys()) == ["LowQual"]
    assert c.info["DP"] == 123
    assert "DB" not in c.info
    assert "TAG" not in c.info
    assert c.samples["S3"].phased is True
    assert c.samples["S3"]["DP"] == 77
    assert c.samples["S1"]["GT"] == (1, 1)
    assert rec.pos == 10  # original untouched


def test_subset_samples(tmp_path: Path):
    vcf_path = _write_vcf(tmp_path)
    with VariantFile(vcf_path, "r") as vf:
        vf.subset_samples(["S3", "S1"])
        # Matches pysam 0.24.1: preserves header order.
        assert list(vf.header.samples) == ["S1", "S3"]
        rec = next(vf)
        assert list(rec.samples.keys()) == ["S1", "S3"]
        assert rec.samples["S1"]["GT"] == (0, 1)
        assert rec.samples["S3"]["GT"] == (1, 2)
        with pytest.raises(ValueError):
            vf.subset_samples(["S1"])


def test_tell_seek_reset_and_new_record(tmp_path: Path):
    vcf_path = _write_vcf(tmp_path)
    with VariantFile(vcf_path, "r") as vf:
        p0 = vf.tell()
        r0 = next(vf)
        p1 = vf.tell()
        r1 = next(vf)
        vf.seek(p1)
        assert next(vf).pos == r1.pos
        vf.reset()
        assert next(vf).pos == r0.pos
        assert p0 < p1

        new_r = vf.new_record(
            contig="chr1",
            start=99,
            alleles=("A", "C"),
            id="rsNew",
            qual=40.0,
            filter="PASS",
            info={"DP": 12, "DB": True},
            samples=[{"GT": (0, 1), "DP": 4}, {"GT": (0, 0), "DP": 4}, {"GT": (1, 1), "DP": 4}],
        )
        line = str(new_r)
        assert line.endswith("\n")
        assert line.startswith("chr1\t100\trsNew\tA\tC\t")


def test_roundtrip_vcf_vcfgz_bcf_and_bytesio(tmp_path: Path):
    vcf_path = _write_vcf(tmp_path)
    with VariantFile(vcf_path, "r") as src:
        hdr = src.header.copy()
        orig = list(src)
    expected = _summarize_records(orig)

    for ext, wmode, exp_fmt, exp_comp in [
        (".vcf", "w", "VCF", "NONE"),
        (".vcf.gz", "wz", "VCF", "BGZF"),
        (".vcf.gz", "wz1", "VCF", "BGZF"),
        (".bcf", "wb", "BCF", "BGZF"),
        (".bcf", "wb6", "BCF", "BGZF"),
        (".uncomp.bcf", "wbu", "BCF", "NONE"),
    ]:
        out_p = tmp_path / f"rt{ext}"
        with VariantFile(out_p, wmode, header=hdr) as w:
            for r in orig:
                w.write(r)
        with VariantFile(out_p, "r") as r:
            assert r.format == exp_fmt
            assert r.compression == exp_comp
            assert _summarize_records(list(r)) == expected

    # BytesIO roundtrip for VCF, VCF.gz, and BCF
    for wmode, exp_fmt in [("w", "VCF"), ("wz", "VCF"), ("wb", "BCF")]:
        buf = io.BytesIO()
        with VariantFile(buf, wmode, header=hdr) as w:
            for r in orig:
                w.write(r)
        buf.seek(0)
        with VariantFile(buf, "r") as r:
            assert r.filename is None
            assert r.format == exp_fmt
            assert _summarize_records(list(r)) == expected


def test_pickle_roundtrip(tmp_path: Path):
    vcf_path = _write_vcf(tmp_path)
    with VariantFile(vcf_path, "r") as vf:
        hdr = vf.header.copy()
        rec = next(vf)

    hdr2 = pickle.loads(pickle.dumps(hdr))
    assert hdr2.version == hdr.version
    assert list(hdr2.samples) == list(hdr.samples)
    assert list(hdr2.contigs.keys()) == list(hdr.contigs.keys())

    rec2 = pickle.loads(pickle.dumps(rec))
    assert str(rec2) == str(rec)
    assert _summarize_records([rec2]) == _summarize_records([rec])


def test_indexed_fetch_and_oracle_cross_read(tmp_path: Path):
    image = _oracle_image()
    if image is None:
        pytest.skip("Docker pysam 0.24.1 oracle not available")

    vcf_path = _write_vcf(tmp_path)
    out_vcfgz = tmp_path / "pysamx_out.vcf.gz"
    out_bcf = tmp_path / "pysamx_out.bcf"

    with VariantFile(vcf_path, "r") as src:
        hdr = src.header.copy()
        orig = list(src)
    expected = _summarize_records(orig)

    with VariantFile(out_vcfgz, "wz", header=hdr) as w:
        for r in orig:
            w.write(r)
    with VariantFile(out_bcf, "wb", header=hdr) as w:
        for r in orig:
            w.write(r)

    # Have real Docker pysam 0.24.1 read both files AND build .tbi + .csi indexes!
    oracle_script = """
import json, pysam

def dump(path):
    out = []
    with pysam.VariantFile(path, 'r') as vf:
        for r in vf:
            info = {}
            for k, v in r.info.items():
                if isinstance(v, tuple):
                    info[k] = [round(x, 5) if isinstance(x, float) else x for x in v]
                elif isinstance(v, float):
                    info[k] = round(v, 5)
                else:
                    info[k] = v
            samples = {}
            for name in r.samples.keys():
                s = r.samples[name]
                sdata = {
                    'GT': list(s['GT']) if s.get('GT') is not None else None,
                    'phased': s.phased,
                    'alleles': list(s.alleles) if s.alleles is not None else None,
                }
                for fk in r.format.keys():
                    if fk == 'GT':
                        continue
                    fv = s.get(fk)
                    if isinstance(fv, tuple):
                        sdata[fk] = [round(x, 5) if isinstance(x, float) else x for x in fv]
                    elif isinstance(fv, float):
                        sdata[fk] = round(fv, 5)
                    else:
                        sdata[fk] = fv
                samples[name] = sdata
            out.append({
                'chrom': r.chrom, 'pos': r.pos, 'start': r.start, 'stop': r.stop,
                'rlen': r.rlen, 'rid': r.rid, 'id': r.id, 'ref': r.ref,
                'alts': list(r.alts) if r.alts is not None else None,
                'alleles': list(r.alleles),
                'qual': round(r.qual, 5) if r.qual is not None else None,
                'filter': list(r.filter.keys()),
                'info': info, 'samples': samples,
            })
    return out

vcfgz = dump('/work/pysamx_out.vcf.gz')
bcf = dump('/work/pysamx_out.bcf')
pysam.tabix_index('/work/pysamx_out.vcf.gz', preset='vcf', force=True)
pysam.tabix_index('/work/pysamx_out.bcf', preset='vcf', csi=True, force=True)
print(json.dumps({'vcfgz': vcfgz, 'bcf': bcf}))
"""
    res = _run_oracle(image, tmp_path, oracle_script)
    # noodles encodes missing String FORMAT values as '.' in both VCF.gz and BCF, which htslib
    # reads back as '.' rather than None; normalize only that field for cross-read comparison.
    def _norm_ft(recs):
        return [
            {
                **r,
                "samples": {
                    sn: {**sv, **({"FT": None} if sv.get("FT") == "." else {})}
                    for sn, sv in r["samples"].items()
                },
            }
            for r in recs
        ]
    assert _norm_ft(res["vcfgz"]) == expected
    assert _norm_ft(res["bcf"]) == expected

    # Now verify pysamx indexed fetch via .tbi on VCF.gz and .csi on BCF!
    with VariantFile(out_vcfgz, "r") as vf:
        assert vf.index_filename is not None
        assert [r.pos for r in vf.fetch("chr1", 0, 100)] == [10, 20]
        assert [r.pos for r in vf.fetch(region="chr1:400-600")] == [500]
        assert [r.pos for r in vf.fetch("chr2")] == [50]
        assert [r.pos for r in vf.fetch("chr1", 100, 200)] == []

    with VariantFile(out_bcf, "r") as bf:
        assert bf.index_filename is not None
        assert [r.pos for r in bf.fetch("chr1", 0, 100)] == [10, 20]
        assert [r.pos for r in bf.fetch(region="chr1:400-600")] == [500]
        assert [r.pos for r in bf.fetch("chr2")] == [50]
        assert [r.pos for r in bf.fetch("chr2", 52, 53)] == [50]  # overlaps via END=53


def test_lazy_record_read_mutate_undeclared_and_concurrent(tmp_path: Path):
    """Verify lazy VCF/BCF reads, lazy-to-materialized mutations, undeclared headers, and concurrency."""
    import threading

    vcf_path = _write_vcf(tmp_path)
    with VariantFile(vcf_path, "r") as src:
        hdr = src.header.copy()
        orig = list(src)

    paths = [vcf_path]
    for ext, wmode in [(".vcf.gz", "wz"), (".bcf", "wb"), (".uncomp.bcf", "wbu")]:
        out_p = tmp_path / f"lazy{ext}"
        with VariantFile(out_p, wmode, header=hdr) as w:
            for r in orig:
                w.write(r)
        paths.append(out_p)

    # 1. Lazy field reads -> copy -> mutate -> verify original stays intact across all 4 encodings.
    for p in paths:
        with VariantFile(p, "r") as vf:
            r0 = next(vf)
            # Read lazily before any mutation/materialization
            assert (r0.chrom, r0.pos, r0.start, r0.stop, r0.rlen, r0.rid) == (
                "chr1",
                10,
                9,
                10,
                1,
                0,
            )
            assert r0.id == "rs1"
            assert r0.ref == "A"
            assert r0.alts == ("G", "T")
            assert r0.alleles == ("A", "G", "T")
            assert r0.alleles_variant_types == ("REF", "SNP", "SNP")
            assert r0.info["DP"] == 50
            assert r0.info["DB"] is True
            assert r0.samples[0]["GT"] == (0, 1)
            assert r0.samples[0].phased is True
            assert r0.samples[0].alleles == ("A", "G")
            assert r0.samples[1]["GT"] == (None, 1)
            assert r0.samples[1].phased is False
            assert r0.samples["S3"]["DP"] == 15

            # Lazy copy -> mutate triggers materialization on copy only
            c = r0.copy()
            c.pos = 999
            c.info["DP"] = 777
            c.samples["S1"]["GT"] = (1, 1)
            c.filter.add("LowQual")
            assert c.pos == 999
            assert c.info["DP"] == 777
            assert c.samples["S1"]["GT"] == (1, 1)
            assert list(c.filter.keys()) == ["LowQual"]
            assert r0.pos == 10
            assert r0.info["DP"] == 50
            assert r0.samples["S1"]["GT"] == (0, 1)
            assert list(r0.filter.keys()) == ["PASS"]

            # 2. Concurrent readers + writer/materializer on the same lazy VariantRecord (3.12 + 3.14t)
            r_shared = next(vf)
            errors: list[BaseException] = []
            barrier = threading.Barrier(4)

            def _reader() -> None:
                try:
                    barrier.wait()
                    for _ in range(200):
                        assert r_shared.chrom == "chr1"
                        assert r_shared.pos in (20, 21)
                        assert r_shared.info["DP"] == 10
                        assert r_shared.samples[0]["GT"] == (0, 0)
                        assert r_shared.samples[2].phased is True
                except BaseException as exc:  # pragma: no cover
                    errors.append(exc)

            def _mutator() -> None:
                try:
                    barrier.wait()
                    for k in range(50):
                        r_shared.pos = 21 if (k % 2 == 0) else 20
                        _ = str(r_shared)
                except BaseException as exc:  # pragma: no cover
                    errors.append(exc)

            threads = [threading.Thread(target=_reader) for _ in range(3)]
            threads.append(threading.Thread(target=_mutator))
            for t in threads:
                t.start()
            for t in threads:
                t.join(timeout=10.0)
                assert not t.is_alive()
            assert not errors

    # 3. Undeclared contig, FILTER, INFO, FORMAT auto-register immediately on next(vf).
    undecl = tmp_path / "undecl.vcf"
    undecl.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chrNew\t10\t.\tA\tG\t.\tMyFilt\tMYINFO=42\tGT:MYFMT\t0/1:99\n",
        encoding="utf-8",
    )
    with VariantFile(undecl, "r") as vf:
        r = next(vf)
        assert "chrNew" in vf.header.contigs
        assert "MyFilt" in vf.header.filters
        assert "MYINFO" in vf.header.info
        assert "GT" in vf.header.formats
        assert "MYFMT" in vf.header.formats
        assert r.info["MYINFO"] == "42"
        assert r.samples[0]["MYFMT"] == "99"

    # 4. drop_samples=True stays lazy and exposes 0 samples and empty FORMAT.
    for p in paths:
        with VariantFile(p, "r", drop_samples=True) as vf:
            rec = next(vf)
            assert len(rec.samples) == 0
            assert list(rec.samples.keys()) == []
            assert list(rec.format.keys()) == []
            assert rec.info["DP"] == 50
            assert "\tGT" not in str(rec)


def test_huge_header_idx_rejected_fast(tmp_path: Path) -> None:
    for name, line in [
        ("contig", "##contig=<ID=chrX,length=100,IDX=2000000000>\n"),
        ("info", '##INFO=<ID=SP,Number=1,Type=Integer,Description="d",IDX=2000000000>\n'),
        ("format", '##FORMAT=<ID=SP,Number=1,Type=Integer,Description="d",IDX=2000000000>\n'),
        ("filter", '##FILTER=<ID=SP,Description="d",IDX=2000000000>\n'),
    ]:
        p = tmp_path / f"huge_idx_{name}.vcf"
        p.write_text(
            f"##fileformat=VCFv4.2\n{line}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="exceeds safety limit"):
            VariantFile(p, "r")
