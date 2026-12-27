"""Regression tests for the pysam 0.24.1 parity completion pass."""

from __future__ import annotations

import errno
import io
import warnings
from enum import IntEnum, IntFlag
from pathlib import Path

import pytest

import pysamx

SMALL_DATA = Path(__file__).parent / "data" / "small"
SORTED_BAM = SMALL_DATA / "view" / "sorted.bam"


def test_enum_flag_and_cigar_constants() -> None:
    assert isinstance(pysamx.CMATCH, pysamx.CIGAR_OPS)
    assert isinstance(pysamx.CMATCH, IntEnum)
    assert pysamx.CMATCH == 0
    assert isinstance(pysamx.FUNMAP, pysamx.SAM_FLAGS)
    assert isinstance(pysamx.FUNMAP, IntFlag)
    assert (pysamx.FPAIRED | pysamx.FUNMAP) == 5


def test_alignment_file_stringio_fileobj_fetch_truncation_and_pileup_kwargs(
    tmp_path: Path,
) -> None:
    # StringIO raises NotImplementedError matching pysam
    with pytest.raises(NotImplementedError):
        pysamx.AlignmentFile(io.StringIO("@HD\tVN:1.6\n"), "r")

    # Malformed gs:// raises OSError with errno.EINVAL
    with pytest.raises(OSError) as einfo:
        pysamx.AlignmentFile("gs:////pysam_data/ex1.bam")
    assert einfo.value.errno == errno.EINVAL

    # Open disk-backed file object supports indexed fetch(), has_index(), and pileup()
    with open(SORTED_BAM, "rb") as fh, pysamx.AlignmentFile(fh, "rb") as af:
        assert af.has_index() is True
        ref = af.references[0]
        reads = list(af.fetch(ref, 0, 1000))
        assert len(reads) > 0
        cols = list(af.pileup(ref, 0, 1000, mask=0, extra_unused_kw=123))
        assert len(cols) > 0
        pr = cols[0].pileups[0]
        for attr in ("is_del", "is_refskip", "is_head", "is_tail"):
            val = getattr(pr, attr)
            assert type(val) is int
            assert val in (0, 1)

    # check_truncation(ignore_truncation=True) warns instead of raising
    trunc = tmp_path / "trunc.bam"
    trunc.write_bytes(SORTED_BAM.read_bytes()[:-28])
    with pysamx.AlignmentFile(trunc, "rb", ignore_truncation=True) as af:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            af.check_truncation(ignore_truncation=True)
        assert any("truncated" in str(w.message).lower() for w in caught)
        with pytest.raises(OSError):
            af.check_truncation(ignore_truncation=False)


def test_all_keyword_parameter_names_and_bgz_readline(tmp_path: Path) -> None:
    # set_verbosity(verbosity=...)
    prev = pysamx.set_verbosity(verbosity=0)
    pysamx.set_verbosity(verbosity=prev)

    # AlignmentHeader / AlignedSegment / AlignmentFile keyword names
    hdr = pysamx.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    )
    seg = pysamx.AlignedSegment.fromstring(
        sam="r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        header=hdr,
    )
    assert seg.get_overlap(start=9, end=15) == 6

    with pysamx.AlignmentFile(SORTED_BAM, "rb") as af:
        ref = af.references[0]
        assert af.is_valid_reference_name(contig=ref) is True
        assert af.is_valid_reference_name(contig="no_such_ref") is False

    # TabixFile keyword names + metadata properties + GFF3Proxy.as_dict
    bed = tmp_path / "a.bed"
    bed.write_text("chr1\t0\t10\tf1\nchr1\t20\t30\tf2\n", encoding="utf-8")
    bed_gz = pysamx.tabix_index(str(bed), preset="bed", force=True)
    with pysamx.TabixFile(bed_gz) as tbx:
        assert tbx.category == "REGIONS"
        assert tbx.compression == "BGZF"
        assert tbx.format == "BED"
        assert "BED" in tbx.description
        assert tbx.version == (-1, -1)
        tbx.check_truncation(ignore_truncation=False)
        with pytest.raises(NotImplementedError):
            tbx.get_tid(contig="chr1")
        with pytest.raises(NotImplementedError):
            tbx.is_valid_reference_name(contig="chr1")

    gff = tmp_path / "a.gff3"
    gff.write_text("chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1;Name=foo\n", encoding="utf-8")
    gff_gz = pysamx.tabix_index(str(gff), preset="gff", force=True)
    with pysamx.TabixFile(gff_gz, parser=pysamx.asGFF3()) as tbx:
        assert tbx.category == "UNKNOWN"
        assert tbx.format == "TEXT_FORMAT"
        row = next(tbx.fetch("chr1", 0, 20))
        assert row.as_dict()["ID"] == "g1"
        assert row.as_dict()["Name"] == "foo"

    # BGZFile.readline(size=...)
    with pysamx.BGZFile(bed_gz, "r") as bf:
        line = bf.readline(size=5)
        assert line == b"chr1\t0\t10\tf1"


def test_variant_file_parity_fixes(tmp_path: Path) -> None:
    # 1) Lenient missing Description on INFO/FORMAT/FILTER/ALT, PASS in empty filter,
    #    FORMAT/INFO String & Character '.' vs '', missing GT allele_indices == (),
    #    <NON_REF> & <*> variant types == 'REF', keyword args on pop/merge/add/seek/get_tid.
    vcf = tmp_path / "parity.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        "##INFO=<ID=DP,Number=1,Type=Integer>\n"
        "##INFO=<ID=CH,Number=1,Type=Character>\n"
        "##INFO=<ID=CSQ,Number=.,Type=String>\n"
        "##FILTER=<ID=LQ>\n"
        "##ALT=<ID=DEL>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String>\n"
        "##FORMAT=<ID=FT,Number=1,Type=String>\n"
        "##FORMAT=<ID=SV,Number=.,Type=String>\n"
        "##FORMAT=<ID=FC,Number=1,Type=Character>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t10\t.\tA\tG\t.\t.\tDP=5;CH=.;CSQ=a,b,,c\tGT:FT:SV:FC\t.:.:a,.,c:.\t0/1\n"
        "chr1\t20\t.\tA\t<NON_REF>,<*>,<DEL>\t.\t.\t.\tFT:SV\t.:a,,c\tOK\n",
        encoding="utf-8",
    )

    bcf = tmp_path / "parity.bcf"
    with pysamx.VariantFile(vcf) as vf, pysamx.VariantFile(bcf, "wb", header=vf.header) as out:
        for r in vf:
            out.write(r)

    for path in (vcf, bcf):
        with pysamx.VariantFile(path) as vf:
            assert vf.get_tid(reference="chr1") == 0
            assert vf.is_valid_reference_name(contig="chr1") is True
            pos0 = vf.tell()
            assert vf.seek(offset=pos0, whence=0) == pos0
            assert vf.seek(offset=0, whence=1) == pos0

            recs = list(vf)
            assert len(recs) == 2

            r0, r1 = recs
            assert list(r0.filter.keys()) == []
            assert "PASS" in r0.filter
            assert r0.filter.get("PASS") is not None
            assert r0.filter["PASS"].name == "PASS"

            assert r0.info["CH"] == "."
            assert r0.info["CSQ"] == ("a", "b", None, "c")
            assert r0.info.pop("NOPE", default=7) == 7
            with pytest.raises(KeyError):
                r0.info.pop("NOPE")

            assert r0.samples["S1"]["FT"] == "."
            assert r0.samples["S1"]["SV"] == ("a", ".", "c")
            assert r0.samples["S1"]["FC"] == "."
            assert r0.samples["S1"].allele_indices == (None,)
            assert r0.samples["S2"]["FT"] == "."
            assert r0.samples["S2"]["SV"] == (".",)
            assert r0.samples["S2"]["FC"] == "."
            assert r0.samples["S1"].pop("NOPE", default=9) == 9
            with pytest.raises(KeyError):
                r0.samples["S1"].pop("NOPE")

            assert r1.alleles_variant_types == ("REF", "REF", "REF", "OTHER")
            assert r1.samples["S1"].allele_indices == ()
            assert r1.samples["S1"]["FT"] == "."
            assert r1.samples["S1"]["SV"] == ("a", None, "c")
            assert r1.samples["S2"]["FT"] == "OK"

    # 2) VariantHeader.contigs.add(id=..., **kwargs), merge(header=...), filter.add(key=...),
    #    VariantHeaderRecord.attrs/pop/update, and non-symbolic new_record(stop=...).
    h1 = pysamx.VariantHeader()
    h1.contigs.add(id="chr1", length=1000, assembly="GRCh38")
    assert "assembly=\"GRCh38\"" in str(h1.contigs["chr1"].header_record)

    h2 = pysamx.VariantHeader()
    h2.filters.add("MyFilt", None, None, "My filter")
    h1.merge(header=h2)
    assert "MyFilt" in h1.filters

    rec_meta = h1.contigs["chr1"].header_record
    assert ("ID", "chr1") in rec_meta.attrs
    assert rec_meta.pop("Missing", default="fallback") == "fallback"
    with pytest.raises(KeyError):
        rec_meta.pop("Missing")
    with pytest.raises(TypeError):
        rec_meta.pop("ID")
    with pytest.raises(TypeError):
        rec_meta.update({"X": "1"})

    non_sym = h1.new_record(contig="chr1", start=9, stop=20, alleles=("A", "G"))
    assert non_sym.stop == 10
    assert "END" not in h1.info
    non_sym.filter.add(key="MyFilt")
    assert "MyFilt" in non_sym.filter

    sym = h1.new_record(contig="chr1", start=9, stop=20, alleles=("A", "<DEL>"))
    assert sym.stop == 20
    assert "END" in h1.info

    # 3) Corrupt auto-discovered sidecar .csi falls back to sequential iteration on VariantFile open
    corrupt_csi = tmp_path / "parity.bcf.csi"
    corrupt_csi.write_bytes(b"NOT_A_VALID_CSI_INDEX_FILE")
    with pysamx.VariantFile(bcf) as vf:
        assert len(list(vf)) == 2
        with pytest.raises(ValueError, match="without index"):
            list(vf.fetch("chr1", 0, 100))
    # Explicit index_filename= still raises loudly
    with pytest.raises((ValueError, OSError)):
        pysamx.VariantFile(bcf, index_filename=corrupt_csi)


def test_vcf_malformed_header_leniency_and_tabix_cached_fetch(tmp_path: Path) -> None:
    # 1) Lenient malformed VCF headers matching htslib: bare ##key, lowercase Type=,
    #    negative Number=-1, duplicate ##fileformat=.
    vcf = tmp_path / "lenient.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##fileformat=VCFv4.2\n"
        "##empty\n"
        "##contig=<ID=chr1,length=1000>\n"
        "##INFO=<ID=FOO,Number=1,Type=string,Description=\"x\">\n"
        "##INFO=<ID=NEG,Number=-1,Type=Integer,Description=\"y\">\n"
        "##FORMAT=<ID=BAR,Number=1,Type=integer,Description=\"z\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t10\t.\tA\tG\t.\tPASS\tFOO=hi;NEG=1,2\tBAR\thello\n",
        encoding="utf-8",
    )
    with pysamx.VariantFile(vcf) as vf:
        assert vf.header.info["FOO"].type == "String"
        assert vf.header.info["NEG"].number == "."
        assert vf.header.formats["BAR"].type == "String"
        assert "##empty" not in str(vf.header)
        recs = list(vf)
        assert len(recs) == 1
        assert recs[0].info["FOO"] == "hi"
        assert recs[0].info["NEG"] == (1, 2)
        assert recs[0].samples["S1"]["BAR"] == "hello"

    # 2) Multi-block TabixFile cached BGZF reads, spanning lines, repeated overlapping windows,
    #    and tell()/seek() cursor parity.
    bed = tmp_path / "multi_block.bed"
    pad = "x" * 100
    with open(bed, "w", encoding="utf-8") as fh:
        fh.write("#header comment\n")
        for i in range(2500):
            s = i * 50
            fh.write(f"chr1\t{s}\t{s + 40}\tr{i}_{pad}\n")
    bed_gz = pysamx.tabix_index(str(bed), preset="bed", force=True)
    with pysamx.TabixFile(bed_gz) as tbx:
        assert list(tbx.header) == ["#header comment"]
        # Repeated overlapping windows hit the BGZF block cache
        for i in range(40):
            w_start = i * 500
            w_end = w_start + 1200
            rows = list(tbx.fetch("chr1", w_start, w_end))
            assert len(rows) > 0
            for row in rows:
                parts = row.split("\t")
                assert parts[0] == "chr1"
                assert int(parts[2]) > w_start and int(parts[1]) < w_end
        # Full scan + tell()/seek() roundtrip
        it = tbx.fetch()
        first = next(it)
        assert first.startswith("chr1\t0\t40\tr0_")
        pos = tbx.tell()
        second = next(it)
        tbx.seek(pos)
        assert next(it) == second
        rest = list(it)
        assert len(rest) == 2498
        eof_pos = tbx.tell()
        tbx.seek(eof_pos)
        assert list(tbx.fetch()) == []

