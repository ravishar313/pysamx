"""Unit & integration tests for Phase 1D: FastaFile, FastxFile, FastqProxy, BGZFile, CLI."""

from __future__ import annotations

import array
import gzip
import os
import shutil
import stat
import sys
from pathlib import Path

import pytest

from pysamx import _cli
from pysamx._cli import SAMTOOLS_COMMANDS, SamtoolsError, find_samx_binary
from pysamx._pysamx import BGZFile, FastaFile, FastqProxy, FastxFile

DATA_DIR = Path(__file__).resolve().parent / "data" / "small"
FAIDX_DIR = DATA_DIR / "faidx"
FASTQ_DIR = DATA_DIR / "fastq"
VIEW_DIR = DATA_DIR / "view"


# ---------------------------------------------------------------------------
# FastaFile
# ---------------------------------------------------------------------------


def test_fasta_basic_and_dunders() -> None:
    path = FAIDX_DIR / "multi.fa"
    with FastaFile(path) as fa:
        assert fa.filename == os.fsencode(path)
        assert fa.references == ["seq1", "seq2", "seq3", "seq4:with:colons", "seq5"]
        assert fa.lengths == [23, 33, 7, 20, 8]
        assert fa.nreferences == 5
        assert len(fa) == 5
        assert not fa.closed
        assert fa.is_open()
        assert "seq1" in fa
        assert "seq4:with:colons" in fa
        assert "missing" not in fa
        assert fa.get_reference_length("seq1") == 23
        assert fa.get_reference_length("seq2") == 33
        assert fa["seq1"] == "ACGTACGTACGTACGTACGTACG"
        assert fa["seq3"] == "GATTACA"
        assert fa["seq4:with:colons"] == "AACCGGTTAACCGGTTAACC"
        assert fa["seq5"] == "ACGUacgu"

        # 0-based half-open
        assert fa.fetch("seq1", 0, 5) == "ACGTA"
        assert fa.fetch("seq1", None, 5) == "ACGTA"
        assert fa.fetch("seq1", 5, None) == "CGTACGTACGTACGTACG"
        assert fa.fetch("seq1", 5, 5) == ""
        assert fa.fetch("seq1", 0, 999) == "ACGTACGTACGTACGTACGTACG"
        assert fa.fetch("seq1", 100, 200) == ""

        # 1-based inclusive region
        assert fa.fetch(region="seq1:1-5") == "ACGTA"
        assert fa.fetch(region="seq1:1-23") == "ACGTACGTACGTACGTACGTACG"
        assert fa.fetch(region="seq1") == "ACGTACGTACGTACGTACGTACG"
        assert fa.fetch(region="seq4:with:colons") == "AACCGGTTAACCGGTTAACC"
        assert fa.fetch(region="seq4:with:colons:1-5") == "AACCG"

    assert fa.closed
    assert not fa.is_open()
    with pytest.raises(ValueError):
        fa.fetch("seq1")
    with pytest.raises(ValueError):
        _ = fa.references
    with pytest.raises(ValueError):
        fa.get_reference_length("seq1")


def test_fasta_bytes_path_and_errors() -> None:
    path = FAIDX_DIR / "multi.fa"
    with FastaFile(os.fsencode(path)) as fa:
        assert fa.fetch("seq3") == "GATTACA"
        with pytest.raises(KeyError):
            fa.get_reference_length("nonexistent")
        with pytest.raises(KeyError):
            fa.fetch("nonexistent")
        with pytest.raises(KeyError):
            fa.fetch(region="nonexistent:1-5")
        with pytest.raises(ValueError):
            fa.fetch()
        with pytest.raises(ValueError):
            fa.fetch("seq1", -1, 5)
        with pytest.raises(ValueError):
            fa.fetch("seq1", 10, 5)
        with pytest.raises(ValueError):
            fa.fetch("seq1", 5, -1)

    with pytest.raises(FileNotFoundError):
        FastaFile("/definitely/does/not/exist.fa")


def test_fasta_bgzf_crlf_noeol_and_autobuild(tmp_path: Path) -> None:
    # Existing .fa.gz + .fai + .gzi
    with FastaFile(FAIDX_DIR / "multi.fa.gz") as fa:
        assert fa.fetch("seq1", 0, 10) == "ACGTACGTAC"
        assert fa.fetch(region="seq2:11-20") == "RYKMSWBDHV"

    with FastaFile(FAIDX_DIR / "big.fa.gz") as fa:
        assert fa.lengths == [120000, 90000]
        assert len(fa.fetch("big1", 50000, 51000)) == 1000
        assert fa.fetch("big2", 89990, 90000) == fa["big2"][-10:]

    # CRLF and no trailing newline
    with FastaFile(FAIDX_DIR / "crlf.fa") as fa:
        assert fa.fetch("seq1") == "ACGTACGTACGTACGTACGTACG"
        assert fa.fetch("seq2") == "ACGTNACGTNRYKMSWBDHVacgtnacgtnryk"

    with FastaFile(FAIDX_DIR / "noeol.fa") as fa:
        assert fa.references == ["x", "y"]
        assert fa.fetch("x") == "ACGTACGTACGTAC"
        assert fa.fetch("y") == "GGGG"

    # Auto-build missing .fai and .gzi
    plain_copy = tmp_path / "auto.fa"
    shutil.copy(FAIDX_DIR / "multi.fa", plain_copy)
    assert not (tmp_path / "auto.fa.fai").exists()
    with FastaFile(plain_copy) as fa:
        assert fa.fetch("seq3") == "GATTACA"
    assert (tmp_path / "auto.fa.fai").exists()

    gz_copy = tmp_path / "auto.fa.gz"
    shutil.copy(FAIDX_DIR / "multi.fa.gz", gz_copy)
    assert not (tmp_path / "auto.fa.gz.fai").exists()
    assert not (tmp_path / "auto.fa.gz.gzi").exists()
    with FastaFile(gz_copy) as fa:
        assert fa.fetch("seq1", 0, 10) == "ACGTACGTAC"
    assert (tmp_path / "auto.fa.gz.fai").exists()
    assert (tmp_path / "auto.fa.gz.gzi").exists()

    # Custom filepath_index / filepath_index_compressed: missing explicit index raises OSError
    # (matching pysam 0.24.1), while existing custom index paths open cleanly.
    custom_fai = tmp_path / "custom.fai"
    custom_gzi = tmp_path / "custom.gzi"
    gz_copy2 = tmp_path / "auto2.fa.gz"
    shutil.copy(FAIDX_DIR / "multi.fa.gz", gz_copy2)
    with pytest.raises(OSError):
        FastaFile(
            gz_copy2,
            filepath_index=custom_fai,
            filepath_index_compressed=custom_gzi,
        )
    shutil.copy(tmp_path / "auto.fa.gz.fai", custom_fai)
    shutil.copy(tmp_path / "auto.fa.gz.gzi", custom_gzi)
    with FastaFile(
        gz_copy2,
        filepath_index=custom_fai,
        filepath_index_compressed=custom_gzi,
    ) as fa:
        assert fa.fetch("seq3") == "GATTACA"


# ---------------------------------------------------------------------------
# FastxFile & FastqProxy
# ---------------------------------------------------------------------------


def test_fastx_fasta_and_fastq_plain_and_gz(tmp_path: Path) -> None:
    with FastxFile(FAIDX_DIR / "multi.fa") as fx:
        assert fx.filename == str(FAIDX_DIR / "multi.fa")
        assert fx.is_open()
        assert not fx.closed
        recs = list(fx)
    assert fx.closed
    assert not fx.is_open()
    assert len(recs) == 5
    assert isinstance(recs[0], FastqProxy)
    assert recs[0].name == "seq1"
    assert recs[0].comment == "first sequence"
    assert recs[0].sequence == "ACGTACGTACGTACGTACGTACG"
    assert recs[0].quality is None
    assert recs[0].get_quality_array() is None
    assert str(recs[0]) == ">seq1 first sequence\nACGTACGTACGTACGTACGTACG"
    assert recs[1].comment is None
    assert str(recs[1]) == ">seq2\nACGTNACGTNRYKMSWBDHVacgtnacgtnryk"
    assert recs[2].comment == "desc with  spaces\tand tab"

    # BGZF FASTA
    with FastxFile(FAIDX_DIR / "multi.fa.gz") as fx:
        gz_recs = [(r.name, r.comment, r.sequence) for r in fx]
    assert gz_recs == [(r.name, r.comment, r.sequence) for r in recs]

    # Plain gzip FASTA
    plain_gz = tmp_path / "plain.fa.gz"
    with gzip.open(plain_gz, "wb") as gz:
        gz.write((FAIDX_DIR / "multi.fa").read_bytes())
    with FastxFile(plain_gz) as fx:
        pgz_recs = [(r.name, r.comment, r.sequence) for r in fx]
    assert pgz_recs == gz_recs

    # CRLF FASTA
    with FastxFile(FAIDX_DIR / "crlf.fa") as fx:
        crlf_recs = [(r.name, r.comment, r.sequence) for r in fx]
    assert crlf_recs == gz_recs

    # FASTQ plain + multi-line + BGZF
    with FastxFile(FAIDX_DIR / "reads.fq") as fx:
        fq_recs = list(fx)
    assert len(fq_recs) == 3
    assert fq_recs[0].name == "read1"
    assert fq_recs[0].comment == "first read"
    assert fq_recs[0].sequence == "ACGTACGTACGT"
    assert fq_recs[0].quality == "IIIIHHHHGGGG"
    qa = fq_recs[0].get_quality_array()
    assert isinstance(qa, array.array)
    assert qa.typecode == "B"
    assert list(qa) == [40, 40, 40, 40, 39, 39, 39, 39, 38, 38, 38, 38]
    qa64 = fq_recs[0].get_quality_array(offset=64)
    assert list(qa64) == [ord(c) - 64 for c in "IIIIHHHHGGGG"]
    assert str(fq_recs[0]) == "@read1 first read\nACGTACGTACGT\n+\nIIIIHHHHGGGG"
    assert fq_recs[1].comment is None
    assert str(fq_recs[1]) == "@read2\nGATTACA\n+\n!!''##$"

    with FastxFile(FAIDX_DIR / "reads_ml.fq") as fx:
        ml = list(fx)
    assert len(ml) == 2
    assert ml[0].sequence == "ACGTACGTACGTACGT"
    assert ml[0].quality == "IIIIHHHHGGGGFFFF"

    with FastxFile(FAIDX_DIR / "reads.fq.gz") as fx:
        fq_gz = list(fx)
    assert [str(r) for r in fq_gz] == [str(r) for r in fq_recs]

    with pytest.raises(FileNotFoundError):
        FastxFile("/definitely/does/not/exist.fq")

    # Closed handle raises ValueError
    with pytest.raises(ValueError):
        next(fx)


# ---------------------------------------------------------------------------
# BGZFile
# ---------------------------------------------------------------------------


def test_bgzfile_roundtrip_seek_tell_and_modes(tmp_path: Path) -> None:
    p = tmp_path / "test.bgz"
    with BGZFile(p, "wb") as bgz:
        assert bgz.is_open()
        assert not bgz.closed
        assert bgz.write(b"hello\nworld\n") == 12
        assert bgz.tell() == 12
    assert bgz.closed
    assert not bgz.is_open()

    with pytest.raises(ValueError):
        bgz.write(b"nope")

    with BGZFile(p, "rb") as bgz:
        assert bgz.read(5) == b"hello"
        assert bgz.tell() == 5
        assert bgz.readline() == b""
        assert bgz.tell() == 6
        assert bgz.readline() == b"world"
        assert bgz.readline() == b""
        assert bgz.seek(0) == 0
        assert bgz.read() == b"hello\nworld\n"

    # Multi-block write with compression level, flush, virtual seek, and iteration
    big_p = tmp_path / "big.bgz"
    payload = b"ABCD" * 20000 + b"\nsecond line\n\nthird line\n"
    with BGZFile(big_p, "wb1") as bgz:
        assert bgz.write(payload) == len(payload)
        t_before = bgz.tell()
        assert t_before > 0
        bgz.flush()
        t_after = bgz.tell()
        assert t_after != t_before
        assert (t_after & 0xFFFF) == 0
        bgz.write(b"fourth\n")

    with BGZFile(big_p, "r") as bgz:
        lines = list(bgz)
        assert len(lines) == 5
        assert len(lines[0]) == 80000
        assert lines[1] == b"second line"
        assert lines[2] == b""
        assert lines[3] == b"third line"
        assert lines[4] == b"fourth"
        assert bgz.seek(0) == 0
        assert bgz.read(16) == b"ABCD" * 4
        voff = bgz.tell()
        assert bgz.read(1000) == b"ABCD" * 250
        assert bgz.seek(voff) == 0
        assert bgz.read(8) == b"ABCDABCD"

    # Seek to exact virtual offset written after flush
    with BGZFile(big_p, "r") as bgz:
        assert bgz.seek(t_after) == 0
        assert bgz.read() == b"fourth\n"

    # Level 0..9 modes
    for mode in ("w", "wb", "w0", "w6", "w9", "wb0", "wb9"):
        mp = tmp_path / f"mode_{mode}.bgz"
        with BGZFile(mp, mode) as bgz:
            bgz.write(b"ok\n")
        with BGZFile(mp, "r") as bgz:
            assert bgz.read() == b"ok\n"

    with pytest.raises(ValueError):
        BGZFile(tmp_path / "bad.bgz", "x")
    with pytest.raises(FileNotFoundError):
        BGZFile(tmp_path / "missing.bgz", "r")


# ---------------------------------------------------------------------------
# samtools CLI wrappers
# ---------------------------------------------------------------------------


def test_cli_commands_registered_and_run(tmp_path: Path) -> None:
    expected_cmds = {
        "view",
        "sort",
        "index",
        "flagstat",
        "idxstats",
        "stats",
        "depth",
        "coverage",
        "faidx",
        "fqidx",
        "dict",
        "merge",
        "fixmate",
        "markdup",
        "mpileup",
        "bedcov",
        "calmd",
        "cat",
        "collate",
        "consensus",
        "fastq",
        "fasta",
        "head",
        "quickcheck",
        "reheader",
        "split",
        "addreplacerg",
        "ampliconclip",
        "ampliconstats",
        "checksum",
        "cram_size",
        "depad",
        "flags",
        "import_",
        "phase",
        "reference",
        "reset",
        "samples",
        "targetcut",
        "tview",
        "bam2fq",
        "fillmd",
        "flag",
    }
    assert expected_cmds.issubset(SAMTOOLS_COMMANDS.keys())
    assert len(SAMTOOLS_COMMANDS) == 43

    bam = VIEW_DIR / "sorted.bam"
    assert find_samx_binary()

    fs = _cli.flagstat(str(bam))
    assert isinstance(fs, str)
    assert "in total" in fs

    fs_lines = _cli.flagstat(bam, split_lines=True)
    assert isinstance(fs_lines, list)
    assert len(fs_lines) > 5

    cnt = _cli.view("-c", str(bam))
    assert cnt.strip().isdigit()
    assert int(cnt.strip()) > 0

    out_txt = tmp_path / "flagstat.txt"
    assert _cli.flagstat(str(bam), save_stdout=out_txt) is None
    assert out_txt.read_text(encoding="utf-8") == fs

    # Binary stdout returns bytes
    raw_bam = _cli.view("-b", str(bam))
    assert isinstance(raw_bam, bytes)
    assert raw_bam[:2] == b"\x1f\x8b"

    # Aliases & special names
    flags_out = _cli.flags("0x1")
    flag_out = _cli.flag("0x1")
    assert flags_out == flag_out
    assert "PAIRED" in flags_out

    # Quickcheck on valid BAM and FASTQ fixture directory exists
    assert _cli.quickcheck(str(bam)) == ""
    assert (FASTQ_DIR / "pairs.bam").exists()

    # Non-zero exit raises SamtoolsError
    with pytest.raises(SamtoolsError) as exc:
        _cli.view("/nonexistent_file_for_test.bam")
    assert "returned with error" in str(exc.value)


def test_cli_env_override_and_missing(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    if sys.platform == "win32":
        fake = tmp_path / "fake_samx.cmd"
        fake.write_text("@echo off\r\necho fake_ok\r\n", encoding="utf-8")
    else:
        fake = tmp_path / "fake_samx"
        fake.write_text("#!/bin/sh\necho fake_ok\n", encoding="utf-8")
        fake.chmod(fake.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PYSAMX_SAMX_BIN", str(fake))
    assert find_samx_binary() == str(fake)
    assert _cli.flagstat("ignored").strip() == "fake_ok"
