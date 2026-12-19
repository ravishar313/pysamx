"""End-to-end Phase 1 (v0.1.0) integration, pickling, concurrency, and safety tests."""

from __future__ import annotations

import concurrent.futures
import pickle
import sys
import sysconfig
from pathlib import Path

import pysamx
import pytest

DATA = Path(__file__).parent / "data" / "small"


def test_top_level_exports_and_pileup_wiring() -> None:
    bam_path = DATA / "mpileup" / "small.bam"
    fa_path = DATA / "mpileup" / "mpileup.ref.fa"
    with pysamx.FastaFile(fa_path) as fa, pysamx.AlignmentFile(bam_path, "rb") as bam:
        cols = list(
            bam.pileup("17", 20, 30, truncate=True, stepper="samtools", fastafile=fa)
        )
        assert len(cols) > 0
        for col in cols:
            assert 20 <= col.reference_pos < 30
            assert col.reference_name == "17"
            for pr in col.pileups:
                assert pr.alignment.query_name is not None


def test_top_level_pickle_roundtrip_without_monkeypatch() -> None:
    bam_path = DATA / "view" / "sorted.bam"
    with pysamx.AlignmentFile(bam_path, "rb") as bam:
        hdr = bam.header
        reads = list(bam.head(10))

    hdr2 = pickle.loads(pickle.dumps(hdr))
    assert hdr2.to_dict() == hdr.to_dict()

    for r in reads:
        r2 = pickle.loads(pickle.dumps(r))
        assert r2.query_name == r.query_name
        assert r2.flag == r.flag
        assert r2.reference_start == r.reference_start
        assert r2.cigartuples == r.cigartuples
        assert r2.query_sequence == r.query_sequence
        assert r2.get_tags() == r.get_tags()


def test_top_level_cli_wrappers() -> None:
    bam_path = DATA / "view" / "sorted.bam"
    out = pysamx.flagstat(str(bam_path))
    assert "QC-passed reads" in out
    count = pysamx.view("-c", str(bam_path))
    assert int(count.strip()) > 0


def test_multithreaded_concurrent_reads_and_free_threading() -> None:
    bam_path = DATA / "mpileup" / "small.bam"

    def worker(idx: int) -> tuple[int, int]:
        with pysamx.AlignmentFile(bam_path, "rb", threads=1) as bam:
            n_reads = sum(1 for _ in bam.fetch("17", 0, 1000))
            n_cols = sum(1 for _ in bam.pileup("17", 20, 100, truncate=True))
            return (n_reads, n_cols)

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        results = list(ex.map(worker, range(16)))
    assert len(set(results)) == 1
    assert results[0][0] > 0 and results[0][1] > 0

    is_gil_enabled = getattr(sys, "_is_gil_enabled", None)
    if sysconfig.get_config_var("Py_GIL_DISABLED") == 1:
        assert is_gil_enabled is not None
        assert is_gil_enabled() is False


def test_segfault_triggers_raise_clean_exceptions(tmp_path: Path) -> None:
    bam_path = DATA / "view" / "sorted.bam"
    bam = pysamx.AlignmentFile(bam_path, "rb")
    it = bam.fetch("ref1", 0, 100)
    bam.close()
    with pytest.raises(ValueError):
        bam.fetch("ref1", 0, 100)
    with pytest.raises(ValueError):
        next(it)

    with pytest.raises(FileNotFoundError):
        pysamx.BGZFile(tmp_path / "does_not_exist.gz", "rb")
    with pytest.raises(ValueError):
        pysamx.BGZFile(tmp_path / "x.gz", "invalid_mode")
