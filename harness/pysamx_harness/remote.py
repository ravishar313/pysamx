"""Drive pysamx cross-platform build, verification, and benchmarks over SSH (e.g. Windows VM on helium).

Usage:
    PYTHONPATH=harness python -m pysamx_harness remote win [platform-check | bench ...]
    PYTHONPATH=harness python -m pysamx_harness platform-check [--with-bench] [--ft314-python ...]
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import platform
import re
import subprocess
import sys
import tarfile
import tempfile
import tomllib
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
HOSTS_FILE = REPO_ROOT / "harness" / "remote_hosts.toml"
METRICS_DIR = REPO_ROOT / "metrics"


def _platform_key() -> str:
    if sys.platform == "win32":
        return "windows"
    if sys.platform == "darwin":
        return "macos"
    return "linux"


def _normalize_for_hash(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _normalize_for_hash(v) for k, v in sorted(obj.items())}
    if isinstance(obj, list):
        return [_normalize_for_hash(v) for v in obj]
    if isinstance(obj, str):
        return obj.replace("\\", "/")
    return obj


def compute_parity_digests(large_dir: Path | None = None) -> dict[str, str]:
    """Compute OS-independent SHA-256 digests over all differential probes + optional large datasets."""
    import numpy as np
    import polars as pl
    import pysamx

    digests: dict[str, str] = {}
    diff_dir = REPO_ROOT / "tests" / "diff"
    data_dir = REPO_ROOT / "tests" / "data" / "small"

    # Disable host-specific upstream VCF cache during cross-OS parity digesting
    # so Linux, macOS, and Windows hash the exact same repo-contained corpus.
    prev_upstream_vcf = os.environ.get("PYSAMX_UPSTREAM_VCF")
    os.environ["PYSAMX_UPSTREAM_VCF"] = os.devnull
    try:
        for case_path in sorted(diff_dir.glob("**/diff_*.py")):
            source = case_path.read_text(encoding="utf-8")
            ns: dict[str, Any] = {}
            exec(compile(source, str(case_path), "exec"), ns)
            with tempfile.TemporaryDirectory(prefix="pysamx_pchk_") as td:
                res = ns["run_probe"](pysamx, data_dir, Path(td))
            # Normalize OS-specific absolute paths in filename fields to basenames / forward slashes
            norm = _normalize_for_hash(res)
            # Strip temporary workdir prefix if embedded in any string value
            raw = json.dumps(norm, sort_keys=True, separators=(",", ":"))
            raw = raw.replace(str(data_dir).replace("\\", "/"), "<DATA>")
            digests[f"small/{case_path.stem}"] = hashlib.sha256(raw.encode("utf-8")).hexdigest()[:16]
    finally:
        if prev_upstream_vcf is None:
            os.environ.pop("PYSAMX_UPSTREAM_VCF", None)
        else:
            os.environ["PYSAMX_UPSTREAM_VCF"] = prev_upstream_vcf

    if large_dir is None:
        cand = Path(r"C:\large") if sys.platform == "win32" else Path("/data/shared/samx-data/large")
        if cand.is_dir() and (cand / "chr20_2M.bam").is_file():
            large_dir = cand

    if large_dir is not None and (large_dir / "chr20_2M.bam").is_file():
        # 1. 2M-read BAM sequential scan digest
        h = hashlib.sha256()
        n = 0
        with pysamx.AlignmentFile(large_dir / "chr20_2M.bam", "rb") as f:
            for r in f:
                n += 1
                if n <= 50_000 or n % 500 == 0:
                    h.update(f"{r.query_name}:{r.flag}:{r.reference_start}:{r.mapping_quality}\n".encode())
        digests["large/chr20_2M_bam"] = f"{n}:{h.hexdigest()[:16]}"

        # 2. 12 GB indexed HG002 BAM: fetch + Arrow + NumPy coverage + pileup
        hg = large_dir / "HG002.GRCh38.300x_chr20.bam"
        if hg.is_file():
            with pysamx.AlignmentFile(hg, "rb") as f:
                reads = list(f.fetch("chr20", 30_000_000, 30_020_000))
                h2 = hashlib.sha256()
                for r in reads:
                    h2.update(f"{r.query_name}:{r.flag}:{r.reference_start}:{r.cigarstring}\n".encode())
                digests["large/hg002_fetch_20kb"] = f"{len(reads)}:{h2.hexdigest()[:16]}"

                df = pl.DataFrame(
                    f.fetch_arrow("chr20", 30_000_000, 30_020_000, columns=["qname", "pos", "mapq", "flag"])
                )
                digests["large/hg002_arrow_20kb"] = (
                    f"{df.height}:{df['pos'].sum()}:{df['mapq'].sum()}:{df['flag'].sum()}"
                )

                cov = f.count_coverage("chr20", 30_000_000, 30_020_000, as_numpy=True)
                digests["large/hg002_cov_20kb"] = hashlib.sha256(
                    np.ascontiguousarray(cov).tobytes()
                ).hexdigest()[:16]

                fa = large_dir / "chr20.fa"
                if not fa.is_file():
                    fa = large_dir / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
                if fa.is_file():
                    hp = hashlib.sha256()
                    cols = 0
                    for c in f.pileup(
                        "chr20", 30_000_000, 30_002_000, truncate=True, stepper="samtools", fastafile=fa
                    ):
                        cols += 1
                        hp.update(f"{c.reference_pos}:{c.nsegments}:{c.get_num_aligned()}\n".encode())
                    digests["large/hg002_pileup_2kb_baq"] = f"{cols}:{hp.hexdigest()[:16]}"

        # 3. Embedded-ref CRAM scan digest
        cram = large_dir / "chr20_2M.embed.cram"
        if cram.is_file():
            hc = hashlib.sha256()
            nc = 0
            with pysamx.AlignmentFile(cram, "rc") as f:
                for r in f:
                    nc += 1
                    if nc <= 25_000 or nc % 500 == 0:
                        hc.update(f"{r.flag}:{r.reference_start}:{r.mapping_quality}\n".encode())
                    if nc >= 100_000:
                        break
            digests["large/chr20_cram_100k"] = f"{nc}:{hc.hexdigest()[:16]}"

        # 4. FASTA faidx digest
        fa = large_dir / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
        if not fa.is_file():
            fa = large_dir / "chr20.fa"
        if fa.is_file():
            with pysamx.FastaFile(fa) as f:
                seq = f.fetch("chr20", 30_000_000, 30_010_000)
                digests["large/faidx_10kb"] = hashlib.sha256(seq.encode("ascii")).hexdigest()[:16]

        # 5. Fastx gzip digest
        fq = large_dir / "chr20_2M_1.fq.gz"
        if fq.is_file():
            hf = hashlib.sha256()
            nf = 0
            with pysamx.FastxFile(fq) as f:
                for rec in f:
                    nf += 1
                    if nf <= 10_000 or nf % 500 == 0:
                        hf.update(f"{rec.name}:{len(rec.sequence)}\n".encode())
                    if nf >= 100_000:
                        break
            digests["large/fastx_100k"] = f"{nf}:{hf.hexdigest()[:16]}"

    return digests


def add_platform_check_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--skip-cargo-test", action="store_true")
    parser.add_argument("--skip-pytest", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=None)
    parser.add_argument("--ft314-python", type=Path, default=None)
    parser.add_argument("--bench-json", type=Path, default=None, help="Optional perf JSON to summarize in platform record.")
    parser.add_argument("--out", type=Path, default=None)


def cmd_platform_check(args: argparse.Namespace) -> int:
    plat = _platform_key()
    out_path = args.out or (METRICS_DIR / "results" / f"{plat}.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    cargo_ok = True
    if not args.skip_cargo_test:
        cargo_cmd = (
            ["cargo", "test", "-p", "pysamx-core"]
            if sys.platform == "win32"
            else ["cargo", "test", "--workspace"]
        )
        p = subprocess.run(cargo_cmd, cwd=REPO_ROOT, check=False)
        cargo_ok = p.returncode == 0

    pytest_ok = True
    pytest_passed: int | None = None
    if not args.skip_pytest:
        p = subprocess.run(
            [sys.executable, "-m", "pytest", "-q"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        print(p.stdout, end="")
        if p.stderr:
            print(p.stderr, end="", file=sys.stderr)
        pytest_ok = p.returncode == 0
        m = re.search(r"(\d+)\s+passed", p.stdout)
        if m:
            pytest_passed = int(m.group(1))

    ft314_summary = "—"
    if args.ft314_python and args.ft314_python.is_file():
        probe = subprocess.run(
            [
                str(args.ft314_python),
                "-m",
                "pytest",
                "-q",
                "tests/test_canary.py",
                "tests/test_header_segment.py",
                "tests/test_alignment_file.py",
                "tests/test_pileup.py",
                "tests/test_seq_bgz_cli.py",
                "tests/test_tabix.py",
                "tests/test_variant_file.py",
                "tests/test_v01_integration.py",
                "tests/test_audit_regressions.py",
                "tests/test_parity_completion.py",
            ],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        m = re.search(r"(\d+)\s+passed", probe.stdout)
        m_skip = re.search(r"(\d+)\s+skipped", probe.stdout)
        gil_p = subprocess.run(
            [str(args.ft314_python), "-c", "import sys, pysamx; print(getattr(sys, '_is_gil_enabled', lambda: True)())"],
            capture_output=True,
            text=True,
            check=False,
        )
        gil_off = gil_p.returncode == 0 and gil_p.stdout.strip().endswith("False")
        if probe.returncode == 0 and m:
            skip_str = f", {m_skip.group(1)} skipped" if m_skip else ""
            ft314_summary = f"{m.group(1)} passed{skip_str} (gil={'False' if gil_off else 'True'})"
        else:
            ft314_summary = "fail"

    digests = compute_parity_digests(args.data_dir)

    # Compare against Linux reference digests if already present.
    parity_ok: bool | None = True
    linux_ref_path = METRICS_DIR / "results" / "linux.json"
    mismatches: dict[str, Any] = {}
    if plat != "linux" and linux_ref_path.is_file():
        ref_digests = json.loads(linux_ref_path.read_text(encoding="utf-8")).get("digests", {})
        for k, v in digests.items():
            if k in ref_digests and ref_digests[k] != v:
                mismatches[k] = {"got": v, "linux": ref_digests[k]}
        parity_ok = len(mismatches) == 0

    bench_summary = "—"
    if args.bench_json and args.bench_json.is_file():
        bd = json.loads(args.bench_json.read_text(encoding="utf-8"))
        ta = bd.get("track_a", {})
        parts: list[str] = []
        scan_d = ta.get("bam_scan_bare", {}).get("modes", {}).get("default", {})
        if scan_d.get("pysamx", {}).get("timing", {}).get("median"):
            ms = scan_d["pysamx"]["timing"]["median"] * 1000
            sp = scan_d.get("speedup")
            parts.append(f"scan={ms:.0f}ms" + (f" ({sp:.2f}×)" if sp else ""))
        cov_d = ta.get("count_coverage_100kb", {}).get("modes", {}).get("default", {})
        if cov_d.get("pysamx", {}).get("timing", {}).get("median"):
            ms = cov_d["pysamx"]["timing"]["median"] * 1000
            sp = cov_d.get("speedup")
            parts.append(f"cov={ms:.1f}ms" + (f" ({sp:.2f}×)" if sp else ""))
        if parts:
            bench_summary = ", ".join(parts)

    rec = {
        "platform": plat,
        "os": platform.platform(),
        "arch": platform.machine(),
        "python": sys.version.split()[0],
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "cargo_test_ok": cargo_ok,
        "pytest_ok": pytest_ok,
        "pytest_passed": pytest_passed,
        "ft314_summary": ft314_summary,
        "parity_ok": parity_ok,
        "mismatches": mismatches,
        "digests": digests,
        "bench_summary": bench_summary,
    }
    out_path.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} (cargo={cargo_ok}, pytest={pytest_passed}, parity_ok={parity_ok}, digests={len(digests)})")
    if mismatches:
        print(f"PARITY MISMATCHES: {json.dumps(mismatches, indent=2)}", file=sys.stderr)
    return 0 if (cargo_ok and pytest_ok and parity_ok is not False) else 1


# ---------------------------------------------------------------------------
# Remote SSH host driver (modeled on samx/harness/samx_harness/remote.py)
# ---------------------------------------------------------------------------


def _tree_files() -> list[str]:
    if (REPO_ROOT / ".git").exists():
        out = subprocess.run(
            ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=True,
        ).stdout
        return [f for f in out.decode().split("\0") if f and (REPO_ROOT / f).is_file()]
    skip_dirs = {".git", "target", ".venv", "__pycache__", ".pytest_cache", ".mypy_cache"}
    files: list[str] = []
    for p in REPO_ROOT.rglob("*"):
        if p.is_file() and not any(part in skip_dirs for part in p.parts) and p.suffix not in (".so", ".pyd"):
            files.append(str(p.relative_to(REPO_ROOT)))
    return files


def _make_tar(files: list[str]) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.PAX_FORMAT) as tf:
        for f in files:
            tf.add(REPO_ROOT / f, arcname=f, recursive=False)
    return buf.getvalue()


def _ssh(host: dict[str, Any], command: str, stdin: bytes | None = None, capture: bool = False) -> subprocess.CompletedProcess[bytes]:
    target = host["ssh"] if isinstance(host["ssh"], list) else [host["ssh"]]
    argv = ["ssh", "-o", "BatchMode=yes", *target, command]
    return subprocess.run(argv, input=stdin, capture_output=capture, check=False)


def sync_up(host: dict[str, Any]) -> None:
    data = _make_tar(_tree_files())
    if host.get("shell") == "posix":
        cmd = f"mkdir -p {host['dir']} && tar -xf - -C {host['dir']}"
    else:
        cmd = (
            f'powershell -NoProfile -Command "New-Item -ItemType Directory -Force \'{host["dir"]}\' | Out-Null"'
            f' && tar -xf - -C "{host["dir"]}"'
        )
    r = _ssh(host, cmd, stdin=data)
    if r.returncode != 0:
        raise SystemExit(f"sync to {host['ssh']} failed (rc={r.returncode})")


def fetch_back(host: dict[str, Any], rel_paths: list[str]) -> None:
    joined = " ".join(f'"{p}"' for p in rel_paths)
    if host.get("shell") == "posix":
        cmd = f"cd {host['dir']} && tar -cf - {joined} 2>/dev/null"
    else:
        cmd = f'tar -cf - -C "{host["dir"]}" {joined}'
    r = _ssh(host, cmd, capture=True)
    if r.stdout:
        with tarfile.open(fileobj=io.BytesIO(r.stdout), mode="r") as tf:
            tf.extractall(REPO_ROOT, filter="data")


def add_remote_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("host", help="Host entry name in harness/remote_hosts.toml (e.g. 'win').")
    parser.add_argument("command", nargs=argparse.REMAINDER, help="PowerShell/shell command to execute after sync.")


def cmd_remote(args: argparse.Namespace) -> int:
    if not HOSTS_FILE.is_file():
        print(f"Missing {HOSTS_FILE}; copy harness/remote_hosts.toml.example first.", file=sys.stderr)
        return 2
    hosts = tomllib.loads(HOSTS_FILE.read_text(encoding="utf-8"))
    if args.host not in hosts:
        print(f"Unknown host {args.host!r}; known: {', '.join(hosts)}", file=sys.stderr)
        return 2
    host = hosts[args.host]
    sync_up(host)
    remote_cmd = " ".join(args.command).lstrip("- ")
    if not remote_cmd:
        print("Synced tree cleanly.")
        return 0
    if host.get("shell") == "posix":
        wrapped = f"{host.get('prelude', 'true')} && cd {host['dir']} && {remote_cmd}"
    else:
        ps = f"{host.get('prelude', '')}; Set-Location '{host['dir']}'; {remote_cmd}; exit $LASTEXITCODE"
        wrapped = f'powershell -NoProfile -Command "{ps}"'
    r = _ssh(host, wrapped)
    return int(r.returncode)
