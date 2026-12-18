"""Upstream pysam v0.24.1 test suite runner executing against `pysamx.install_as_pysam()`.

Usage:
    PYTHONPATH=harness python -m pysamx_harness.upstream
    PYTHONPATH=harness python -m pysamx_harness.upstream --pattern AlignmentFile
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import textwrap
import urllib.request
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
LOCK_PATH = REPO_ROOT / "reference" / "lock.json"
PYSAM_VERSION = "0.24.1"
PYSAM_TARBALL_URL = (
    f"https://github.com/pysam-developers/pysam/archive/refs/tags/v{PYSAM_VERSION}.tar.gz"
)
DEFAULT_SHARED_CACHE = Path(f"/data/shared/pysamx-env/upstream-pysam-{PYSAM_VERSION}")


def reference_image() -> str:
    data = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    return str(data["image"])


def default_cache_dir() -> Path:
    parent = DEFAULT_SHARED_CACHE.parent
    if parent.is_dir() and os.access(parent, os.W_OK):
        return DEFAULT_SHARED_CACHE
    return Path(tempfile.gettempdir()) / f"pysamx-upstream-pysam-{PYSAM_VERSION}"


def _safe_extract_stripped(tar: tarfile.TarFile, dest: Path) -> None:
    """Safely extract a GitHub archive tarball stripping the top-level directory."""
    dest_resolved = dest.resolve()
    for member in tar.getmembers():
        parts = Path(member.name).parts
        if len(parts) <= 1:
            continue
        rel = Path(*parts[1:])
        target = (dest_resolved / rel).resolve()
        if dest_resolved not in target.parents and target != dest_resolved:
            raise ValueError(f"Refusing unsafe path traversal member: {member.name}")
        if member.isdir():
            target.mkdir(parents=True, exist_ok=True)
        elif member.isfile():
            target.parent.mkdir(parents=True, exist_ok=True)
            src = tar.extractfile(member)
            if src is None:
                continue
            with src, open(target, "wb") as out:
                shutil.copyfileobj(src, out)
            mode = member.mode & 0o777
            if mode:
                try:
                    os.chmod(target, mode)
                except OSError:
                    pass
        elif member.issym():
            # Skip symlinks pointing outside the extracted tree.
            link_target = Path(member.linkname)
            if link_target.is_absolute():
                continue
            resolved_link = (target.parent / link_target).resolve()
            if dest_resolved not in resolved_link.parents and resolved_link != dest_resolved:
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists() or target.is_symlink():
                target.unlink()
            os.symlink(member.linkname, target)


def ensure_upstream_source(cache_dir: Path, skip_download: bool = False) -> Path:
    """Download and extract pysam v0.24.1 source/tests into cache_dir if not cached."""
    tests_dir = cache_dir / "tests"
    if tests_dir.is_dir() and any(tests_dir.glob("*_test.py")):
        return cache_dir

    if skip_download:
        raise FileNotFoundError(
            f"Upstream pysam {PYSAM_VERSION} tests not found at {tests_dir} and --skip-download was set."
        )

    cache_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(prefix="pysam_v0241_", suffix=".tar.gz", delete=False) as tf:
        tmp_tar = Path(tf.name)
    try:
        print(f"Downloading {PYSAM_TARBALL_URL} ...", flush=True)
        urllib.request.urlretrieve(PYSAM_TARBALL_URL, tmp_tar)
        print(f"Extracting into {cache_dir} ...", flush=True)
        with tarfile.open(tmp_tar, "r:gz") as tar:
            _safe_extract_stripped(tar, cache_dir)
    finally:
        tmp_tar.unlink(missing_ok=True)

    if not tests_dir.is_dir():
        raise RuntimeError(f"Extraction succeeded but {tests_dir} was not found.")
    return cache_dir


def build_upstream_test_data(cache_dir: Path) -> dict[str, Any]:
    """Best-effort build of upstream small test data using the pinned Docker oracle."""
    if shutil.which("docker") is None:
        return {"status": "skipped", "reason": "docker not available"}

    image = reference_image()
    tests_dir = cache_dir / "tests"
    data_subdirs = [d for d in ("pysam_data", "tabix_data", "cbcf_data") if (tests_dir / d / "Makefile").is_file()]
    if not data_subdirs:
        return {"status": "skipped", "reason": "no upstream data Makefiles found"}

    # Check whether the oracle image can actually run `make` (and optionally `gcc`).
    probe = subprocess.run(
        ["docker", "run", "--rm", image, "sh", "-c", "command -v make && command -v samtools || true"],
        capture_output=True,
        text=True,
        check=False,
        timeout=30,
    )
    if probe.returncode != 0 or "make" not in probe.stdout:
        return {"status": "skipped", "reason": "make not present in pysamx-reference image"}

    results: dict[str, str] = {}
    for sub in data_subdirs:
        # Build inside Docker; ignore failures caused by missing C compilers / external tools.
        cmd = [
            "docker",
            "run",
            "--rm",
            "-v",
            f"{cache_dir}:/upstream",
            "-w",
            f"/upstream/tests/{sub}",
            image,
            "make",
            "-k",
        ]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=120)
            results[sub] = "ok" if proc.returncode == 0 else "partial_or_skipped"
        except subprocess.TimeoutExpired:
            results[sub] = "timeout"
        except Exception as exc:
            results[sub] = f"error:{exc}"
    return {"status": "done", "subdirs": results}


def _parse_pytest_counts(output: str) -> dict[str, int]:
    counts = {"passed": 0, "failed": 0, "errors": 0, "skipped": 0}
    # Scan lines from the bottom for pytest's short summary line (`=== ... in 1.23s ===`).
    for line in reversed(output.splitlines()):
        stripped = line.strip("= ").strip()
        if not stripped:
            continue
        if any(tok in stripped for tok in (" passed", " failed", " error", " skipped", "no tests ran")):
            for key, pat in (
                ("passed", r"(\d+)\s+passed"),
                ("failed", r"(\d+)\s+failed"),
                ("errors", r"(\d+)\s+errors?"),
                ("skipped", r"(\d+)\s+skipped"),
            ):
                m = re.search(pat, stripped)
                if m:
                    counts[key] = int(m.group(1))
            if sum(counts.values()) > 0 or "no tests ran" in stripped:
                break
    return counts


def _run_single_test_file(test_file: Path, tests_dir: Path, timeout_s: int) -> dict[str, Any]:
    """Run one upstream pytest file in an isolated subprocess with pysamx shimmed as pysam."""
    wrapper = textwrap.dedent(
        f"""
        import os, sys
        import pysamx
        pysamx.install_as_pysam()
        sys.path.insert(0, {str(tests_dir)!r})
        os.chdir({str(tests_dir)!r})
        import pytest
        raise SystemExit(pytest.main(["-q", "--tb=no", "--no-header", "-o", "addopts=", {str(test_file)!r}]))
        """
    )
    try:
        proc = subprocess.run(
            [sys.executable, "-c", wrapper],
            capture_output=True,
            text=True,
            check=False,
            timeout=timeout_s,
        )
        combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
        counts = _parse_pytest_counts(combined)
        status = "pass" if proc.returncode == 0 else ("skip" if proc.returncode == 5 else "fail")
        if proc.returncode < 0:
            status = f"signal({-proc.returncode})"
        return {
            "file": test_file.name,
            "status": status,
            "returncode": proc.returncode,
            **counts,
        }
    except subprocess.TimeoutExpired:
        return {
            "file": test_file.name,
            "status": "timeout",
            "returncode": -1,
            "passed": 0,
            "failed": 0,
            "errors": 1,
            "skipped": 0,
        }


def _print_summary_table(results: list[dict[str, Any]]) -> None:
    print("\n" + "=" * 78)
    print(f"{'Test File':<36} {'Status':<10} {'Pass':>6} {'Fail':>6} {'Err':>6} {'Skip':>6}")
    print("-" * 78)
    tot_p = tot_f = tot_e = tot_s = 0
    for r in results:
        print(
            f"{r['file']:<36} {r['status']:<10} "
            f"{r['passed']:>6} {r['failed']:>6} {r['errors']:>6} {r['skipped']:>6}"
        )
        tot_p += r["passed"]
        tot_f += r["failed"]
        tot_e += r["errors"]
        tot_s += r["skipped"]
    print("-" * 78)
    print(f"{'TOTAL':<36} {'':<10} {tot_p:>6} {tot_f:>6} {tot_e:>6} {tot_s:>6}")
    print("=" * 78)


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Cache directory for upstream pysam v0.24.1 source/tests.",
    )
    parser.add_argument(
        "--pattern",
        type=str,
        default=None,
        help="Substring filter for test filenames.",
    )
    parser.add_argument(
        "--files",
        nargs="*",
        default=None,
        help="Specific upstream test filenames to run (relative to tests/).",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=60,
        help="Per-file timeout in seconds (default: 60).",
    )
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Fail instead of downloading if upstream tests are not cached.",
    )
    parser.add_argument(
        "--skip-build-data",
        action="store_true",
        help="Skip attempting to compile small upstream test data via Docker.",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional path to write JSON summary report.",
    )


def run_upstream(args: argparse.Namespace) -> int:
    cache_dir = (args.cache_dir or default_cache_dir()).resolve()
    ensure_upstream_source(cache_dir, skip_download=args.skip_download)

    if not args.skip_build_data:
        build_info = build_upstream_test_data(cache_dir)
        print(f"Upstream test data build: {build_info}", flush=True)

    tests_dir = cache_dir / "tests"
    if args.files:
        test_files = [tests_dir / f for f in args.files if (tests_dir / f).is_file()]
    else:
        test_files = sorted(
            set(tests_dir.glob("*_test.py")) | set(tests_dir.glob("test_*.py"))
        )
    if args.pattern:
        test_files = [f for f in test_files if args.pattern in f.name]

    if not test_files:
        print(f"No matching upstream test files in {tests_dir}", file=sys.stderr)
        return 1

    print(f"Running {len(test_files)} upstream pysam {PYSAM_VERSION} test files ...", flush=True)
    results: list[dict[str, Any]] = []
    for tf in test_files:
        res = _run_single_test_file(tf, tests_dir, args.timeout)
        print(
            f"  [{res['status']:<7}] {res['file']} "
            f"(p={res['passed']} f={res['failed']} e={res['errors']} s={res['skipped']})",
            flush=True,
        )
        results.append(res)

    _print_summary_table(results)

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "pysam_version": PYSAM_VERSION,
            "cache_dir": str(cache_dir),
            "results": results,
            "totals": {
                "passed": sum(r["passed"] for r in results),
                "failed": sum(r["failed"] for r in results),
                "errors": sum(r["errors"] for r in results),
                "skipped": sum(r["skipped"] for r in results),
            },
        }
        args.json_out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {args.json_out}")

    # Return 0 if every executed file passed or cleanly skipped (no tests collected).
    any_fail = any(r["failed"] > 0 or r["errors"] > 0 or r["status"] not in ("pass", "skip") for r in results)
    return 1 if any_fail else 0


def cmd_upstream(args: argparse.Namespace) -> int:
    return run_upstream(args)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pysamx_harness.upstream",
        description=f"Run upstream pysam v{PYSAM_VERSION} pytest suite via pysamx.install_as_pysam().",
    )
    add_arguments(parser)
    return run_upstream(parser.parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
