"""CLI entry point for differential verification against the pinned pysam 0.24.1 Docker oracle.

Usage:
    PYTHONPATH=harness python -m pysamx_harness run [pattern]
    PYTHONPATH=harness python -m pysamx_harness oracle-info
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
LOCK_PATH = REPO_ROOT / "reference" / "lock.json"


def reference_image() -> str:
    data = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    return str(data["image"])


def run_in_oracle(script: str, workdir: Path) -> dict[str, Any]:
    """Execute a differential probe script against real pysam inside the pinned Docker image."""
    image = reference_image()
    cmd = [
        "docker",
        "run",
        "--rm",
        "-v",
        f"{REPO_ROOT}:/repo:ro",
        "-v",
        f"{workdir}:/work",
        "-w",
        "/work",
        "-e",
        "PYSAMX_TARGET=pysam",
        "-e",
        "PYSAMX_DATA=/repo/tests/data/small",
        image,
        "python",
        "-c",
        script,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Oracle exited {proc.returncode}:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


def run_in_pysamx(script: str, workdir: Path) -> dict[str, Any]:
    """Execute the exact same differential probe script against native pysamx."""
    env = os.environ.copy()
    env["PYSAMX_TARGET"] = "pysamx"
    env["PYSAMX_DATA"] = str(REPO_ROOT / "tests" / "data" / "small")
    proc = subprocess.run(
        [sys.executable, "-c", script],
        cwd=str(workdir),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"pysamx exited {proc.returncode}:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


def run_diff_file(case_path: Path) -> tuple[bool, str]:
    """Run a differential case file exporting `PROBE_SCRIPT` or `run_probe(mod, data_dir, tmpdir)`."""
    source = case_path.read_text(encoding="utf-8")
    runner_snippet = (
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "target = os.environ['PYSAMX_TARGET']\n"
        "if target == 'pysamx':\n"
        "    import pysamx as mod\n"
        "else:\n"
        "    import pysam as mod\n"
        "data_dir = Path(os.environ['PYSAMX_DATA'])\n"
        "work_dir = Path.cwd()\n"
        f"{source}\n"
        "res = run_probe(mod, data_dir, work_dir)\n"
        "print(json.dumps(res, sort_keys=True))\n"
    )
    with tempfile.TemporaryDirectory(prefix="pysamx_oracle_") as td_oracle, tempfile.TemporaryDirectory(
        prefix="pysamx_local_"
    ) as td_local:
        # Ensure Docker user can write into mounted workdir
        os.chmod(td_oracle, 0o777)
        expected = run_in_oracle(runner_snippet, Path(td_oracle))
        actual = run_in_pysamx(runner_snippet, Path(td_local))

    if expected == actual:
        return True, f"PASS {case_path.relative_to(REPO_ROOT)}"
    return (
        False,
        f"FAIL {case_path.relative_to(REPO_ROOT)}\n"
        f"  expected (pysam):  {json.dumps(expected, sort_keys=True)[:1000]}\n"
        f"  actual   (pysamx): {json.dumps(actual, sort_keys=True)[:1000]}",
    )


def cmd_oracle_info(_args: argparse.Namespace) -> int:
    image = reference_image()
    proc = subprocess.run(["docker", "run", "--rm", image], check=False)
    return proc.returncode


def cmd_run(args: argparse.Namespace) -> int:
    diff_dir = REPO_ROOT / "tests" / "diff"
    cases = sorted(diff_dir.glob("**/diff_*.py"))
    if args.pattern:
        cases = [c for c in cases if args.pattern in str(c)]
    if not cases:
        print("No differential cases found under tests/diff/", file=sys.stderr)
        return 1
    passed = 0
    failed = 0
    for case in cases:
        ok, msg = run_diff_file(case)
        print(msg)
        if ok:
            passed += 1
        else:
            failed += 1
    print(f"\nDifferential summary: {passed}/{passed + failed} passed")
    return 0 if failed == 0 else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="pysamx_harness")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_info = sub.add_parser("oracle-info", help="Print pinned reference pysam version")
    p_info.set_defaults(func=cmd_oracle_info)

    p_run = sub.add_parser("run", help="Run differential parity cases against Docker pysam")
    p_run.add_argument("pattern", nargs="?", default=None)
    p_run.set_defaults(func=cmd_run)

    ns = parser.parse_args(argv)
    return int(ns.func(ns))


if __name__ == "__main__":
    raise SystemExit(main())
