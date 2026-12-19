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


def run_in_oracle(
    script: str, workdir: Path, native_pysam: Path | None = None
) -> dict[str, Any]:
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
    env = None
    if native_pysam is not None:
        env = os.environ.copy()
        env.update(
            PYSAMX_TARGET="pysam", PYSAMX_DATA=str(REPO_ROOT / "tests/data/small")
        )
        # Docker probes use fixed mount points, including literal /work paths.
        # Resolve those paths before executing the identical probe natively.
        script = script.replace("/repo/", REPO_ROOT.as_posix() + "/")
        script = script.replace("/work/", workdir.as_posix() + "/")
        cmd = [str(native_pysam), "-c", script]
        version = subprocess.run(
            [str(native_pysam), "-c", "import pysam; print(pysam.__version__)"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        if version != "0.24.1":
            raise RuntimeError(f"Native oracle must be pysam 0.24.1, found {version}")
    proc = subprocess.run(
        cmd, cwd=workdir, env=env, capture_output=True, text=True, check=False
    )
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


def run_diff_file(
    case_path: Path, native_pysam: Path | None = None
) -> tuple[bool, str]:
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
    with (
        tempfile.TemporaryDirectory(prefix="pysamx_oracle_") as td_oracle,
        tempfile.TemporaryDirectory(prefix="pysamx_local_") as td_local,
    ):
        # Ensure Docker user can write into mounted workdir
        os.chmod(td_oracle, 0o777)
        expected = run_in_oracle(runner_snippet, Path(td_oracle), native_pysam)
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
        ok, msg = run_diff_file(case, args.native_pysam)
        print(msg)
        if ok:
            passed += 1
        else:
            failed += 1
    print(f"\nDifferential summary: {passed}/{passed + failed} passed")
    return 0 if failed == 0 else 1


def cmd_cross_read(args: argparse.Namespace) -> int:
    """Bidirectional cross-read verification: pysamx-written BAM/SAM/CRAM/BGZ read by Docker pysam 0.24.1 and vice versa."""
    import pysamx

    src_bam = REPO_ROOT / "tests" / "data" / "small" / "mpileup" / "small.bam"
    ref_fa = REPO_ROOT / "tests" / "data" / "small" / "mpileup" / "mpileup.ref.fa"
    with tempfile.TemporaryDirectory(prefix="pysamx_xread_") as td:
        os.chmod(td, 0o777)
        td_path = Path(td)
        out_bam = td_path / "from_pysamx.bam"
        out_sam = td_path / "from_pysamx.sam"
        out_cram = td_path / "from_pysamx.cram"
        out_bgz = td_path / "from_pysamx.bgz"

        # 1. Write BAM, SAM, CRAM, BGZ with pysamx (modifying tags on each read)
        records_expected = []
        with pysamx.AlignmentFile(src_bam, "rb") as src:
            hdr = src.header
            with (
                pysamx.AlignmentFile(out_bam, "wb", header=hdr) as wb,
                pysamx.AlignmentFile(out_sam, "w", header=hdr) as ws,
                pysamx.AlignmentFile(
                    out_cram, "wc", header=hdr, reference_filename=ref_fa
                ) as wc,
            ):
                for idx, read in enumerate(src):
                    r = read.copy()
                    r.set_tag("XI", idx)
                    r.set_tag("XS", f"read_{idx}")
                    wb.write(r)
                    ws.write(r)
                    wc.write(r)
                    records_expected.append(
                        [
                            r.query_name,
                            r.flag,
                            r.reference_id,
                            r.reference_start,
                            r.mapping_quality,
                            r.cigarstring,
                            r.query_sequence,
                            list(r.query_qualities)
                            if r.query_qualities is not None
                            else None,
                            r.get_tag("XI"),
                            r.get_tag("XS"),
                        ]
                    )
        with pysamx.BGZFile(out_bgz, "wb") as bgz:
            bgz.write(b"line1\nline2\nline3\n")

        # 2. Read all 4 pysamx-written files inside Docker pysam 0.24.1 AND write back from pysam 0.24.1
        oracle_script = """
import json, pysam
from pathlib import Path

ref = Path('/repo/tests/data/small/mpileup/mpileup.ref.fa')
def dump(path, mode, **kw):
    out = []
    with pysam.AlignmentFile(str(path), mode, **kw) as f:
        for r in f:
            out.append([
                r.query_name, r.flag, r.reference_id, r.reference_start,
                r.mapping_quality, r.cigarstring, r.query_sequence,
                list(r.query_qualities) if r.query_qualities is not None else None,
                r.get_tag('XI'), r.get_tag('XS'),
            ])
    return out

bam_recs = dump('/work/from_pysamx.bam', 'rb')
sam_recs = dump('/work/from_pysamx.sam', 'r')
cram_recs = dump('/work/from_pysamx.cram', 'rc', reference_filename=str(ref))
with pysam.BGZFile('/work/from_pysamx.bgz', 'rb') as bgz:
    bgz_data = bgz.read().decode('ascii')

# Write BAM + CRAM from real pysam 0.24.1 for pysamx to read back
with pysam.AlignmentFile('/work/from_pysamx.bam', 'rb') as src:
    with pysam.AlignmentFile('/work/from_pysam.bam', 'wb', template=src) as ob, \
         pysam.AlignmentFile('/work/from_pysam.cram', 'wc', template=src, reference_filename=str(ref)) as oc:
        for r in src:
            ob.write(r)
            oc.write(r)

print(json.dumps({
    'bam_match': bam_recs == sam_recs,
    'cram_match': cram_recs == bam_recs,
    'n_recs': len(bam_recs),
    'bam_recs': bam_recs,
    'bgz_data': bgz_data,
}))
"""
        oracle_res = run_in_oracle(oracle_script, td_path, args.native_pysam)
        assert oracle_res["bam_match"], "pysam 0.24.1 BAM vs SAM mismatch"
        assert oracle_res["cram_match"], "pysam 0.24.1 CRAM vs BAM mismatch"
        assert oracle_res["bam_recs"] == records_expected, (
            "pysam 0.24.1 readback != pysamx written"
        )
        assert oracle_res["bgz_data"] == "line1\nline2\nline3\n", (
            f"BGZ mismatch: {oracle_res['bgz_data']!r}"
        )

        # 3. Read real pysam-written BAM & CRAM back with pysamx
        for fname, mode, kw in [
            (td_path / "from_pysam.bam", "rb", {}),
            (td_path / "from_pysam.cram", "rc", {"reference_filename": ref_fa}),
        ]:
            readback = []
            with pysamx.AlignmentFile(fname, mode, **kw) as f:
                for r in f:
                    readback.append(
                        [
                            r.query_name,
                            r.flag,
                            r.reference_id,
                            r.reference_start,
                            r.mapping_quality,
                            r.cigarstring,
                            r.query_sequence,
                            list(r.query_qualities)
                            if r.query_qualities is not None
                            else None,
                            r.get_tag("XI"),
                            r.get_tag("XS"),
                        ]
                    )
            assert readback == records_expected, (
                f"pysamx readback failed for {fname.name}"
            )

        print(
            f"PASS cross-read: {len(records_expected)} records × (BAM, SAM, CRAM) + BGZF "
            "100% bidirectional parity with pysam 0.24.1"
        )
    return 0


def main(argv: list[str] | None = None) -> int:
    from pysamx_harness import bench, remote, upstream

    parser = argparse.ArgumentParser(prog="pysamx_harness")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_info = sub.add_parser("oracle-info", help="Print pinned reference pysam version")
    p_info.set_defaults(func=cmd_oracle_info)

    p_run = sub.add_parser(
        "run", help="Run differential parity cases against Docker pysam"
    )
    p_run.add_argument("pattern", nargs="?", default=None)
    p_run.add_argument(
        "--native-pysam",
        type=Path,
        help="Python with native pysam==0.24.1 (no Docker).",
    )
    p_run.set_defaults(func=cmd_run)

    p_xread = sub.add_parser(
        "cross-read", help="Run bidirectional cross-read against Docker pysam"
    )
    p_xread.add_argument(
        "--native-pysam",
        type=Path,
        help="Python with native pysam==0.24.1 (no Docker).",
    )
    p_xread.set_defaults(func=cmd_cross_read)

    p_bench = sub.add_parser(
        "bench", help="Run head-to-head benchmarks against Docker pysam"
    )
    bench.add_arguments(p_bench)
    p_bench.set_defaults(func=bench.cmd_bench)

    p_up = sub.add_parser(
        "upstream",
        help="Run upstream pysam v0.24.1 pytest suite via install_as_pysam()",
    )
    upstream.add_arguments(p_up)
    p_up.set_defaults(func=upstream.cmd_upstream)

    p_pchk = sub.add_parser(
        "platform-check",
        help="Run native platform tests + cross-platform parity digests",
    )
    remote.add_platform_check_arguments(p_pchk)
    p_pchk.set_defaults(func=remote.cmd_platform_check)

    p_rem = sub.add_parser(
        "remote", help="Sync tree and run a command on a remote host (e.g. Windows VM)"
    )
    remote.add_remote_arguments(p_rem)
    p_rem.set_defaults(func=remote.cmd_remote)

    ns = parser.parse_args(argv)
    return int(ns.func(ns))


if __name__ == "__main__":
    raise SystemExit(main())
