"""CLI entry point for differential verification against the pinned pysam 0.24.1 Docker oracle.

Usage:
    PYTHONPATH=harness python -m pysamx_harness run [pattern]
    PYTHONPATH=harness python -m pysamx_harness oracle-info
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
LOCK_PATH = REPO_ROOT / "reference" / "lock.json"


def _rewrite_mount_paths(script: str, workdir: Path) -> str:
    """Rewrite Docker /repo/ and /work/ prefixes in one pass so neither can match inside the other."""
    roots = {
        "/repo/": REPO_ROOT.as_posix() + "/",
        "/work/": workdir.as_posix() + "/",
    }
    return re.sub(r"/(?:repo|work)/", lambda m: roots[m.group(0)], script)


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
    upstream = Path("/data/shared/pysamx-env/upstream-pysam-0.24.1/tests/cbcf_data")
    if upstream.is_dir():
        cmd[3:3] = [
            "-v",
            f"{upstream}:/upstream-cbcf:ro",
            "-e",
            "PYSAMX_UPSTREAM_VCF=/upstream-cbcf",
        ]
    env = None
    if native_pysam is not None:
        env = os.environ.copy()
        env.update(
            PYSAMX_TARGET="pysam", PYSAMX_DATA=str(REPO_ROOT / "tests/data/small")
        )
        if upstream.is_dir():
            env["PYSAMX_UPSTREAM_VCF"] = str(upstream)
        # Docker probes use fixed mount points, including literal /work paths.
        # Resolve those paths in a single pass so paths like /home/runner/work/... are not rewritten twice.
        script = _rewrite_mount_paths(script, workdir)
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
    upstream = Path("/data/shared/pysamx-env/upstream-pysam-0.24.1/tests/cbcf_data")
    if upstream.is_dir():
        env["PYSAMX_UPSTREAM_VCF"] = str(upstream)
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
        for label in ("summary", "corpus_summary"):
            if label in actual:
                print(
                    f"{case_path.stem} {label}: {json.dumps(actual[label], sort_keys=True)}"
                )
        return True, f"PASS {case_path.relative_to(REPO_ROOT)}"

    def differences(left: Any, right: Any, path: str = "") -> list[str]:
        if left == right:
            return []
        if isinstance(left, dict) and isinstance(right, dict):
            rows = []
            for key in sorted(left.keys() | right.keys()):
                rows.extend(differences(left.get(key), right.get(key), f"{path}/{key}"))
                if len(rows) >= 20:
                    break
            return rows[:20]
        return [f"  {path}: pysam={str(left)[:180]!r}; pysamx={str(right)[:180]!r}"]

    return False, (
        f"FAIL {case_path.relative_to(REPO_ROOT)}\n"
        + "\n".join(differences(expected, actual))
    )


def cmd_oracle_info(_args: argparse.Namespace) -> int:
    image = reference_image()
    proc = subprocess.run(["docker", "run", "--rm", image], check=False)
    return proc.returncode


def cmd_run(args: argparse.Namespace) -> int:
    diff_dir = REPO_ROOT / "tests" / "diff"
    cases = sorted(diff_dir.glob("**/diff_*.py"))
    if args.pattern:
        cases = [c for c in cases if any(pattern in str(c) for pattern in args.pattern)]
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
    """Write and cross-read every format and its indexes in both directions."""
    # Both engines execute the same writer and reader. Expected records come
    # from the input before writing, so a shared roundtrip loss cannot pass.
    script = r"""
import json, os
from contextlib import ExitStack
from pathlib import Path
if os.environ['PYSAMX_TARGET'] == 'pysamx':
    import pysamx as mod
else:
    import pysam as mod
root = Path('/work/')
ref = '/repo/tests/data/small/mpileup/mpileup.ref.fa'
src_bam = '/repo/tests/data/small/mpileup/small.bam'
prefix = root / PREFIX

def alignment(r):
    return [r.query_name, r.flag, r.reference_id, r.reference_start,
            r.mapping_quality, r.cigarstring, r.query_sequence,
            list(r.query_qualities) if r.query_qualities is not None else None,
            r.get_tag('XI'), r.get_tag('XS')]

def variant(r):
    return [r.chrom, r.pos, r.ref, list(r.alts or ()), r.info['DP'],
            [[s, list(r.samples[s]['GT']), r.samples[s].phased]
             for s in r.samples]]

formats = [('bam', 'wb', 'rb', {}), ('sam', 'w', 'r', {}),
           ('cram', 'wc', 'rc', {'reference_filename': ref})]
variants = [('vcf.gz', 'wz', False), ('bcf', 'wb', True)]
if ACTION == 'write':
    expected = {}
    reads = []
    with mod.AlignmentFile(src_bam, 'rb') as src, ExitStack() as stack:
        writers = [stack.enter_context(mod.AlignmentFile(str(prefix)+'.'+ext,
                   mode, header=src.header, **kw)) for ext, mode, _, kw in formats]
        for idx, r in enumerate(src):
            r.set_tag('XI', idx)
            r.set_tag('XS', f'read_{idx}')
            reads.append(alignment(r))
            for writer in writers:
                writer.write(r)
    for ext, _, _, _ in formats:
        expected[ext] = reads
    payload = b'line1\nline2\nline3\n'
    with mod.BGZFile(str(prefix)+'.bgz', 'wb') as bgz:
        bgz.write(payload)
    expected['bgzf'] = payload.decode('ascii')
    rows = ['chr1\t0\t10\ta', 'chr1\t20\t30\tb', 'chr2\t5\t15\tc']
    for csi in (False, True):
        bed = str(prefix)+('.csi.bed' if csi else '.tbi.bed')
        Path(bed).write_text('\n'.join(rows)+'\n', encoding='ascii')
        mod.tabix_index(bed, preset='bed', force=True, csi=csi)
        expected['tabix_csi' if csi else 'tabix_tbi'] = [rows, rows[1:2], []]
    vcf = str(prefix)+'.vcf'
    Path(vcf).write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n'
        '##contig=<ID=chr2,length=10000>\n'
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n'
        'chr1\t10\t.\tA\tG\t50\tPASS\tDP=20\tGT\t0/1\t1|1\n'
        'chr1\t50\t.\tC\tT,A\t60\tPASS\tDP=30\tGT\t1|2\t0/0\n'
        'chr2\t25\t.\tG\tA\t40\tPASS\tDP=10\tGT\t1/1\t0|1\n',
        encoding='ascii')
    with mod.VariantFile(vcf) as src:
        records = list(src)
        original = [variant(r) for r in records]
        for ext, mode, csi in variants:
            path = str(prefix)+'.'+ext
            with mod.VariantFile(path, mode, header=src.header) as dst:
                for r in records:
                    dst.write(r)
            mod.tabix_index(path, preset='vcf', csi=csi, force=True)
            expected[ext] = [original, original[1:2], original[2:], []]
    result = expected
else:
    result = {}
    for ext, _, mode, kw in formats:
        with mod.AlignmentFile(str(prefix)+'.'+ext, mode, **kw) as src:
            result[ext] = [alignment(r) for r in src]
    with mod.BGZFile(str(prefix)+'.bgz', 'rb') as bgz:
        result['bgzf'] = bgz.read().decode('ascii')
    for kind in ('tbi', 'csi'):
        path = str(prefix)+'.'+kind+'.bed.gz'
        assert Path(path+'.'+kind).is_file(), path
        with mod.TabixFile(path, index=path+'.'+kind) as tb:
            result['tabix_'+kind] = [list(tb.fetch()), list(tb.fetch('chr1', 15, 35)),
                                     list(tb.fetch('chr1', 100, 110))]
    for ext, _, csi in variants:
        path = str(prefix)+'.'+ext
        assert Path(path+('.csi' if csi else '.tbi')).is_file(), path
        with mod.VariantFile(path) as vf:
            result[ext] = [[variant(r) for r in vf],
                          [variant(r) for r in vf.fetch('chr1', 20, 60)],
                          [variant(r) for r in vf.fetch('chr2')],
                          [variant(r) for r in vf.fetch('chr1', 100, 110)]]
print(json.dumps(result, sort_keys=True))
"""
    with tempfile.TemporaryDirectory(prefix="pysamx_xread_") as td:
        if sys.platform != "win32":
            os.chmod(td, 0o777)
        workdir = Path(td)

        def execute(target: str, action: str, prefix: str) -> dict[str, Any]:
            probe = f"ACTION={action!r}\nPREFIX={prefix!r}\n" + script
            if target == "pysam":
                return run_in_oracle(probe, workdir, args.native_pysam)
            probe = _rewrite_mount_paths(probe, workdir)
            return run_in_pysamx(probe, workdir)

        for writer, reader in (("pysamx", "pysam"), ("pysam", "pysamx")):
            expected = execute(writer, "write", "from_" + writer)
            actual = execute(reader, "read", "from_" + writer)
            for fmt in expected:
                if expected[fmt] != actual.get(fmt):
                    raise AssertionError(
                        f"cross-read {writer} -> {reader}: {fmt} mismatch"
                    )
            print(
                f"PASS cross-read {writer} -> {reader}: BAM, SAM, CRAM, BGZF, "
                "Tabix (TBI/CSI), VCF.gz (TBI), BCF (CSI), including indexed fetch"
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
    p_run.add_argument("pattern", nargs="*", default=[])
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
