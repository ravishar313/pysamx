"""Subprocess dispatcher for `pysam.<samtools_cmd>()` wrappers backed by `samx`."""

from __future__ import annotations

import builtins
import os
import shutil
import subprocess
import sys
import sysconfig
from pathlib import Path
from typing import Any


class SamtoolsError(RuntimeError):
    """Raised when a samtools CLI command exits with a non-zero status."""


_HELIUM_DEV_SAMX = Path("/data/shared/samx-env/target/main/release/samx")


def find_samx_binary() -> str:
    """Locate the `samx` executable in priority order."""
    exe = "samx.exe" if sys.platform == "win32" else "samx"

    env_bin = os.environ.get("PYSAMX_SAMX_BIN")
    if env_bin:
        env_path = Path(env_bin)
        if env_path.is_file() and os.access(env_path, os.X_OK):
            return str(env_path)

    bundled = Path(__file__).resolve().parent / "_bin" / exe
    if bundled.is_file() and os.access(bundled, os.X_OK):
        return str(bundled)

    # Check the active Python environment's scripts/bin directory so direct
    # `/path/to/venv/bin/python` invocations find the `samx` wheel dependency
    # even without activating the virtualenv onto PATH.
    for candidate_dir in (Path(sys.executable).parent, Path(sysconfig.get_path("scripts") or "")):
        if str(candidate_dir):
            cand = candidate_dir / exe
            if cand.is_file() and os.access(cand, os.X_OK):
                return str(cand)

    which_bin = shutil.which("samx")
    if which_bin:
        return which_bin

    if _HELIUM_DEV_SAMX.is_file() and os.access(_HELIUM_DEV_SAMX, os.X_OK):
        return str(_HELIUM_DEV_SAMX)

    raise FileNotFoundError(
        "Could not locate `samx` binary. Checked PYSAMX_SAMX_BIN, bundled "
        "pysamx/_bin/samx, active Python scripts directory, PATH, and "
        "/data/shared/samx-env/target/main/release/samx."
    )


def _stringify_arg(arg: Any) -> str:
    if isinstance(arg, os.PathLike):
        arg = os.fspath(arg)
    if isinstance(arg, bytes):
        return arg.decode("utf-8")
    return str(arg)


_INDEX_VALUE_FLAGS = frozenset(
    ("-m", "--min-shift", "-o", "--output", "--output-file", "-@", "--threads")
)


def _check_index_input_exists(str_args: list[str]) -> None:
    """Match pysam's `libcutils._pysam_dispatch` pre-check for `samtools index`."""
    skip_next = False
    for arg in str_args:
        if skip_next:
            skip_next = False
            continue
        if arg.startswith("-"):
            if arg in _INDEX_VALUE_FLAGS:
                skip_next = True
            continue
        if "://" not in arg and arg != "-" and not os.path.exists(arg):
            raise OSError(f"No such file or directory: '{arg}'")
        break


_MAX_HTTP_FALLBACK_BYTES = 256 << 20
_MAX_HTTP_INDEX_BYTES = 64 << 20


def _download_capped(
    url: str, dst: Path, limit: int, headers: builtins.dict[str, str] | None = None
) -> int | None:
    import urllib.request

    req = urllib.request.Request(url, headers=headers or {})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            status: int = getattr(resp, "status", 200)
            if status != 200:
                return status
            total = 0
            with open(dst, "wb") as out:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > limit:
                        return None
                    out.write(chunk)
            return 200
    except OSError:
        return None


def _stage_non_range_http_args(str_args: list[str], tmp_dir: Path) -> list[str] | None:
    """If any HTTP(S) argument is served without byte-Range support (returns 200 to a
    Range request), stage it and any sibling index locally (bounded to 256 MiB)."""
    import urllib.parse

    rewritten = list(str_args)
    staged_any = False
    for idx, arg in enumerate(str_args):
        if not arg.startswith(("http://", "https://")):
            continue
        parsed = urllib.parse.urlsplit(arg)
        name = Path(parsed.path).name or f"input_{idx}.bam"
        local = tmp_dir / f"{idx}_{name}"
        status = _download_capped(
            arg, local, _MAX_HTTP_FALLBACK_BYTES, headers={"Range": "bytes=0-0"}
        )
        if status != 200:
            return None
        for ext in (".bai", ".csi", ".crai"):
            idx_url = urllib.parse.urlunsplit(
                (parsed.scheme, parsed.netloc, parsed.path + ext, parsed.query, parsed.fragment)
            )
            idx_local = tmp_dir / f"{idx}_{name}{ext}"
            if _download_capped(idx_url, idx_local, _MAX_HTTP_INDEX_BYTES) == 200:
                break
            if idx_local.exists():
                idx_local.unlink()
        rewritten[idx] = str(local)
        staged_any = True
    return rewritten if staged_any else None


def _run_samtools(
    cli_name: str,
    args: tuple[Any, ...],
    *,
    catch_stdout: bool = True,
    save_stdout: str | os.PathLike[str] | None = None,
    split_lines: bool = False,
    raw: bool = False,
) -> str | bytes | list[str] | None:
    del raw  # No output parsers are attached; stdout is always returned raw.
    str_args = [_stringify_arg(a) for a in args]
    if cli_name == "index" and str_args:
        _check_index_input_exists(str_args)

    bin_path = find_samx_binary()

    def _exec(exec_args: list[str]) -> subprocess.CompletedProcess[bytes]:
        cmd = [bin_path, cli_name, *exec_args]
        if save_stdout is not None:
            out_path = os.fspath(save_stdout)
            with open(out_path, "wb") as fh:
                return subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, check=False)
        if not catch_stdout:
            return subprocess.run(cmd, stdout=None, stderr=subprocess.PIPE, check=False)
        return subprocess.run(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False
        )

    proc = _exec(str_args)
    if proc.returncode != 0 and any(a.startswith(("http://", "https://")) for a in str_args):
        import tempfile

        with tempfile.TemporaryDirectory(prefix="pysamx-http-") as td:
            staged = _stage_non_range_http_args(str_args, Path(td))
            if staged is not None:
                retry = _exec(staged)
                if retry.returncode == 0:
                    proc = retry

    if proc.returncode != 0:
        stdout_text = (
            proc.stdout.decode("utf-8", errors="replace")
            if proc.stdout is not None
            else ""
        )
        stderr_text = proc.stderr.decode("utf-8", errors="replace")
        raise SamtoolsError(
            f"samtools {cli_name} returned with error {proc.returncode}: "
            f"stdout={stdout_text}, stderr={stderr_text}"
        )

    if save_stdout is not None or not catch_stdout:
        return None

    try:
        text = proc.stdout.decode("utf-8")
    except UnicodeDecodeError:
        if split_lines:
            raise
        return proc.stdout

    if split_lines:
        return text.splitlines()
    return text


class PysamDispatcher:
    """Callable samtools dispatcher compatible with pysam.utils imports."""

    def __init__(self, collection: str, dispatch: str, parsers: Any = None) -> None:
        self.collection = collection
        self.dispatch = dispatch
        self.parsers = parsers

    def __call__(
        self,
        *args: Any,
        catch_stdout: bool = True,
        save_stdout: str | os.PathLike[str] | None = None,
        split_lines: bool = False,
        raw: bool = False,
    ) -> str | bytes | list[str] | None:
        if self.collection != "samtools":
            raise NotImplementedError(
                f"{self.collection} commands are not implemented by samx"
            )
        return _run_samtools(
            self.dispatch,
            args,
            catch_stdout=catch_stdout,
            save_stdout=save_stdout,
            split_lines=split_lines,
            raw=raw,
        )

    def usage(self) -> str:
        """Return command help, accepting the non-zero exit used by samtools."""
        proc = subprocess.run(
            [find_samx_binary(), self.dispatch, "--help"],
            capture_output=True,
            check=False,
        )
        return (proc.stdout + proc.stderr).decode("utf-8", errors="replace")


class _SamtoolsCommand(PysamDispatcher):
    def __init__(self, py_name: str, cli_name: str) -> None:
        super().__init__("samtools", cli_name)
        self.__name__ = py_name
        self.__doc__ = f"Run samtools {cli_name} using samx."


_COMMAND_MAP: dict[str, str] = {
    "view": "view",
    "sort": "sort",
    "index": "index",
    "flagstat": "flagstat",
    "idxstats": "idxstats",
    "stats": "stats",
    "depth": "depth",
    "coverage": "coverage",
    "faidx": "faidx",
    "fqidx": "fqidx",
    "dict": "dict",
    "merge": "merge",
    "fixmate": "fixmate",
    "markdup": "markdup",
    "mpileup": "mpileup",
    "bedcov": "bedcov",
    "calmd": "calmd",
    "cat": "cat",
    "collate": "collate",
    "consensus": "consensus",
    "fastq": "fastq",
    "fasta": "fasta",
    "head": "head",
    "quickcheck": "quickcheck",
    "reheader": "reheader",
    "split": "split",
    "addreplacerg": "addreplacerg",
    "ampliconclip": "ampliconclip",
    "ampliconstats": "ampliconstats",
    "checksum": "checksum",
    "cram_size": "cram-size",
    "depad": "depad",
    "flags": "flags",
    "import_": "import",
    "phase": "phase",
    "reference": "reference",
    "reset": "reset",
    "samples": "samples",
    "targetcut": "targetcut",
    "tview": "tview",
    # Aliases
    "bam2fq": "bam2fq",
    "fillmd": "fillmd",
    "flag": "flag",
}

SAMTOOLS_COMMANDS: dict[str, _SamtoolsCommand] = {
    py_name: _SamtoolsCommand(py_name, cli_name)
    for py_name, cli_name in _COMMAND_MAP.items()
}

view = SAMTOOLS_COMMANDS["view"]
sort = SAMTOOLS_COMMANDS["sort"]
index = SAMTOOLS_COMMANDS["index"]
flagstat = SAMTOOLS_COMMANDS["flagstat"]
idxstats = SAMTOOLS_COMMANDS["idxstats"]
stats = SAMTOOLS_COMMANDS["stats"]
depth = SAMTOOLS_COMMANDS["depth"]
coverage = SAMTOOLS_COMMANDS["coverage"]
faidx = SAMTOOLS_COMMANDS["faidx"]
fqidx = SAMTOOLS_COMMANDS["fqidx"]
dict = SAMTOOLS_COMMANDS["dict"]
merge = SAMTOOLS_COMMANDS["merge"]
fixmate = SAMTOOLS_COMMANDS["fixmate"]
markdup = SAMTOOLS_COMMANDS["markdup"]
mpileup = SAMTOOLS_COMMANDS["mpileup"]
bedcov = SAMTOOLS_COMMANDS["bedcov"]
calmd = SAMTOOLS_COMMANDS["calmd"]
cat = SAMTOOLS_COMMANDS["cat"]
collate = SAMTOOLS_COMMANDS["collate"]
consensus = SAMTOOLS_COMMANDS["consensus"]
fastq = SAMTOOLS_COMMANDS["fastq"]
fasta = SAMTOOLS_COMMANDS["fasta"]
head = SAMTOOLS_COMMANDS["head"]
quickcheck = SAMTOOLS_COMMANDS["quickcheck"]
reheader = SAMTOOLS_COMMANDS["reheader"]
split = SAMTOOLS_COMMANDS["split"]
addreplacerg = SAMTOOLS_COMMANDS["addreplacerg"]
ampliconclip = SAMTOOLS_COMMANDS["ampliconclip"]
ampliconstats = SAMTOOLS_COMMANDS["ampliconstats"]
checksum = SAMTOOLS_COMMANDS["checksum"]
cram_size = SAMTOOLS_COMMANDS["cram_size"]
depad = SAMTOOLS_COMMANDS["depad"]
flags = SAMTOOLS_COMMANDS["flags"]
import_ = SAMTOOLS_COMMANDS["import_"]
phase = SAMTOOLS_COMMANDS["phase"]
reference = SAMTOOLS_COMMANDS["reference"]
reset = SAMTOOLS_COMMANDS["reset"]
samples = SAMTOOLS_COMMANDS["samples"]
targetcut = SAMTOOLS_COMMANDS["targetcut"]
tview = SAMTOOLS_COMMANDS["tview"]
bam2fq = SAMTOOLS_COMMANDS["bam2fq"]
fillmd = SAMTOOLS_COMMANDS["fillmd"]
flag = SAMTOOLS_COMMANDS["flag"]

__all__ = [
    "PysamDispatcher",
    "SamtoolsError",
    "find_samx_binary",
    "SAMTOOLS_COMMANDS",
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
]
