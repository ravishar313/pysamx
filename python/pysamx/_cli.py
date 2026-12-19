"""Subprocess dispatcher for `pysam.<samtools_cmd>()` wrappers backed by `samx`."""

from __future__ import annotations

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
    cmd = [bin_path, cli_name, *str_args]

    if save_stdout is not None:
        out_path = os.fspath(save_stdout)
        with open(out_path, "wb") as fh:
            proc = subprocess.run(
                cmd,
                stdout=fh,
                stderr=subprocess.PIPE,
                check=False,
            )
        if proc.returncode != 0:
            stderr_text = proc.stderr.decode("utf-8", errors="replace")
            raise SamtoolsError(
                f"samtools {cli_name} returned with error {proc.returncode}: "
                f"stdout=, stderr={stderr_text}"
            )
        return None

    if not catch_stdout:
        proc = subprocess.run(
            cmd,
            stdout=None,
            stderr=subprocess.PIPE,
            check=False,
        )
        if proc.returncode != 0:
            stderr_text = proc.stderr.decode("utf-8", errors="replace")
            raise SamtoolsError(
                f"samtools {cli_name} returned with error {proc.returncode}: "
                f"stdout=, stderr={stderr_text}"
            )
        return None

    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if proc.returncode != 0:
        stdout_text = proc.stdout.decode("utf-8", errors="replace")
        stderr_text = proc.stderr.decode("utf-8", errors="replace")
        raise SamtoolsError(
            f"samtools {cli_name} returned with error {proc.returncode}: "
            f"stdout={stdout_text}, stderr={stderr_text}"
        )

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
