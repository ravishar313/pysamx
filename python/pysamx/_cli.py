"""Subprocess dispatcher for `pysam.<samtools_cmd>()` wrappers backed by `samx`."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Callable


class SamtoolsError(RuntimeError):
    """Raised when a samtools CLI command exits with a non-zero status."""


_HELIUM_DEV_SAMX = Path("/data/shared/samx-env/target/main/release/samx")


def find_samx_binary() -> str:
    """Locate the `samx` executable in priority order."""
    exe = "samx.exe" if sys.platform == "win32" else "samx"
    bundled = Path(__file__).resolve().parent / "_bin" / exe
    if bundled.is_file() and os.access(bundled, os.X_OK):
        return str(bundled)

    env_bin = os.environ.get("PYSAMX_SAMX_BIN")
    if env_bin:
        env_path = Path(env_bin)
        if env_path.is_file() and os.access(env_path, os.X_OK):
            return str(env_path)

    which_bin = shutil.which("samx")
    if which_bin:
        return which_bin

    if _HELIUM_DEV_SAMX.is_file() and os.access(_HELIUM_DEV_SAMX, os.X_OK):
        return str(_HELIUM_DEV_SAMX)

    raise FileNotFoundError(
        "Could not locate `samx` binary. Checked bundled pysamx/_bin/samx, "
        "PYSAMX_SAMX_BIN, PATH, and /data/shared/samx-env/target/main/release/samx."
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


def _make_command(py_name: str, cli_name: str) -> Callable[..., Any]:
    def _cmd(
        *args: Any,
        catch_stdout: bool = True,
        save_stdout: str | os.PathLike[str] | None = None,
        split_lines: bool = False,
        raw: bool = False,
    ) -> str | bytes | list[str] | None:
        return _run_samtools(
            cli_name,
            args,
            catch_stdout=catch_stdout,
            save_stdout=save_stdout,
            split_lines=split_lines,
            raw=raw,
        )

    _cmd.__name__ = py_name
    _cmd.__qualname__ = py_name
    _cmd.__doc__ = f"Run `samtools {cli_name}` via `samx`."
    return _cmd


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

SAMTOOLS_COMMANDS: dict[str, Callable[..., Any]] = {
    py_name: _make_command(py_name, cli_name)
    for py_name, cli_name in _COMMAND_MAP.items()
}

globals().update(SAMTOOLS_COMMANDS)

__all__ = ["SamtoolsError", "find_samx_binary", "SAMTOOLS_COMMANDS", *SAMTOOLS_COMMANDS.keys()]
