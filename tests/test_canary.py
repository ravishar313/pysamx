"""Canary tests for Phase 0 extension module loading, shim, constants, and free-threading."""

from __future__ import annotations

import importlib
import sys
import sysconfig
from types import ModuleType

import pysamx


def test_version_and_constants() -> None:
    assert pysamx.__version__ == "0.1.1"
    assert pysamx.__samtools_version__ == "1.25"
    assert pysamx.__htslib_version__ == "1.25"
    assert pysamx.CMATCH == 0
    assert pysamx.FUNMAP == 0x4


def test_verbosity_roundtrip() -> None:
    orig = pysamx.get_verbosity()
    prev = pysamx.set_verbosity(0)
    assert prev == orig
    assert pysamx.get_verbosity() == 0
    assert pysamx.set_verbosity(orig) == 0
    assert pysamx.get_verbosity() == orig


def test_install_as_pysam_shim() -> None:
    pysamx.install_as_pysam()
    try:
        import pysam  # type: ignore[import-not-found]

        assert pysam.AlignmentFile is pysamx.AlignmentFile
        assert pysam.__version__ == pysamx.__version__
        assert pysam.__file__ == pysamx.__file__
        for name in (
            "libcbgzf",
            "version",
            "libcalignmentfile",
            "libcbcf",
            "libcvcf",
            "Pileup",
            "libcsamtools",
            "libcbcftools",
        ):
            assert importlib.import_module(f"pysam.{name}") is getattr(pysam, name)
        assert pysam.version.__samtools_version__ == pysamx.__samtools_version__
    finally:
        pysamx.uninstall_as_pysam()


def test_free_threaded_gil_stays_disabled() -> None:
    # Under free-threaded Python (3.13t/3.14t), importing pysamx must NOT re-enable the GIL.
    is_gil_enabled = getattr(sys, "_is_gil_enabled", None)
    if sysconfig.get_config_var("Py_GIL_DISABLED") == 1:
        assert is_gil_enabled is not None
        assert is_gil_enabled() is False


def test_shim_version_and_module_restoration() -> None:
    names = ("pysam", "pysam.config", "pysam.version")
    saved = {name: sys.modules.get(name) for name in names}
    sentinels = {name: ModuleType(name) for name in names}
    sys.modules.update(sentinels)
    try:
        pysamx.install_as_pysam(compat_version=True)
        assert sys.modules["pysam"].__version__ == "0.24.1"
        assert pysamx.__version__ == "0.1.1"
        pysamx.install_as_pysam()
        assert sys.modules["pysam"].__version__ == "0.1.1"
        pysamx.uninstall_as_pysam()
        assert all(sys.modules[name] is value for name, value in sentinels.items())
    finally:
        pysamx.uninstall_as_pysam()
        for name, value in saved.items():
            if value is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = value


def test_cli_command_usage() -> None:
    for command in pysamx.SAMTOOLS_COMMANDS.values():
        assert callable(command.usage)
    assert "view" in pysamx.view.usage().lower()


def test_pysam_utility_aliases() -> None:
    assert pysamx.AlignedRead is pysamx.AlignedSegment
    assert issubclass(pysamx.AlignmentFile, pysamx.HTSFile)
    assert issubclass(pysamx.VariantFile, pysamx.HTSFile)
    assert issubclass(pysamx.TabixFile, pysamx.HTSFile)
    assert pysamx.parse_region(region="chr1:11-20") == ("chr1", 10, 20)
    assert pysamx.parse_region(reference="chr1", start=10, end=20) == ("chr1", 10, 20)
    saved = pysamx.get_encoding_error_handler()
    try:
        assert pysamx.set_encoding_error_handler("replace") == saved
        assert pysamx.get_encoding_error_handler() == "replace"
    finally:
        pysamx.set_encoding_error_handler(saved)
    from pathlib import Path

    with pysamx.AlignmentFile(
        Path(__file__).parent / "data/small/view/sorted.bam", "rb"
    ) as af:
        assert all(
            isinstance(item, pysamx.IndexStats) for item in af.get_index_statistics()
        )
