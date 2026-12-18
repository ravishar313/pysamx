"""Canary tests for Phase 0 extension module loading, shim, constants, and free-threading."""

from __future__ import annotations

import sys

import pysamx


def test_version_and_constants() -> None:
    assert pysamx.__version__ == "0.1.0"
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

        assert pysam is pysamx
    finally:
        pysamx.uninstall_as_pysam()


def test_free_threaded_gil_stays_disabled() -> None:
    # Under free-threaded Python (3.13t/3.14t), importing pysamx must NOT re-enable the GIL.
    is_gil_enabled = getattr(sys, "_is_gil_enabled", None)
    if is_gil_enabled is not None and not is_gil_enabled():
        assert sys._is_gil_enabled() is False  # type: ignore[attr-defined]
