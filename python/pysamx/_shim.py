"""Optional sys.modules shim allowing existing `import pysam` code to run against pysamx."""

from __future__ import annotations

import sys
from types import ModuleType

_SUBMODULES: tuple[str, ...] = (
    "libchtslib",
    "libcalignmentfile",
    "libcalignedsegment",
    "libcfaidx",
    "libctabix",
    "libctabixproxies",
    "libcbcf",
    "libcsamfile",
    "libcutils",
    "samtools",
    "utils",
)

_SHIM_NAMES: tuple[str, ...] = ("pysam", *(f"pysam.{s}" for s in _SUBMODULES))

_PREV_MODULES: dict[str, ModuleType | None] = {}
_INSTALLED: bool = False


def install_as_pysam() -> None:
    """Register `pysamx` as `sys.modules['pysam']` and its standard submodules."""
    global _INSTALLED
    import pysamx

    if not _INSTALLED:
        _PREV_MODULES.clear()
        for name in _SHIM_NAMES:
            _PREV_MODULES[name] = sys.modules.get(name)
        _INSTALLED = True
    for name in _SHIM_NAMES:
        sys.modules[name] = pysamx
    sys.modules["pysam.config"] = pysamx.config
    for sub in _SUBMODULES:
        setattr(pysamx, sub, pysamx)


def uninstall_as_pysam() -> None:
    """Restore whatever `sys.modules['pysam*']` entries existed before `install_as_pysam()`."""
    global _INSTALLED
    if not _INSTALLED:
        return
    import pysamx

    for sub in _SUBMODULES:
        if getattr(pysamx, sub, None) is pysamx:
            delattr(pysamx, sub)
    sys.modules.pop("pysam.config", None)
    for name, prev in _PREV_MODULES.items():
        if prev is None:
            sys.modules.pop(name, None)
        else:
            sys.modules[name] = prev
    _PREV_MODULES.clear()
    _INSTALLED = False
