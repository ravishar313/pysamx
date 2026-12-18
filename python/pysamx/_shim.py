"""Optional sys.modules shim allowing existing `import pysam` code to run against pysamx."""

from __future__ import annotations

import sys
from types import ModuleType

_PREV_PYSAM: ModuleType | None = None
_INSTALLED: bool = False


def install_as_pysam() -> None:
    """Register `pysamx` as `sys.modules['pysam']` (reversible via `uninstall_as_pysam`)."""
    global _PREV_PYSAM, _INSTALLED
    import pysamx

    if not _INSTALLED:
        _PREV_PYSAM = sys.modules.get("pysam")
        _INSTALLED = True
    sys.modules["pysam"] = pysamx


def uninstall_as_pysam() -> None:
    """Restore whatever `sys.modules['pysam']` was before `install_as_pysam()`."""
    global _PREV_PYSAM, _INSTALLED
    if not _INSTALLED:
        return
    if _PREV_PYSAM is None:
        sys.modules.pop("pysam", None)
    else:
        sys.modules["pysam"] = _PREV_PYSAM
    _PREV_PYSAM = None
    _INSTALLED = False
