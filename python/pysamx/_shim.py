"""Reversible registration of pysam-compatible module namespaces."""

from __future__ import annotations

import sys
from types import ModuleType

_SUBMODULES = (
    "libchtslib",
    "libcalignmentfile",
    "libcalignedsegment",
    "libcfaidx",
    "libctabix",
    "libctabixproxies",
    "libcbcf",
    "libcsamfile",
    "libcutils",
    "libcbgzf",
    "libcvcf",
    "version",
    "Pileup",
    "libcsamtools",
    "libcbcftools",
    "samtools",
    "utils",
    "config",
)
_PREV_MODULES: dict[str, ModuleType | None] = {}
_INSTALLED = False


def install_as_pysam(compat_version: bool = False) -> None:
    """Install isolated shim modules; optionally advertise the target API version.

    pysamx's own namespace and version are never changed. Repeated installation
    keeps the original restoration snapshot and updates the advertised version.
    """
    global _INSTALLED
    import pysamx

    names = ("pysam", *(f"pysam.{s}" for s in _SUBMODULES))
    if not _INSTALLED:
        _PREV_MODULES.update({name: sys.modules.get(name) for name in names})
        _INSTALLED = True
    shim = ModuleType("pysam")
    shim.__dict__.update(
        {k: v for k, v in vars(pysamx).items() if not k.startswith("__")}
    )
    shim.__dict__.update(
        __version__="0.24.1" if compat_version else pysamx.__version__,
        __samtools_version__=pysamx.__samtools_version__,
        __htslib_version__=pysamx.__htslib_version__,
        __file__=pysamx.__file__,
        __path__=[],
        __all__=list(pysamx.__all__),
    )
    sys.modules["pysam"] = shim
    for sub in _SUBMODULES:
        module = ModuleType(f"pysam.{sub}")
        module.__dict__.update(
            {k: v for k, v in vars(shim).items() if not k.startswith("__")}
        )
        if sub == "config":
            module.__dict__.update(vars(pysamx.config))
        elif sub == "version":
            for key in ("__version__", "__samtools_version__", "__htslib_version__"):
                module.__dict__[key] = shim.__dict__[key]
        setattr(shim, sub, module)
        sys.modules[f"pysam.{sub}"] = module


def uninstall_as_pysam() -> None:
    """Restore every module slot touched by installation, including config."""
    global _INSTALLED
    if not _INSTALLED:
        return
    for name, previous in _PREV_MODULES.items():
        if previous is None:
            sys.modules.pop(name, None)
        else:
            sys.modules[name] = previous
    _PREV_MODULES.clear()
    _INSTALLED = False
