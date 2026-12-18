"""Subprocess dispatcher for `pysam.<samtools_cmd>()` wrappers backed by `samx`."""

from __future__ import annotations


class SamtoolsError(RuntimeError):
    """Raised when a samtools CLI command exits with a non-zero status."""
