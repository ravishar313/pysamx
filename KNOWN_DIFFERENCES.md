# Known Differences from `pysam 0.24.1`

Every deliberate behavioral difference between `pysamx` and `pysam 0.24.1` is documented here.

1. **No Cython `.pxd` C-ABI (`get_include()`, `get_libraries()`):** `pysamx` is compiled pure Rust (`samx-core` + `noodles`) with zero `libhts` C library dependency so it ships native Windows, macOS, and Linux wheels. Third-party Cython extensions that `cimport` `pysam`'s `htslib` structs cannot link against `pysamx`.
2. **Clean Python exceptions instead of C segfaults:** Operations that can trigger `SIGSEGV` in `pysam` (closing a handle mid-iteration, GC'ing a parent `AlignmentFile` while an iterator is live, corrupt tags/files, cross-thread handle misuse) raise standard catchable Python exceptions (`ValueError`, `OSError`).
3. **Multi-threaded I/O by default:** When `threads` is omitted on compressed BAM/CRAM/VCF files, `pysamx` defaults to `min(4, cores)` (matching `samx`) while keeping outputs identical. Pass `threads=1` for single-threaded parity benchmarking.
4. **Picklable records & `io.BytesIO` support:** `AlignedSegment`, `AlignmentHeader`, and `VariantRecord` support `pickle`, and file classes accept in-memory `io.BytesIO` / file-like objects in addition to filesystem paths.
5. **Jupyter-safe `samtools.*` CLI wrappers:** `samtools` subcommand wrappers invoke the bundled `samx` binary instead of redirecting process-global C `stdout` fd 1.
6. **`bcftools.*` CLI wrappers omitted:** `pysamx` implements full `VariantFile` (VCF/BCF) programmatically in Rust, but omits `pysam.bcftools.*` CLI wrappers until a standalone Rust `bcftools` exists.
7. **`__version__` / `__htslib_version__`:** `__version__` reports the `pysamx` version; `__samtools_version__` and `__htslib_version__` report `"1.25"` (matching `samx-core`).
