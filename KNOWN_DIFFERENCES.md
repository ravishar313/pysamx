# Known Differences from `pysam 0.24.1`

This document lists deliberate behavioral differences and unimplemented legacy/advanced `pysam 0.24.1` API surfaces in `pysamx`.

## Behavioral Differences

1. **No Cython `.pxd` C-ABI (`get_include()`, `get_libraries()`, `get_defines()`, `set_runtime_libraries()`):** `pysamx` is compiled with Rust/PyO3 (`samx-core` + `noodles`) with no system `libhts` dependency so it builds natively on Windows, macOS, Linux, and free-threaded Python. Third-party Cython extensions that `cimport` `pysam`'s `htslib` structs cannot link against `pysamx` (upstream `compile_test.py` and `linking_test.py` are out of scope).
2. **Clean Python exceptions instead of C segfaults:** Operations that can trigger `SIGSEGV` in `pysam` — explicitly closing a handle mid-iteration (e.g., exiting a `with` block or calling `af.close()` and then calling `next(it)`), opening a missing file or invalid mode in `BGZFile`, corrupt tags/files, or cross-thread handle misuse — raise standard catchable Python exceptions (`ValueError`, `FileNotFoundError`, `OSError`, `RuntimeError`). Iterators over temporary unclosed handles (e.g., `list(AlignmentFile(path).fetch(...))`) keep their parent handle alive and work just like `pysam`.
3. **Multi-threaded I/O by default:** When `threads` is omitted on compressed BAM/CRAM files, `pysamx` defaults to `min(4, cores)` (matching `samx`) while keeping outputs identical. Pass `threads=1` for single-threaded parity benchmarking.
4. **Picklable records & in-memory / cloud remote I/O:** `AlignedSegment`, `AlignmentHeader`, `FastqProxy`, `VariantHeader`, and `VariantRecord` support `pickle`. `AlignmentFile` and `VariantFile` accept `io.BytesIO`, Python file-like objects, OS file descriptors (`int` / `.fileno()`), and remote `http://`/`https://`/`s3://`/`gs://`/`htsget://` URLs via `samx-core` in addition to filesystem paths. Re-entrant calls into the same file handle from inside a file-like `read()`/`write()` callback raise `RuntimeError` instead of deadlocking.
5. **Jupyter-safe `samtools.*` CLI wrappers:** `samtools` subcommand wrappers invoke the `samx` binary (installed automatically via the `samx>=0.3.0` package dependency, or overridden via `PYSAMX_SAMX_BIN`, `pysamx/_bin/samx`, or `PATH`) instead of redirecting process-global C `stdout` fd 1.
6. **`bcftools.*` CLI wrappers omitted:** `pysamx` implements programmatic `VariantFile`/`VariantHeader`/`VariantRecord` (VCF/VCF.gz/BCF) in Rust, but omits `pysam.bcftools.*` / `py_bcftools` CLI wrappers until a standalone Rust `bcftools` exists (upstream `samtools_test.py` and `typechecking_test.py` import `pysam.bcftools` at module load; running `upstream --audit-blocked` with a test-only stub achieves 10/13 on `samtools_test.py`).
7. **Legacy deprecated `pysam.VCF` text parser omitted:** `pysamx` implements the modern `VariantFile` API and `TabixFile(..., parser=asVCF())` rather than `pysam`'s deprecated pre-`VariantFile` `pysam.VCF` / `VCFRecord` classes (which causes 92 setup errors + 1 failure in strict `tabix_test.py`; unblocking the modern `TestVCFFromVariantFile` subclasses via `upstream --audit-blocked` passes 46/46).
8. **Post-exhaustion `PileupColumn` lifetime:** `PileupColumn` owns cloned/shared alignment data (`Arc<Bam>`), so inspecting a saved `PileupColumn` after the iterator advances remains valid rather than raising `ValueError` or referencing stale C memory (accounts for the 2 failures in upstream `AlignmentFilePileup_test.py`).
9. **BGZF block boundary compression differences:** `pysamx` uses `libdeflate` (via `samx-core`) rather than `zlib`, so freshly compressed BGZF blocks can differ slightly in compressed byte length while remaining 100% RFC 1952 / SAMv1 BGZF-compliant and cross-readable by `htslib`/`pysam` (accounts for `TestDeNovoConstruction::testBAMWholeFile`).
10. **BCF / VCF representation edge cases:**
    - `noodles` encodes missing `String` FORMAT fields as `"."` in BCF, and some BCF missing INFO arrays (e.g., `gnomad.bcf`) can return `None` where `htslib` returns `(None,)` / `"."`.
    - Duplicate INFO keys in a BCF record keep the last value on read (matching text VCF; `pysam 0.24.1`'s getter exposes the first value).
    - Two upstream VCF header metadata edge cases (`20.vcf` and `21.vcf`) differ slightly on Flag `Number` representation.
11. **`__version__` / `__htslib_version__`:** `__version__` reports the `pysamx` version (`"0.1.0"`); pass `install_as_pysam(compat_version=True)` if downstream code checks `pysam.__version__ >= "0.20"`. `__samtools_version__` and `__htslib_version__` report `"1.25"` (matching `samx-core`).
12. **64-bit unsigned integer safety vs 32-bit `pysam` overflow:** `AlignedSegment` preserves exact values for `I`-type aux tags `>= 2^31` and 32-bit-overflowing synthetic CIGAR sums (e.g., `capwrap.sam`), whereas `pysam 0.24.1` wraps signed 32-bit integers to negative values.
13. **`VariantFile.fetch()` region extensions:** `region="chr1:200"` is parsed as an open-ended interval `[200, end]` and unbraced colon-containing contigs (e.g., `HLA-A*01:01`) are matched against header contigs first (matching `TabixFile`/`FastaFile`/htslib specs; `pysam 0.24.1` raises `IndexError` on these two forms).
14. **Header `@PG` trailing spaces:** `AlignmentHeader` preserves embedded tabs and trailing spaces in `@PG CL:` values (matching raw SAM lines; `pysam.AlignmentHeader.to_dict()` trims trailing spaces).
15. **Minor `TabixFile` / `BGZFile` differences:** `TabixFile.mode` returns `"r"` (`pysam 0.24.1` returns `None`); `BGZFile.rewind()` seeks to offset `0` in read mode; `BGZFile(..., fileobj=...)` is not supported (pass a path).

## Unimplemented `pysam` API Surfaces

The following legacy, internal, or htslib-specific `pysam 0.24.1` symbols are intentionally not implemented in `pysamx v0.1.0`:

- **Omitted top-level classes & helpers:** `VCF`, `VCFRecord`, `HFile`, `BaseIndex`, `BaseIterator`, `BCFIndex`, `BCFIterator`, `TabixIndex`, `NamedTupleProxy`, `GZIteratorHead`, `VariantContig`, `VariantMetadata`, `VariantHeaderMetadata`, `VariantHeaderRecords`, `bcftools`, `py_bcftools`, `py_samtools`, `samtools` (submodule object — individual commands are exported directly on `pysamx`), `utils`, `get_include`, `get_libraries`, `get_defines`, `set_runtime_libraries`, and deprecated samtools 0.1.x wrappers (`bamshuf`, `rmdup`, `pad2unpad`, `fqimport`). Note: Cython submodule names (`libcalignmentfile`, `libcbcf`, `libcvcf`, `libcbgzf`, `libcsamtools`, `libcbcftools`, `Pileup`, `version`, etc.) are shimmed into `sys.modules` when `pysamx.install_as_pysam()` is called.
- **Omitted attributes on shared classes:**
  - `AlignmentFile`: `add_hts_options`, `duplicate_filehandle`
  - `VariantFile`: `add_hts_options`, `duplicate_filehandle`, `open`
  - `VariantHeaderContigs`: `clear_header`, `remove_header`
  - `BGZFile`: `index`
  - `TabixFile`: `add_hts_options`, `category`, `check_truncation`, `compression`, `description`, `duplicate_filehandle`, `format`, `version`
  - `HTSFile`: serves as the common base type (`isinstance(af, HTSFile)`, `isinstance(vf, HTSFile)`, `isinstance(tb, HTSFile)` are all `True`), with file-operation methods defined on the concrete subclasses rather than on `HTSFile` itself.
