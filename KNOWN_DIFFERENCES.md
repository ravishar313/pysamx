# Known Differences from `pysam 0.24.1`

This document lists all deliberate behavioral differences, edge-case divergences, and unimplemented `pysam 0.24.1` API surfaces in `pysamx v0.1.0`.

## Behavioral Differences

1. **No Cython `.pxd` C-ABI (`get_include()`, `get_libraries()`, `get_defines()`, `set_runtime_libraries()`):** `pysamx` is compiled with Rust/PyO3 (`samx-core` + `noodles`) with no system `libhts` dependency so it builds natively on Windows, macOS, Linux, and free-threaded Python. Third-party Cython extensions that `cimport` `pysam`'s `htslib` structs cannot link against `pysamx` (upstream `compile_test.py` and `linking_test.py` are out of scope).
2. **Clean Python exceptions instead of C segfaults:** Operations that can trigger `SIGSEGV` in `pysam` — explicitly closing a handle mid-iteration (e.g., exiting a `with` block or calling `af.close()` and then calling `next(it)`), opening a missing file or invalid mode in `BGZFile`, corrupt BAM/BCF/index files, or cross-thread misuse — raise standard catchable Python exceptions (`ValueError`, `FileNotFoundError`, `OSError`, `RuntimeError`). Iterators over temporary unclosed handles (e.g., `list(AlignmentFile(path).fetch(...))`) keep their parent handle alive and work just like `pysam`.
3. **Free-threaded `3.14t` concurrent mutation safety:** File handles, iterators, pileup columns, and row proxies are `Send + Sync` and safe across threads with the GIL disabled. Concurrently mutating the *same* `AlignedSegment` object from multiple threads simultaneously raises a safe `RuntimeError: Already borrowed` rather than racing or crashing.
4. **Multi-threaded I/O by default:** When `threads` is omitted on compressed BAM/CRAM files, `pysamx` defaults to `min(4, cores)` (matching `samx`) while keeping outputs identical. Pass `threads=1` for single-threaded parity benchmarking.
5. **Picklable records & in-memory / cloud remote I/O:** `AlignedSegment`, `AlignmentHeader`, `FastqProxy`, `VariantHeader`, and `VariantRecord` support `pickle`. `AlignmentFile` and `VariantFile` accept `io.BytesIO`, Python file-like objects, OS file descriptors (`int` / `.fileno()`), and remote `http://`/`https://`/`s3://`/`gs://`/`htsget://` URLs via `samx-core`.
   - Re-entrant calls into the same handle from inside a file-like `read()`/`write()` callback raise `RuntimeError` instead of deadlocking.
   - `AlignmentFile` wrapping an open Python file object supports sequential iteration (`fetch(until_eof=True)`); random-access region `fetch(contig, start, stop)` requires a path with an index (whereas `pysam` inspects `fileobj.name` for a sibling index).
   - Non-seekable HTTP(S) BAM fallback and remote FASTA fallback buffer up to `256 MiB` in memory.
6. **Jupyter-safe `samtools.*` CLI wrappers & `samx` platform coverage:** `samtools` subcommand wrappers invoke the `samx` binary (`PYSAMX_SAMX_BIN` override > bundled `pysamx/_bin/samx` > active Python scripts dir from the `samx>=0.3.0` dependency > `PATH`) instead of redirecting process-global C `stdout` fd 1. `samx 0.3.0` publishes wheels for Linux (`x86_64`/`aarch64` glibc), macOS (`arm64`/`x86_64`), and Windows (`AMD64`); platforms without a `samx` wheel (e.g., `win-arm64`, `musl-aarch64`) require a locally built `samx` binary.
7. **`bcftools.*` CLI wrappers omitted:** `pysamx` implements programmatic `VariantFile`/`VariantHeader`/`VariantRecord` (VCF/VCF.gz/BCF) in Rust, but omits `pysam.bcftools.*` / `py_bcftools` CLI wrappers until a standalone Rust `bcftools` exists (upstream `samtools_test.py` and `typechecking_test.py` import `pysam.bcftools` at module load; running `upstream --audit-blocked` with a test-only stub achieves 10/13 on `samtools_test.py`).
8. **Legacy deprecated `pysam.VCF` text parser omitted:** `pysamx` implements the modern `VariantFile` API and `TabixFile(..., parser=asVCF())` rather than `pysam`'s deprecated pre-`VariantFile` `pysam.VCF` / `VCFRecord` classes (which causes 92 setup errors + 1 failure in strict `tabix_test.py`; unblocking `TestVCFFromVariantFile` via `upstream --audit-blocked` passes 46/46).
9. **Post-exhaustion `PileupColumn` lifetime:** `PileupColumn` owns cloned/shared alignment data (`Arc<Bam>`), so inspecting a saved `PileupColumn` after the iterator advances remains valid rather than raising `ValueError` or referencing stale C memory (accounts for the 2 failures in upstream `AlignmentFilePileup_test.py`).
10. **BGZF block boundary compression differences:** `pysamx` uses `libdeflate` (via `samx-core`) rather than `zlib`, so freshly compressed BGZF blocks can differ slightly in compressed byte length while remaining 100% RFC 1952 / SAMv1 BGZF-compliant and cross-readable by `htslib`/`pysam` (accounts for `TestDeNovoConstruction::testBAMWholeFile`).
11. **VCF / BCF representation & strictness edge cases:**
    - **Header safety guard:** `VariantFile` validates VCF header prefixes immediately (rejecting binary/non-VCF files, NUL bytes, and `#`/blank-line bombs in `< 1 ms`) and caps single VCF text header lines at `256 MiB` and total VCF/BCF header budget (raw bytes + `512 B/line` structural overhead) at `512 MiB` (large cohorts such as 200,000+ samples, multi-MB `##` meta lines, and 700,000-contig headers open cleanly, while compressed `##k=v` header bombs fail in `< 50 ms` at `~31 MiB` RSS).
    - **Header strictness:** `noodles-vcf` rejects malformed VCF headers that `htslib` accepts leniently: empty meta value `##empty=`, structured meta lines without `ID`, `##INFO` without `Description`, lowercase `Type=string`, `Number=-1`, duplicate `##fileformat`, and unterminated quotes.
    - **Text-path deduplication & coercion:** Duplicate INFO keys (`DP=5;DP=6`, `FLG;FLG`) keep the last value on read/write (`pysam` exposes the first on read and preserves duplicates on text write); duplicate FILTER (`q10;q10`) and ID (`rs1;rs2;rs1`) tokens deduplicate. Non-conforming typed text values normalize on write (`FLG=1` -> `FLG`, multi-char `Character` `CH=xy` -> `CH=x`, valueless non-Flag `NOTE` -> `NOTE=.`, float in Integer `DP=1.5` -> `DP=.` whereas `pysam` truncates to `DP=1`).
    - **BCF details:** Reserved BCF int32 sentinel values and `END < POS` are preserved in text VCF but raise on BCF write; non-standard `pysam`-written BCFs with `FLG=1` raise on read; some BCF missing INFO arrays (e.g., `gnomad.bcf`) return `None` where `htslib` returns `(None,)`. Two upstream VCF header metadata edge cases (`20.vcf`, `21.vcf`) differ slightly on Flag `Number` representation.
    - **Record / header accessor nuances:**
      - `VariantHeaderRecord` omits the internal BCF `IDX` attribute (`keys()`, `values()`, `items()`, `len()`, `in`, and `[]` do not expose `IDX`).
      - `.id` on `VariantHeaderFilter`, `VariantHeaderInfoEntry`, and `VariantHeaderFormatEntry` reports per-section ordinals (`0, 1, 2, ...`) rather than `htslib`'s shared cross-section dictionary index, and `list(header.formats)` preserves declaration order rather than reordering FORMAT IDs that share a name with an earlier INFO ID (e.g., `DP`).
      - `header.records` is a plain Python `list[VariantHeaderRecord]` (no `.header` attribute).
      - Missing `FORMAT` string values return `None` (`pysam` returns `'.'`); empty elements inside INFO string arrays (`CSQ=a,b,,c`) return `''` (`pysam` returns `None`).
      - Missing-GT `sample.allele_indices` returns `None` (`pysam` returns `()`).
      - `<NON_REF>` reports variant type `'OTHER'` (`pysam` reports `'REF'`).
      - Symbolic alleles without an explicit `INFO/END` do not synthesize `END=` automatically.
      - `"PASS" in rec.filter` on an empty `.` filter returns `False` (`pysam` returns `True`); `bool(VariantHeader().filters)` reflects header length (`True` due to default `PASS`); write-mode `VariantFile.is_vcf`/`is_bcf`/`format` reflect the opened write format directly.
      - Lenient indexing supersets: `rec.filter[-1]` indexes from the end (`pysam` raises `IndexError`), and `rec.format[0]` / `del rec.format[0]` accept integer positions (`pysam` raises `TypeError`).
      - `VariantFile.fetch` accepts `stop >= 2^31` leniently (clamped to index bounds, whereas `pysam` raises).
12. **`__version__` / `__htslib_version__`:** `__version__` reports the `pysamx` version (`"0.1.0"`); pass `install_as_pysam(compat_version=True)` if downstream code checks `pysam.__version__ >= "0.20"`. `__samtools_version__` and `__htslib_version__` report `"1.25"` (matching `samx-core`).
13. **64-bit unsigned integer safety vs 32-bit `pysam` overflow:** `AlignedSegment` preserves exact values for `I`-type aux tags `>= 2^31` and 32-bit-overflowing synthetic CIGAR sums (e.g., `capwrap.sam`), whereas `pysam 0.24.1` wraps signed 32-bit integers to negative values.
14. **`VariantFile.fetch()` region extensions:** `region="chr1:200"` is parsed as an open-ended interval `[200, end]` and unbraced colon-containing contigs (e.g., `HLA-A*01:01`) are matched against header contigs first (matching `TabixFile`/`FastaFile`/htslib specs; `pysam 0.24.1` raises `IndexError` on these two forms).
15. **Minor Alignment / Header / Tabix / BGZF / Constant details:**
    - `AlignedSegment().bin` initializes to `4680` (the unmapped bin for `pos = -1`, `bam_reg2bin(-1, 0)`); `pysam` initializes it to `0` until written.
    - `AlignmentHeader` preserves embedded tabs and trailing spaces in `@PG CL:` values (matching raw SAM; `pysam.AlignmentHeader.to_dict()` trims trailing spaces); `str(AlignmentHeader)` with no `@SQ` lines omits the extra trailing blank line `pysam` emits.
    - Malformed SAM fixture `mpileup/1read.sam` opens with 0 records in `pysamx` whereas `pysam` raises `ValueError`.
    - `TabixFile.mode` returns `"r"` (`pysam` returns `None`); accessing an unknown attribute on `GTFProxy` / `GFF3Proxy` raises `AttributeError` (`pysam` raises `KeyError`); `BGZFile.rewind()` seeks to offset `0` in read mode; `BGZFile(..., fileobj=...)` is not supported (pass a path).
    - Module-level flag/CIGAR constants (`FUNMAP`, `CMATCH`, etc.) are plain `int` values rather than `SAM_FLAGS` / `CIGAR_OPS` `IntEnum` members.

## Unimplemented `pysam 0.24.1` API Surfaces

The following legacy, internal, or htslib-specific `pysam 0.24.1` symbols and attributes are not implemented in `pysamx v0.1.0` (verified programmatically against live `pysam 0.24.1`):

- **Omitted top-level names (45):** `VCF`, `VCFRecord`, `HFile`, `BaseIndex`, `BaseIterator`, `BCFIndex`, `BCFIterator`, `TabixIndex`, `NamedTupleProxy`, `GZIteratorHead`, `VariantContig`, `VariantMetadata`, `VariantHeaderMetadata`, `VariantHeaderRecords`, `KEY_NAMES`, `bcftools`, `py_bcftools`, `py_samtools`, `samtools` (submodule object — individual commands are exported directly on `pysamx`), `utils`, `get_include`, `get_libraries`, `get_defines`, `set_runtime_libraries`, deprecated samtools 0.1.x wrappers (`bamshuf`, `rmdup`, `pad2unpad`, `fqimport`), re-exported stdlib/meta names (`os`, `sysconfig`, `pysam`, `version`, `Pileup`), and Cython submodule attributes (`libcalignedsegment`, `libcalignmentfile`, `libcbcf`, `libcbcftools`, `libcbgzf`, `libcfaidx`, `libchtslib`, `libcsamfile`, `libcsamtools`, `libctabix`, `libctabixproxies`, `libcutils`, `libcvcf` — shimmed into `sys.modules` by `install_as_pysam()`).
- **Omitted attributes on shared classes and sub-objects** (excluding Cython's synthesized `__setstate__` stub on non-picklable Cython extension types):
  - `HTSFile`: serves as the common base type (`isinstance(af/vf/tb, HTSFile)` is `True`), with file-operation methods defined on the concrete subclasses rather than on `HTSFile` itself (`__enter__`, `__exit__`, `add_hts_options`, `category`, `check_truncation`, `close`, `closed`, `compression`, `description`, `duplicate_filehandle`, `filename`, `flush`, `format`, `get_reference_name`, `get_tid`, `index_filename`, `is_bam`, `is_bcf`, `is_closed`, `is_cram`, `is_open`, `is_read`, `is_remote`, `is_sam`, `is_stream`, `is_valid_reference_name`, `is_valid_tid`, `is_vcf`, `is_write`, `mode`, `parse_region`, `reset`, `seek`, `tell`, `threads`, `version`).
  - `AlignmentFile`: `add_hts_options`, `duplicate_filehandle`.
  - `AlignmentHeader`: `__bool__`.
  - `IteratorRow` (`AlignmentIterator`): `nextiter`.
  - `IteratorColumn`: `addReference`, `add_reference`, `seq_len`.
  - `FastqProxy`: `__deepcopy__`.
  - `BGZFile`: `index`.
  - `TabixFile`: `add_hts_options`, `category`, `check_truncation`, `compression`, `description`, `duplicate_filehandle`, `format`, `version`.
  - `tabix_generic_iterator`: `infile`, `parser`.
  - `TupleProxy`: `compare`, `getMaxFields`, `getMinFields`.
  - `BedProxy`, `VCFProxy`: `__getattr__`, `compare`, `getMaxFields`, `getMinFields`, `map_key2field`.
  - `GTFProxy`: `__cmp__`, `__getattr__`, `attribute_string2dict`, `attribute_string2iterator`, `compare`, `dict2attribute_string`, `getMaxFields`, `getMinFields`, `invert`, `map_key2field`, `separator`.
  - `GFF3Proxy`: `__cmp__`, `__getattr__`, `as_dict` (`asDict`/`to_dict` exist), `attribute_string2dict`, `attribute_string2iterator`, `compare`, `dict2attribute_string`, `getMaxFields`, `getMinFields`, `invert`, `map_key2field`, `separator`.
  - Tabix row parsers (`asTuple`, `asBed`, `asGTF`, `asGFF3`, `asVCF`): `__call__`, `get_encoding`, `set_encoding`.
  - `VariantFile`: `add_hts_options`, `duplicate_filehandle`, `open`.
  - `VariantFile.index` (`VariantIndex`): `fetch`, `iteritems`, `iterkeys`, `itervalues`.
  - `VariantHeader`: `__bool__`.
  - `VariantHeader.records`: plain Python `list` (no `.header` attribute or custom `__bool__`).
  - `VariantHeaderRecord`: `__bool__`, `attrs`, `header`, `pop`, `remove`, `update`.
  - `VariantHeaderContigs`: `__bool__`, `clear_header`, `remove_header`.
  - `VariantHeaderContig` (`VariantContig`): `header`, `remove_header`.
  - `VariantHeaderInfo`, `VariantHeaderFilters`, `VariantHeaderFormats` (`VariantHeaderMetadata`): `__bool__`, `clear_header`, `get`, `header`, `iteritems`, `iterkeys`, `itervalues`, `remove_header`.
  - `VariantHeaderInfoEntry`, `VariantHeaderFormatEntry` (`VariantMetadata`): `header`, `remove_header`.
  - `VariantHeaderFilter` (`VariantMetadata`): `header`, `number`, `remove_header`, `type`.
  - `VariantHeaderSamples`: `__bool__`, `header`.
  - `VariantRecordInfo`, `VariantRecordSamples`: `__bool__`.
