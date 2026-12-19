# `pysamx` — Initial Engineering, Testing & Benchmarking Plan (Historical)

> [!NOTE]
> This is the original pre-implementation planning document. For current `v0.1.0` capabilities, measured benchmarks, and API differences from `pysam 0.24.1`, see [README.md](../README.md) and [KNOWN_DIFFERENCES.md](../KNOWN_DIFFERENCES.md).

**Goal:** Build **`pysamx`** (`/Users/ravi/Upsurge/pysamx`), a memory-safe Rust + PyO3 replacement for the core **`pysam 0.24.x`** API (`htslib 1.24/1.25` semantics) targeting **Windows, macOS, and Linux** (CPython `3.9–3.15` + free-threaded `3.13t`/`3.14t`), eliminating `htslib` build pain and C segfaults while adding non-breaking Rust fast paths (pushed-down filters, zero-copy Arrow/NumPy, pickling, `BytesIO`, multi-region sweep).

> [!IMPORTANT]
> **Dependency Prerequisite:** Building starts once remote I/O (`s3://`, `gs://`, `https://`) and remote `REF_PATH` land in `samx-core`. `pysamx` will **depend on `samx-core` directly** (never fork/copy its ~38.9k LOC), so cloud streaming, CRAM fixes, and performance wins flow straight into `pysamx`.

---

## 1. Architecture & Repository Layout

```mermaid
flowchart TD
    PY["Python layer: python/pysamx/<br/>__init__.py, _cli.py, _shim.py, *.pyi"] --> EXT["crates/pysamx-py (PyO3 cdylib _pysamx)<br/>PyClasses, GIL release, Arrow/NumPy capsules, pickle"]
    EXT --> CORE["crates/pysamx-core (new Rust lib)<br/>Tabix, VCF/BCF, Arrow/NumPy builders, PyReadWriteSeek"]
    EXT --> SAMX["samx-core (path/git dep, NOT copied)<br/>SAM/BAM/CRAM, BGZF, BAI/CSI/CRAI, faidx, fastq, pileup+BAQ+mods, hts_expr, remote I/O"]
    CORE --> SAMX
    CORE --> NOODLES["noodles-tabix / noodles-vcf / noodles-bcf<br/>+ samx's 4 patched vendor/noodles-*"]
    PY --> BIN["Bundled samx binary<br/>(pysam.view/sort/flagstat/... CLI wrappers)"]
```

### Workspace Layout (`/Users/ravi/Upsurge/pysamx`)
- `Cargo.toml` — Workspace with `crates/pysamx-core`, `crates/pysamx-py`, and `fuzz/`.
  - Depends on `samx-core` (`path = "../samx/crates/samx-core"` during active local dev; pinned `git = "https://github.com/ravishar313/samx", rev = "..."` for CI/releases).
  - Mirrors `samx`'s 4 `[patch.crates-io]` entries (`noodles-bam`, `noodles-cram`, `noodles-fasta`, `noodles-sam`) until upstreamed ([BACKLOG.md:9](/Users/ravi/Upsurge/samx/BACKLOG.md:9)) — required because Cargo ignores `[patch.crates-io]` inside transitive dependencies.
- `crates/pysamx-core/` — Pure-Rust components that don't live in `samx-core`:
  - `io_bridge.rs`: `Read + Write + Seek` adapter for Python `io.BytesIO` / file-like objects.
  - `tabix/`: Tabix `.tbi`/`.csi` reader, builder (`tabix_index`), and record parsers.
  - `vcf/`: VCF/BCF reader, writer, header/record/sample model (architected cleanly so a future `bcfx` CLI can reuse it).
  - `arrow/`: Zero-copy Arrow C Data Interface (`__arrow_c_stream__`) builders for alignments, variants, and tabix rows.
  - `numpy/`: Direct contiguous buffer builders for coverage and pileup matrices.
- `crates/pysamx-py/` — PyO3 `cdylib` (`_pysamx`), `abi3-py39` for GIL CPython `3.9–3.15` + version-specific builds for `cp313t`/`cp314t`.
- `python/pysamx/` — Thin Python package, `samtools` subprocess dispatcher, `install_as_pysam()` shim, `py.typed`, and complete `.pyi` stubs.
- `pyproject.toml` — `maturin` build (`bindings = "pyo3"`, adapted from [packaging/pypi/pyproject.toml](/Users/ravi/Upsurge/samx/packaging/pypi/pyproject.toml)).
- `reference/` — `Dockerfile` + `lock.json` pinning Linux **`pysam 0.24.1`** + `pytest` + `polars`/`numpy`/`pyarrow` as the behavioral oracle.
- `harness/` — `uv run verify` CLI mirroring `samx`'s harness (`run`, `upstream`, `cross-read`, `perf`, `mem`, `large`, `wheels`).
- `tests/` — Differential suites, upstream `pysam` test mirror, additive feature tests, property tests, and large-data checks.
- `metrics/` — `scoreboard.md`, `perf.json`, `mem.json`, `fuzz.json`, `gates.json`.
- `KNOWN_DIFFERENCES.md` & `THIRD_PARTY_LICENSES.md`.

### Small Upstream Prep in `samx-core` (~50–100 LOC, Non-Breaking)
Before Phase 1 starts, make two tiny additions in `samx-core`:
1. **`hts_log` verbosity level hook:** Global/atomic verbosity getter/setter so `pysamx.set_verbosity(0)` cleanly silences htslib stderr noise in Python/Jupyter.
2. **Visibility exports:** Expose any `pub(crate)` helpers needed by `pysamx-py` (e.g., `cram_ref` loader, mutable `Bam` field/tag setters, index stat readers).

---

## 2. Build Phases & Scope Gate

> [!NOTE]
> **Scope Gate (`v0.1.0` first):** Phase 0 + Phase 1 is the **smallest shippable version** (~3,800–4,600 non-test LOC) that solves the ~75–80% core `pysam` workload natively on Windows/macOS/Linux. We ship and verify `v0.1.0` completely before layering Phase 2 (`TabixFile` + Arrow/NumPy/filters) and Phase 3 (`VariantFile` VCF/BCF).

| Phase | Milestone | Scope | Est. Non-Test LOC | Est. Duration (samx pace) |
|---|---|---|---:|---:|
| **Phase 0** | Scaffold & Oracle | Repo setup, `samx-core` prep PR, PyO3/`maturin` build, Docker `pysam 0.24.1` harness | ~400 | 0.5 day |
| **Phase 1** | **`v0.1.0`** (Core Alignment Parity) | `AlignmentFile`, `AlignmentHeader`, `AlignedSegment`, `Pileup*`, `FastaFile`, `FastxFile`, `BGZFile`, `samtools.*` CLI, `BytesIO`, pickle, `.pyi` stubs, multi-OS + `3.13t`/`3.14t` wheels | ~3,800–4,600 | 4–5 days |
| **Phase 2** | **`v0.2.0`** (Tabix + Rust Fast Paths) | `TabixFile` + `tabix_index`/`compress` + parsers; pushed-down filters (`min_mapq`, flags, `expr`); zero-copy Arrow (`__arrow_c_stream__`), NumPy coverage/pileup, multi-region `fetch_regions()` | ~2,000–2,800 | 2–4 days |
| **Phase 3** | **`v0.3.0`** (Full VCF/BCF Parity) | `VariantFile`, `VariantHeader`, `VariantRecord`, `Info`/`Filter`/`Samples`/`Sample`, VCF/VCF.gz/BCF read/write/fetch, Variant Arrow export + pickle | ~4,000–5,500 | 5–7 days |
| **Phase 4** | **`v1.0.0`** (Hardening & Release) | Fuzzing + leak/concurrency soak, downstream package smoke suite, full wheel CI matrix, PyPI + `conda-forge` release | ~400 | 2 days |
| **Total** | | **Full pure-Python `pysam` parity + fast paths** | **~10,600–13,700** | **~2–2.5 weeks** |

### Phase-by-Phase Deliverables

#### Phase 0 — Scaffold, `samx-core` Wiring & Differential Oracle
- Create `/Users/ravi/Upsurge/pysamx`, wire `samx-core` + 4 `[patch.crates-io]` `noodles-*` crates.
- Land `samx-core` verbosity hook & pub exports.
- Build `reference/Dockerfile` pinning Linux `pysam 0.24.1` and implement `uv run verify run` canary harness.
- Copy curated small fixtures from `samx`'s `tests/data/small/` + `LICENSE.samtools`/`LICENSE.htslib`.
- **Gate:** `maturin develop` passes on macOS/Linux/Windows; canary differential test matches Docker `pysam 0.24.1`.

#### Phase 1 (`v0.1.0`) — Alignments, Pileup, Sequences, BGZ & `samtools` CLI
- **1A. `AlignmentHeader` & `AlignedSegment` (~1,400 LOC):**
  - Wrap `samx_core::pileup::bam::Bam` (raw BAM bytes) directly — keeps per-record memory compact, supports `CG` long CIGARs & 64-bit positions, and makes `__getstate__`/`__setstate__` pickling trivial (~20 LOC).
  - Full properties: `query_name`, `flag` + all `is_*` booleans, `reference_id`/`name`/`start`/`end`/`length`, `mapping_quality`, `cigartuples`/`cigarstring`/`get_cigar_stats()`, `next_reference_*`, `template_length`, `query_sequence`/`query_qualities`/`query_alignment_*`.
  - Methods: `get_aligned_pairs(matches_only, with_seq)`, `get_blocks()`, `get_reference_positions()`, `get_reference_sequence()` (via `MD` tag), `get_tag()`/`set_tag()`/`has_tag()`/`get_tags()` (`A`/`i`/`f`/`Z`/`H`/`B` array types), `modified_bases` & `modified_bases_forward` (backed by [pileup/mods.rs](/Users/ravi/Upsurge/samx/crates/samx-core/src/pileup/mods.rs)), `to_string()`/`fromstring()`/`to_dict()`/`from_dict()`.
- **1B. `AlignmentFile` (~1,100 LOC):**
  - Open modes (`"r"`, `"rb"`, `"rc"`, `"w"`, `"wb"`, `"wc"`, `"wbu"`, `"wh"`, etc.), `reference_filename`, `index_filename`, `threads=` (default `min(4, cores)`), `template`/`header`, `check_sq`, `require_index`, `pathlib.Path`, and `io.BytesIO` / Python file-like streams.
  - Sequential & indexed `fetch(contig, start, stop, region, until_eof, multiple_iterators)`, `count()`, `count_coverage()`, `find_introns()`, `head()`, `mapped`/`unmapped`/`nocoordinate`, `get_index_statistics()`, `check_index()`/`has_index()`, `tell()`/`seek()`/`reset()`, `write()`, `close()`, context manager.
  - Concurrency safety: `Send + Sync` handles with explicit closed/borrowed state checks (`ValueError` instead of segfaults, safe under `3.13t`/`3.14t`).
- **1C. `PileupColumn` & `PileupRead` (~600 LOC):**
  - Backed directly by [pileup/mod.rs](/Users/ravi/Upsurge/samx/crates/samx-core/src/pileup/mod.rs) + `baq`: `max_depth`, `stepper` (`"all"`, `"samtools"`, `"nofilter"`), `ignore_overlaps`, `ignore_orphans`, `min_base_quality`, `min_mapping_quality`, `flag_filter`, `flag_require`, `truncate`, `fastafile`, `compute_baq`, `redo_baq`, `get_query_sequences()`/`qualities()`/`names()`/`positions()`/`mapping_qualities()`, `set_min_base_quality()`.
- **1D. `FastaFile`, `FastxFile` (`FastqProxy`), `BGZFile` (~600 LOC):**
  - Backed by [faidx/mod.rs](/Users/ravi/Upsurge/samx/crates/samx-core/src/faidx/mod.rs) (`.fai` + `.gzi`), `samx_core::fastq`, and `samx_core::index::bgzf` / `bgzf_out` (`read`, `write`, `tell`, `seek`, context manager).
- **1E. `samtools` CLI Wrappers, Shim & Stubs (~400 LOC):**
  - All 40 `samtools` commands (`pysamx.view`, `pysamx.sort`, `pysamx.flagstat`, `pysamx.index`, `pysamx.faidx`, etc.) executed via bundled `samx` binary with clean stdout/stderr capture (`save_stdout` works cleanly in Jupyter & threads without touching C fd 1).
  - `pysamx.install_as_pysam()`, `set_verbosity()`/`get_verbosity()`, strict `.pyi` stubs + `py.typed`.
- **Gate:** Phase 1 differential suite + ported upstream alignment/pileup/faidx/fastx/bgz tests green; bidirectional cross-read with real `pysam 0.24.1` green; Windows/macOS/Linux + `3.13t`/`3.14t` wheels build & pass.

#### Phase 2 (`v0.2.0`) — `TabixFile` + Additive Rust Fast Paths
- **2A. `TabixFile` (~1,000 LOC):**
  - `noodles-tabix` + `samx-core` BGZF/CSI indexing (`tabix_index()`, `tabix_compress()`, presets `bed`/`gff`/`vcf`/`sam`, custom columns/comment char/skip lines/0-based flag).
  - `fetch()`, `header`, `contigs`, row parsers (`asTuple`, `asBed`, `asGTF`, `asGFF3`, `asVCF`), `BytesIO`.
- **2B. Additive Fast Paths (~1,200 LOC, 100% opt-in / non-breaking):**
  - **Pushed-down Rust filters** on `fetch()` & `pileup()`: `min_mapq=`, `exclude_flags=`, `require_flags=`, `expr="..."` (reusing `samx`'s `hts_expr` engine) — filters reads in Rust before allocating Python objects.
  - **Zero-copy Arrow C Data Interface** (`__arrow_c_stream__` / `fetch_arrow()` via PyCapsule, zero runtime `pyarrow` dependency; works directly with `polars.from_arrow()`, `pyarrow.table()`, `duckdb`).
  - **Direct NumPy arrays:** `count_coverage(..., as_numpy=True)` and `pileup_numpy(...)` via buffer protocol / PyCapsule (no mandatory runtime `numpy` dependency).
  - **Multi-region / BED sweep:** `fetch_regions(intervals_or_bed)` doing a single sorted deduplicated pass in Rust.
- **Gate:** Upstream `tabix_test.py` green; Arrow/NumPy/pushed-down benchmarks hit ≥5× target vs idiomatic `pysam`; zero regressions on Phase 1.

#### Phase 3 (`v0.3.0`) — Full `VariantFile` (VCF / BCF) Parity
- Built in `crates/pysamx-core/src/vcf/` on `noodles-vcf` + `noodles-bcf` + `samx-core` BGZF/CSI/TBI (designed to double as the core of a future `bcfx` CLI).
- `VariantFile` (`.vcf`, `.vcf.gz`, `.bcf`, uncompressed BCF; read/write, indexed `fetch()`, `subset_samples()`, `tell()`/`seek()`, `BytesIO`, context manager).
- `VariantHeader` (`contigs`, `filters`, `info`, `formats`, `samples`, `records`, `add_line()`, `add_meta()`, `add_sample()`, `copy()`).
- `VariantRecord`, `VariantRecordInfo`, `VariantRecordFilter`, `VariantRecordSamples`, `VariantRecordSample` (exact `None` missing-value handling, scalar vs tuple `Number` coercion, phased/unphased `GT` tuples, `allele_indices`, `alleles`, `phased`, 0-based half-open `start`/`stop`, `rlen`).
- Additive: `VariantFile.fetch_arrow()` + pickle support on `VariantRecord`.
- **Gate:** Ported upstream `VariantFile_test.py` green; bidirectional cross-read of written VCF/VCF.gz/BCF with `pysam 0.24.1` and `bcftools 1.25` green.

#### Phase 4 (`v1.0.0`) — Hardening, Fuzzing, Downstream Integration & Release
- Fuzzing + Hypothesis property suites + memory leak soak tests.
- Downstream real-world script/notebook smoke tests with `pysamx.install_as_pysam()`.
- CI wheel matrix (`manylinux_2_28` x64/arm64, `musllinux_1_2` x64, macOS arm64/x64, Windows x64; `abi3-py39` + `cp313t`/`cp314t`) + PyPI & `conda-forge` (with `win-64`).

### Explicitly Out of Scope (Documented in `KNOWN_DIFFERENCES.md`)
- **`pysam` Cython `.pxd` C-ABI** (`pysam.get_include()` / third-party Cython extensions linking `libhts` symbols) — fundamentally incompatible with pure-Rust native Windows wheels.
- **`pysam.bcftools.*` CLI wrappers** — omitted until a Rust `bcftools` (`bcfx`) exists.

---

## 3. Testing Strategy (7 Verification Layers)

Every layer mirrors the rigor of `samx`'s `verify` harness and writes machine-readable evidence to `metrics/`:

1. **Differential Oracle Suite (`uv run verify run`)**
   - Identical Python test cases execute against (a) pinned Linux **`pysam 0.24.1`** in `reference/` Docker and (b) native `pysamx`.
   - Compares serialized outputs, field types, exact exception classes (`ValueError`, `KeyError`, `OSError`, `FileNotFoundError`, `IndexError`), and normalized diagnostics.
   - Any intentional divergence is explicitly registered and justified in `KNOWN_DIFFERENCES.md`.

2. **Official Upstream `pysam` Test Suite (`uv run verify upstream`)**
   - Checkout/pin `pysam 0.24.1`'s own `tests/` (`AlignmentFile_test.py`, `AlignedSegment_test.py`, `AlignmentFilePileup_test.py`, `faidx_test.py`, `tabix_test.py`, `VariantFile_test.py`, `samtools_test.py`) and run under `pytest` with `pysamx.install_as_pysam()`.
   - Maintain a strict skip/xfail manifest (only Cython C-API & `bcftools` CLI tests skipped) tracked in `metrics/scoreboard.md`.

3. **Bidirectional Cross-Read (`uv run verify run --cross-read`)**
   - Every file written by `pysamx` (SAM, BAM, CRAM, `.bai`, `.csi`, `.crai`, `.fai`, `.gzi`, `.tbi`, VCF, VCF.gz, BCF) is read back by **real `pysam 0.24.1`** (and `samtools`/`bcftools`) and verified record-for-record identical — and vice versa.

4. **Memory Safety, Leak & Concurrency Suite**
   - **Segfault-to-exception tests:** Explicitly reproduce every classic `pysam` crash (close handle mid-iteration, GC parent `AlignmentFile` while `PileupColumn` is live, invalid tag types, truncated/corrupt BAM/CRAM/VCF/TBI, bad `MM`/`ML` tags) and assert clean Python exceptions.
   - **Free-threaded stress tests (`3.13t`/`3.14t`):** Assert `sys._is_gil_enabled() is False` after `import pysamx`; hammer shared handles and independent handles from 8+ Python threads under `ThreadPoolExecutor` (zero panics, zero data races).
   - **Refcount / RSS leak checks:** Open/iterate/close 10,000 handles and stream 10M records; assert flat RSS (`< 1%` drift after warmup) via `tracemalloc` + OS RSS.
   - **Property & fuzz testing:** Python **Hypothesis** (random `AlignedSegment` / `VariantRecord` mutations → SAM/BAM/CRAM/VCF roundtrip + `pickle` roundtrip + `BytesIO` vs file equivalence) + **`cargo-fuzz`** on Tabix, VCF/BCF, Arrow builders, and `PyReadWriteSeek`.

5. **OS, Architecture & Python ABI Matrix**
   - **Platforms:** Linux `x64` (`manylinux_2_28` + `musllinux_1_2`), Linux `arm64`, macOS `arm64` & `x64`, **Windows 11 `x64`** (backslashes, `>260`-char paths, CRLF text inputs, `>4 GB` BAMs, `multiprocessing` with `spawn`).
   - **Python versions:** `3.9`, `3.10`, `3.11`, `3.12`, `3.13`, `3.14`, `3.15` (via `abi3-py39`) + **`3.13t` & `3.14t`** (version-specific free-threaded wheels).

6. **Large-Data Tier (`uv run verify large`)**
   - Reuses `samx`'s real datasets — GIAB HG002 (`chr20` 300× BAM, 12 GB BAM), 1000G NA12878 (15 GB CRAM), GRCh38 FASTA — plus 1000G multi-sample VCF/BCF (`2,504` samples) and GENCODE `.gtf.gz.tbi`. Proves 64-bit offsets, `>4 GB` seeks, `CG` long CIGARs, and deep pileups.

7. **Downstream Ecosystem Smoke Suite**
   - Real pure-Python bioinformatics patterns via `pysamx.install_as_pysam()`: UMI/barcode extraction, BED-guided read counting, Polars/DuckDB analytics, `mypy`/`pyright` strict type checks against `.pyi` stubs, and a headless **Jupyter notebook (`nbconvert --execute`)** test verifying clean output capture and zero kernel crashes.

---

## 4. Benchmarking Plan (`uv run verify perf` & `verify mem`)

Benchmarks are split into **two honest tracks** so we separate 1:1 `pysam` compatibility speed from additive Rust fast-path wins.

### Methodology
- **Hardware parity:** Head-to-head `pysam 0.24.1` vs `pysamx` on the **same Linux machine** (since `pysam` has no native Windows build); standalone `pysamx` numbers also recorded on macOS Apple Silicon and Windows 11.
- **Measurement:** Warm page cache, 1 warmup + 5 timed runs per workload, reporting **median wall time + IQR** (`metrics/perf.json`) and **peak RSS** via `ru_maxrss` / `/usr/bin/time -v` (`metrics/mem.json`), summarized in `metrics/scoreboard.md`.
- **Two thread modes for Track A:** Both **matched threads (`threads=1` on both)** and **default settings (`pysam` 1 thread vs `pysamx` `min(4, cores)`)**, matching `samx`'s methodology.

### Track A — 1:1 `pysam` Parity Benchmarks (Identical User Code)

| Category | Workloads (Real GIAB / 1000G / GENCODE Data) | What It Tests |
|---|---|---|
| **Alignment Read** | 2M-read BAM & CRAM scan: (a) bare iteration, (b) `pos`/`flag`/`mapq` access, (c) `query_sequence`+`query_qualities`, (d) `get_tag("NM")` & `modified_bases` | BGZF/CRAM decode + PyO3 object-creation & field-access overhead |
| **Indexed Fetch** | 100 random 10 kb windows + 1 dense 1 Mb window on BAM+`.bai` & CRAM+`.crai` | Index seek latency + region iterator setup |
| **Alignment Write** | Read → modify tag → write 2M BAM & CRAM records | Parallel BGZF / CRAM encode + PyO3 extraction |
| **Pileup & Coverage** | `pileup()` over 100 kb (300× depth, plain + `compute_baq=True` with FASTA); `count()` & `count_coverage()` over 1 Mb | `samx_core::pileup` + BAQ SIMD + Python wrapper cost |
| **FASTA / FASTQ** | `FastaFile.fetch()` (10k random GRCh38 windows, `.fa` & `.fa.gz`); `FastxFile` scan (1M `.fq.gz` reads) | `faidx` + `.gzi` seek and FASTQ streaming |
| **Tabix** | `TabixFile.fetch()` (10k gene windows on GENCODE `.gtf.gz.tbi`, raw + `asGTF()`) | `.tbi` lookup + row parser overhead |
| **VCF / BCF** | 100k-record GIAB single-sample VCF.gz/BCF + 1000G 2,504-sample BCF scan & indexed `fetch()` | `noodles-vcf`/`bcf` + genotype/sample proxy overhead |
| **CLI & Overhead** | `pysam.flagstat()`, `pysam.sort()`, cold `import pysamx`, wheel size | Subprocess overhead + binary/package footprint |

### Track B — Additive Fast-Path Benchmarks (Idiomatic `pysam` vs `pysamx` Superpowers)

| Workload | Baseline (`pysam 0.24.1`) | `pysamx` Fast Path | Also Compare Against |
|---|---|---|---|
| **Filtered BAM scan** (`MAPQ >= 30`, primary only, 2M reads) | Python `for r in bam: if ...` | `bam.fetch(..., min_mapq=30, exclude_flags=0x904)` & `expr=...` | — |
| **BAM / VCF → Polars DataFrame** (2M reads / 100k variants) | Python loop building dicts/lists → `pl.DataFrame` | `pl.from_arrow(f.fetch_arrow(...))` | **`oxbow`** (read-only Rust/Arrow baseline) |
| **4-base coverage matrix** (10 Mb region) | `np.array(bam.count_coverage(...))` | `bam.count_coverage(..., as_numpy=True)` | — |
| **Multi-region BED query** (5,000 exons) | Python loop over `bam.fetch()` + read-name dedup | `bam.fetch_regions("exons.bed")` | — |
| **Free-threaded `3.14t` scaling** (1, 2, 4, 8 threads on disjoint chromosomes) | `pysam` (re-enables GIL or forces `multiprocessing`) | `ThreadPoolExecutor` with native `pysamx` (`3.14t`) | `multiprocessing` pickle overhead |

### Quantitative Release Gates

| Metric | Target Gate |
|---|---|
| **Parity correctness** | **100%** pass on differential suite + bidirectional `--cross-read` + upstream `pysam` in-scope tests |
| **Track A (matched threads, 1:1 code)** | Median wall time **`<= 1.0×`** `pysam`, worst-case **`<= 1.15×`**; median peak RSS **`<= 1.10×`** |
| **Track A (default threads, 1:1 code)** | Median **`>= 1.8×`** speedup on compressed BAM/CRAM/VCF workloads `>= 1s` |
| **Track B (pushed-down / Arrow / NumPy)** | **`>= 5×`** faster than idiomatic `pysam` (and competitive with / faster than `oxbow` on Arrow BAM ingest) |
| **Free-threaded `3.14t` scaling** | **`>= 3.0×`** speedup at 4 threads across disjoint regions; zero crashes/data races |
| **Memory leaks & safety** | `< 1%` RSS drift over 10M-record soak; **0** crashes across fuzz + segfault-regression suites |
| **Wheel footprint & import** | Cold `import pysamx` `< 30 ms`; stripped wheels `< 12 MiB` (incl. bundled `samx`) |

---

## 5. Ready-to-Start Checklist (When You Say Go)

Once your remote I/O + `REF_PATH` changes land in `samx`:
1. Confirm whether `pysamx` should pin a commit/tag of `samx` or use `../samx` path deps during Phase 0–3 dev.
2. Land the tiny `samx-core` prep PR (`hts_log` verbosity hook + any needed `pub` exports).
3. Scaffold `/Users/ravi/Upsurge/pysamx` (Phase 0) and build **Phase 1 (`v0.1.0`)** end-to-end first.
