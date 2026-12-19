# pysamx

**A fast, memory-safe, Rust/PyO3 drop-in replacement for `pysam` — built on [`samx-core`](https://github.com/ravishar313/samx) and `noodles`, with native prebuilt wheels for Windows, macOS, Linux, and free-threaded Python (`3.13t`/`3.14t`).**

## Highlights

- **Zero C toolchain / `libhts` dependency:** Compiled pure Rust (`samx-core` + `noodles`) via PyO3 `0.30.1` (`gil_used = false`). Works natively on Windows, macOS, Linux, and free-threaded Python without WSL or system `htslib`.
- **Drop-in `pysam` API parity:** Subclassable core types (`AlignmentFile`, `AlignmentHeader`, `AlignedSegment` including tags & `MM`/`ML` `modified_bases`, `PileupColumn`/`PileupRead`, `FastaFile`, `FastxFile`/`FastqProxy`/`FastxRecord`, `BGZFile`, `TabixFile` + `tabix_compress`/`tabix_index` + mutable row parsers `asTuple`/`asBed`/`asGTF`/`asGFF3`/`asVCF`, `VariantFile`/`VariantHeader`/`VariantRecord` for VCF/VCF.gz/BCF), `samtools` CLI wrappers backed by `samx`, and `pysamx.install_as_pysam()` shim.
- **Memory-safe & Pythonic:** Catchable `ValueError`/`OSError` instead of C segfaults, automatic writer flush on drop, GC cycle traversal on handles/proxies, picklable headers/records (`AlignedSegment`, `AlignmentHeader`, `FastqProxy`, `VariantHeader`, `VariantRecord`), `io.BytesIO` & OS file-descriptor support, cloud-native remote I/O (`http://`, `https://`, `s3://`, `gs://`, `htsget://`) via `samx-core`, and true GIL-free scaling on Python `3.14t`.
- **Non-breaking additive Rust fast paths:**
  - Streaming pushed-down filters on `AlignmentFile.fetch(..., min_mapq=, exclude_flags=, require_flags=, expr=)` (using `samx-core`'s filter expressions on raw BAM bytes before allocating Python objects).
  - Zero-copy Arrow C Data Interface (`__arrow_c_stream__`) via `fetch_arrow()` / `fetch_arrow_file()` straight into Polars, PyArrow, or DuckDB.
  - Direct `(4, L)` / `(6, L)` `uint32` NumPy arrays via `count_coverage(..., as_numpy=True)` and `pileup_numpy()`.
  - Sorted, deduplicated multi-region / BED queries via `fetch_regions()`.

## Quick Examples

### Drop-in `pysam` replacement

```python
import pysamx as pysam
# Or globally for third-party libraries (pass compat_version=True for `pysam >= 0.x` checks):
# import pysamx; pysamx.install_as_pysam()

with pysam.AlignmentFile("sample.bam", "rb") as bam:
    for read in bam.fetch("chr1", 10_000, 20_000):
        if read.mapping_quality >= 30:
            nm = read.get_tag("NM")
```

### Additive Rust fast paths

```python
import polars as pl
import pysamx

with pysamx.AlignmentFile("sample.bam", "rb") as bam:
    # 1. Streaming Rust predicate filter (O(1) memory, skips non-matching raw BAM records)
    hq = list(bam.fetch("chr1", 10_000, 200_000, min_mapq=30, exclude_flags=0x900))

    # 2. Zero-copy Arrow C Data Interface -> Polars DataFrame
    df = pl.DataFrame(bam.fetch_arrow("chr1", 10_000, 200_000, columns=["qname", "pos", "mapq", "flag"]))

    # 3. Direct (4, L) uint32 NumPy coverage matrix & (6, L) A/C/G/T/N/DEL pileup matrix
    cov = bam.count_coverage("chr1", 10_000, 110_000, as_numpy=True)
    plp = bam.pileup_numpy("chr1", 10_000, 110_000, min_base_quality=15)

    # 4. Sorted multi-region / BED fetch (single indexed pass, zero duplicate reads)
    reads = bam.fetch_regions("targets.bed")
```

## Benchmarks (`pysamx` vs `pysam 0.24.1`)

Measured from a single clean build (`00daba8`, `dirty=False`) on `helium` against the pinned Docker `pysam 0.24.1` oracle on the large benchmark dataset (`/data/shared/samx-data/large`: 2M-read HG002 BAM, 12 GB indexed HG002 BAM, 500k CRAM, 3.1 GB GRCh38 FASTA, 500k gzipped FASTQ, plus deterministic 50k-row BED.gz and 20k-record × 4-sample VCF.gz), pinned to CPUs `40-47`, 1 warmup + 5 timed runs (median & IQR), with strict checksum equality enforced on every Track A row.

> **Important methodological notes:**
> - **`threads=1`** is a strict 1-thread vs 1-thread comparison. **`default`** reflects out-of-the-box defaults (`pysamx` uses `min(4, cores)` threads; `pysam` uses `1` thread).
> - The pinned PyPI `pysam 0.24.1` wheel reports **`HAVE_LIBDEFLATE=False`** (`zlib`), whereas `pysamx` uses `libdeflate` via `samx-core`. Single-thread BAM gains include libdeflate vs zlib and will be smaller against a custom libdeflate-linked `htslib` build.
> - Full unedited machine-readable data (including RSS with subprocess memory on `cli_flagstat_2m`) is in [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/perf.json`](metrics/perf.json), and [`metrics/mem.json`](metrics/mem.json).

### Track A — 1:1 `pysam` API parity (Linux `x86_64`, CPUs `40–47`, `runs=5`)

| Benchmark | `threads=1` (`pysam` → `pysamx`) | `threads=1` speedup | `default` (`pysam` 1t → `pysamx` 4t) | `default` speedup |
|---|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | 2.766 s → 1.296 s | **2.13×** | 2.715 s → 502.6 ms | **5.40×** |
| `bam_scan_fields` (2M reads) | 4.518 s → 2.639 s | **1.71×** | 4.436 s → 1.774 s | **2.50×** |
| `bam_scan_full` (500k reads: seq/qual/cigar/tags) | 2.273 s → 1.705 s | **1.33×** | 2.240 s → 1.505 s | **1.49×** |
| `bam_scan_tags` (2M reads) | 3.574 s → 1.732 s | **2.06×** | 3.587 s → 938.4 ms | **3.82×** |
| `bam_fetch_100win` (12 GB HG002) | 6.171 s → 2.797 s | **2.21×** | 6.189 s → 1.938 s | **3.19×** |
| `bam_write_500k` | 6.889 s → 4.449 s | **1.55×** | 6.912 s → 1.741 s | **3.97×** |
| `cram_scan_500k` | 871.4 ms → 801.2 ms | **1.09×** | 872.9 ms → 808.2 ms | **1.08×** |
| `pileup_10kb_nobaq` | 15.3 ms → 13.6 ms | **1.12×** | 15.0 ms → 14.8 ms | **1.01×** |
| `pileup_10kb_baq` | 159.1 ms → 141.3 ms | **1.13×** | 158.9 ms → 144.3 ms | **1.10×** |
| `count_coverage_100kb` | 318.3 ms → 37.4 ms | **8.50×** | 325.2 ms → 33.2 ms | **9.80×** |
| `faidx_10k_windows` (3.1 GB GRCh38) | 83.1 ms → 80.8 ms | **1.03×** | 81.3 ms → 81.3 ms | **1.00×** |
| `fastx_500k_gz` | 977.9 ms → 649.4 ms | **1.51×** | 986.7 ms → 648.4 ms | **1.52×** |
| `tabix_fetch_100win` (50k-row BED.gz) | 67.6 ms → 143.4 ms | **0.47×** | 67.8 ms → 144.0 ms | **0.47×** |
| `vcf_scan` (20k variants × 4 samples) | 101.2 ms → 109.9 ms | **0.92×** | 99.6 ms → 108.7 ms | **0.92×** |
| `cli_flagstat_2m` | 2.193 s → 844.9 ms | **2.60×** | 2.285 s → 286.4 ms | **7.98×** |
| `import_time` | — | — | 29.0 ms → 20.5 ms | **1.42×** |

### Track B — Additive fast paths (`pysamx` vs `pysamx`) & free-threaded `3.14t`

All Track B fast paths are compared against an interleaved, warmed-up, equal-output `pysamx` Python-loop baseline at `threads=1` (`multi_region_bed` also verifies identical `12,780`-read output against Docker `pysam 0.24.1`):

| Benchmark | Baseline (`pysamx`, `threads=1`) | Fast path (`threads=1`) | Speedup |
|---|---:|---:|---:|
| `filtered_scan` (`min_mapq=30, exclude_flags=0x900`, 2M reads) | 1.423 s | 1.343 s | **1.06×** |
| `bam_to_polars` (4 cols, 100 kb via `__arrow_c_stream__`) | 24.1 ms | 18.2 ms | **1.32×** |
| `coverage_numpy` (100 kb `(4, L)` `uint32`) | 36.1 ms | 23.7 ms | **1.53×** |
| `multi_region_bed` (500 BED windows, 12 GB BAM, deduplicated `12,780` reads) | 873.4 ms *(Docker `pysam`: 1.503 s)* | 17.8 ms | **49.09×** *(84.5× vs `pysam`)* |
| `ft314_scaling` (`CPython 3.14.10t`, `gil=False`, 8 HG002 regions, 3 runs) | 1t = 184 ms | 2t = 99 ms (1.86×), 4t = 57 ms (3.23×), 8t = 55 ms (3.33×) | **3.33×** |

### Cross-Platform Verification & Native Benchmarks

Verified natively from the same clean build (`00daba8`, `dirty=False`) on **Linux (`x86_64`)**, **Windows 11 (`AMD64`, MSVC)**, and **macOS (`arm64`, Apple Silicon)**. All full small-probe and sampled large-dataset SHA-256 parity digests match identically across all three OSes ([`metrics/results/{linux,windows,macos}.json`](metrics/results/)):

| Platform | Dataset / Oracle | Python / 3.14t (`gil=False`) | Rust + Pytest | Parity Digests | 2M BAM Scan (`1t` / `default`) | 100 kb Coverage (`1t` / `default`) | BED 500-win | 3.14t Scaling (1t→8t) |
|---|---|---|---|---|---:|---:|---:|---:|
| **Linux (`x86_64`)** | Full `large` (12 GB HG002) / Docker `pysam 0.24.1` | 3.12.16 / 3.14.10t (`67` pass) | 15/15 + 112/112 | 17/17 ref | **1.30 s** (2.13×) / **503 ms** (5.40×) | **37.4 ms** (8.50×) / **33.2 ms** (9.80×) | **49.09×** | **3.33×** |
| **Windows 11 (`AMD64`)** | Full `large` (12 GB HG002) / no native `pysam` | 3.12.16 / 3.14.10t (`65` pass) | 15/15 + 110/110* | **17/17 match** | **1.56 s** (23.7 MiB) / **711 ms** (29.9 MiB) | **43.1 ms** (27.0 MiB) / **46.3 ms** (38.5 MiB) | **44.97×** | **3.10×** |
| **macOS (`arm64`)** | `chr20_2M` subset (482 MB) / native `pysam 0.24.1` | 3.12.9 / 3.14.5t (`65` pass) | 15/15 + 110/110* | **13/13 match** | **635 ms** (1.24×) / **245 ms** (3.23×) | **15.8 ms** (8.16×) / **12.5 ms** (9.80×) | **39.39×** | **3.28×** |

*\*2 Docker-oracle-only tests skip where Linux Docker isn't running, plus 4 `pysam`-installed fastpath tests (all 4 verified passing natively on macOS against `pysam 0.24.1`). Full per-OS scoreboards: [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/scoreboard-windows.md`](metrics/scoreboard-windows.md), [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md).*

## Verification Summary

- **Rust quality gates (`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --locked`):** 15/15 Rust tests passed on Linux, Windows 11 (MSVC), and macOS (`arm64`), 0 warnings.
- **Python suite (`pytest`):** 112 passed on Linux; 110 passed on Windows 11 and macOS `arm64` (plus 4/4 `test_fastpaths_against_native_pysam` verified against native `pysam 0.24.1` on macOS) — covering unit, integration, audit regressions (unclosed writer drop flush, VCF IUPAC/UTF-8/`%` fidelity, single- and multi-threaded mutex/GIL deadlock resistance, GC cycle collection, Arrow UTF-8 clamping, subclassing), Unicode/spaces/CRLF/307-char Windows paths, local mock remote I/O (`http://`, `s3://`, `gs://`, `htsget://`), Hypothesis fuzzing, and a multi-surface RSS, file-descriptor, and OS-thread leak soak (`< 8 MiB` steady-state RSS delta, zero FD/thread growth across BAM, CRAM, pileup, Arrow consumed/unconsumed streams, NumPy, VCF/BCF, Tabix, FASTA, FASTX, and BGZF).
- **Static typing & runtime stub parity:** `mypy python/pysamx` (0 issues) and `python -m mypy.stubtest pysamx` (**0 errors** across all 5 modules, Linux & macOS).
- **Differential oracle vs `pysam 0.24.1`:** **9/9** parity suites passed on Linux (Docker `pysam 0.24.1`) and macOS (native `pysam 0.24.1`), including `diff_all_fixtures` (record-level parity across 138 BAM/SAM/CRAM fixtures) and `diff_vcf_corpus` (IUPAC REF, `%`/UTF-8, trailing missing FORMAT fields, duplicate INFO headers, undeclared INFO, mixed phasing, `fetch` rewind/errors, and auto-`END` BCF).
- **Bidirectional cross-read vs `pysam 0.24.1`:** 100% parity across BAM, SAM, CRAM, BGZF, Tabix `.tbi`/`.csi`, and VCF.gz/BCF.
- **Free-threaded `CPython 3.14t` (`_is_gil_enabled() == False`):** Passed natively on Linux (`3.14.10t`, 73 passed incl. audit regressions), Windows 11 (`3.14.10t`, 71 passed), and macOS `arm64` (`3.14.5t`, 71 passed) with `3.1–3.3×` multi-thread scaling across all three OSes.
- **Upstream `pysam 0.24.1` pytest suite (via `pysamx.install_as_pysam()`):** **906 passed, 11 failed, 94 errors, 5 skipped** in the strict unmodified run ([`metrics/upstream_pysam_0_24_1.json`](metrics/upstream_pysam_0_24_1.json) with exact JUnit test IDs for every failure/error) — **100%** on `AlignedSegment_test.py` (182/182), `AlignmentFileHeader_test.py` (41/41), `VariantFile_test.py` (63/63), `VariantRecord_test.py` (12/12), `faidx_test.py` (43/43), `tabixproxies_test.py` (46/46), and `test_samtools_python.py` (4/4); `StreamFiledescriptors_test.py` (1 passed, 1 skipped); `AlignmentFile_test.py` (363/368); `AlignmentFilePileup_test.py` (30/32 — remaining 2 test pysam's post-iteration `ValueError`); `tabix_test.py` (121 passed, 1 failed, 92 setup errors from omitted legacy `pysam.VCF`). Separately, running `--audit-blocked` with temporary stubs for the omitted legacy `pysam.VCF` and `pysam.bcftools` import blockers achieves **44/44 (100%)** on `TestVCFFromVariantFile_*` and **10/13** on `samtools_test.py` (see [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md)).
- **Licensing & CI:** Dual-licensed `MIT OR Apache-2.0` (`LICENSE-MIT`, `LICENSE-APACHE`), automated [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) (`scripts/third_party_notices.py --check`), GitHub Actions CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml), running `stubtest` and native `pysam==0.24.1` differential/cross-read gates), and multi-platform PyPI wheel workflow ([`.github/workflows/pypi.yml`](.github/workflows/pypi.yml)).

## Build & Verify (Dev via `helium`, Windows VM, and macOS)

```sh
scripts/hx 'cargo test --workspace && maturin develop --release && pytest -q && mypy python/pysamx && python -m mypy.stubtest pysamx'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness run'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness cross-read'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness bench'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness platform-check --bench-json metrics/perf.json'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness remote win'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness upstream --audit-blocked --skip-build-data'
```
