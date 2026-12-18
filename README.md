# pysamx

**A fast, memory-safe, Rust/PyO3 drop-in replacement for `pysam` — built on [`samx-core`](https://github.com/ravishar313/samx) and `noodles`, with native prebuilt wheels for Windows, macOS, Linux, and free-threaded Python (`3.13t`/`3.14t`).**

## Highlights

- **Zero C toolchain / `libhts` dependency:** Compiled pure Rust (`samx-core` + `noodles`) via PyO3 `0.30.1` (`gil_used = false`). Works natively on Windows, macOS, Linux, and free-threaded Python without WSL or system `htslib`.
- **Drop-in `pysam` API parity:** `AlignmentFile`, `AlignmentHeader`, `AlignedSegment` (including tags & `MM`/`ML` `modified_bases`), `PileupColumn`/`PileupRead`, `FastaFile`, `FastxFile`/`FastqProxy`, `BGZFile`, `TabixFile` + `tabix_compress`/`tabix_index` + row parsers (`asTuple`, `asBed`, `asGTF`, `asGFF3`, `asVCF`), `VariantFile`/`VariantHeader`/`VariantRecord` (VCF/VCF.gz/BCF), `samtools` CLI wrappers backed by `samx`, and `pysamx.install_as_pysam()` shim.
- **Memory-safe & Pythonic:** Catchable `ValueError`/`OSError` instead of C segfaults, picklable headers/records (`AlignedSegment`, `AlignmentHeader`, `FastqProxy`, `VariantHeader`, `VariantRecord`), `io.BytesIO` & OS file-descriptor support, cloud-native remote I/O (`http://`, `https://`, `s3://`, `gs://`, `htsget://`) via `samx-core`, and true GIL-free scaling on Python `3.14t`.
- **Non-breaking additive Rust fast paths:**
  - Streaming pushed-down filters on `AlignmentFile.fetch(..., min_mapq=, exclude_flags=, require_flags=, expr=)` (using `samx-core`'s filter expressions on raw BAM bytes before allocating Python objects).
  - Zero-copy Arrow C Data Interface (`__arrow_c_stream__`) via `fetch_arrow()` / `fetch_arrow_file()` straight into Polars, PyArrow, or DuckDB.
  - Direct `(4, L)` / `(6, L)` `uint32` NumPy arrays via `count_coverage(..., as_numpy=True)` and `pileup_numpy()`.
  - Sorted, deduplicated multi-region / BED queries via `fetch_regions()`.

## Quick Examples

### Drop-in `pysam` replacement

```python
import pysamx as pysam
# Or globally for third-party libraries:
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

Measured on `helium` against the pinned Docker `pysam 0.24.1` oracle on the large benchmark dataset (`/data/shared/samx-data/large`: 2M-read HG002 BAM, 12 GB indexed HG002 BAM, 500k CRAM, 3.1 GB GRCh38 FASTA, 500k gzipped FASTQ), pinned to CPUs `40-47`, 1 warmup + 5 timed runs (median & IQR). Full machine-readable data is in [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/perf.json`](metrics/perf.json), and [`metrics/mem.json`](metrics/mem.json).

### Track A — 1:1 `pysam` API parity

| Benchmark | `threads=1` speedup | `default` threads speedup | `pysam` median (default) | `pysamx` median (default) |
|---|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | **2.12×** | **5.56×** | 2.715 s | 488.2 ms |
| `bam_scan_fields` (2M reads) | **1.92×** | **3.50×** | 3.353 s | 957.5 ms |
| `bam_scan_tags` (2M reads) | **2.08×** | **4.03×** | 3.583 s | 890.2 ms |
| `bam_fetch_100win` (12 GB HG002) | **2.24×** | **4.19×** | 6.167 s | 1.472 s |
| `bam_write_500k` | **1.55×** | **4.04×** | 6.923 s | 1.711 s |
| `cram_scan_500k` | **1.08×** | **1.09×** | 881.0 ms | 805.1 ms |
| `pileup_10kb_nobaq` | **1.11×** | **1.04×** | 15.2 ms | 14.6 ms |
| `pileup_10kb_baq` | **1.12×** | **1.11×** | 160.4 ms | 144.1 ms |
| `count_coverage_100kb` | **8.99×** | **9.54×** | 325.2 ms | 34.1 ms |
| `faidx_10k_windows` (3.1 GB GRCh38) | **1.00×** | **0.99×** | 74.2 ms | 75.0 ms |
| `fastx_500k_gz` | **1.59×** | **1.59×** | 972.5 ms | 610.8 ms |
| `cli_flagstat_2m` | **2.57×** | **7.93×** | 2.284 s | 287.9 ms |
| `import_time` | — | **1.65×** | 29.3 ms | 17.8 ms |

### Track B — Additive fast paths & free-threaded `3.14t`

| Benchmark | Baseline (`pysamx` Python loop) | Fast path | Speedup |
|---|---:|---:|---:|
| `filtered_scan` (streaming `min_mapq=30, exclude_flags=0x900`, 2M reads) | 615.6 ms | 509.4 ms | **1.21×** (~6.5× vs `pysam`) |
| `bam_to_polars` (4 cols, 100 kb via `__arrow_c_stream__`) | 20.6 ms | 11.4 ms | **1.81×** |
| `coverage_numpy` (100 kb `(4, L)` `uint32`) | 34.3 ms | 19.1 ms | **1.80×** (~17× vs `pysam`) |
| `multi_region_bed` (500 BED windows, 12 GB BAM) | 42.871 s | 1.211 s | **35.40×** |
| `ft314_scaling` (`CPython 3.14.10t`, `gil=False`, 8 HG002 regions) | 1t = 187 ms | 2t = 100 ms (1.87×), 4t = 58 ms (3.24×), 8t = 56 ms (3.32×) | **3.32×** |

### Cross-Platform Verification & Native Benchmarks

Verified natively on **Linux (`x86_64`)**, **Windows 11 (`AMD64`, MSVC)**, and **macOS (`arm64`, Apple Silicon)** — every small differential probe and multi-GB large-dataset SHA-256 parity digest matches **bit-for-bit** across all three OSes (`metrics/results/{linux,windows,macos}.json`):

| Platform | Python / 3.14t (`gil=False`) | Rust + Pytest | Parity Digests | 2M BAM Scan (default) | 100 kb Coverage | BED 500-win | 3.14t Scaling (1t→8t) |
|---|---|---|---|---:|---:|---:|---:|
| **Linux (`x86_64`)** | 3.12.16 / 3.14.10t (`64` pass) | 7/7 + 102/102 | 15/15 ref | **488 ms** (**5.56×** vs `pysam`) | **34.1 ms** (**9.54×**) | **35.40×** | **3.32×** |
| **Windows 11 (`AMD64`)** | 3.12.16 / 3.14.10t (`62` pass) | 7/7 + 100/100* | **15/15 match** | **790 ms** (RSS 25.4 MiB) | **49.2 ms** (RSS 33.8 MiB) | **43.82×** | **3.33×** |
| **macOS (`arm64`)** | 3.12.9 / 3.14.5t (`62` pass) | 7/7 + 100/100* | **11/11 match** | **353 ms** (**5.85×** vs native `pysam`) | **17.8 ms** (**9.57×**) | **72.17×** | **3.34×** |

*\*2 Docker-oracle-only tests skip cleanly where the Linux Docker oracle isn't running. Full per-OS scoreboards: [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/scoreboard-windows.md`](metrics/scoreboard-windows.md), [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md).*

## Verification Summary

- **Rust quality gates (`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test`):** 7/7 passed on Linux, Windows 11 (MSVC), and macOS (`arm64`), 0 warnings.
- **Python suite (`pytest`):** 102/102 passed on Linux; 100/100 (+ 2 Docker-only skips) on Windows 11 and macOS `arm64` — unit, integration, Unicode/spaces/CRLF/307-char Windows long paths, cloud remote I/O (`http://`, `s3://`, `gs://`, `htsget://` + remote `pileup`/`faidx`), Hypothesis property fuzzing, 2,000-handle / 200k-record zero-leak soak, and `pathlib.Path` zero-growth check.
- **Static typing (`mypy python/pysamx`):** 0 issues across all Python modules and `.pyi` stubs (Linux & macOS).
- **Differential oracle vs Docker `pysam 0.24.1`:** 7/7 parity suites passed (`canary`, `header_segment`, `alignment_file`, `pileup`, `seq_bgz_cli`, `tabix`, `variant_file`).
- **Bidirectional cross-read vs `pysam 0.24.1`:** 100% parity across BAM, SAM, CRAM, BGZF, Tabix `.tbi`/`.csi`, and VCF.gz/BCF.
- **Free-threaded `CPython 3.14t` (`_is_gil_enabled() == False`):** Passed natively on Linux (`3.14.10t`, 64/64), Windows 11 (`3.14.10t`, 62/62 + 2 Docker skips), and macOS `arm64` (`3.14.5t`, 62/62 + 2 Docker skips) with `3.3×` multi-thread scaling on all three OSes.
- **Upstream `pysam 0.24.1` pytest suite (via `pysamx.install_as_pysam()`):** **903 tests passing** (`metrics/upstream_pysam_0_24_1.json`) — **100%** on `AlignmentFileHeader_test.py` (41/41), `VariantFile_test.py` (63/63), `VariantRecord_test.py` (12/12), `tabixproxies_test.py` (46/46), `test_samtools_python.py` (4/4), and `StreamFiledescriptors_test.py` (1/1); **99.5%** on `AlignedSegment_test.py` (181/182); **98.6%** on `AlignmentFile_test.py` (363/368); **93.8%** on `AlignmentFilePileup_test.py` (30/32 — remaining 2 intentionally test pysam's post-iteration `ValueError`, whereas `pysamx` keeps columns safely materialized); 41/43 on `faidx_test.py` (43/43 standalone); and 121/122 on `tabix_test.py` (100% of `TabixFile`/`tabix_index`/`tabix_compress`/remote HTTP). Remaining failures/errors are Cython `.pxd`/C-ABI tests, omitted `bcftools` CLI wrappers, and the deprecated legacy `pysam.VCF` text parser (see [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md)).
- **Licensing & CI:** Dual-licensed `MIT OR Apache-2.0` (`LICENSE-MIT`, `LICENSE-APACHE`), automated [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) (`scripts/third_party_notices.py --check`), GitHub Actions CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)), and multi-platform PyPI wheel workflow ([`.github/workflows/pypi.yml`](.github/workflows/pypi.yml)).

## Build & Verify (Dev via `helium`, Windows VM, and macOS)

```sh
scripts/hx 'cargo test --workspace && maturin develop --release && pytest -q && mypy python/pysamx'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness run'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness cross-read'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness bench'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness platform-check --bench-json metrics/perf.json'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness remote win'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness upstream --skip-build-data'
```
