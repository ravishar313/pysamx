# pysamx

**A fast, memory-safe Rust/PyO3 replacement for `pysam` — built on [`samx-core`](https://github.com/ravishar313/samx) and `noodles`, supporting Windows, macOS, Linux, and free-threaded Python (`3.14t`).**

## Install

**PyPI (Windows, macOS & Linux — 35 prebuilt wheels for CPython `3.9–3.14` + `3.14t`, no compiler needed):**
```sh
pip install pysamx
# or
uv add pysamx
```
Installing from PyPI automatically pulls `samx>=0.3.2` for `pysam.<samtools_cmd>()` CLI wrappers. Prebuilt wheels cover Linux `manylinux_2_28` (`x86_64`, `aarch64`), macOS (`arm64`, `x86_64`), and native Windows (`x64`), plus an `sdist` source tarball on [PyPI](https://pypi.org/project/pysamx/) and [GitHub Releases](https://github.com/ravishar313/pysamx/releases).

**Bioconda (in review — all CI checks passing):** [bioconda/bioconda-recipes#73773](https://github.com/bioconda/bioconda-recipes/pull/73773) (`linux-64`, `linux-aarch64`, `osx-64`, `osx-arm64`, with BioContainers generated automatically on merge).

## Highlights

- **Zero system `libhts` / `htslib` dependency:** Compiled via Rust and PyO3 `0.30.1` (`gil_used = false`) on `samx-core` and `noodles` (Cargo dependencies include C-sys crates `libdeflate-sys` and `ring` built automatically via `cc` at wheel build time — no system `htslib`, `libcurl`, or WSL required).
- **High-parity `pysam` API for core bioinformatics workflows:** Subclassable core types inheriting `HTSFile` (`AlignmentFile`, `AlignmentHeader`, `AlignedSegment` including tags & `MM`/`ML` `modified_bases`, `PileupColumn`/`PileupRead`, `IndexedReads`, `FastaFile`, `FastxFile`/`FastqProxy`/`FastxRecord`, `BGZFile` with `io.TextIOWrapper` support, `TabixFile` + `tabix_compress`/`tabix_index` + mutable row parsers `asTuple`/`asBed`/`asGTF`/`asGFF3`/`asVCF`, lazy-unpacking `VariantFile`/`VariantHeader`/`VariantRecord` for VCF/VCF.gz/BCF), `samtools` CLI wrappers backed by `samx>=0.3.2`, and `pysamx.install_as_pysam()`. See [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md) for omitted legacy/advanced surfaces.
- **Memory-safe & Pythonic:** Catchable `ValueError`/`OSError`/`RuntimeError` instead of C segfaults (including explicit close mid-iteration, re-entrant file-like callbacks, oversized write counts, and corrupt BCF/BAM/header-`IDX` files), automatic writer flush on drop/cycle-GC/interpreter exit, GC cycle traversal on handles/proxies, picklable headers/records (`AlignedSegment`, `AlignmentHeader`, `FastqProxy`, `VariantHeader`, `VariantRecord`), `io.BytesIO` & OS file-descriptor support, remote I/O (`http://`, `https://`, `s3://`, `s3+http://`, `s3+https://`, `gs://`, `htsget://`) via `samx-core`, and true GIL-free scaling on Python `3.14t`.
- **Non-breaking additive Rust fast paths:**
  - Streaming pushed-down filters on `AlignmentFile.fetch(..., min_mapq=, exclude_flags=, require_flags=, expr=)` (filtering on raw BAM bytes before allocating Python objects).
  - Zero-copy Arrow C Data Interface (`__arrow_c_stream__`) via `fetch_arrow()` / `fetch_arrow_file()` straight into Polars, PyArrow, or DuckDB.
  - Direct `(4, L)` / `(6, L)` `uint32` NumPy arrays via `count_coverage(..., as_numpy=True)` and `pileup_numpy()`.
  - Sorted, deduplicated multi-region / BED queries via `fetch_regions()`.

## Quick Examples

### Core `pysam`-compatible workflow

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

Linux (`x86_64`) Track A, Track B, upstream suite, and parity digests are measured from clean `v0.1.3` build (**`a19001c`**, `dirty=False`), with strict checksum equality enforced on every Track A row. Both the stock PyPI `pysam 0.24.1` wheel (`HAVE_LIBDEFLATE=False`) and a native host-compiled `libdeflate`-linked `pysam 0.24.1` (`HAVE_LIBDEFLATE=True`, no Docker) are measured below on the same CPUs (`40–47`). macOS (`arm64`) and Windows 11 (`AMD64`) cross-platform baselines below were measured on `v0.1.0` (`e44daed`, `dirty=False`).

> **Important methodological notes:**
> - **`threads=1`** is a strict 1-thread vs 1-thread comparison. **`default`** reflects out-of-the-box defaults (`pysamx` uses `min(4, cores)` threads; `pysam` uses `1` thread).
> - **Compression library & Docker vs native:** The stock PyPI `pysam 0.24.1` wheel reports **`HAVE_LIBDEFLATE=False`** (`zlib`), whereas `pysamx` uses `libdeflate` via `samx-core`. To remove both the `zlib`-vs-`libdeflate` and Docker confounds, the second table below compares host `pysamx` directly against a **native source-built `pysam 0.24.1` linked against system `libdeflate` (`HAVE_LIBDEFLATE=True`, no Docker)** on the exact same machine and CPUs (`40–47`) — `pysamx` still wins **15/17 default rows** (`1.04×–7.90×`) and **12/16 single-thread rows** (`1.06×–6.98×`) while using less single-thread RSS on **15/16 rows** ([`metrics/scoreboard-linux-libdeflate.md`](metrics/scoreboard-linux-libdeflate.md)). On **macOS `arm64`** (`e44daed`, pre-`0.1.1` lazy-VCF & pre-`0.1.3` Tabix BGZF cache, native host vs host on the 482 MB `chr20_2M` subset), see [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md).
> - **Per-process RSS:** Linux measures true per-process `/proc/self/status` `VmHWM` (no parent `fork` floor); CLI rows sum worker and external-child peaks (Linux child `VmHWM` sampled every 1 ms). Full unedited machine-readable data is in [`metrics/perf.json`](metrics/perf.json), [`metrics/perf-linux-libdeflate.json`](metrics/perf-linux-libdeflate.json), [`metrics/mem.json`](metrics/mem.json), [`metrics/mem-linux-libdeflate.json`](metrics/mem-linux-libdeflate.json), [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/scoreboard-linux-libdeflate.md`](metrics/scoreboard-linux-libdeflate.md), [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md), and [`metrics/scoreboard-windows.md`](metrics/scoreboard-windows.md).

### Track A — 1:1 `pysam` API parity vs stock PyPI `pysam 0.24.1` (`HAVE_LIBDEFLATE=False`, Linux `x86_64`, CPUs `40–47`, `runs=5`, `large`)

Dataset: `/data/shared/samx-data/large` (2M-read HG002 BAM, 12 GB indexed HG002 BAM, 500k CRAM, 3.1 GB GRCh38 FASTA, 500k gzipped FASTQ, plus deterministic 50k-row BED.gz and 20k-record × 4-sample VCF.gz & BCF).

| Benchmark | `threads=1` (`pysam` → `pysamx`) | `threads=1` speedup | `default` (`pysam` 1t → `pysamx` 4t) | `default` speedup | RSS `pysam` → `pysamx` (`1t` / `4t` MiB) |
|---|---:|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | 2.738 s → 1.332 s | **2.06×** | 2.731 s → 551.1 ms | **4.96×** | 25.2 → 25.9 / 25.0 → 33.1 |
| `bam_scan_fields` (2M reads) | 4.463 s → 2.670 s | **1.67×** | 4.472 s → 1.819 s | **2.46×** | 25.1 → 26.0 / 25.2 → 33.0 |
| `bam_scan_full` (500k reads: seq/qual/cigar/tags) | 2.209 s → 1.685 s | **1.31×** | 2.351 s → 1.484 s | **1.58×** | 25.2 → 26.1 / 25.1 → 33.3 |
| `bam_scan_tags` (2M reads) | 3.599 s → 1.804 s | **2.00×** | 3.610 s → 970.7 ms | **3.72×** | 25.3 → 25.9 / 25.1 → 33.3 |
| `bam_fetch_100win` (12 GB HG002) | 6.154 s → 2.797 s | **2.20×** | 6.162 s → 1.829 s | **3.37×** | 26.3 → 26.8 / 26.1 → 38.4 |
| `bam_write_500k` | 6.909 s → 4.513 s | **1.53×** | 6.911 s → 1.874 s | **3.69×** | 26.0 → 26.3 / 26.0 → 35.1 |
| `cram_scan_500k` | 905.0 ms → 829.6 ms | **1.09×** | 883.9 ms → 899.7 ms | **0.98×** | 33.7 → 47.7 / 34.8 → 46.5 |
| `pileup_10kb_nobaq` | 15.3 ms → 13.9 ms | **1.10×** | 15.0 ms → 14.9 ms | **1.01×** | 27.8 → 26.8 / 28.4 → 33.8 |
| `pileup_10kb_baq` | 159.9 ms → 141.3 ms | **1.13×** | 158.1 ms → 144.2 ms | **1.10×** | 89.2 → 89.9 / 88.9 → 95.9 |
| `count_coverage_100kb` | 322.6 ms → 39.9 ms | **8.08×** | 327.2 ms → 36.3 ms | **9.02×** | 28.5 → 29.8 / 28.9 → 39.5 |
| `faidx_10k_windows` (3.1 GB GRCh38) | 81.5 ms → 79.7 ms | **1.02×** | 82.7 ms → 79.2 ms | **1.04×** | 27.5 → 24.5 / 27.4 → 24.6 |
| `fastx_500k_gz` | 970.7 ms → 649.6 ms | **1.49×** | 979.7 ms → 644.0 ms | **1.52×** | 24.6 → 21.8 / 24.6 → 21.9 |
| `tabix_fetch_100win` (50k-row BED.gz) | 97.7 ms → 21.4 ms | **4.56×** | 66.9 ms → 20.9 ms | **3.20×** | 24.8 → 23.1 / 24.8 → 23.1 |
| `vcf_scan` (20k variants × 4 samples) | 103.8 ms → 57.9 ms | **1.79×** | 100.6 ms → 57.1 ms | **1.76×** | 25.2 → 23.8 / 25.3 → 23.8 |
| `bcf_scan` (20k variants × 4 samples) | 105.5 ms → 78.5 ms | **1.34×** | 107.8 ms → 77.2 ms | **1.40×** | 25.4 → 23.1 / 25.2 → 23.1 |
| `cli_flagstat_2m` | 2.217 s → 936.4 ms | **2.37×** | 2.283 s → 271.1 ms | **8.42×** | 26.6 → 31.3 / 25.0 → 36.8 |
| `import_time` | — | — | 28.6 ms → 21.3 ms | **1.35×** | — / 17.0 → 18.0 |

### Track A (Apples-to-Apples) — Native host-vs-host vs `libdeflate`-linked `pysam 0.24.1` (`HAVE_LIBDEFLATE=True`, no Docker)

Same machine, same CPUs (`40–47`), same `large` dataset (`runs=5`), with `pysam 0.24.1` built natively from source linked against system `libdeflate` ([`metrics/scoreboard-linux-libdeflate.md`](metrics/scoreboard-linux-libdeflate.md)):

| Benchmark | `threads=1` (`pysam` → `pysamx`) | `threads=1` speedup | `default` (`pysam` 1t → `pysamx` 4t) | `default` speedup | RSS `pysam` → `pysamx` (`1t` / `4t` MiB) |
|---|---:|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | 1.709 s → 1.331 s | **1.28×** | 1.718 s → 540.5 ms | **3.18×** | 30.0 → 25.9 / 29.7 → 33.2 |
| `bam_scan_fields` (2M reads) | 3.090 s → 2.634 s | **1.17×** | 3.070 s → 1.815 s | **1.69×** | 29.7 → 26.0 / 29.9 → 33.3 |
| `bam_scan_full` (500k reads) | 1.672 s → 1.689 s | **0.99×** | 1.670 s → 1.606 s | **1.04×** | 30.1 → 26.1 / 29.9 → 33.4 |
| `bam_scan_tags` (2M reads) | 2.449 s → 1.767 s | **1.39×** | 2.443 s → 967.8 ms | **2.52×** | 29.9 → 26.0 / 30.0 → 33.3 |
| `bam_fetch_100win` (12 GB HG002) | 3.770 s → 2.806 s | **1.34×** | 3.756 s → 1.811 s | **2.07×** | 31.1 → 26.8 / 30.9 → 39.2 |
| `bam_write_500k` | 4.082 s → 4.473 s | **0.91×** | 4.097 s → 1.894 s | **2.16×** | 30.9 → 26.7 / 31.1 → 35.7 |
| `cram_scan_500k` | 859.5 ms → 810.2 ms | **1.06×** | 863.0 ms → 812.3 ms | **1.06×** | 41.1 → 49.9 / 40.8 → 49.7 |
| `pileup_10kb_nobaq` | 12.4 ms → 14.0 ms | **0.88×** | 12.3 ms → 15.2 ms | **0.81×** | 32.8 → 26.6 / 32.8 → 33.9 |
| `pileup_10kb_baq` | 157.0 ms → 140.0 ms | **1.12×** | 157.5 ms → 143.9 ms | **1.09×** | 95.6 → 89.8 / 95.6 → 96.1 |
| `count_coverage_100kb` | 283.2 ms → 40.6 ms | **6.98×** | 284.1 ms → 35.9 ms | **7.90×** | 34.1 → 29.9 / 34.1 → 39.1 |
| `faidx_10k_windows` (3.1 GB GRCh38) | 73.0 ms → 78.4 ms | **0.93×** | 74.2 ms → 79.5 ms | **0.93×** | 31.8 → 24.6 / 31.8 → 24.6 |
| `fastx_500k_gz` | 695.8 ms → 650.4 ms | **1.07×** | 699.9 ms → 643.7 ms | **1.09×** | 28.9 → 21.9 / 29.0 → 21.9 |
| `tabix_fetch_100win` (50k-row BED.gz) | 54.6 ms → 20.9 ms | **2.61×** | 54.9 ms → 21.1 ms | **2.60×** | 29.5 → 23.1 / 29.4 → 23.1 |
| `vcf_scan` (20k variants × 4 samples) | 84.8 ms → 60.1 ms | **1.41×** | 83.3 ms → 65.4 ms | **1.27×** | 30.0 → 23.8 / 29.9 → 23.7 |
| `bcf_scan` (20k variants × 4 samples) | 84.0 ms → 77.3 ms | **1.09×** | 84.3 ms → 77.9 ms | **1.08×** | 29.8 → 23.1 / 29.6 → 23.1 |
| `cli_flagstat_2m` | 1.245 s → 1.291 s | **0.96×** | 1.334 s → 292.7 ms | **4.56×** | 31.0 → 31.4 / 29.9 → 37.7 |
| `import_time` | — | — | 27.7 ms → 21.2 ms | **1.31×** | — / 25.0 → 18.0 |

### Track B — Additive fast paths (`pysamx` vs `pysamx`) & free-threaded `3.14t`

All Track B fast paths are compared against an interleaved, warmed-up, equal-output `pysamx` Python-loop baseline at `threads=1` (`multi_region_bed` also verifies identical `12,780`-read output against `pysam 0.24.1`):

| Benchmark | Baseline (`pysamx`, `threads=1`) | Fast path (`threads=1`) | Speedup |
|---|---:|---:|---:|
| `filtered_scan` (`min_mapq=30, exclude_flags=0x900`, 2M reads) | 1.489 s | 1.427 s | **1.04×** |
| `bam_to_polars` (4 cols, 100 kb via `__arrow_c_stream__`) | 24.1 ms | 18.2 ms | **1.32×** |
| `coverage_numpy` (100 kb `(4, L)` `uint32`) | 40.3 ms | 23.6 ms | **1.71×** |
| `multi_region_bed` (500 dense 22–24 bp primer windows in 75 kb span, 12 GB BAM, `12,780` reads)* | 923.2 ms *(PyPI `pysam`: 1.500 s; native `libdeflate` `pysam`: 877 ms)* | 18.7 ms | **49.43×** *(80.3× vs PyPI / 46.3× vs native `libdeflate` `pysam`)* |
| `ft314_scaling` (`CPython 3.14.10t`, `gil=False`, 8 HG002 regions, 5 runs; [`perf-linux-libdeflate.json`](metrics/perf-linux-libdeflate.json)) | 1t = 188 ms | 2t = 102 ms (1.86×), 4t = 60 ms (3.15×), 8t = 63 ms (3.01×) | **3.15×** |

*\*Workload caveat: `multi_region_bed`'s 49.4× speedup reflects dense short amplicon/primer windows within a 75 kb span where repeated per-window seeks re-decompress overlapping BGZF blocks; sparser disjoint windows across wider spans see smaller gains.*

### Cross-Platform Verification & Native Benchmarks

Verified natively on **Linux (`x86_64`, `a19001c` `v0.1.3`)**, **Windows 11 (`AMD64`, MSVC, `e44daed` `v0.1.0`)**, and **macOS (`arm64`, Apple Silicon, `e44daed` `v0.1.0`)** (and across all three OSes in GitHub Actions CI + PyPI wheel builds). All full small-probe and sampled large-dataset SHA-256 parity digests match identically across all three OSes ([`metrics/results/{linux,windows,macos}.json`](metrics/results/)):

| Platform | Dataset / Oracle | Python / 3.14t (`gil=False`) | Rust + Pytest | Parity Digests | 2M BAM Scan (`1t` / `default`) | 100 kb Coverage (`1t` / `default`) | BED 500-win | 3.14t Scaling (1t→8t) |
|---|---|---|---|---|---:|---:|---:|---:|
| **Linux (`x86_64`, `a19001c`)** | Full `large` (12 GB HG002) / Docker `pysam 0.24.1` (`runs=5`) | 3.12.16 / 3.14.10t (`99` pass, `1` skip) | 25/25 + 138/138* | 17/17 ref | **1.33 s** (2.06×) / **551 ms** (4.96×) | **39.9 ms** (8.08×) / **36.3 ms** (9.02×) | **49.43×** | **3.15×** (5 runs) |
| **Windows 11 (`AMD64`, `e44daed`)** | Full `large` (12 GB HG002) / no native `pysam` (`runs=3`) | 3.12.16 / 3.14.10t (`89` pass, `3` skip) | 23/23 + 128/128* | **17/17 match** | **1.59 s** (23.4 MiB) / **768 ms** (30.0 MiB) | **42.7 ms** (26.9 MiB) / **43.9 ms** (38.6 MiB) | **48.70×** | **3.09×** (3 runs) |
| **macOS (`arm64`, `e44daed`)** | `chr20_2M` subset (482 MB) / native `pysam 0.24.1` (`runs=5`) | 3.12.9 / 3.14.5t (`89` pass, `3` skip) | 23/23 + 128/128* | **13/13 match** | **645 ms** (1.25×) / **242 ms** (3.32×) | **14.9 ms** (8.03×) / **11.7 ms** (9.88×) | **41.94×** | **3.26×** (5 runs) |

*\*On `3.12`, 4 `pysam`-installed fastpath tests skip when `pysam` is absent (all 4 verified passing natively on macOS against `pysam 0.24.1`), plus 2 Docker-oracle-only tests where Linux Docker isn't running. On `3.14t`, 1 `pyarrow`-optional test skips (plus the 2 Docker-only tests on Windows and macOS).*

## Downstream Ecosystem Compatibility

Tested end-to-end on Linux (`x86_64`, CPUs `40–47`, 1 warmup + 3 timed runs, GIAB HG002) by injecting `pysamx 0.1.3` into **unmodified third-party Python bioinformatics tools** solely via a 2-line `sitecustomize.py` calling `pysamx.install_as_pysam(compat_version=True)` — zero edits to any tool ([`metrics/downstream.json`](metrics/downstream.json)):

| Unmodified Tool | Workload (GIAB HG002) | PyPI `pysam 0.24.1` | Native `libdeflate` `pysam` | `pysamx 0.1.3` | Speedup (PyPI / `libdeflate`) | Output Parity |
|---|---|---:|---:|---:|---:|---|
| **`UMI-tools 1.1.6`** (`dedup --paired`) | 500k paired UMI reads → `478,449` BAM records | `21.38 s` | `14.81 s` | **`8.96 s`** | **`2.39×`** / **`1.65×`** | **100% record-identical** *(verified by real `pysam`)* |
| **`RSeQC 5.0.6`** (`bam_stat.py`) | `2,013,896` reads | `6.02 s` | `4.68 s` | **`2.83 s`** | **`2.13×`** / **`1.65×`** | **100% byte-identical** |
| **`deepTools 3.5.6`** (`bamCoverage -p 1`) | 12 GB HG002 (`chr20:30M–31M`, bedGraph) | `12.39 s` | `10.87 s` | **`9.76 s`** | **`1.27×`** / **`1.11×`** | **100% byte-identical** |
| **`deepTools 3.5.6`** (`bamCoverage -p 4`) | 12 GB HG002 (`chr20:30M–32M`, 4 forked workers) | `16.67 s` | `14.73 s` | **`13.29 s`** | **`1.25×`** / **`1.11×`** | **100% byte-identical** |
| **`NanoStat 1.6.0`** (`--bam -t 1`) | `2,013,896` reads | `15.57 s` | `14.29 s` | **`13.15 s`** | **`1.18×`** / **`1.09×`** | **100% byte-identical** |
| **`sinto 0.10.1`** (`fragments -p 1`) | 500k barcoded paired reads (`212,330` frags) | `5.63 s` | `5.28 s` | **`4.86 s`** | **`1.16×`** / **`1.09×`** | **100% byte-identical** *(`PYTHONHASHSEED=0`)* |
| **`RSeQC 5.0.6`** (`clipping_profile.py`) | `2,013,896` reads (`-s PE`) | `22.73 s` | `21.37 s` | **`20.35 s`** | **`1.12×`** / **`1.05×`** | **100% byte-identical** (`.xls`) |
| **`RSeQC 5.0.6`** (`read_duplication.py`) | `2,013,896` reads | *(parity)* | *(parity)* | *(parity)* | — | **100% byte-identical** (`seq` + `pos` `.xls`) |
| **`vcfpy 0.14.2`** | 20k VCF.gz scan + 100 Tabix fetches | `0.814 s` | `0.819 s` | `0.827 s` | `0.98×` / `0.99×` | **100% byte-identical** *(pure-Python parser bound)* |

> **Notes:** `deepTools 4.1.0` moved `bamCoverage`/`multiBamSummary` to a compiled native extension (`deeptools.hp.r_bamcoverage`) that bypasses `pysam` (`1.00×`, 100% identical output); `deepTools 3.5.6` is the `pysam`-backed release tested above. `sinto fragments` breaks duplicate cell-barcode ties using Python hash order (`pysam` run 1 ≠ run 2 unless `PYTHONHASHSEED=0`, under which all `212,330` fragments match byte-for-byte; coordinate+count digests always match identically). Packages that compile against `pysam`'s Cython C-ABI (`cimport pysam`, e.g., `whatshap`, `pysamstats`) are out of scope (see [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md)).

## Verification Summary

- **Rust quality gates (`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --locked` on Linux & macOS local; `cargo test -p pysamx-core --locked` on Windows MSVC & macOS CI):** 25/25 Rust tests passed on Linux (`a19001c`; 23/23 on `e44daed` Windows/macOS), 0 warnings.
- **Python suite (`pytest`):** 138 passed on Linux (`a19001c`); 128 passed on `e44daed` Windows 11 and macOS `arm64` (plus 4/4 `test_fastpaths_against_native_pysam` verified against native `pysam 0.24.1` on macOS) — covering unit, integration, parity-completion (`0` keyword-parameter renames across all 441 shared callables, open file-object sibling index fetch, `s3+http`/`s3+https`/`gs://`/non-Range HTTP fallback, VCF/BCF `.` vs `""` string/character parity, lenient missing header `Description`, bare `##key`, lowercase `Type=`, `Number=-1`, duplicate `##fileformat=`, `PASS` on empty `.` filters, `TabixFile` metadata & multi-block BGZF cache/cursor parity, `GFF3Proxy.as_dict`, `BGZFile.readline(size=)`, and enum constants), audit regressions (unclosed writer drop/cycle/atexit flush including `BGZFile`, temporary `AlignmentFile` handle iterators, bounded non-VCF rejection and compressed VCF/BCF `##k=v` header-bomb, sparse `IDX=` allocation-bomb, and truncated `l_text` caps while supporting >1 MiB valid VCF `#CHROM`/`##` header lines and linear `O(N)` multi-100k-contig `str(header)`, lazy VCF/BCF record unpacking parity and concurrent mutation safety, VCF/BCF GATK header-order BCF→BCF roundtrips, `rec.filter.add()` PASS-replacement & undeclared-filter `KeyError` parity, IUPAC/lowercase/Latin-1 FORMAT & INFO/bijective `U+E000`/`.`/`""`/`%`/UTF-8/missing-scalar-`DP=.` fidelity, single- and multi-threaded mutex/GIL/3.14t-GC deadlock resistance across `GTFProxy`, `GFF3Proxy`, `FastxFile`, and `PileupColumn`, TBI/CSI large-coordinate clamping, oversized `write()` / `batch_size` / corrupt BCF `n_fmt_sample`, invalid empty non-string/type-0 & duplicate FORMAT keys, `16M`-cell sample×FORMAT cap & record framing, and pre-validated corrupt `.bai`/`.tbi`/`.csi`/`.fai` panic & memory safety with silent stderr, offset-based `IndexedReads`, `BGZFile` `io.TextIOWrapper`, `HTSFile` inheritance, callable `is_open`, `len(PileupColumn)`, `VariantHeaderRecord`, `rec.filter`/`rec.format`, and subclassing), Unicode/spaces/CRLF/307-char Windows paths, local mock remote I/O (`http://`, `s3://`, `gs://`, `htsget://`), Hypothesis fuzzing, and a multi-surface RSS, file-descriptor, and OS-thread leak soak (`< 8 MiB` steady-state RSS delta, zero FD/thread growth across BAM, CRAM, pileup, Arrow consumed/unconsumed streams, NumPy, VCF/BCF, Tabix, FASTA, FASTX, and BGZF).
- **Static typing & runtime stub parity:** `mypy python/pysamx` (0 issues) and `python -m mypy.stubtest pysamx` (**0 errors** across all 5 modules on Linux & macOS; verifies `pysamx`'s stubs match `pysamx`'s runtime extension).
- **Differential oracle vs `pysam 0.24.1`:** **9/9** parity suites passed on Linux (Docker `pysam 0.24.1`) and macOS (native `pysam 0.24.1`), including `diff_all_fixtures` (**117** readable fixtures / **11,281** records compared with typed tags at a 2,000-record/file cap affecting 3 large fixtures, plus **21** error-parity fixtures = 138 total) and `diff_vcf_corpus` (synthetic VCF/BCF edge cases plus **28** upstream VCF/BCF fixtures — 24 readable / 111 records + 4 error fixtures — on Linux).
- **Bidirectional cross-read vs `pysam 0.24.1`:** 100% pass in **both directions** (`pysamx -> pysam` and `pysam -> pysamx`) across BAM, SAM, CRAM, BGZF, Tabix (`.tbi`/`.csi`), VCF.gz (`.tbi`), and BCF (`.csi`), including indexed fetch for Tabix/VCF/BCF indexes (BAM `.bai`/`.crai` indexing is delegated to `samx` CLI), verified on Linux (Docker) and macOS (native).
- **Free-threaded `CPython 3.14t` (`_is_gil_enabled() == False`):** Passed natively on Linux (`3.14.10t`, 99 passed, 1 skipped at `a19001c`), Windows 11 (`3.14.10t`, 89 passed, 3 skipped at `e44daed`), and macOS `arm64` (`3.14.5t`, 89 passed, 3 skipped at `e44daed`) — including all audit and parity-completion regressions — with `3.09–3.26×` multi-thread scaling across all three OSes.
- **Upstream `pysam 0.24.1` pytest suite (via `pysamx.install_as_pysam()`):** **910 passed, 7 failed, 94 errors, 5 skipped** in the strict unmodified run ([`metrics/upstream_pysam_0_24_1.json`](metrics/upstream_pysam_0_24_1.json) with exact `git_sha`/`git_dirty`/`timestamp_utc` and JUnit test IDs for every failure/error) — **100%** on `AlignedSegment_test.py` (182/182), `AlignmentFileHeader_test.py` (41/41), `VariantFile_test.py` (63/63), `VariantRecord_test.py` (12/12), `faidx_test.py` (43/43), `tabixproxies_test.py` (46/46), and `test_samtools_python.py` (4/4); `StreamFiledescriptors_test.py` (1 passed, 1 skipped); `AlignmentFile_test.py` (**367/368** — the sole remaining failure is BGZF compressed-block byte-length equality in `testBAMWholeFile` due to `libdeflate` vs `zlib`); `AlignmentFilePileup_test.py` (30/32 — remaining 2 test pysam's post-iteration `ValueError`); `compile_test.py` (0/3, 2 skipped — Cython C-ABI out of scope); `tabix_test.py` (121 passed, 1 failed, 92 setup errors from omitted legacy `pysam.VCF`); `samtools_test.py` and `typechecking_test.py` (1 collection error each from omitted `pysam.bcftools`). Separately, running `--audit-blocked` ([`metrics/upstream_pysam_0_24_1_audit_blocked.json`](metrics/upstream_pysam_0_24_1_audit_blocked.json)) with temporary stubs for the omitted legacy `pysam.VCF` and `pysam.bcftools` import blockers achieves **46/46 (100%)** on `TestVCFFromVariantFile` and **10/13** on `samtools_test.py` (see [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md)).
- **Licensing & CI workflows:** Dual-licensed `MIT OR Apache-2.0` (`LICENSE-MIT`, `LICENSE-APACHE`), automated [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) (`scripts/third_party_notices.py --check`) and `licenses/*` bundled into wheels via PEP 639 `license-files`, GitHub Actions CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml), 4/4 jobs passing on Linux, free-threaded `3.14t`, macOS, and Windows including `stubtest` and native `pysam==0.24.1` differential/cross-read gates), and multi-platform PyPI wheel workflow ([`.github/workflows/pypi.yml`](.github/workflows/pypi.yml), 18/18 jobs passing and publishing 35 wheels + `sdist` to PyPI).

## Build & Verify (Dev via `helium`, Windows VM, and macOS)

```sh
scripts/hx 'cargo test --workspace && maturin develop --release && pytest -q && mypy python/pysamx && python -m mypy.stubtest pysamx'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness run'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness cross-read'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness bench'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness platform-check --bench-json metrics/perf.json'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness upstream --audit-blocked --skip-build-data'
```
