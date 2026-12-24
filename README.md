# pysamx

**A fast, memory-safe Rust/PyO3 replacement for `pysam` — built on [`samx-core`](https://github.com/ravishar313/samx) and `noodles`, supporting Windows, macOS, Linux, and free-threaded Python (`3.14t`).**

## Install

**PyPI (Windows, macOS & Linux — 35 prebuilt wheels for CPython `3.9–3.14` + `3.14t`, no compiler needed):**
```sh
pip install pysamx
# or
uv add pysamx
```
Installing from PyPI automatically pulls `samx>=0.3.0` for `pysam.<samtools_cmd>()` CLI wrappers. Prebuilt wheels cover Linux `manylinux_2_28` (`x86_64`, `aarch64`), macOS (`arm64`, `x86_64`), and native Windows (`x64`), plus an `sdist` source tarball on [PyPI](https://pypi.org/project/pysamx/) and [GitHub Releases](https://github.com/ravishar313/pysamx/releases).

**Bioconda (in review — all CI checks passing):** [bioconda/bioconda-recipes#73773](https://github.com/bioconda/bioconda-recipes/pull/73773) (`linux-64`, `linux-aarch64`, `osx-64`, `osx-arm64`, with BioContainers generated automatically on merge).

## Highlights

- **Zero system `libhts` / `htslib` dependency:** Compiled via Rust and PyO3 `0.30.1` (`gil_used = false`) on `samx-core` and `noodles` (Cargo dependencies include C-sys crates `libdeflate-sys` and `ring` built automatically via `cc` at wheel build time — no system `htslib`, `libcurl`, or WSL required).
- **High-parity `pysam` API for core bioinformatics workflows:** Subclassable core types inheriting `HTSFile` (`AlignmentFile`, `AlignmentHeader`, `AlignedSegment` including tags & `MM`/`ML` `modified_bases`, `PileupColumn`/`PileupRead`, `IndexedReads`, `FastaFile`, `FastxFile`/`FastqProxy`/`FastxRecord`, `BGZFile` with `io.TextIOWrapper` support, `TabixFile` + `tabix_compress`/`tabix_index` + mutable row parsers `asTuple`/`asBed`/`asGTF`/`asGFF3`/`asVCF`, lazy-unpacking `VariantFile`/`VariantHeader`/`VariantRecord` for VCF/VCF.gz/BCF), `samtools` CLI wrappers backed by `samx>=0.3.0`, and `pysamx.install_as_pysam()`. See [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md) for omitted legacy/advanced surfaces.
- **Memory-safe & Pythonic:** Catchable `ValueError`/`OSError`/`RuntimeError` instead of C segfaults (including explicit close mid-iteration, re-entrant file-like callbacks, oversized write counts, and corrupt BCF/BAM/header-`IDX` files), automatic writer flush on drop/cycle-GC/interpreter exit, GC cycle traversal on handles/proxies, picklable headers/records (`AlignedSegment`, `AlignmentHeader`, `FastqProxy`, `VariantHeader`, `VariantRecord`), `io.BytesIO` & OS file-descriptor support, remote I/O (`http://`, `https://`, `s3://`, `gs://`, `htsget://`) via `samx-core`, and true GIL-free scaling on Python `3.14t`.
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

Linux (`x86_64`) Track A, Track B, upstream suite, and parity digests are measured from clean `v0.1.1` build (**`2ec7a7e`**, `dirty=False`), with strict checksum equality enforced on every Track A row. macOS (`arm64`) and Windows 11 (`AMD64`) cross-platform baselines below were measured on `v0.1.0` (`e44daed`, `dirty=False`).

> **Important methodological notes:**
> - **`threads=1`** is a strict 1-thread vs 1-thread comparison. **`default`** reflects out-of-the-box defaults (`pysamx` uses `min(4, cores)` threads; `pysam` uses `1` thread).
> - **Compression library:** The pinned PyPI `pysam 0.24.1` wheel reports **`HAVE_LIBDEFLATE=False`** (`zlib`), whereas `pysamx` uses `libdeflate` via `samx-core`. Single-thread BAM gains include libdeflate vs zlib and will be smaller against a custom libdeflate-linked `htslib` build.
> - **Docker vs native host confound (Linux vs macOS):** The Linux table below compares containerized Docker `pysam 0.24.1` (`pysamx-reference:0.24.1`) against host `pysamx` (both pinned to CPUs `40–47`). On **Linux native host-vs-host** (`2ec7a7e`, no Docker), lazy VCF/BCF unpacking also beats native `pysam 0.24.1` on every scan workload (`vcf_scan` **1.49×**, `bcf_scan` **1.17×**, and `2.07×–2.89×` on site-only `vcf.gz` scans). On **macOS `arm64`** (`e44daed`, pre-lazy-VCF, native host vs host on the 482 MB `chr20_2M` subset), `threads=1` BAM/CRAM/BAQ/coverage/CLI speedups are `1.07×–8.03×` (`bam_scan_bare 1.25×`, `fields 1.14×`, `full 1.08×`, `tags 1.29×`, `fetch 1.24×`, `write 1.30×`, `cram 1.07×`, `pileup_baq 1.34×`, `count_coverage 8.03×`, `cli_flagstat 1.61×`, plus `import_time 1.69×`), while 6 pre-`0.1.1` single-thread rows were slower than native `pysam`: `fastx_500k_gz` (`0.94×` `1t` / `0.93×` `default`), `faidx_10k_windows` (`0.87×` / `0.85×`), `pileup_10kb_nobaq` (`0.85×` / `0.76×`), `vcf_scan` (`0.73×` / `0.74×`), `bcf_scan` (`0.63×` / `0.63×`), and `tabix_fetch_100win` (`0.34×` / `0.35×`). See [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md) for every macOS row.
> - **Per-process RSS:** Linux measures true per-process `/proc/self/status` `VmHWM` (no parent `fork` floor); CLI rows sum worker and external-child peaks (Linux child `VmHWM` sampled every 1 ms). Full unedited machine-readable data is in [`metrics/perf.json`](metrics/perf.json), [`metrics/mem.json`](metrics/mem.json), [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md), and [`metrics/scoreboard-windows.md`](metrics/scoreboard-windows.md).

### Track A — 1:1 `pysam` API parity (Linux `x86_64`, CPUs `40–47`, `runs=5`, `large` dataset)

Dataset: `/data/shared/samx-data/large` (2M-read HG002 BAM, 12 GB indexed HG002 BAM, 500k CRAM, 3.1 GB GRCh38 FASTA, 500k gzipped FASTQ, plus deterministic 50k-row BED.gz and 20k-record × 4-sample VCF.gz & BCF).

| Benchmark | `threads=1` (`pysam` → `pysamx`) | `threads=1` speedup | `default` (`pysam` 1t → `pysamx` 4t) | `default` speedup | RSS `pysam` → `pysamx` (`1t` / `4t` MiB) |
|---|---:|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | 2.753 s → 1.327 s | **2.07×** | 2.807 s → 562.0 ms | **4.99×** | 25.3 → 26.0 / 25.1 → 32.5 |
| `bam_scan_fields` (2M reads) | 4.464 s → 2.664 s | **1.68×** | 4.475 s → 1.882 s | **2.38×** | 25.2 → 26.1 / 25.0 → 32.6 |
| `bam_scan_full` (500k reads: seq/qual/cigar/tags) | 2.238 s → 1.751 s | **1.28×** | 2.325 s → 1.499 s | **1.55×** | 25.2 → 26.1 / 25.0 → 32.6 |
| `bam_scan_tags` (2M reads) | 3.591 s → 1.778 s | **2.02×** | 3.647 s → 965.7 ms | **3.78×** | 25.2 → 26.1 / 25.3 → 32.5 |
| `bam_fetch_100win` (12 GB HG002) | 6.235 s → 2.848 s | **2.19×** | 6.199 s → 1.581 s | **3.92×** | 26.5 → 27.4 / 26.3 → 39.6 |
| `bam_write_500k` | 6.934 s → 4.502 s | **1.54×** | 6.926 s → 1.828 s | **3.79×** | 26.2 → 26.4 / 26.3 → 36.5 |
| `cram_scan_500k` | 895.0 ms → 823.6 ms | **1.09×** | 879.8 ms → 824.2 ms | **1.07×** | 35.3 → 48.5 / 34.9 → 47.8 |
| `pileup_10kb_nobaq` | 15.3 ms → 14.3 ms | **1.07×** | 15.0 ms → 15.6 ms | **0.97×** | 27.9 → 26.7 / 28.3 → 33.2 |
| `pileup_10kb_baq` | 160.5 ms → 144.1 ms | **1.11×** | 159.7 ms → 145.8 ms | **1.10×** | 89.1 → 90.0 / 89.5 → 95.8 |
| `count_coverage_100kb` | 330.4 ms → 36.8 ms | **8.99×** | 323.0 ms → 34.3 ms | **9.42×** | 28.9 → 30.2 / 28.6 → 39.6 |
| `faidx_10k_windows` (3.1 GB GRCh38) | 88.7 ms → 82.5 ms | **1.08×** | 86.4 ms → 82.3 ms | **1.05×** | 27.4 → 24.6 / 27.4 → 24.6 |
| `fastx_500k_gz` | 981.0 ms → 697.4 ms | **1.41×** | 986.0 ms → 699.6 ms | **1.41×** | 24.8 → 22.0 / 24.5 → 22.0 |
| `tabix_fetch_100win` (50k-row BED.gz) | 67.6 ms → 129.5 ms | **0.52×** | 67.6 ms → 128.8 ms | **0.53×** | 24.9 → 23.6 / 25.0 → 23.5 |
| `vcf_scan` (20k variants × 4 samples) | 105.8 ms → 64.5 ms | **1.64×** | 102.2 ms → 58.1 ms | **1.76×** | 25.4 → 23.7 / 25.4 → 23.6 |
| `bcf_scan` (20k variants × 4 samples) | 108.9 ms → 77.0 ms | **1.42×** | 110.0 ms → 77.6 ms | **1.42×** | 25.4 → 23.3 / 25.4 → 23.2 |
| `cli_flagstat_2m` | 2.202 s → 800.4 ms | **2.75×** | 2.283 s → 271.7 ms | **8.40×** | 26.4 → 31.4 / 25.3 → 36.9 |
| `import_time` | — | — | 28.7 ms → 21.1 ms | **1.36×** | — / 17.3 → 18.1 |

### Track B — Additive fast paths (`pysamx` vs `pysamx`) & free-threaded `3.14t`

All Track B fast paths are compared against an interleaved, warmed-up, equal-output `pysamx` Python-loop baseline at `threads=1` (`multi_region_bed` also verifies identical `12,780`-read output against `pysam 0.24.1`):

| Benchmark | Baseline (`pysamx`, `threads=1`) | Fast path (`threads=1`) | Speedup |
|---|---:|---:|---:|
| `filtered_scan` (`min_mapq=30, exclude_flags=0x900`, 2M reads) | 1.477 s | 1.426 s | **1.04×** |
| `bam_to_polars` (4 cols, 100 kb via `__arrow_c_stream__`) | 25.1 ms | 18.7 ms | **1.34×** |
| `coverage_numpy` (100 kb `(4, L)` `uint32`) | 36.6 ms | 23.8 ms | **1.54×** |
| `multi_region_bed` (500 dense 22–24 bp primer windows in 75 kb span, 12 GB BAM, `12,780` reads)* | 924.5 ms *(Docker `pysam`: 1.511 s)* | 18.6 ms | **49.58×** *(81.0× vs `pysam`)* |
| `ft314_scaling` (`CPython 3.14.10t`, `gil=False`, 8 HG002 regions, 5 runs) | 1t = 191 ms | 2t = 102 ms (1.88×), 4t = 59 ms (3.23×), 8t = 58 ms (3.28×) | **3.28×** |

*\*Workload caveat: `multi_region_bed`'s 49.6× speedup reflects dense short amplicon/primer windows within a 75 kb span where repeated per-window seeks re-decompress overlapping BGZF blocks; sparser disjoint windows across wider spans see smaller gains.*

### Cross-Platform Verification & Native Benchmarks

Verified natively on **Linux (`x86_64`, `2ec7a7e` `v0.1.1`)**, **Windows 11 (`AMD64`, MSVC, `e44daed` `v0.1.0`)**, and **macOS (`arm64`, Apple Silicon, `e44daed` `v0.1.0`)** (`v0.1.1` also verified across all three OSes in GitHub Actions CI + PyPI wheel builds). All full small-probe and sampled large-dataset SHA-256 parity digests match identically across all three OSes ([`metrics/results/{linux,windows,macos}.json`](metrics/results/)):

| Platform | Dataset / Oracle | Python / 3.14t (`gil=False`) | Rust + Pytest | Parity Digests | 2M BAM Scan (`1t` / `default`) | 100 kb Coverage (`1t` / `default`) | BED 500-win | 3.14t Scaling (1t→8t) |
|---|---|---|---|---|---:|---:|---:|---:|
| **Linux (`x86_64`, `2ec7a7e`)** | Full `large` (12 GB HG002) / Docker `pysam 0.24.1` (`runs=5`) | 3.12.16 / 3.14.10t (`94` pass, `1` skip) | 25/25 + 133/133* | 17/17 ref | **1.33 s** (2.07×) / **562 ms** (4.99×) | **36.8 ms** (8.99×) / **34.3 ms** (9.42×) | **49.58×** | **3.28×** (5 runs) |
| **Windows 11 (`AMD64`, `e44daed`)** | Full `large` (12 GB HG002) / no native `pysam` (`runs=3`) | 3.12.16 / 3.14.10t (`89` pass, `3` skip) | 23/23 + 128/128* | **17/17 match** | **1.59 s** (23.4 MiB) / **768 ms** (30.0 MiB) | **42.7 ms** (26.9 MiB) / **43.9 ms** (38.6 MiB) | **48.70×** | **3.09×** (3 runs) |
| **macOS (`arm64`, `e44daed`)** | `chr20_2M` subset (482 MB) / native `pysam 0.24.1` (`runs=5`) | 3.12.9 / 3.14.5t (`89` pass, `3` skip) | 23/23 + 128/128* | **13/13 match** | **645 ms** (1.25×) / **242 ms** (3.32×) | **14.9 ms** (8.03×) / **11.7 ms** (9.88×) | **41.94×** | **3.26×** (5 runs) |

*\*On `3.12`, 4 `pysam`-installed fastpath tests skip when `pysam` is absent (all 4 verified passing natively on macOS against `pysam 0.24.1`), plus 2 Docker-oracle-only tests where Linux Docker isn't running. On `3.14t`, 1 `pyarrow`-optional test skips (plus the 2 Docker-only tests on Windows and macOS).*

## Verification Summary

- **Rust quality gates (`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --locked` on Linux & macOS local; `cargo test -p pysamx-core --locked` on Windows MSVC & macOS CI):** 25/25 Rust tests passed on Linux (`2ec7a7e`; 23/23 on `e44daed` Windows/macOS), 0 warnings.
- **Python suite (`pytest`):** 133 passed on Linux (`2ec7a7e`); 128 passed on `e44daed` Windows 11 and macOS `arm64` (plus 4/4 `test_fastpaths_against_native_pysam` verified against native `pysam 0.24.1` on macOS) — covering unit, integration, audit regressions (unclosed writer drop/cycle/atexit flush including `BGZFile`, temporary `AlignmentFile` handle iterators, bounded non-VCF rejection and compressed VCF/BCF `##k=v` header-bomb, sparse `IDX=` allocation-bomb, and truncated `l_text` caps while supporting >1 MiB valid VCF `#CHROM`/`##` header lines and linear `O(N)` multi-100k-contig `str(header)`, lazy VCF/BCF record unpacking parity and concurrent mutation safety, VCF/BCF GATK header-order BCF→BCF roundtrips, `rec.filter.add()` PASS-replacement & undeclared-filter `KeyError` parity, IUPAC/lowercase/Latin-1 FORMAT & INFO/bijective `U+E000`/`.`/`""`/`%`/UTF-8/missing-scalar-`DP=.` fidelity, single- and multi-threaded mutex/GIL/3.14t-GC deadlock resistance across `GTFProxy`, `GFF3Proxy`, `FastxFile`, and `PileupColumn`, TBI/CSI large-coordinate clamping, oversized `write()` / `batch_size` / corrupt BCF `n_fmt_sample`, invalid empty non-string/type-0 & duplicate FORMAT keys, `16M`-cell sample×FORMAT cap & record framing, and pre-validated corrupt `.bai`/`.tbi`/`.csi`/`.fai` panic & memory safety with silent stderr, offset-based `IndexedReads`, `BGZFile` `io.TextIOWrapper`, `HTSFile` inheritance, callable `is_open`, `len(PileupColumn)`, `VariantHeaderRecord`, `rec.filter`/`rec.format`, and subclassing), Unicode/spaces/CRLF/307-char Windows paths, local mock remote I/O (`http://`, `s3://`, `gs://`, `htsget://`), Hypothesis fuzzing, and a multi-surface RSS, file-descriptor, and OS-thread leak soak (`< 8 MiB` steady-state RSS delta, zero FD/thread growth across BAM, CRAM, pileup, Arrow consumed/unconsumed streams, NumPy, VCF/BCF, Tabix, FASTA, FASTX, and BGZF).
- **Static typing & runtime stub parity:** `mypy python/pysamx` (0 issues) and `python -m mypy.stubtest pysamx` (**0 errors** across all 5 modules on Linux & macOS; verifies `pysamx`'s stubs match `pysamx`'s runtime extension).
- **Differential oracle vs `pysam 0.24.1`:** **9/9** parity suites passed on Linux (Docker `pysam 0.24.1`) and macOS (native `pysam 0.24.1`), including `diff_all_fixtures` (**117** readable fixtures / **11,281** records compared with typed tags at a 2,000-record/file cap affecting 3 large fixtures, plus **21** error-parity fixtures = 138 total) and `diff_vcf_corpus` (synthetic VCF/BCF edge cases plus **28** upstream VCF/BCF fixtures — 24 readable / 111 records + 4 error fixtures — on Linux).
- **Bidirectional cross-read vs `pysam 0.24.1`:** 100% pass in **both directions** (`pysamx -> pysam` and `pysam -> pysamx`) across BAM, SAM, CRAM, BGZF, Tabix (`.tbi`/`.csi`), VCF.gz (`.tbi`), and BCF (`.csi`), including indexed fetch for Tabix/VCF/BCF indexes (BAM `.bai`/`.crai` indexing is delegated to `samx` CLI), verified on Linux (Docker) and macOS (native).
- **Free-threaded `CPython 3.14t` (`_is_gil_enabled() == False`):** Passed natively on Linux (`3.14.10t`, 94 passed, 1 skipped at `2ec7a7e`), Windows 11 (`3.14.10t`, 89 passed, 3 skipped at `e44daed`), and macOS `arm64` (`3.14.5t`, 89 passed, 3 skipped at `e44daed`) — including all audit regressions — with `3.09–3.28×` multi-thread scaling across all three OSes.
- **Upstream `pysam 0.24.1` pytest suite (via `pysamx.install_as_pysam()`):** **906 passed, 11 failed, 94 errors, 5 skipped** in the strict unmodified run ([`metrics/upstream_pysam_0_24_1.json`](metrics/upstream_pysam_0_24_1.json) with exact `git_sha`/`git_dirty`/`timestamp_utc` and JUnit test IDs for every failure/error) — **100%** on `AlignedSegment_test.py` (182/182), `AlignmentFileHeader_test.py` (41/41), `VariantFile_test.py` (63/63), `VariantRecord_test.py` (12/12), `faidx_test.py` (43/43), `tabixproxies_test.py` (46/46), and `test_samtools_python.py` (4/4); `StreamFiledescriptors_test.py` (1 passed, 1 skipped); `AlignmentFile_test.py` (363/368 — the 5 failures are `StringIO` exception type, BGZF compressed-block byte-length equality in `testBAMWholeFile`, and 3 remote-I/O tests: local HTTP `samtools view`, plus external S3 and GCS); `AlignmentFilePileup_test.py` (30/32 — remaining 2 test pysam's post-iteration `ValueError`); `compile_test.py` (0/3, 2 skipped — Cython C-ABI out of scope); `tabix_test.py` (121 passed, 1 failed, 92 setup errors from omitted legacy `pysam.VCF`); `samtools_test.py` and `typechecking_test.py` (1 collection error each from omitted `pysam.bcftools`). Separately, running `--audit-blocked` ([`metrics/upstream_pysam_0_24_1_audit_blocked.json`](metrics/upstream_pysam_0_24_1_audit_blocked.json)) with temporary stubs for the omitted legacy `pysam.VCF` and `pysam.bcftools` import blockers achieves **46/46 (100%)** on `TestVCFFromVariantFile` and **10/13** on `samtools_test.py` (see [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md)).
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
