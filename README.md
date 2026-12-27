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

Linux (`x86_64`) Track A, Track B, upstream suite, and parity digests are measured from clean `v0.1.2` build (**`264d0f0`**, `dirty=False`), with strict checksum equality enforced on every Track A row. macOS (`arm64`) and Windows 11 (`AMD64`) cross-platform baselines below were measured on `v0.1.0` (`e44daed`, `dirty=False`).

> **Important methodological notes:**
> - **`threads=1`** is a strict 1-thread vs 1-thread comparison. **`default`** reflects out-of-the-box defaults (`pysamx` uses `min(4, cores)` threads; `pysam` uses `1` thread).
> - **Compression library:** The pinned PyPI `pysam 0.24.1` wheel reports **`HAVE_LIBDEFLATE=False`** (`zlib`), whereas `pysamx` uses `libdeflate` via `samx-core`. Single-thread BAM gains include libdeflate vs zlib and will be smaller against a custom libdeflate-linked `htslib` build.
> - **Docker vs native host confound (Linux vs macOS):** The Linux table below compares containerized Docker `pysam 0.24.1` (`pysamx-reference:0.24.1`) against host `pysamx` (both pinned to CPUs `40–47`). On **Linux native host-vs-host** (`2ec7a7e`, no Docker), lazy VCF/BCF unpacking also beats native `pysam 0.24.1` on every scan workload (`vcf_scan` **1.49×**, `bcf_scan` **1.17×**, and `2.07×–2.89×` on site-only `vcf.gz` scans). On **macOS `arm64`** (`e44daed`, pre-lazy-VCF, native host vs host on the 482 MB `chr20_2M` subset), `threads=1` BAM/CRAM/BAQ/coverage/CLI speedups are `1.07×–8.03×` (`bam_scan_bare 1.25×`, `fields 1.14×`, `full 1.08×`, `tags 1.29×`, `fetch 1.24×`, `write 1.30×`, `cram 1.07×`, `pileup_baq 1.34×`, `count_coverage 8.03×`, `cli_flagstat 1.61×`, plus `import_time 1.69×`), while 6 pre-`0.1.1` single-thread rows were slower than native `pysam`: `fastx_500k_gz` (`0.94×` `1t` / `0.93×` `default`), `faidx_10k_windows` (`0.87×` / `0.85×`), `pileup_10kb_nobaq` (`0.85×` / `0.76×`), `vcf_scan` (`0.73×` / `0.74×`), `bcf_scan` (`0.63×` / `0.63×`), and `tabix_fetch_100win` (`0.34×` / `0.35×`). See [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md) for every macOS row.
> - **Per-process RSS:** Linux measures true per-process `/proc/self/status` `VmHWM` (no parent `fork` floor); CLI rows sum worker and external-child peaks (Linux child `VmHWM` sampled every 1 ms). Full unedited machine-readable data is in [`metrics/perf.json`](metrics/perf.json), [`metrics/mem.json`](metrics/mem.json), [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md), and [`metrics/scoreboard-windows.md`](metrics/scoreboard-windows.md).

### Track A — 1:1 `pysam` API parity (Linux `x86_64`, CPUs `40–47`, `runs=5`, `large` dataset)

Dataset: `/data/shared/samx-data/large` (2M-read HG002 BAM, 12 GB indexed HG002 BAM, 500k CRAM, 3.1 GB GRCh38 FASTA, 500k gzipped FASTQ, plus deterministic 50k-row BED.gz and 20k-record × 4-sample VCF.gz & BCF).

| Benchmark | `threads=1` (`pysam` → `pysamx`) | `threads=1` speedup | `default` (`pysam` 1t → `pysamx` 4t) | `default` speedup | RSS `pysam` → `pysamx` (`1t` / `4t` MiB) |
|---|---:|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | 2.735 s → 1.361 s | **2.01×** | 2.739 s → 568.5 ms | **4.82×** | 25.3 → 25.8 / 25.0 → 33.1 |
| `bam_scan_fields` (2M reads) | 4.554 s → 2.701 s | **1.69×** | 4.507 s → 1.976 s | **2.28×** | 25.0 → 25.9 / 25.1 → 33.1 |
| `bam_scan_full` (500k reads: seq/qual/cigar/tags) | 2.228 s → 1.722 s | **1.29×** | 2.250 s → 1.527 s | **1.47×** | 25.2 → 26.0 / 25.4 → 33.1 |
| `bam_scan_tags` (2M reads) | 3.615 s → 1.796 s | **2.01×** | 3.602 s → 997.9 ms | **3.61×** | 25.3 → 25.9 / 25.3 → 33.1 |
| `bam_fetch_100win` (12 GB HG002) | 6.175 s → 2.834 s | **2.18×** | 6.193 s → 1.579 s | **3.92×** | 26.2 → 26.8 / 26.2 → 38.5 |
| `bam_write_500k` | 6.896 s → 4.536 s | **1.52×** | 6.920 s → 1.823 s | **3.80×** | 25.8 → 26.4 / 25.8 → 35.3 |
| `cram_scan_500k` | 909.5 ms → 835.5 ms | **1.09×** | 878.8 ms → 814.6 ms | **1.08×** | 34.9 → 49.5 / 34.9 → 49.2 |
| `pileup_10kb_nobaq` | 15.6 ms → 14.4 ms | **1.08×** | 15.1 ms → 15.3 ms | **0.99×** | 28.1 → 26.8 / 28.0 → 33.8 |
| `pileup_10kb_baq` | 159.1 ms → 144.1 ms | **1.10×** | 160.1 ms → 146.3 ms | **1.09×** | 89.4 → 89.9 / 90.1 → 95.4 |
| `count_coverage_100kb` | 319.5 ms → 36.7 ms | **8.70×** | 329.2 ms → 33.7 ms | **9.76×** | 29.2 → 29.9 / 28.9 → 39.1 |
| `faidx_10k_windows` (3.1 GB GRCh38) | 85.2 ms → 84.3 ms | **1.01×** | 85.0 ms → 83.7 ms | **1.01×** | 27.4 → 24.8 / 27.3 → 24.8 |
| `fastx_500k_gz` | 970.1 ms → 713.7 ms | **1.36×** | 995.6 ms → 720.4 ms | **1.38×** | 24.7 → 21.8 / 24.5 → 21.8 |
| `tabix_fetch_100win` (50k-row BED.gz) | 67.6 ms → 131.3 ms | **0.52×** | 66.5 ms → 130.7 ms | **0.51×** | 24.6 → 23.4 / 24.9 → 23.4 |
| `vcf_scan` (20k variants × 4 samples) | 101.6 ms → 58.5 ms | **1.74×** | 99.0 ms → 59.0 ms | **1.68×** | 25.6 → 23.7 / 25.6 → 23.7 |
| `bcf_scan` (20k variants × 4 samples) | 106.9 ms → 80.7 ms | **1.32×** | 110.3 ms → 76.6 ms | **1.44×** | 25.4 → 23.1 / 25.4 → 23.1 |
| `cli_flagstat_2m` | 2.187 s → 797.1 ms | **2.74×** | 2.283 s → 271.1 ms | **8.42×** | 26.7 → 31.3 / 25.1 → 36.7 |
| `import_time` | — | — | 29.9 ms → 21.7 ms | **1.38×** | — / 17.3 → 18.0 |

### Track B — Additive fast paths (`pysamx` vs `pysamx`) & free-threaded `3.14t`

All Track B fast paths are compared against an interleaved, warmed-up, equal-output `pysamx` Python-loop baseline at `threads=1` (`multi_region_bed` also verifies identical `12,780`-read output against `pysam 0.24.1`):

| Benchmark | Baseline (`pysamx`, `threads=1`) | Fast path (`threads=1`) | Speedup |
|---|---:|---:|---:|
| `filtered_scan` (`min_mapq=30, exclude_flags=0x900`, 2M reads) | 1.484 s | 1.412 s | **1.05×** |
| `bam_to_polars` (4 cols, 100 kb via `__arrow_c_stream__`) | 24.4 ms | 18.4 ms | **1.32×** |
| `coverage_numpy` (100 kb `(4, L)` `uint32`) | 36.5 ms | 23.9 ms | **1.52×** |
| `multi_region_bed` (500 dense 22–24 bp primer windows in 75 kb span, 12 GB BAM, `12,780` reads)* | 919.7 ms *(Docker `pysam`: 1.513 s)* | 18.6 ms | **49.53×** *(81.5× vs `pysam`)* |
| `ft314_scaling` (`CPython 3.14.10t`, `gil=False`, 8 HG002 regions, 5 runs) | 1t = 189 ms | 2t = 102 ms (1.84×), 4t = 59 ms (3.18×), 8t = 57 ms (3.32×) | **3.32×** |

*\*Workload caveat: `multi_region_bed`'s 49.5× speedup reflects dense short amplicon/primer windows within a 75 kb span where repeated per-window seeks re-decompress overlapping BGZF blocks; sparser disjoint windows across wider spans see smaller gains.*

### Cross-Platform Verification & Native Benchmarks

Verified natively on **Linux (`x86_64`, `264d0f0` `v0.1.2`)**, **Windows 11 (`AMD64`, MSVC, `e44daed` `v0.1.0`)**, and **macOS (`arm64`, Apple Silicon, `e44daed` `v0.1.0`)** (`v0.1.2` also verified across all three OSes in GitHub Actions CI + PyPI wheel builds). All full small-probe and sampled large-dataset SHA-256 parity digests match identically across all three OSes ([`metrics/results/{linux,windows,macos}.json`](metrics/results/)):

| Platform | Dataset / Oracle | Python / 3.14t (`gil=False`) | Rust + Pytest | Parity Digests | 2M BAM Scan (`1t` / `default`) | 100 kb Coverage (`1t` / `default`) | BED 500-win | 3.14t Scaling (1t→8t) |
|---|---|---|---|---|---:|---:|---:|---:|
| **Linux (`x86_64`, `264d0f0`)** | Full `large` (12 GB HG002) / Docker `pysam 0.24.1` (`runs=5`) | 3.12.16 / 3.14.10t (`98` pass, `1` skip) | 25/25 + 137/137* | 17/17 ref | **1.36 s** (2.01×) / **568 ms** (4.82×) | **36.7 ms** (8.70×) / **33.7 ms** (9.76×) | **49.53×** | **3.32×** (5 runs) |
| **Windows 11 (`AMD64`, `e44daed`)** | Full `large` (12 GB HG002) / no native `pysam` (`runs=3`) | 3.12.16 / 3.14.10t (`89` pass, `3` skip) | 23/23 + 128/128* | **17/17 match** | **1.59 s** (23.4 MiB) / **768 ms** (30.0 MiB) | **42.7 ms** (26.9 MiB) / **43.9 ms** (38.6 MiB) | **48.70×** | **3.09×** (3 runs) |
| **macOS (`arm64`, `e44daed`)** | `chr20_2M` subset (482 MB) / native `pysam 0.24.1` (`runs=5`) | 3.12.9 / 3.14.5t (`89` pass, `3` skip) | 23/23 + 128/128* | **13/13 match** | **645 ms** (1.25×) / **242 ms** (3.32×) | **14.9 ms** (8.03×) / **11.7 ms** (9.88×) | **41.94×** | **3.26×** (5 runs) |

*\*On `3.12`, 4 `pysam`-installed fastpath tests skip when `pysam` is absent (all 4 verified passing natively on macOS against `pysam 0.24.1`), plus 2 Docker-oracle-only tests where Linux Docker isn't running. On `3.14t`, 1 `pyarrow`-optional test skips (plus the 2 Docker-only tests on Windows and macOS).*

## Verification Summary

- **Rust quality gates (`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --locked` on Linux & macOS local; `cargo test -p pysamx-core --locked` on Windows MSVC & macOS CI):** 25/25 Rust tests passed on Linux (`264d0f0`; 23/23 on `e44daed` Windows/macOS), 0 warnings.
- **Python suite (`pytest`):** 137 passed on Linux (`264d0f0`); 128 passed on `e44daed` Windows 11 and macOS `arm64` (plus 4/4 `test_fastpaths_against_native_pysam` verified against native `pysam 0.24.1` on macOS) — covering unit, integration, parity-completion (`0` keyword-parameter renames across all 441 shared callables, open file-object sibling index fetch, `s3+http`/`s3+https`/`gs://`/non-Range HTTP fallback, VCF/BCF `.` vs `""` string/character parity, lenient missing header `Description`, `PASS` on empty `.` filters, `TabixFile` metadata, `GFF3Proxy.as_dict`, `BGZFile.readline(size=)`, and enum constants), audit regressions (unclosed writer drop/cycle/atexit flush including `BGZFile`, temporary `AlignmentFile` handle iterators, bounded non-VCF rejection and compressed VCF/BCF `##k=v` header-bomb, sparse `IDX=` allocation-bomb, and truncated `l_text` caps while supporting >1 MiB valid VCF `#CHROM`/`##` header lines and linear `O(N)` multi-100k-contig `str(header)`, lazy VCF/BCF record unpacking parity and concurrent mutation safety, VCF/BCF GATK header-order BCF→BCF roundtrips, `rec.filter.add()` PASS-replacement & undeclared-filter `KeyError` parity, IUPAC/lowercase/Latin-1 FORMAT & INFO/bijective `U+E000`/`.`/`""`/`%`/UTF-8/missing-scalar-`DP=.` fidelity, single- and multi-threaded mutex/GIL/3.14t-GC deadlock resistance across `GTFProxy`, `GFF3Proxy`, `FastxFile`, and `PileupColumn`, TBI/CSI large-coordinate clamping, oversized `write()` / `batch_size` / corrupt BCF `n_fmt_sample`, invalid empty non-string/type-0 & duplicate FORMAT keys, `16M`-cell sample×FORMAT cap & record framing, and pre-validated corrupt `.bai`/`.tbi`/`.csi`/`.fai` panic & memory safety with silent stderr, offset-based `IndexedReads`, `BGZFile` `io.TextIOWrapper`, `HTSFile` inheritance, callable `is_open`, `len(PileupColumn)`, `VariantHeaderRecord`, `rec.filter`/`rec.format`, and subclassing), Unicode/spaces/CRLF/307-char Windows paths, local mock remote I/O (`http://`, `s3://`, `gs://`, `htsget://`), Hypothesis fuzzing, and a multi-surface RSS, file-descriptor, and OS-thread leak soak (`< 8 MiB` steady-state RSS delta, zero FD/thread growth across BAM, CRAM, pileup, Arrow consumed/unconsumed streams, NumPy, VCF/BCF, Tabix, FASTA, FASTX, and BGZF).
- **Static typing & runtime stub parity:** `mypy python/pysamx` (0 issues) and `python -m mypy.stubtest pysamx` (**0 errors** across all 5 modules on Linux & macOS; verifies `pysamx`'s stubs match `pysamx`'s runtime extension).
- **Differential oracle vs `pysam 0.24.1`:** **9/9** parity suites passed on Linux (Docker `pysam 0.24.1`) and macOS (native `pysam 0.24.1`), including `diff_all_fixtures` (**117** readable fixtures / **11,281** records compared with typed tags at a 2,000-record/file cap affecting 3 large fixtures, plus **21** error-parity fixtures = 138 total) and `diff_vcf_corpus` (synthetic VCF/BCF edge cases plus **28** upstream VCF/BCF fixtures — 24 readable / 111 records + 4 error fixtures — on Linux).
- **Bidirectional cross-read vs `pysam 0.24.1`:** 100% pass in **both directions** (`pysamx -> pysam` and `pysam -> pysamx`) across BAM, SAM, CRAM, BGZF, Tabix (`.tbi`/`.csi`), VCF.gz (`.tbi`), and BCF (`.csi`), including indexed fetch for Tabix/VCF/BCF indexes (BAM `.bai`/`.crai` indexing is delegated to `samx` CLI), verified on Linux (Docker) and macOS (native).
- **Free-threaded `CPython 3.14t` (`_is_gil_enabled() == False`):** Passed natively on Linux (`3.14.10t`, 98 passed, 1 skipped at `264d0f0`), Windows 11 (`3.14.10t`, 89 passed, 3 skipped at `e44daed`), and macOS `arm64` (`3.14.5t`, 89 passed, 3 skipped at `e44daed`) — including all audit and parity-completion regressions — with `3.09–3.32×` multi-thread scaling across all three OSes.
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
