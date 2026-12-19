# pysamx

**A fast, memory-safe Rust/PyO3 replacement for `pysam` — built on [`samx-core`](https://github.com/ravishar313/samx) and `noodles`, supporting Windows, macOS, Linux, and free-threaded Python (`3.13t`/`3.14t`).**

## Highlights

- **Zero system `libhts` / `htslib` dependency:** Compiled via Rust and PyO3 `0.30.1` (`gil_used = false`) on `samx-core` and `noodles` (Cargo dependencies include C-sys crates `libdeflate-sys` and `ring` built automatically via `cc` at wheel build time — no system `htslib`, `libcurl`, or WSL required).
- **High-parity `pysam` API for core bioinformatics workflows:** Subclassable core types inheriting `HTSFile` (`AlignmentFile`, `AlignmentHeader`, `AlignedSegment` including tags & `MM`/`ML` `modified_bases`, `PileupColumn`/`PileupRead`, `IndexedReads`, `FastaFile`, `FastxFile`/`FastqProxy`/`FastxRecord`, `BGZFile` with `io.TextIOWrapper` support, `TabixFile` + `tabix_compress`/`tabix_index` + mutable row parsers `asTuple`/`asBed`/`asGTF`/`asGFF3`/`asVCF`, `VariantFile`/`VariantHeader`/`VariantRecord` for VCF/VCF.gz/BCF), `samtools` CLI wrappers backed by `samx>=0.3.0`, and `pysamx.install_as_pysam()`. See [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md) for omitted legacy/advanced surfaces.
- **Memory-safe & Pythonic:** Catchable `ValueError`/`OSError`/`RuntimeError` instead of C segfaults (including explicit close mid-iteration, re-entrant file-like callbacks, oversized write counts, and corrupt BCF/BAM files), automatic writer flush on drop/cycle-GC/interpreter exit, GC cycle traversal on handles/proxies, picklable headers/records (`AlignedSegment`, `AlignmentHeader`, `FastqProxy`, `VariantHeader`, `VariantRecord`), `io.BytesIO` & OS file-descriptor support, remote I/O (`http://`, `https://`, `s3://`, `gs://`, `htsget://`) via `samx-core`, and true GIL-free scaling on Python `3.14t`.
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

Measured from a single clean build (**`c3c44b7`**, `dirty=False`) across Linux (`x86_64`), macOS (`arm64`), and Windows 11 (`AMD64`), with strict checksum equality enforced on every Track A row.

> **Important methodological notes:**
> - **`threads=1`** is a strict 1-thread vs 1-thread comparison. **`default`** reflects out-of-the-box defaults (`pysamx` uses `min(4, cores)` threads; `pysam` uses `1` thread).
> - **Compression library:** The pinned PyPI `pysam 0.24.1` wheel reports **`HAVE_LIBDEFLATE=False`** (`zlib`), whereas `pysamx` uses `libdeflate` via `samx-core`. Single-thread BAM gains include libdeflate vs zlib and will be smaller against a custom libdeflate-linked `htslib` build.
> - **Docker vs native host confound (Linux vs macOS):** The Linux table below compares containerized Docker `pysam 0.24.1` (`pysamx-reference:0.24.1`) against host `pysamx` (both pinned to CPUs `40–47`). On **macOS `arm64`**, where both run natively on the same host (on the 482 MB `chr20_2M` subset), `threads=1` BAM/CRAM/BAQ/coverage/CLI speedups are `1.07×–7.58×` (`bam_scan_bare 1.28×`, `fields 1.09×`, `full 1.09×`, `tags 1.32×`, `fetch 1.26×`, `write 1.27×`, `cram 1.07×`, `pileup_baq 1.33×`, `count_coverage 7.58×`, `cli_flagstat 1.60×`, plus `import_time 1.50×`), while 6 single-thread rows are slower than native `pysam`: `fastx_500k_gz` (`0.93×` `1t` / `0.91×` `default`), `faidx_10k_windows` (`0.84×` / `0.87×`), `pileup_10kb_nobaq` (`0.84×` / `0.73×`), `vcf_scan` (`0.73×` / `0.75×`), `bcf_scan` (`0.61×` / `0.61×`), and `tabix_fetch_100win` (`0.34×` / `0.34×`). See [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md) for every macOS row.
> - **Per-process RSS:** Linux measures true per-process `/proc/self/status` `VmHWM` (no parent `fork` floor); CLI rows sum worker and external-child peaks (Linux child `VmHWM` sampled every 1 ms). Full unedited machine-readable data is in [`metrics/perf.json`](metrics/perf.json), [`metrics/mem.json`](metrics/mem.json), [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md), and [`metrics/scoreboard-windows.md`](metrics/scoreboard-windows.md).

### Track A — 1:1 `pysam` API parity (Linux `x86_64`, CPUs `40–47`, `runs=5`, `large` dataset)

Dataset: `/data/shared/samx-data/large` (2M-read HG002 BAM, 12 GB indexed HG002 BAM, 500k CRAM, 3.1 GB GRCh38 FASTA, 500k gzipped FASTQ, plus deterministic 50k-row BED.gz and 20k-record × 4-sample VCF.gz & BCF).

| Benchmark | `threads=1` (`pysam` → `pysamx`) | `threads=1` speedup | `default` (`pysam` 1t → `pysamx` 4t) | `default` speedup | RSS `pysam` → `pysamx` (`1t` / `4t` MiB) |
|---|---:|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | 2.746 s → 1.354 s | **2.03×** | 2.731 s → 546.9 ms | **4.99×** | 25.1 → 25.9 / 25.4 → 32.4 |
| `bam_scan_fields` (2M reads) | 4.471 s → 2.710 s | **1.65×** | 4.498 s → 1.854 s | **2.43×** | 25.2 → 26.0 / 24.9 → 33.3 |
| `bam_scan_full` (500k reads: seq/qual/cigar/tags) | 2.195 s → 1.772 s | **1.24×** | 2.230 s → 1.515 s | **1.47×** | 25.2 → 26.1 / 25.4 → 32.5 |
| `bam_scan_tags` (2M reads) | 3.595 s → 1.785 s | **2.01×** | 3.588 s → 967.1 ms | **3.71×** | 25.0 → 26.0 / 25.3 → 32.7 |
| `bam_fetch_100win` (12 GB HG002) | 6.192 s → 2.825 s | **2.19×** | 6.251 s → 1.543 s | **4.05×** | 26.2 → 26.9 / 26.4 → 38.9 |
| `bam_write_500k` | 6.938 s → 4.512 s | **1.54×** | 6.907 s → 1.820 s | **3.79×** | 26.0 → 26.7 / 25.8 → 36.8 |
| `cram_scan_500k` | 890.3 ms → 812.5 ms | **1.10×** | 878.6 ms → 826.4 ms | **1.06×** | 34.7 → 48.6 / 36.0 → 46.9 |
| `pileup_10kb_nobaq` | 15.2 ms → 13.9 ms | **1.09×** | 15.1 ms → 15.9 ms | **0.95×** | 28.1 → 26.8 / 28.3 → 33.9 |
| `pileup_10kb_baq` | 159.2 ms → 143.4 ms | **1.11×** | 158.5 ms → 146.4 ms | **1.08×** | 90.2 → 89.8 / 89.0 → 96.0 |
| `count_coverage_100kb` | 322.7 ms → 36.6 ms | **8.81×** | 317.8 ms → 33.8 ms | **9.41×** | 29.2 → 29.8 / 29.2 → 39.2 |
| `faidx_10k_windows` (3.1 GB GRCh38) | 82.8 ms → 82.1 ms | **1.01×** | 82.0 ms → 81.0 ms | **1.01×** | 27.5 → 24.5 / 27.4 → 24.6 |
| `fastx_500k_gz` | 982.0 ms → 656.5 ms | **1.50×** | 977.5 ms → 659.1 ms | **1.48×** | 24.7 → 21.9 / 24.5 → 21.9 |
| `tabix_fetch_100win` (50k-row BED.gz) | 67.1 ms → 131.1 ms | **0.51×** | 67.5 ms → 131.3 ms | **0.51×** | 25.1 → 23.2 / 25.0 → 23.2 |
| `vcf_scan` (20k variants × 4 samples) | 99.0 ms → 113.1 ms | **0.88×** | 99.3 ms → 109.0 ms | **0.91×** | 25.2 → 23.3 / 25.2 → 23.4 |
| `bcf_scan` (20k variants × 4 samples) | 109.6 ms → 134.2 ms | **0.82×** | 107.7 ms → 136.2 ms | **0.79×** | 25.4 → 22.9 / 25.6 → 22.9 |
| `cli_flagstat_2m` | 2.192 s → 802.2 ms | **2.73×** | 2.284 s → 270.8 ms | **8.43×** | 26.7 → 31.2 / 25.1 → 36.5 |
| `import_time` | — | — | 29.8 ms → 21.2 ms | **1.41×** | — / 17.2 → 17.9 |

### Track B — Additive fast paths (`pysamx` vs `pysamx`) & free-threaded `3.14t`

All Track B fast paths are compared against an interleaved, warmed-up, equal-output `pysamx` Python-loop baseline at `threads=1` (`multi_region_bed` also verifies identical `12,780`-read output against `pysam 0.24.1`):

| Benchmark | Baseline (`pysamx`, `threads=1`) | Fast path (`threads=1`) | Speedup |
|---|---:|---:|---:|
| `filtered_scan` (`min_mapq=30, exclude_flags=0x900`, 2M reads) | 1.491 s | 1.455 s | **1.02×** |
| `bam_to_polars` (4 cols, 100 kb via `__arrow_c_stream__`) | 24.1 ms | 18.2 ms | **1.32×** |
| `coverage_numpy` (100 kb `(4, L)` `uint32`) | 35.8 ms | 23.6 ms | **1.51×** |
| `multi_region_bed` (500 dense 22–24 bp primer windows in 75 kb span, 12 GB BAM, `12,780` reads)* | 878.8 ms *(Docker `pysam`: 1.508 s)* | 18.5 ms | **47.60×** *(81.7× vs `pysam`)* |
| `ft314_scaling` (`CPython 3.14.10t`, `gil=False`, 8 HG002 regions, 5 runs) | 1t = 190 ms | 2t = 102 ms (1.87×), 4t = 58 ms (3.26×), 8t = 57 ms (3.32×) | **3.32×** |

*\*Workload caveat: `multi_region_bed`'s 47.6× speedup reflects dense short amplicon/primer windows within a 75 kb span where repeated per-window seeks re-decompress overlapping BGZF blocks; sparser disjoint windows across wider spans see smaller gains.*

### Cross-Platform Verification & Native Benchmarks

Verified natively from the same clean build (**`c3c44b7`**, `dirty=False`) on **Linux (`x86_64`)**, **Windows 11 (`AMD64`, MSVC)**, and **macOS (`arm64`, Apple Silicon)**. All full small-probe and sampled large-dataset SHA-256 parity digests match identically across all three OSes ([`metrics/results/{linux,windows,macos}.json`](metrics/results/)):

| Platform | Dataset / Oracle | Python / 3.14t (`gil=False`) | Rust + Pytest | Parity Digests | 2M BAM Scan (`1t` / `default`) | 100 kb Coverage (`1t` / `default`) | BED 500-win | 3.14t Scaling (1t→8t) |
|---|---|---|---|---|---:|---:|---:|---:|
| **Linux (`x86_64`)** | Full `large` (12 GB HG002) / Docker `pysam 0.24.1` (`runs=5`) | 3.12.16 / 3.14.10t (`83` pass, `1` skip) | 19/19 + 122/122 | 17/17 ref | **1.35 s** (2.03×) / **547 ms** (4.99×) | **36.6 ms** (8.81×) / **33.8 ms** (9.41×) | **47.60×** | **3.32×** (5 runs) |
| **Windows 11 (`AMD64`)** | Full `large` (12 GB HG002) / no native `pysam` (`runs=3`) | 3.12.16 / 3.14.10t (`81` pass, `3` skip) | 19/19 + 120/120* | **17/17 match** | **1.63 s** (23.9 MiB) / **807 ms** (30.1 MiB) | **42.2 ms** (27.4 MiB) / **44.0 ms** (38.6 MiB) | **45.59×** | **3.20×** (3 runs) |
| **macOS (`arm64`)** | `chr20_2M` subset (482 MB) / native `pysam 0.24.1` (`runs=5`) | 3.12.9 / 3.14.5t (`81` pass, `3` skip) | 19/19 + 120/120* | **13/13 match** | **644 ms** (1.28×) / **248 ms** (3.34×) | **15.2 ms** (7.58×) / **12.0 ms** (9.73×) | **40.54×** | **3.08×** (5 runs) |

*\*On `3.12`, 2 Docker-oracle-only tests skip where Linux Docker isn't running, plus 4 `pysam`-installed fastpath tests (all 4 verified passing natively on macOS against `pysam 0.24.1`). On `3.14t`, 1 `pyarrow`-optional test skips (plus the 2 Docker-only tests on Windows and macOS).*

## Verification Summary

- **Rust quality gates (`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --locked`):** 19/19 Rust tests passed on Linux, Windows 11 (MSVC), and macOS (`arm64`), 0 warnings.
- **Python suite (`pytest`):** 122 passed on Linux; 120 passed on Windows 11 and macOS `arm64` (plus 4/4 `test_fastpaths_against_native_pysam` verified against native `pysam 0.24.1` on macOS) — covering unit, integration, audit regressions (unclosed writer drop/cycle/atexit flush including `BGZFile`, temporary `AlignmentFile` handle iterators, bounded non-VCF rejection while supporting >1 MiB valid VCF `#CHROM`/`##` header lines, VCF/BCF IUPAC/lowercase/Latin-1/PUA/`.`/`""`/`%`/UTF-8 fidelity, single- and multi-threaded mutex/GIL/3.14t-GC deadlock resistance across `GTFProxy`, `GFF3Proxy`, `FastxFile`, and `PileupColumn`, TBI/CSI large-coordinate clamping, oversized `write()` / `batch_size` / corrupt BCF and corrupt `.bai`/`.tbi`/`.csi` index panic safety, offset-based `IndexedReads`, `BGZFile` `io.TextIOWrapper`, `HTSFile` inheritance, callable `is_open`, `len(PileupColumn)`, `VariantHeaderRecord`, `rec.filter`/`rec.format`, and subclassing), Unicode/spaces/CRLF/307-char Windows paths, local mock remote I/O (`http://`, `s3://`, `gs://`, `htsget://`), Hypothesis fuzzing, and a multi-surface RSS, file-descriptor, and OS-thread leak soak (`< 8 MiB` steady-state RSS delta, zero FD/thread growth across BAM, CRAM, pileup, Arrow consumed/unconsumed streams, NumPy, VCF/BCF, Tabix, FASTA, FASTX, and BGZF).
- **Static typing & runtime stub parity:** `mypy python/pysamx` (0 issues) and `python -m mypy.stubtest pysamx` (**0 errors** across all 5 modules on Linux & macOS; verifies `pysamx`'s stubs match `pysamx`'s runtime extension).
- **Differential oracle vs `pysam 0.24.1`:** **9/9** parity suites passed on Linux (Docker `pysam 0.24.1`) and macOS (native `pysam 0.24.1`), including `diff_all_fixtures` (**117** readable fixtures / **11,281** records compared with typed tags at a 2,000-record/file cap affecting 3 large fixtures, plus **21** error-parity fixtures = 138 total) and `diff_vcf_corpus` (synthetic VCF/BCF edge cases plus **28** upstream VCF/BCF fixtures — 24 readable / 111 records + 4 error fixtures — on Linux).
- **Bidirectional cross-read vs `pysam 0.24.1`:** 100% pass in **both directions** (`pysamx -> pysam` and `pysam -> pysamx`) across BAM, SAM, CRAM, BGZF, Tabix (`.tbi`/`.csi`), VCF.gz (`.tbi`), and BCF (`.csi`), including indexed fetch for Tabix/VCF/BCF indexes (BAM `.bai`/`.crai` indexing is delegated to `samx` CLI), verified on Linux (Docker) and macOS (native).
- **Free-threaded `CPython 3.14t` (`_is_gil_enabled() == False`):** Passed natively on Linux (`3.14.10t`, 83 passed, 1 skipped), Windows 11 (`3.14.10t`, 81 passed, 3 skipped), and macOS `arm64` (`3.14.5t`, 81 passed, 3 skipped) — including all audit regressions — with `3.08–3.32×` multi-thread scaling across all three OSes.
- **Upstream `pysam 0.24.1` pytest suite (via `pysamx.install_as_pysam()`):** **906 passed, 11 failed, 94 errors, 5 skipped** in the strict unmodified run ([`metrics/upstream_pysam_0_24_1.json`](metrics/upstream_pysam_0_24_1.json) with exact `git_sha`/`git_dirty`/`timestamp_utc` and JUnit test IDs for every failure/error) — **100%** on `AlignedSegment_test.py` (182/182), `AlignmentFileHeader_test.py` (41/41), `VariantFile_test.py` (63/63), `VariantRecord_test.py` (12/12), `faidx_test.py` (43/43), `tabixproxies_test.py` (46/46), and `test_samtools_python.py` (4/4); `StreamFiledescriptors_test.py` (1 passed, 1 skipped); `AlignmentFile_test.py` (363/368 — the 5 failures are `StringIO` exception type, BGZF compressed-block byte-length equality in `testBAMWholeFile`, and 3 external remote tests for HTTP `samtools view`, S3, and GCS); `AlignmentFilePileup_test.py` (30/32 — remaining 2 test pysam's post-iteration `ValueError`); `tabix_test.py` (121 passed, 1 failed, 92 setup errors from omitted legacy `pysam.VCF`). Separately, running `--audit-blocked` ([`metrics/upstream_pysam_0_24_1_audit_blocked.json`](metrics/upstream_pysam_0_24_1_audit_blocked.json)) with temporary stubs for the omitted legacy `pysam.VCF` and `pysam.bcftools` import blockers achieves **46/46 (100%)** on `TestVCFFromVariantFile` and **10/13** on `samtools_test.py` (see [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md)).
- **Licensing & CI workflows (configured, pre-push):** Dual-licensed `MIT OR Apache-2.0` (`LICENSE-MIT`, `LICENSE-APACHE`), automated [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) (`scripts/third_party_notices.py --check`), GitHub Actions CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml), building inside an explicit `.venv` with `samx==0.3.0` on Linux, macOS, Windows, and `3.14t`, plus `stubtest` and native `pysam==0.24.1` differential/cross-read gates), and multi-platform PyPI wheel workflow ([`.github/workflows/pypi.yml`](.github/workflows/pypi.yml); optional `cli` extra depends on `samx>=0.3.0`, which publishes binary wheels for `x86_64`/`aarch64` Linux glibc, macOS, and Windows `x64`). These workflows have not yet executed on GitHub Actions because the repository is local/pre-push.

## Build & Verify (Dev via `helium`, Windows VM, and macOS)

```sh
scripts/hx 'cargo test --workspace && maturin develop --release && pytest -q && mypy python/pysamx && python -m mypy.stubtest pysamx'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness run'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness cross-read'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness bench'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness platform-check --bench-json metrics/perf.json'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness upstream --audit-blocked --skip-build-data'
```
