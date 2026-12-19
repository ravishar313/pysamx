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

Measured from a single clean build (**`2237555`**, `dirty=False`) across Linux (`x86_64`), macOS (`arm64`), and Windows 11 (`AMD64`), with strict checksum equality enforced on every Track A row.

> **Important methodological notes:**
> - **`threads=1`** is a strict 1-thread vs 1-thread comparison. **`default`** reflects out-of-the-box defaults (`pysamx` uses `min(4, cores)` threads; `pysam` uses `1` thread).
> - **Compression library:** The pinned PyPI `pysam 0.24.1` wheel reports **`HAVE_LIBDEFLATE=False`** (`zlib`), whereas `pysamx` uses `libdeflate` via `samx-core`. Single-thread BAM gains include libdeflate vs zlib and will be smaller against a custom libdeflate-linked `htslib` build.
> - **Docker vs native host confound (Linux vs macOS):** The Linux table below compares containerized Docker `pysam 0.24.1` (`pysamx-reference:0.24.1`) against host `pysamx` (both pinned to CPUs `40–47`). On **macOS `arm64`**, where both run natively on the same host (on the 482 MB `chr20_2M` subset), `threads=1` BAM/CRAM/BAQ/coverage/CLI speedups are `1.02×–7.67×` (`bam_scan_bare 1.22×`, `fields 1.13×`, `full 1.02×`, `tags 1.29×`, `fetch 1.25×`, `write 1.24×`, `cram 1.06×`, `pileup_baq 1.34×`, `count_coverage 7.67×`, `cli_flagstat 1.53×`, plus `import_time 1.58×`), while 6 single-thread rows are slower than native `pysam`: `fastx_500k_gz` (`0.95×` `1t` / `0.93×` `default`), `faidx_10k_windows` (`0.85×` / `0.87×`), `pileup_10kb_nobaq` (`0.83×` / `0.76×`), `vcf_scan` (`0.73×` / `0.69×`), `bcf_scan` (`0.63×` / `0.62×`), and `tabix_fetch_100win` (`0.35×` / `0.34×`). See [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md) for every macOS row.
> - **Per-process RSS:** Linux measures true per-process `/proc/self/status` `VmHWM` (no parent `fork` floor); CLI rows sum worker and external-child peaks (Linux child `VmHWM` sampled every 1 ms). Full unedited machine-readable data is in [`metrics/perf.json`](metrics/perf.json), [`metrics/mem.json`](metrics/mem.json), [`metrics/scoreboard.md`](metrics/scoreboard.md), [`metrics/scoreboard-macos.md`](metrics/scoreboard-macos.md), and [`metrics/scoreboard-windows.md`](metrics/scoreboard-windows.md).

### Track A — 1:1 `pysam` API parity (Linux `x86_64`, CPUs `40–47`, `runs=5`, `large` dataset)

Dataset: `/data/shared/samx-data/large` (2M-read HG002 BAM, 12 GB indexed HG002 BAM, 500k CRAM, 3.1 GB GRCh38 FASTA, 500k gzipped FASTQ, plus deterministic 50k-row BED.gz and 20k-record × 4-sample VCF.gz & BCF).

| Benchmark | `threads=1` (`pysam` → `pysamx`) | `threads=1` speedup | `default` (`pysam` 1t → `pysamx` 4t) | `default` speedup | RSS `pysam` → `pysamx` (`1t` / `4t` MiB) |
|---|---:|---:|---:|---:|---:|
| `bam_scan_bare` (2M reads) | 2.741 s → 1.350 s | **2.03×** | 2.733 s → 564.2 ms | **4.84×** | 25.3 → 25.8 / 25.2 → 32.5 |
| `bam_scan_fields` (2M reads) | 4.535 s → 2.704 s | **1.68×** | 4.502 s → 1.876 s | **2.40×** | 25.2 → 25.9 / 25.3 → 33.2 |
| `bam_scan_full` (500k reads: seq/qual/cigar/tags) | 2.237 s → 1.762 s | **1.27×** | 2.240 s → 1.521 s | **1.47×** | 25.2 → 26.0 / 25.1 → 31.7 |
| `bam_scan_tags` (2M reads) | 3.614 s → 1.785 s | **2.02×** | 3.576 s → 990.8 ms | **3.61×** | 25.4 → 25.9 / 25.3 → 32.4 |
| `bam_fetch_100win` (12 GB HG002) | 6.220 s → 2.822 s | **2.20×** | 6.235 s → 1.741 s | **3.58×** | 26.1 → 27.1 / 26.3 → 39.1 |
| `bam_write_500k` | 6.952 s → 4.474 s | **1.55×** | 6.897 s → 1.885 s | **3.66×** | 26.1 → 26.6 / 25.8 → 37.4 |
| `cram_scan_500k` | 889.1 ms → 808.6 ms | **1.10×** | 888.3 ms → 822.1 ms | **1.08×** | 35.5 → 48.6 / 34.3 → 47.5 |
| `pileup_10kb_nobaq` | 15.2 ms → 14.3 ms | **1.07×** | 15.0 ms → 15.1 ms | **0.99×** | 28.2 → 26.8 / 28.0 → 33.9 |
| `pileup_10kb_baq` | 159.1 ms → 142.9 ms | **1.11×** | 160.6 ms → 144.7 ms | **1.11×** | 89.1 → 90.1 / 89.6 → 96.1 |
| `count_coverage_100kb` | 321.9 ms → 37.2 ms | **8.66×** | 322.0 ms → 34.0 ms | **9.48×** | 27.9 → 29.9 / 28.5 → 39.5 |
| `faidx_10k_windows` (3.1 GB GRCh38) | 90.9 ms → 85.4 ms | **1.06×** | 84.6 ms → 80.9 ms | **1.05×** | 27.4 → 24.5 / 27.6 → 24.6 |
| `fastx_500k_gz` | 976.6 ms → 655.9 ms | **1.49×** | 975.5 ms → 661.5 ms | **1.48×** | 24.6 → 21.9 / 24.5 → 22.0 |
| `tabix_fetch_100win` (50k-row BED.gz) | 67.6 ms → 131.8 ms | **0.51×** | 67.8 ms → 132.9 ms | **0.51×** | 24.7 → 23.1 / 25.1 → 23.1 |
| `vcf_scan` (20k variants × 4 samples) | 100.0 ms → 107.9 ms | **0.93×** | 101.0 ms → 108.3 ms | **0.93×** | 25.3 → 22.9 / 25.6 → 22.9 |
| `bcf_scan` (20k variants × 4 samples) | 109.8 ms → 127.6 ms | **0.86×** | 106.7 ms → 129.2 ms | **0.83×** | 25.5 → 22.9 / 25.4 → 22.8 |
| `cli_flagstat_2m` | 2.224 s → 802.1 ms | **2.77×** | 2.284 s → 270.6 ms | **8.44×** | 26.7 → 31.3 / 25.1 → 36.5 |
| `import_time` | — | — | 28.7 ms → 21.3 ms | **1.35×** | — / 17.2 → 18.0 |

### Track B — Additive fast paths (`pysamx` vs `pysamx`) & free-threaded `3.14t`

All Track B fast paths are compared against an interleaved, warmed-up, equal-output `pysamx` Python-loop baseline at `threads=1` (`multi_region_bed` also verifies identical `12,780`-read output against `pysam 0.24.1`):

| Benchmark | Baseline (`pysamx`, `threads=1`) | Fast path (`threads=1`) | Speedup |
|---|---:|---:|---:|
| `filtered_scan` (`min_mapq=30, exclude_flags=0x900`, 2M reads) | 1.493 s | 1.438 s | **1.04×** |
| `bam_to_polars` (4 cols, 100 kb via `__arrow_c_stream__`) | 24.3 ms | 18.3 ms | **1.33×** |
| `coverage_numpy` (100 kb `(4, L)` `uint32`) | 36.2 ms | 23.6 ms | **1.53×** |
| `multi_region_bed` (500 dense 22–24 bp primer windows in 75 kb span, 12 GB BAM, `12,780` reads)* | 924.0 ms *(Docker `pysam`: 1.508 s)* | 18.9 ms | **48.76×** *(79.6× vs `pysam`)* |
| `ft314_scaling` (`CPython 3.14.10t`, `gil=False`, 8 HG002 regions, 5 runs) | 1t = 191 ms | 2t = 101 ms (1.88×), 4t = 59 ms (3.24×), 8t = 57 ms (3.34×) | **3.34×** |

*\*Workload caveat: `multi_region_bed`'s 48.8× speedup reflects dense short amplicon/primer windows within a 75 kb span where repeated per-window seeks re-decompress overlapping BGZF blocks; sparser disjoint windows across wider spans see smaller gains.*

### Cross-Platform Verification & Native Benchmarks

Verified natively from the same clean build (**`2237555`**, `dirty=False`) on **Linux (`x86_64`)**, **Windows 11 (`AMD64`, MSVC)**, and **macOS (`arm64`, Apple Silicon)**. All full small-probe and sampled large-dataset SHA-256 parity digests match identically across all three OSes ([`metrics/results/{linux,windows,macos}.json`](metrics/results/)):

| Platform | Dataset / Oracle | Python / 3.14t (`gil=False`) | Rust + Pytest | Parity Digests | 2M BAM Scan (`1t` / `default`) | 100 kb Coverage (`1t` / `default`) | BED 500-win | 3.14t Scaling (1t→8t) |
|---|---|---|---|---|---:|---:|---:|---:|
| **Linux (`x86_64`)** | Full `large` (12 GB HG002) / Docker `pysam 0.24.1` (`runs=5`) | 3.12.16 / 3.14.10t (`87` pass, `1` skip) | 22/22 + 126/126 | 17/17 ref | **1.35 s** (2.03×) / **564 ms** (4.84×) | **37.2 ms** (8.66×) / **34.0 ms** (9.48×) | **48.76×** | **3.34×** (5 runs) |
| **Windows 11 (`AMD64`)** | Full `large` (12 GB HG002) / no native `pysam` (`runs=3`) | 3.12.16 / 3.14.10t (`85` pass, `3` skip) | 22/22 + 124/124* | **17/17 match** | **1.63 s** (23.6 MiB) / **747 ms** (30.2 MiB) | **41.5 ms** (27.3 MiB) / **43.6 ms** (38.6 MiB) | **48.29×** | **2.95×** (3 runs) |
| **macOS (`arm64`)** | `chr20_2M` subset (482 MB) / native `pysam 0.24.1` (`runs=5`) | 3.12.9 / 3.14.5t (`85` pass, `3` skip) | 22/22 + 124/124* | **13/13 match** | **659 ms** (1.22×) / **245 ms** (3.25×) | **15.5 ms** (7.67×) / **12.1 ms** (9.89×) | **41.17×** | **3.10×** (5 runs) |

*\*On `3.12`, 2 Docker-oracle-only tests skip where Linux Docker isn't running, plus 4 `pysam`-installed fastpath tests (all 4 verified passing natively on macOS against `pysam 0.24.1`). On `3.14t`, 1 `pyarrow`-optional test skips (plus the 2 Docker-only tests on Windows and macOS).*

## Verification Summary

- **Rust quality gates (`cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace --locked` on Linux & macOS; `cargo test -p pysamx-core --locked` on Windows MSVC):** 22/22 Rust tests passed on Linux, Windows 11 (MSVC), and macOS (`arm64`), 0 warnings.
- **Python suite (`pytest`):** 126 passed on Linux; 124 passed on Windows 11 and macOS `arm64` (plus 4/4 `test_fastpaths_against_native_pysam` verified against native `pysam 0.24.1` on macOS) — covering unit, integration, audit regressions (unclosed writer drop/cycle/atexit flush including `BGZFile`, temporary `AlignmentFile` handle iterators, bounded non-VCF rejection and compressed `##k=v` header-bomb caps while supporting >1 MiB valid VCF `#CHROM`/`##` header lines and linear `O(N)` multi-100k-contig `str(header)`, VCF/BCF GATK header-order BCF→BCF roundtrips, IUPAC/lowercase/Latin-1 FORMAT & INFO/bijective `U+E000`/`.`/`""`/`%`/UTF-8/missing-scalar-`DP=.` fidelity, single- and multi-threaded mutex/GIL/3.14t-GC deadlock resistance across `GTFProxy`, `GFF3Proxy`, `FastxFile`, and `PileupColumn`, TBI/CSI large-coordinate clamping, oversized `write()` / `batch_size` / corrupt BCF record framing and pre-validated corrupt `.bai`/`.tbi`/`.csi` index panic & memory safety with silent stderr, offset-based `IndexedReads`, `BGZFile` `io.TextIOWrapper`, `HTSFile` inheritance, callable `is_open`, `len(PileupColumn)`, `VariantHeaderRecord`, `rec.filter`/`rec.format`, and subclassing), Unicode/spaces/CRLF/307-char Windows paths, local mock remote I/O (`http://`, `s3://`, `gs://`, `htsget://`), Hypothesis fuzzing, and a multi-surface RSS, file-descriptor, and OS-thread leak soak (`< 8 MiB` steady-state RSS delta, zero FD/thread growth across BAM, CRAM, pileup, Arrow consumed/unconsumed streams, NumPy, VCF/BCF, Tabix, FASTA, FASTX, and BGZF).
- **Static typing & runtime stub parity:** `mypy python/pysamx` (0 issues) and `python -m mypy.stubtest pysamx` (**0 errors** across all 5 modules on Linux & macOS; verifies `pysamx`'s stubs match `pysamx`'s runtime extension).
- **Differential oracle vs `pysam 0.24.1`:** **9/9** parity suites passed on Linux (Docker `pysam 0.24.1`) and macOS (native `pysam 0.24.1`), including `diff_all_fixtures` (**117** readable fixtures / **11,281** records compared with typed tags at a 2,000-record/file cap affecting 3 large fixtures, plus **21** error-parity fixtures = 138 total) and `diff_vcf_corpus` (synthetic VCF/BCF edge cases plus **28** upstream VCF/BCF fixtures — 24 readable / 111 records + 4 error fixtures — on Linux).
- **Bidirectional cross-read vs `pysam 0.24.1`:** 100% pass in **both directions** (`pysamx -> pysam` and `pysam -> pysamx`) across BAM, SAM, CRAM, BGZF, Tabix (`.tbi`/`.csi`), VCF.gz (`.tbi`), and BCF (`.csi`), including indexed fetch for Tabix/VCF/BCF indexes (BAM `.bai`/`.crai` indexing is delegated to `samx` CLI), verified on Linux (Docker) and macOS (native).
- **Free-threaded `CPython 3.14t` (`_is_gil_enabled() == False`):** Passed natively on Linux (`3.14.10t`, 87 passed, 1 skipped), Windows 11 (`3.14.10t`, 85 passed, 3 skipped), and macOS `arm64` (`3.14.5t`, 85 passed, 3 skipped) — including all audit regressions — with `2.95–3.34×` multi-thread scaling across all three OSes.
- **Upstream `pysam 0.24.1` pytest suite (via `pysamx.install_as_pysam()`):** **906 passed, 11 failed, 94 errors, 5 skipped** in the strict unmodified run ([`metrics/upstream_pysam_0_24_1.json`](metrics/upstream_pysam_0_24_1.json) with exact `git_sha`/`git_dirty`/`timestamp_utc` and JUnit test IDs for every failure/error) — **100%** on `AlignedSegment_test.py` (182/182), `AlignmentFileHeader_test.py` (41/41), `VariantFile_test.py` (63/63), `VariantRecord_test.py` (12/12), `faidx_test.py` (43/43), `tabixproxies_test.py` (46/46), and `test_samtools_python.py` (4/4); `StreamFiledescriptors_test.py` (1 passed, 1 skipped); `AlignmentFile_test.py` (363/368 — the 5 failures are `StringIO` exception type, BGZF compressed-block byte-length equality in `testBAMWholeFile`, and 3 external remote tests for HTTP `samtools view`, S3, and GCS); `AlignmentFilePileup_test.py` (30/32 — remaining 2 test pysam's post-iteration `ValueError`); `tabix_test.py` (121 passed, 1 failed, 92 setup errors from omitted legacy `pysam.VCF`). Separately, running `--audit-blocked` ([`metrics/upstream_pysam_0_24_1_audit_blocked.json`](metrics/upstream_pysam_0_24_1_audit_blocked.json)) with temporary stubs for the omitted legacy `pysam.VCF` and `pysam.bcftools` import blockers achieves **46/46 (100%)** on `TestVCFFromVariantFile` and **10/13** on `samtools_test.py` (see [`KNOWN_DIFFERENCES.md`](KNOWN_DIFFERENCES.md)).
- **Licensing & CI workflows (configured, pre-push):** Dual-licensed `MIT OR Apache-2.0` (`LICENSE-MIT`, `LICENSE-APACHE`), automated [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) (`scripts/third_party_notices.py --check`) and `licenses/*` bundled into wheels via PEP 639 `license-files`, GitHub Actions CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml), building inside an explicit `.venv` with `samx==0.3.0` on Linux, macOS, Windows, and `3.14t`, plus `stubtest` and native `pysam==0.24.1` differential/cross-read gates), and multi-platform PyPI wheel workflow ([`.github/workflows/pypi.yml`](.github/workflows/pypi.yml); optional `cli` extra depends on `samx>=0.3.0`, which publishes binary wheels for `x86_64`/`aarch64` Linux glibc, macOS, and Windows `x64`). These workflows have not yet executed on GitHub Actions because the repository is local/pre-push.

## Build & Verify (Dev via `helium`, Windows VM, and macOS)

```sh
scripts/hx 'cargo test --workspace && maturin develop --release && pytest -q && mypy python/pysamx && python -m mypy.stubtest pysamx'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness run'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness cross-read'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness bench'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness platform-check --bench-json metrics/perf.json'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness upstream --audit-blocked --skip-build-data'
```
