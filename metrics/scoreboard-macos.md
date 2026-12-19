# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `2fe7d1e` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T14:34:23.834450+00:00
- **Dataset tier:** `custom` (`/private/tmp/pysamx-mac-data`)
- **Mode:** full (warmup=1, runs=5)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `native:/tmp/pysamx-mac-pysam/bin/python`

- **RSS:** per-process peak (Linux `/proc/self/status` VmHWM; macOS rusage; Windows working set).
  CLI rows sum worker and external-child peaks; these need not occur simultaneously.
  Linux child VmHWM is sampled every 1 ms while the external command runs.
## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | 791.0 ms (2.2 ms) | 725.0 ms (16.2 ms) | **1.09×** | 29.4 | 28.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 776.7 ms (8.9 ms) | 244.0 ms (6.6 ms) | **3.18×** | 29.1 | 43.0 |
| `bam_scan_fields` | threads=1 | 1.348 s (26.6 ms) | 1.235 s (14.5 ms) | **1.09×** | 29.3 | 29.2 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 1.356 s (31.3 ms) | 808.9 ms (2.1 ms) | **1.68×** | 29.1 | 36.1 |
| `bam_scan_full` | threads=1 | 680.5 ms (5.1 ms) | 689.4 ms (3.7 ms) | **0.99×** | 29.4 | 29.2 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 703.7 ms (9.0 ms) | 581.9 ms (7.0 ms) | **1.21×** | 29.4 | 36.0 |
| `tabix_fetch_100win` | threads=1 | 26.0 ms (0.2 ms) | 75.5 ms (0.6 ms) | **0.34×** | 28.6 | 26.7 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 26.9 ms (0.5 ms) | 75.4 ms (0.1 ms) | **0.36×** | 28.7 | 26.5 |
| `vcf_scan` | threads=1 | 33.1 ms (0.6 ms) | 45.6 ms (0.7 ms) | **0.73×** | 29.4 | 27.4 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 33.2 ms (0.7 ms) | 43.0 ms (0.2 ms) | **0.77×** | 29.2 | 27.4 |
| `bcf_scan` | threads=1 | 30.9 ms (0.5 ms) | 51.5 ms (0.1 ms) | **0.60×** | 29.0 | 27.1 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 30.8 ms (0.7 ms) | 51.9 ms (1.0 ms) | **0.59×** | 29.2 | 27.6 |
| `bam_scan_tags` | threads=1 | 1.078 s (7.6 ms) | 829.3 ms (3.6 ms) | **1.30×** | 29.2 | 29.2 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 1.070 s (23.2 ms) | 429.4 ms (2.7 ms) | **2.49×** | 29.2 | 36.0 |
| `bam_fetch_100win` | threads=1 | 648.9 ms (3.6 ms) | 516.5 ms (7.3 ms) | **1.26×** | 30.1 | 29.5 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 643.9 ms (5.1 ms) | 462.1 ms (0.6 ms) | **1.39×** | 30.2 | 43.6 |
| `bam_write_500k` | threads=1 | 3.726 s (19.7 ms) | 2.933 s (2.5 ms) | **1.27×** | 30.8 | 30.1 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 3.746 s (22.6 ms) | 1.819 s (3.7 ms) | **2.06×** | 30.4 | 38.8 |
| `cram_scan_500k` | threads=1 | 363.0 ms (1.9 ms) | 341.7 ms (1.4 ms) | **1.06×** | 47.2 | 66.1 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 366.2 ms (2.8 ms) | 340.4 ms (1.6 ms) | **1.08×** | 47.1 | 66.3 |
| `pileup_10kb_nobaq` | threads=1 | 4.8 ms (0.0 ms) | 5.5 ms (0.1 ms) | **0.87×** | 31.2 | 30.4 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 4.7 ms (0.1 ms) | 6.1 ms (0.0 ms) | **0.78×** | 31.3 | 37.1 |
| `pileup_10kb_baq` | threads=1 | 55.9 ms (0.1 ms) | 42.0 ms (0.2 ms) | **1.33×** | 92.8 | 93.1 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 55.9 ms (0.2 ms) | 42.6 ms (0.2 ms) | **1.31×** | 93.0 | 99.5 |
| `count_coverage_100kb` | threads=1 | 118.9 ms (0.6 ms) | 15.1 ms (0.2 ms) | **7.90×** | 33.3 | 34.1 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 116.4 ms (0.5 ms) | 11.7 ms (0.2 ms) | **9.96×** | 33.1 | 45.3 |
| `faidx_10k_windows` | threads=1 | 34.4 ms (0.6 ms) | 39.0 ms (0.1 ms) | **0.88×** | 29.6 | 27.8 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 34.4 ms (0.6 ms) | 39.0 ms (0.1 ms) | **0.88×** | 29.6 | 27.7 |
| `fastx_500k_gz` | threads=1 | 390.1 ms (13.7 ms) | 387.0 ms (2.7 ms) | **1.01×** | 28.3 | 26.1 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 360.0 ms (0.6 ms) | 384.8 ms (4.4 ms) | **0.94×** | 28.4 | 26.2 |
| `cli_flagstat_2m` | threads=1 | 638.3 ms (0.5 ms) | 415.0 ms (0.1 ms) | **1.54×** | 29.4 | 33.4 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 627.5 ms (2.1 ms) | 143.8 ms (0.1 ms) | **4.37×** | 28.8 | 39.0 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 12.6 ms (0.1 ms) | 8.0 ms (0.1 ms) | **1.58×** | 23.0 | 21.2 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 702.4 ms | 672.5 ms | **1.04×** |
| `bam_to_polars` | ok | 11.0 ms | 8.5 ms | **1.29×** |
| `coverage_numpy` | ok | 15.1 ms | 9.8 ms | **1.55×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 297.7 ms | 7.4 ms | **40.47×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.090s (1.0×), 2t=0.052s (1.72×), 4t=0.030s (2.98×), 8t=0.029s (3.15×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 116 passed | 67 passed (gil=False) | match | scan=562ms (4.90×), cov=35.2ms (9.10×) |
| `macos` | arm64 / Py 3.12.9 | pass | 114 passed | 65 passed (gil=False) | match | scan=244ms (3.18×), cov=11.7ms (9.96×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 114 passed | 65 passed (gil=False) | match | scan=886ms, cov=43.6ms |
