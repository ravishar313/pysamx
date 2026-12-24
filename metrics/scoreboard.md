# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `2ec7a7e` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-24T08:51:09.139955+00:00
- **Dataset tier:** `large` (`/data/shared/samx-data/large`)
- **Mode:** full (warmup=1, runs=5)
- **CPU pinning:** `40-47` (taskset=True)
- **Oracle image:** `pysamx-reference:0.24.1`

- **RSS:** per-process peak (Linux `/proc/self/status` VmHWM; macOS rusage; Windows working set).
  CLI rows sum worker and external-child peaks; these need not occur simultaneously.
  Linux child VmHWM is sampled every 1 ms while the external command runs.
## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | 2.753 s (16.8 ms) | 1.327 s (2.0 ms) | **2.07×** | 25.3 | 26.0 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.807 s (10.7 ms) | 562.0 ms (13.2 ms) | **4.99×** | 25.1 | 32.5 |
| `bam_scan_fields` | threads=1 | 4.464 s (6.5 ms) | 2.664 s (13.2 ms) | **1.68×** | 25.2 | 26.1 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.475 s (25.0 ms) | 1.882 s (4.3 ms) | **2.38×** | 25.0 | 32.6 |
| `bam_scan_full` | threads=1 | 2.238 s (12.4 ms) | 1.751 s (1.8 ms) | **1.28×** | 25.2 | 26.1 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.325 s (19.7 ms) | 1.499 s (2.8 ms) | **1.55×** | 25.0 | 32.6 |
| `tabix_fetch_100win` | threads=1 | 67.6 ms (0.6 ms) | 129.5 ms (0.4 ms) | **0.52×** | 24.9 | 23.6 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 67.6 ms (0.1 ms) | 128.8 ms (0.6 ms) | **0.53×** | 25.0 | 23.5 |
| `vcf_scan` | threads=1 | 105.8 ms (1.6 ms) | 64.5 ms (0.3 ms) | **1.64×** | 25.4 | 23.7 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 102.2 ms (1.1 ms) | 58.1 ms (0.2 ms) | **1.76×** | 25.4 | 23.6 |
| `bcf_scan` | threads=1 | 108.9 ms (0.6 ms) | 77.0 ms (0.1 ms) | **1.42×** | 25.4 | 23.3 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 110.0 ms (0.6 ms) | 77.6 ms (0.1 ms) | **1.42×** | 25.4 | 23.2 |
| `bam_scan_tags` | threads=1 | 3.591 s (8.8 ms) | 1.778 s (5.1 ms) | **2.02×** | 25.2 | 26.1 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.647 s (24.0 ms) | 965.7 ms (2.2 ms) | **3.78×** | 25.3 | 32.5 |
| `bam_fetch_100win` | threads=1 | 6.235 s (11.7 ms) | 2.848 s (28.1 ms) | **2.19×** | 26.5 | 27.4 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.199 s (27.2 ms) | 1.581 s (12.7 ms) | **3.92×** | 26.3 | 39.6 |
| `bam_write_500k` | threads=1 | 6.934 s (33.8 ms) | 4.502 s (18.1 ms) | **1.54×** | 26.2 | 26.4 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.926 s (15.1 ms) | 1.828 s (7.3 ms) | **3.79×** | 26.3 | 36.5 |
| `cram_scan_500k` | threads=1 | 895.0 ms (0.2 ms) | 823.6 ms (7.3 ms) | **1.09×** | 35.3 | 48.5 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 879.8 ms (12.4 ms) | 824.2 ms (8.6 ms) | **1.07×** | 34.9 | 47.8 |
| `pileup_10kb_nobaq` | threads=1 | 15.3 ms (0.2 ms) | 14.3 ms (0.3 ms) | **1.07×** | 27.9 | 26.7 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.0 ms (0.1 ms) | 15.6 ms (0.3 ms) | **0.97×** | 28.3 | 33.2 |
| `pileup_10kb_baq` | threads=1 | 160.5 ms (0.6 ms) | 144.1 ms (0.9 ms) | **1.11×** | 89.1 | 90.0 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 159.7 ms (0.4 ms) | 145.8 ms (0.3 ms) | **1.10×** | 89.5 | 95.8 |
| `count_coverage_100kb` | threads=1 | 330.4 ms (8.2 ms) | 36.8 ms (1.5 ms) | **8.99×** | 28.9 | 30.2 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 323.0 ms (1.8 ms) | 34.3 ms (0.9 ms) | **9.42×** | 28.6 | 39.6 |
| `faidx_10k_windows` | threads=1 | 88.7 ms (4.2 ms) | 82.5 ms (0.1 ms) | **1.08×** | 27.4 | 24.6 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 86.4 ms (0.6 ms) | 82.3 ms (0.1 ms) | **1.05×** | 27.4 | 24.6 |
| `fastx_500k_gz` | threads=1 | 981.0 ms (3.3 ms) | 697.4 ms (1.5 ms) | **1.41×** | 24.8 | 22.0 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 986.0 ms (4.7 ms) | 699.6 ms (1.1 ms) | **1.41×** | 24.5 | 22.0 |
| `cli_flagstat_2m` | threads=1 | 2.202 s (21.1 ms) | 800.4 ms (0.8 ms) | **2.75×** | 26.4 | 31.4 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.283 s (2.0 ms) | 271.7 ms (0.3 ms) | **8.40×** | 25.3 | 36.9 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 28.7 ms (1.6 ms) | 21.1 ms (0.1 ms) | **1.36×** | 17.3 | 18.1 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.477 s | 1.426 s | **1.04×** |
| `bam_to_polars` | ok | 25.1 ms | 18.7 ms | **1.34×** |
| `coverage_numpy` | ok | 36.6 ms | 23.8 ms | **1.54×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 924.5 ms | 18.6 ms | **49.58×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.191s (1.0×), 2t=0.102s (1.88×), 4t=0.059s (3.23×), 8t=0.058s (3.28×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 133 passed | 94 passed, 1 skipped (gil=False) | match | scan=562ms (4.99×), cov=34.3ms (9.42×) |
| `macos` | arm64 / Py 3.12.9 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=242ms (3.32×), cov=11.7ms (9.88×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=768ms, cov=43.9ms |
