# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `2fe7d1e` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T14:41:32.352089+00:00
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
| `bam_scan_bare` | threads=1 | 2.736 s (8.7 ms) | 1.342 s (6.4 ms) | **2.04×** | 25.2 | 25.8 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.752 s (5.9 ms) | 561.5 ms (2.2 ms) | **4.90×** | 25.3 | 32.5 |
| `bam_scan_fields` | threads=1 | 4.540 s (10.8 ms) | 2.617 s (5.3 ms) | **1.73×** | 25.1 | 25.9 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.471 s (29.4 ms) | 1.891 s (5.2 ms) | **2.36×** | 25.2 | 32.4 |
| `bam_scan_full` | threads=1 | 2.252 s (5.1 ms) | 1.734 s (4.1 ms) | **1.30×** | 25.0 | 25.9 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.232 s (5.5 ms) | 1.530 s (3.0 ms) | **1.46×** | 25.2 | 32.4 |
| `tabix_fetch_100win` | threads=1 | 68.8 ms (0.7 ms) | 131.6 ms (0.2 ms) | **0.52×** | 24.9 | 23.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 66.7 ms (0.8 ms) | 131.8 ms (0.2 ms) | **0.51×** | 25.2 | 23.3 |
| `vcf_scan` | threads=1 | 101.7 ms (0.1 ms) | 107.2 ms (0.2 ms) | **0.95×** | 25.6 | 22.9 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 101.4 ms (0.5 ms) | 108.1 ms (0.8 ms) | **0.94×** | 25.4 | 22.9 |
| `bcf_scan` | threads=1 | 108.3 ms (0.4 ms) | 132.9 ms (0.3 ms) | **0.81×** | 25.2 | 23.0 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 109.7 ms (1.7 ms) | 132.8 ms (0.5 ms) | **0.83×** | 25.3 | 22.9 |
| `bam_scan_tags` | threads=1 | 3.598 s (8.2 ms) | 1.734 s (3.3 ms) | **2.08×** | 25.1 | 25.8 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.598 s (12.2 ms) | 945.6 ms (1.7 ms) | **3.81×** | 25.4 | 32.4 |
| `bam_fetch_100win` | threads=1 | 6.204 s (28.9 ms) | 2.826 s (10.1 ms) | **2.19×** | 26.3 | 26.9 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.434 s (16.2 ms) | 1.558 s (15.3 ms) | **4.13×** | 26.3 | 38.7 |
| `bam_write_500k` | threads=1 | 6.914 s (24.4 ms) | 4.470 s (8.4 ms) | **1.55×** | 26.1 | 26.7 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.917 s (6.3 ms) | 1.773 s (80.8 ms) | **3.90×** | 26.1 | 36.5 |
| `cram_scan_500k` | threads=1 | 910.5 ms (19.3 ms) | 818.2 ms (4.9 ms) | **1.11×** | 34.8 | 48.1 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 896.2 ms (21.0 ms) | 809.2 ms (1.6 ms) | **1.11×** | 35.0 | 48.0 |
| `pileup_10kb_nobaq` | threads=1 | 15.1 ms (0.2 ms) | 13.7 ms (0.4 ms) | **1.10×** | 28.4 | 26.5 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.0 ms (0.0 ms) | 15.0 ms (0.4 ms) | **1.00×** | 28.4 | 33.9 |
| `pileup_10kb_baq` | threads=1 | 159.0 ms (1.5 ms) | 141.4 ms (0.6 ms) | **1.12×** | 89.1 | 89.8 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 159.6 ms (0.8 ms) | 143.5 ms (0.2 ms) | **1.11×** | 90.1 | 95.7 |
| `count_coverage_100kb` | threads=1 | 331.9 ms (16.5 ms) | 38.5 ms (1.3 ms) | **8.62×** | 29.2 | 30.2 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 320.0 ms (2.0 ms) | 35.2 ms (1.4 ms) | **9.10×** | 27.8 | 39.0 |
| `faidx_10k_windows` | threads=1 | 81.8 ms (0.5 ms) | 82.5 ms (0.4 ms) | **0.99×** | 27.5 | 24.6 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 82.3 ms (0.7 ms) | 81.9 ms (0.2 ms) | **1.00×** | 27.4 | 24.8 |
| `fastx_500k_gz` | threads=1 | 979.9 ms (2.6 ms) | 708.5 ms (3.6 ms) | **1.38×** | 24.4 | 21.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 977.7 ms (11.7 ms) | 701.0 ms (1.8 ms) | **1.40×** | 24.7 | 21.9 |
| `cli_flagstat_2m` | threads=1 | 2.289 s (34.6 ms) | 800.0 ms (1.7 ms) | **2.86×** | 26.5 | 31.4 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.281 s (4.7 ms) | 271.8 ms (0.8 ms) | **8.39×** | 24.9 | 37.8 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 29.9 ms (0.7 ms) | 21.1 ms (0.2 ms) | **1.42×** | 17.2 | 18.1 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.494 s | 1.436 s | **1.04×** |
| `bam_to_polars` | ok | 24.8 ms | 18.9 ms | **1.31×** |
| `coverage_numpy` | ok | 36.8 ms | 24.0 ms | **1.53×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 877.8 ms | 18.6 ms | **47.11×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.191s (1.0×), 2t=0.102s (1.88×), 4t=0.059s (3.25×), 8t=0.058s (3.29×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 116 passed | 67 passed (gil=False) | match | scan=562ms (4.90×), cov=35.2ms (9.10×) |
| `macos` | arm64 / Py 3.12.9 | pass | 114 passed | 65 passed (gil=False) | match | scan=244ms (3.18×), cov=11.7ms (9.96×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 114 passed | 65 passed (gil=False) | match | scan=886ms, cov=43.6ms |
