# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `00daba8` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T13:00:13.657314+00:00
- **Dataset tier:** `large` (`/data/shared/samx-data/large`)
- **Mode:** full (warmup=1, runs=5)
- **CPU pinning:** `40-47` (taskset=True)
- **Oracle image:** `pysamx-reference:0.24.1`

## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | 2.766 s (3.4 ms) | 1.296 s (1.4 ms) | **2.13×** | 24.0 | 26.2 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.715 s (20.2 ms) | 502.6 ms (1.0 ms) | **5.40×** | 24.0 | 31.2 |
| `bam_scan_fields` | threads=1 | 4.518 s (6.1 ms) | 2.639 s (9.8 ms) | **1.71×** | 24.0 | 26.2 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.436 s (48.2 ms) | 1.774 s (3.5 ms) | **2.50×** | 22.5 | 31.3 |
| `bam_scan_full` | threads=1 | 2.273 s (3.8 ms) | 1.705 s (6.6 ms) | **1.33×** | 24.8 | 26.2 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.240 s (13.3 ms) | 1.505 s (4.2 ms) | **1.49×** | 24.4 | 32.0 |
| `tabix_fetch_100win` | threads=1 | 67.6 ms (0.1 ms) | 143.4 ms (0.2 ms) | **0.47×** | 22.9 | 26.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 67.8 ms (0.4 ms) | 144.0 ms (0.4 ms) | **0.47×** | 24.0 | 26.2 |
| `vcf_scan` | threads=1 | 101.2 ms (3.1 ms) | 109.9 ms (0.2 ms) | **0.92×** | 24.4 | 26.2 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 99.6 ms (0.9 ms) | 108.7 ms (0.0 ms) | **0.92×** | 23.2 | 26.2 |
| `bam_scan_tags` | threads=1 | 3.574 s (6.4 ms) | 1.732 s (13.5 ms) | **2.06×** | 23.6 | 26.2 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.587 s (6.7 ms) | 938.4 ms (0.8 ms) | **3.82×** | 24.0 | 32.1 |
| `bam_fetch_100win` | threads=1 | 6.171 s (20.7 ms) | 2.797 s (4.4 ms) | **2.21×** | 26.2 | 26.2 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.189 s (41.1 ms) | 1.938 s (5.3 ms) | **3.19×** | 26.2 | 37.8 |
| `bam_write_500k` | threads=1 | 6.889 s (41.9 ms) | 4.449 s (3.1 ms) | **1.55×** | 24.4 | 26.2 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.912 s (13.3 ms) | 1.741 s (46.5 ms) | **3.97×** | 24.8 | 33.0 |
| `cram_scan_500k` | threads=1 | 871.4 ms (4.8 ms) | 801.2 ms (3.8 ms) | **1.09×** | 35.5 | 48.5 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 872.9 ms (3.0 ms) | 808.2 ms (9.0 ms) | **1.08×** | 35.7 | 47.5 |
| `pileup_10kb_nobaq` | threads=1 | 15.3 ms (0.1 ms) | 13.6 ms (0.3 ms) | **1.12×** | 27.0 | 26.3 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.0 ms (0.1 ms) | 14.8 ms (0.3 ms) | **1.01×** | 26.2 | 32.0 |
| `pileup_10kb_baq` | threads=1 | 159.1 ms (0.4 ms) | 141.3 ms (0.4 ms) | **1.13×** | 89.9 | 89.1 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 158.9 ms (1.4 ms) | 144.3 ms (0.7 ms) | **1.10×** | 90.0 | 94.7 |
| `count_coverage_100kb` | threads=1 | 318.3 ms (1.4 ms) | 37.4 ms (0.8 ms) | **8.50×** | 28.4 | 28.9 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 325.2 ms (1.9 ms) | 33.2 ms (0.2 ms) | **9.80×** | 27.4 | 38.8 |
| `faidx_10k_windows` | threads=1 | 83.1 ms (0.3 ms) | 80.8 ms (0.4 ms) | **1.03×** | 25.1 | 26.2 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 81.3 ms (0.7 ms) | 81.3 ms (0.1 ms) | **1.00×** | 25.5 | 26.2 |
| `fastx_500k_gz` | threads=1 | 977.9 ms (1.2 ms) | 649.4 ms (8.3 ms) | **1.51×** | 23.6 | 26.2 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 986.7 ms (5.0 ms) | 648.4 ms (24.7 ms) | **1.52×** | 24.0 | 26.2 |
| `cli_flagstat_2m` | threads=1 | 2.193 s (19.8 ms) | 844.9 ms (1.7 ms) | **2.60×** | 24.0 | 46.0 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.285 s (11.7 ms) | 286.4 ms (0.6 ms) | **7.98×** | 23.6 | 46.0 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 29.0 ms (1.6 ms) | 20.5 ms (0.1 ms) | **1.42×** | 24.0 | 19.9 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.423 s | 1.343 s | **1.06×** |
| `bam_to_polars` | ok | 24.1 ms | 18.2 ms | **1.32×** |
| `coverage_numpy` | ok | 36.1 ms | 23.7 ms | **1.53×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 873.4 ms | 17.8 ms | **49.09×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.184s (1.0×), 2t=0.099s (1.86×), 4t=0.057s (3.23×), 8t=0.055s (3.33×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 112 passed | 67 passed (gil=False) | match | scan=503ms (5.40×), cov=33.2ms (9.80×) |
| `macos` | arm64 / Py 3.12.9 | pass | 110 passed | 65 passed (gil=False) | match | scan=245ms (3.23×), cov=12.5ms (9.80×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 110 passed | 65 passed (gil=False) | match | scan=711ms, cov=46.3ms |
