# pysamx vs pysam 0.24.1 Scoreboard

- **Generated (UTC):** 2026-12-18T22:05:12.636127+00:00
- **Dataset tier:** `custom` (`/private/tmp/pysamx-mac-data`)
- **Mode:** full (warmup=1, runs=3)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `native:/tmp/pysamx-mac-pysam/bin/python`

## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | 1 | 3.323 s (834.0 ms) | 2.353 s (306.6 ms) | **1.41×** | 28.3 | 29.2 |
| `bam_scan_bare` | default | 2.065 s (1.635 s) | 353.2 ms (6.1 ms) | **5.85×** | 27.7 | 37.0 |
| `bam_scan_fields` | 1 | 1.560 s (44.3 ms) | 1.275 s (1.014 s) | **1.22×** | 26.7 | 26.1 |
| `bam_scan_fields` | default | 1.557 s (51.9 ms) | 656.3 ms (10.8 ms) | **2.37×** | 26.8 | 32.9 |
| `bam_scan_tags` | 1 | 1.630 s (11.2 ms) | 1.240 s (28.7 ms) | **1.31×** | 26.7 | 25.8 |
| `bam_scan_tags` | default | 1.636 s (33.7 ms) | 608.3 ms (23.2 ms) | **2.69×** | 26.8 | 32.8 |
| `bam_fetch_100win` | 1 | 1.001 s (2.5 ms) | 776.1 ms (13.6 ms) | **1.29×** | 27.6 | 27.4 |
| `bam_fetch_100win` | default | 1.007 s (22.5 ms) | 695.4 ms (7.5 ms) | **1.45×** | 27.4 | 48.7 |
| `bam_write_500k` | 1 | 5.844 s (19.6 ms) | 4.552 s (1.405 s) | **1.28×** | 28.2 | 26.8 |
| `bam_write_500k` | default | 12.177 s (7.408 s) | 2.536 s (166.0 ms) | **4.80×** | 29.4 | 42.3 |
| `cram_scan_500k` | 1 | 562.6 ms (5.3 ms) | 515.3 ms (1.5 ms) | **1.09×** | 44.9 | 58.4 |
| `cram_scan_500k` | default | 556.3 ms (8.7 ms) | 512.1 ms (5.8 ms) | **1.09×** | 59.1 | 61.4 |
| `pileup_10kb_nobaq` | 1 | 7.1 ms (0.2 ms) | 9.3 ms (0.2 ms) | **0.76×** | 28.6 | 34.8 |
| `pileup_10kb_nobaq` | default | 7.0 ms (0.2 ms) | 11.0 ms (0.1 ms) | **0.64×** | 28.4 | 52.3 |
| `pileup_10kb_baq` | 1 | 84.1 ms (1.0 ms) | 70.7 ms (0.6 ms) | **1.19×** | 90.4 | 99.5 |
| `pileup_10kb_baq` | default | 84.0 ms (0.5 ms) | 71.8 ms (1.2 ms) | **1.17×** | 90.2 | 113.4 |
| `count_coverage_100kb` | 1 | 176.7 ms (2.4 ms) | 23.0 ms (0.1 ms) | **7.67×** | 30.4 | 31.1 |
| `count_coverage_100kb` | default | 170.1 ms (1.3 ms) | 17.8 ms (0.2 ms) | **9.57×** | 30.5 | 42.0 |
| `faidx_10k_windows` | 1 | 48.0 ms (2.7 ms) | 57.7 ms (2.4 ms) | **0.83×** | 26.9 | 24.2 |
| `faidx_10k_windows` | default | 47.5 ms (1.4 ms) | 55.9 ms (1.4 ms) | **0.85×** | 27.0 | 24.1 |
| `fastx_500k_gz` | 1 | 538.1 ms (11.5 ms) | 547.6 ms (3.7 ms) | **0.98×** | 25.8 | 22.9 |
| `fastx_500k_gz` | default | 540.4 ms (6.8 ms) | 544.8 ms (7.1 ms) | **0.99×** | 25.7 | 22.8 |
| `cli_flagstat_2m` | 1 | 918.0 ms (6.5 ms) | 761.8 ms (1.9 ms) | **1.21×** | 27.2 | 22.4 |
| `cli_flagstat_2m` | default | 961.7 ms (2.4 ms) | 257.2 ms (1.3 ms) | **3.74×** | 26.5 | 22.4 |
| `import_time` | default | 19.3 ms (0.9 ms) | 10.6 ms (0.3 ms) | **1.83×** | 23.4 | 20.7 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 401.9 ms | 359.7 ms | **1.12×** |
| `bam_to_polars` | ok | 11.5 ms | 7.5 ms | **1.52×** |
| `coverage_numpy` | ok | 18.1 ms | 10.0 ms | **1.81×** |
| `multi_region_bed` | ok | 32.728 s | 453.5 ms | **72.17×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.142s (1.0×), 2t=0.090s (1.58×), 4t=0.045s (3.17×), 8t=0.042s (3.34×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 102 passed | 64 passed (gil=False) | match | scan=488ms (5.56×), cov=34.1ms (9.54×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 100 passed | 62 passed (gil=False) | match | scan=790ms, cov=49.2ms |
