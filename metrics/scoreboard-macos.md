# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `00daba8` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T12:54:18.003424+00:00
- **Dataset tier:** `custom` (`/private/tmp/pysamx-mac-data`)
- **Mode:** full (warmup=1, runs=5)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `native:/tmp/pysamx-mac-pysam/bin/python`

## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | 789.5 ms (0.9 ms) | 634.8 ms (20.9 ms) | **1.24×** | 28.9 | 28.7 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 791.3 ms (24.2 ms) | 245.0 ms (8.9 ms) | **3.23×** | 28.9 | 35.5 |
| `bam_scan_fields` | threads=1 | 1.408 s (19.4 ms) | 1.257 s (14.2 ms) | **1.12×** | 29.0 | 28.9 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 1.492 s (54.3 ms) | 901.9 ms (8.1 ms) | **1.66×** | 28.9 | 35.9 |
| `bam_scan_full` | threads=1 | 714.3 ms (2.2 ms) | 687.4 ms (2.2 ms) | **1.04×** | 29.0 | 28.9 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 730.1 ms (5.7 ms) | 589.3 ms (4.5 ms) | **1.24×** | 28.9 | 35.8 |
| `tabix_fetch_100win` | threads=1 | 28.0 ms (2.9 ms) | 87.4 ms (2.9 ms) | **0.32×** | 28.3 | 26.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 27.0 ms (1.8 ms) | 87.1 ms (1.9 ms) | **0.31×** | 28.2 | 26.2 |
| `vcf_scan` | threads=1 | 34.5 ms (0.5 ms) | 44.4 ms (0.5 ms) | **0.78×** | 29.0 | 26.8 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 35.3 ms (1.2 ms) | 44.9 ms (0.7 ms) | **0.79×** | 28.9 | 26.6 |
| `bam_scan_tags` | threads=1 | 1.116 s (6.4 ms) | 860.9 ms (4.6 ms) | **1.30×** | 28.9 | 28.8 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 1.111 s (17.1 ms) | 449.9 ms (6.7 ms) | **2.47×** | 29.0 | 36.5 |
| `bam_fetch_100win` | threads=1 | 673.8 ms (7.8 ms) | 532.3 ms (6.0 ms) | **1.27×** | 29.8 | 29.6 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 671.4 ms (11.3 ms) | 490.0 ms (5.1 ms) | **1.37×** | 29.8 | 51.1 |
| `bam_write_500k` | threads=1 | 4.088 s (81.7 ms) | 3.050 s (18.2 ms) | **1.34×** | 30.5 | 29.7 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 4.013 s (67.6 ms) | 1.941 s (46.1 ms) | **2.07×** | 30.5 | 40.7 |
| `cram_scan_500k` | threads=1 | 380.9 ms (0.3 ms) | 354.8 ms (2.1 ms) | **1.07×** | 54.3 | 68.7 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 381.8 ms (10.2 ms) | 353.7 ms (1.0 ms) | **1.08×** | 56.7 | 67.6 |
| `pileup_10kb_nobaq` | threads=1 | 5.0 ms (0.1 ms) | 5.7 ms (0.3 ms) | **0.87×** | 30.9 | 30.0 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 5.1 ms (0.2 ms) | 6.3 ms (0.2 ms) | **0.82×** | 30.6 | 36.3 |
| `pileup_10kb_baq` | threads=1 | 58.2 ms (0.0 ms) | 43.1 ms (0.2 ms) | **1.35×** | 92.8 | 92.6 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 58.4 ms (0.4 ms) | 44.1 ms (2.5 ms) | **1.32×** | 92.6 | 109.9 |
| `count_coverage_100kb` | threads=1 | 128.9 ms (1.2 ms) | 15.8 ms (0.1 ms) | **8.16×** | 32.7 | 33.9 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 122.4 ms (0.1 ms) | 12.5 ms (0.1 ms) | **9.80×** | 32.9 | 44.7 |
| `faidx_10k_windows` | threads=1 | 41.6 ms (1.2 ms) | 46.6 ms (0.5 ms) | **0.89×** | 29.4 | 27.4 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 41.3 ms (1.4 ms) | 46.6 ms (0.3 ms) | **0.89×** | 29.2 | 27.2 |
| `fastx_500k_gz` | threads=1 | 369.3 ms (1.8 ms) | 402.9 ms (6.1 ms) | **0.92×** | 27.9 | 25.7 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 366.0 ms (1.7 ms) | 403.1 ms (4.8 ms) | **0.91×** | 27.7 | 25.8 |
| `cli_flagstat_2m` | threads=1 | 628.7 ms (0.2 ms) | 428.6 ms (0.4 ms) | **1.47×** | 29.4 | 32.7 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 651.5 ms (2.0 ms) | 148.7 ms (0.4 ms) | **4.38×** | 28.6 | 37.9 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 13.7 ms (0.1 ms) | 8.3 ms (0.6 ms) | **1.65×** | 23.2 | 20.9 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 702.8 ms | 670.7 ms | **1.05×** |
| `bam_to_polars` | ok | 11.2 ms | 9.0 ms | **1.25×** |
| `coverage_numpy` | ok | 15.7 ms | 10.1 ms | **1.56×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 309.2 ms | 7.8 ms | **39.39×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.093s (1.0×), 2t=0.050s (1.83×), 4t=0.031s (3.03×), 8t=0.028s (3.28×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 112 passed | 67 passed (gil=False) | match | scan=503ms (5.40×), cov=33.2ms (9.80×) |
| `macos` | arm64 / Py 3.12.9 | pass | 110 passed | 65 passed (gil=False) | match | scan=245ms (3.23×), cov=12.5ms (9.80×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 110 passed | 65 passed (gil=False) | match | scan=711ms, cov=46.3ms |
