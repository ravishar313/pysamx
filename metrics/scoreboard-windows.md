# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `00daba8` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `None`
- **Generated (UTC):** 2026-12-19T13:08:15.683958+00:00
- **Dataset tier:** `large` (`C:\large`)
- **Mode:** full (warmup=1, runs=3)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `skipped`

## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | — | 1.558 s (9.6 ms) | — | — | 23.7 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | — | 711.4 ms (1.6 ms) | — | — | 29.9 |
| `bam_scan_fields` | threads=1 | — | 3.143 s (24.5 ms) | — | — | 23.5 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | — | 2.373 s (24.5 ms) | — | — | 30.1 |
| `bam_scan_full` | threads=1 | — | 2.228 s (96.4 ms) | — | — | 23.5 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | — | 1.982 s (19.4 ms) | — | — | 30.0 |
| `tabix_fetch_100win` | threads=1 | — | 154.8 ms (0.2 ms) | — | — | 20.8 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 154.4 ms (0.1 ms) | — | — | 20.7 |
| `vcf_scan` | threads=1 | — | 148.0 ms (0.6 ms) | — | — | 21.4 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | — | 150.2 ms (0.2 ms) | — | — | 21.0 |
| `bam_scan_tags` | threads=1 | — | 2.059 s (5.1 ms) | — | — | 23.4 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | — | 1.255 s (16.3 ms) | — | — | 29.8 |
| `bam_fetch_100win` | threads=1 | — | 3.344 s (13.8 ms) | — | — | 24.2 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 2.086 s (58.2 ms) | — | — | 36.7 |
| `bam_write_500k` | threads=1 | — | 4.911 s (26.5 ms) | — | — | 23.6 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | — | 2.014 s (11.8 ms) | — | — | 31.8 |
| `cram_scan_500k` | threads=1 | — | 1.035 s (52.5 ms) | — | — | 43.9 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | — | 1.035 s (51.7 ms) | — | — | 44.2 |
| `pileup_10kb_nobaq` | threads=1 | — | 17.1 ms (0.2 ms) | — | — | 24.1 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | — | 22.3 ms (0.3 ms) | — | — | 30.7 |
| `pileup_10kb_baq` | threads=1 | — | 117.5 ms (1.0 ms) | — | — | 87.0 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | — | 121.9 ms (1.2 ms) | — | — | 93.4 |
| `count_coverage_100kb` | threads=1 | — | 43.1 ms (0.4 ms) | — | — | 27.0 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | — | 46.3 ms (1.0 ms) | — | — | 38.5 |
| `faidx_10k_windows` | threads=1 | — | 129.8 ms (0.9 ms) | — | — | 23.4 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | — | 131.4 ms (1.6 ms) | — | — | 23.5 |
| `fastx_500k_gz` | threads=1 | — | 804.3 ms (2.1 ms) | — | — | 20.4 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | — | 817.0 ms (1.1 ms) | — | — | 20.6 |
| `cli_flagstat_2m` | threads=1 | — | 946.3 ms (1.9 ms) | — | — | 29.5 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | — | 333.0 ms (11.1 ms) | — | — | 34.9 |
| `import_time` | default (pysamx 4t vs pysam 1t) | — | 55.6 ms (1.2 ms) | — | — | 16.9 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.759 s | 1.661 s | **1.06×** |
| `bam_to_polars` | ok | 32.5 ms | 23.9 ms | **1.36×** |
| `coverage_numpy` | ok | 43.1 ms | 27.2 ms | **1.58×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 1.111 s | 24.7 ms | **44.97×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.234s (1.0×), 2t=0.130s (1.8×), 4t=0.079s (2.94×), 8t=0.075s (3.1×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 112 passed | 67 passed (gil=False) | match | scan=503ms (5.40×), cov=33.2ms (9.80×) |
| `macos` | arm64 / Py 3.12.9 | pass | 110 passed | 65 passed (gil=False) | match | scan=245ms (3.23×), cov=12.5ms (9.80×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 110 passed | 65 passed (gil=False) | match | scan=711ms, cov=46.3ms |
