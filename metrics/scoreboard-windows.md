# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `2fe7d1e` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `None`
- **Generated (UTC):** 2026-12-19T14:57:49.841861+00:00
- **Dataset tier:** `large` (`C:\large`)
- **Mode:** full (warmup=1, runs=3)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `skipped`

- **RSS:** per-process peak (Linux `/proc/self/status` VmHWM; macOS rusage; Windows working set).
  CLI rows sum worker and external-child peaks; these need not occur simultaneously.
  Linux child VmHWM is sampled every 1 ms while the external command runs.
## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | — | 1.684 s (16.4 ms) | — | — | 23.6 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | — | 886.4 ms (21.8 ms) | — | — | 30.2 |
| `bam_scan_fields` | threads=1 | — | 3.589 s (32.6 ms) | — | — | 23.8 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | — | 2.553 s (116.2 ms) | — | — | 30.1 |
| `bam_scan_full` | threads=1 | — | 2.431 s (111.7 ms) | — | — | 23.8 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | — | 2.124 s (32.0 ms) | — | — | 30.5 |
| `tabix_fetch_100win` | threads=1 | — | 216.4 ms (3.6 ms) | — | — | 21.3 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 147.9 ms (1.9 ms) | — | — | 21.3 |
| `vcf_scan` | threads=1 | — | 150.8 ms (1.7 ms) | — | — | 21.8 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | — | 154.0 ms (5.0 ms) | — | — | 21.8 |
| `bcf_scan` | threads=1 | — | 190.5 ms (2.0 ms) | — | — | 21.4 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | — | 187.1 ms (0.3 ms) | — | — | 21.6 |
| `bam_scan_tags` | threads=1 | — | 2.175 s (4.0 ms) | — | — | 23.7 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | — | 1.284 s (30.0 ms) | — | — | 30.4 |
| `bam_fetch_100win` | threads=1 | — | 3.461 s (24.0 ms) | — | — | 24.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 2.130 s (45.5 ms) | — | — | 36.7 |
| `bam_write_500k` | threads=1 | — | 4.947 s (3.1 ms) | — | — | 24.1 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | — | 2.071 s (51.8 ms) | — | — | 31.9 |
| `cram_scan_500k` | threads=1 | — | 1.005 s (51.2 ms) | — | — | 43.9 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | — | 1.012 s (50.9 ms) | — | — | 44.4 |
| `pileup_10kb_nobaq` | threads=1 | — | 17.5 ms (0.2 ms) | — | — | 24.7 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | — | 22.7 ms (3.4 ms) | — | — | 30.9 |
| `pileup_10kb_baq` | threads=1 | — | 117.5 ms (0.4 ms) | — | — | 87.2 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | — | 121.8 ms (4.4 ms) | — | — | 94.0 |
| `count_coverage_100kb` | threads=1 | — | 42.1 ms (0.2 ms) | — | — | 27.6 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | — | 43.6 ms (0.8 ms) | — | — | 38.8 |
| `faidx_10k_windows` | threads=1 | — | 126.5 ms (9.2 ms) | — | — | 24.2 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | — | 126.7 ms (1.5 ms) | — | — | 24.0 |
| `fastx_500k_gz` | threads=1 | — | 814.4 ms (1.2 ms) | — | — | 21.1 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | — | 806.7 ms (3.3 ms) | — | — | 20.9 |
| `cli_flagstat_2m` | threads=1 | — | 859.6 ms (20.0 ms) | — | — | 42.7 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | — | 363.3 ms (62.8 ms) | — | — | 38.5 |
| `import_time` | default (pysamx 4t vs pysam 1t) | — | 58.8 ms (3.0 ms) | — | — | 17.1 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.834 s | 1.719 s | **1.07×** |
| `bam_to_polars` | ok | 31.4 ms | 23.5 ms | **1.34×** |
| `coverage_numpy` | ok | 41.7 ms | 26.7 ms | **1.56×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 1.117 s | 24.1 ms | **46.36×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.239s (1.0×), 2t=0.132s (1.8×), 4t=0.080s (3.0×), 8t=0.071s (3.35×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 116 passed | 67 passed (gil=False) | match | scan=562ms (4.90×), cov=35.2ms (9.10×) |
| `macos` | arm64 / Py 3.12.9 | pass | 114 passed | 65 passed (gil=False) | match | scan=244ms (3.18×), cov=11.7ms (9.96×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 114 passed | 65 passed (gil=False) | match | scan=886ms, cov=43.6ms |
