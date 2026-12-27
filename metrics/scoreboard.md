# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `264d0f0` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-27T14:23:32.497691+00:00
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
| `bam_scan_bare` | threads=1 | 2.735 s (11.4 ms) | 1.361 s (4.7 ms) | **2.01×** | 25.3 | 25.8 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.739 s (15.9 ms) | 568.5 ms (4.8 ms) | **4.82×** | 25.0 | 33.1 |
| `bam_scan_fields` | threads=1 | 4.554 s (13.6 ms) | 2.701 s (21.2 ms) | **1.69×** | 25.0 | 25.9 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.507 s (18.6 ms) | 1.976 s (4.3 ms) | **2.28×** | 25.1 | 33.1 |
| `bam_scan_full` | threads=1 | 2.228 s (10.1 ms) | 1.722 s (10.1 ms) | **1.29×** | 25.2 | 26.0 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.250 s (6.0 ms) | 1.527 s (5.9 ms) | **1.47×** | 25.4 | 33.1 |
| `tabix_fetch_100win` | threads=1 | 67.6 ms (0.4 ms) | 131.3 ms (0.7 ms) | **0.52×** | 24.6 | 23.4 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 66.5 ms (0.5 ms) | 130.7 ms (0.4 ms) | **0.51×** | 24.9 | 23.4 |
| `vcf_scan` | threads=1 | 101.6 ms (2.4 ms) | 58.5 ms (0.2 ms) | **1.74×** | 25.6 | 23.7 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 99.0 ms (0.6 ms) | 59.0 ms (0.2 ms) | **1.68×** | 25.6 | 23.7 |
| `bcf_scan` | threads=1 | 106.9 ms (0.2 ms) | 80.7 ms (0.1 ms) | **1.32×** | 25.4 | 23.1 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 110.3 ms (0.3 ms) | 76.6 ms (0.3 ms) | **1.44×** | 25.4 | 23.1 |
| `bam_scan_tags` | threads=1 | 3.615 s (15.1 ms) | 1.796 s (1.9 ms) | **2.01×** | 25.3 | 25.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.602 s (26.0 ms) | 997.9 ms (6.4 ms) | **3.61×** | 25.3 | 33.1 |
| `bam_fetch_100win` | threads=1 | 6.175 s (30.5 ms) | 2.834 s (7.4 ms) | **2.18×** | 26.2 | 26.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.193 s (24.5 ms) | 1.579 s (9.4 ms) | **3.92×** | 26.2 | 38.5 |
| `bam_write_500k` | threads=1 | 6.896 s (46.8 ms) | 4.536 s (31.6 ms) | **1.52×** | 25.8 | 26.4 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.920 s (41.3 ms) | 1.823 s (21.7 ms) | **3.80×** | 25.8 | 35.3 |
| `cram_scan_500k` | threads=1 | 909.5 ms (15.8 ms) | 835.5 ms (7.6 ms) | **1.09×** | 34.9 | 49.5 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 878.8 ms (14.5 ms) | 814.6 ms (2.4 ms) | **1.08×** | 34.9 | 49.2 |
| `pileup_10kb_nobaq` | threads=1 | 15.6 ms (0.8 ms) | 14.4 ms (0.5 ms) | **1.08×** | 28.1 | 26.8 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.1 ms (0.6 ms) | 15.3 ms (0.5 ms) | **0.99×** | 28.0 | 33.8 |
| `pileup_10kb_baq` | threads=1 | 159.1 ms (0.7 ms) | 144.1 ms (0.5 ms) | **1.10×** | 89.4 | 89.9 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 160.1 ms (2.7 ms) | 146.3 ms (0.4 ms) | **1.09×** | 90.1 | 95.4 |
| `count_coverage_100kb` | threads=1 | 319.5 ms (0.5 ms) | 36.7 ms (0.7 ms) | **8.70×** | 29.2 | 29.9 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 329.2 ms (2.8 ms) | 33.7 ms (0.4 ms) | **9.76×** | 28.9 | 39.1 |
| `faidx_10k_windows` | threads=1 | 85.2 ms (8.7 ms) | 84.3 ms (0.5 ms) | **1.01×** | 27.4 | 24.8 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 85.0 ms (4.1 ms) | 83.7 ms (0.4 ms) | **1.01×** | 27.3 | 24.8 |
| `fastx_500k_gz` | threads=1 | 970.1 ms (12.3 ms) | 713.7 ms (4.2 ms) | **1.36×** | 24.7 | 21.8 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 995.6 ms (8.4 ms) | 720.4 ms (3.6 ms) | **1.38×** | 24.5 | 21.8 |
| `cli_flagstat_2m` | threads=1 | 2.187 s (13.8 ms) | 797.1 ms (2.6 ms) | **2.74×** | 26.7 | 31.3 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.283 s (1.4 ms) | 271.1 ms (0.5 ms) | **8.42×** | 25.1 | 36.7 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 29.9 ms (0.4 ms) | 21.7 ms (0.4 ms) | **1.38×** | 17.3 | 18.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.484 s | 1.412 s | **1.05×** |
| `bam_to_polars` | ok | 24.4 ms | 18.4 ms | **1.32×** |
| `coverage_numpy` | ok | 36.5 ms | 23.9 ms | **1.52×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 919.7 ms | 18.6 ms | **49.53×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.189s (1.0×), 2t=0.102s (1.84×), 4t=0.059s (3.18×), 8t=0.057s (3.32×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 137 passed | 98 passed, 1 skipped (gil=False) | match | scan=568ms (4.82×), cov=33.7ms (9.76×) |
| `macos` | arm64 / Py 3.12.9 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=242ms (3.32×), cov=11.7ms (9.88×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=768ms, cov=43.9ms |
