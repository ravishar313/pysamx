# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `a19001c` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-27T18:23:07.324726+00:00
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
| `bam_scan_bare` | threads=1 | 2.738 s (60.7 ms) | 1.332 s (3.8 ms) | **2.06×** | 25.2 | 25.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.731 s (4.7 ms) | 551.1 ms (3.5 ms) | **4.96×** | 25.0 | 33.1 |
| `bam_scan_fields` | threads=1 | 4.463 s (8.6 ms) | 2.670 s (3.3 ms) | **1.67×** | 25.1 | 26.0 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.472 s (35.1 ms) | 1.819 s (2.0 ms) | **2.46×** | 25.2 | 33.0 |
| `bam_scan_full` | threads=1 | 2.209 s (3.4 ms) | 1.685 s (22.6 ms) | **1.31×** | 25.2 | 26.1 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.351 s (3.9 ms) | 1.484 s (7.8 ms) | **1.58×** | 25.1 | 33.3 |
| `tabix_fetch_100win` | threads=1 | 97.7 ms (38.7 ms) | 21.4 ms (0.1 ms) | **4.56×** | 24.8 | 23.1 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 66.9 ms (0.4 ms) | 20.9 ms (0.1 ms) | **3.20×** | 24.8 | 23.1 |
| `vcf_scan` | threads=1 | 103.8 ms (0.2 ms) | 57.9 ms (0.3 ms) | **1.79×** | 25.2 | 23.8 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 100.6 ms (1.2 ms) | 57.1 ms (0.1 ms) | **1.76×** | 25.3 | 23.8 |
| `bcf_scan` | threads=1 | 105.5 ms (0.0 ms) | 78.5 ms (0.3 ms) | **1.34×** | 25.4 | 23.1 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 107.8 ms (0.3 ms) | 77.2 ms (0.5 ms) | **1.40×** | 25.2 | 23.1 |
| `bam_scan_tags` | threads=1 | 3.599 s (17.9 ms) | 1.804 s (4.1 ms) | **2.00×** | 25.3 | 25.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.610 s (16.2 ms) | 970.7 ms (4.4 ms) | **3.72×** | 25.1 | 33.3 |
| `bam_fetch_100win` | threads=1 | 6.154 s (48.8 ms) | 2.797 s (8.3 ms) | **2.20×** | 26.3 | 26.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.162 s (9.7 ms) | 1.829 s (104.4 ms) | **3.37×** | 26.1 | 38.4 |
| `bam_write_500k` | threads=1 | 6.909 s (37.0 ms) | 4.513 s (13.2 ms) | **1.53×** | 26.0 | 26.3 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.911 s (24.9 ms) | 1.874 s (11.0 ms) | **3.69×** | 26.0 | 35.1 |
| `cram_scan_500k` | threads=1 | 905.0 ms (4.5 ms) | 829.6 ms (26.0 ms) | **1.09×** | 33.7 | 47.7 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 883.9 ms (19.0 ms) | 899.7 ms (8.0 ms) | **0.98×** | 34.8 | 46.5 |
| `pileup_10kb_nobaq` | threads=1 | 15.3 ms (0.3 ms) | 13.9 ms (0.4 ms) | **1.10×** | 27.8 | 26.8 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.0 ms (0.3 ms) | 14.9 ms (0.3 ms) | **1.01×** | 28.4 | 33.8 |
| `pileup_10kb_baq` | threads=1 | 159.9 ms (3.0 ms) | 141.3 ms (0.8 ms) | **1.13×** | 89.2 | 89.9 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 158.1 ms (2.8 ms) | 144.2 ms (0.3 ms) | **1.10×** | 88.9 | 95.9 |
| `count_coverage_100kb` | threads=1 | 322.6 ms (2.9 ms) | 39.9 ms (0.9 ms) | **8.08×** | 28.5 | 29.8 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 327.2 ms (2.5 ms) | 36.3 ms (0.2 ms) | **9.02×** | 28.9 | 39.5 |
| `faidx_10k_windows` | threads=1 | 81.5 ms (8.5 ms) | 79.7 ms (0.4 ms) | **1.02×** | 27.5 | 24.5 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 82.7 ms (2.2 ms) | 79.2 ms (0.0 ms) | **1.04×** | 27.4 | 24.6 |
| `fastx_500k_gz` | threads=1 | 970.7 ms (7.8 ms) | 649.6 ms (3.3 ms) | **1.49×** | 24.6 | 21.8 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 979.7 ms (9.2 ms) | 644.0 ms (3.3 ms) | **1.52×** | 24.6 | 21.9 |
| `cli_flagstat_2m` | threads=1 | 2.217 s (32.6 ms) | 936.4 ms (245.4 ms) | **2.37×** | 26.6 | 31.3 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.283 s (3.3 ms) | 271.1 ms (0.7 ms) | **8.42×** | 25.0 | 36.8 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 28.6 ms (1.6 ms) | 21.3 ms (0.0 ms) | **1.35×** | 17.0 | 18.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.489 s | 1.427 s | **1.04×** |
| `bam_to_polars` | ok | 24.1 ms | 18.2 ms | **1.32×** |
| `coverage_numpy` | ok | 40.3 ms | 23.6 ms | **1.71×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 923.2 ms | 18.7 ms | **49.43×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.189s (1.0×), 2t=0.105s (1.8×), 4t=0.100s (1.88×), 8t=0.085s (2.21×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 138 passed | 99 passed, 1 skipped (gil=False) | match | scan=551ms (4.96×), cov=36.3ms (9.02×) |
| `macos` | arm64 / Py 3.12.9 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=242ms (3.32×), cov=11.7ms (9.88×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=768ms, cov=43.9ms |
