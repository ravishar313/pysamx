# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `a19001c` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `True`
- **Generated (UTC):** 2026-12-27T18:31:03.370667+00:00
- **Dataset tier:** `large` (`/data/shared/samx-data/large`)
- **Mode:** full (warmup=1, runs=5)
- **CPU pinning:** `40-47` (taskset=True)
- **Oracle image:** `native:/data/shared/pysamx-env/venv/pysam-libdeflate/bin/python`

- **RSS:** per-process peak (Linux `/proc/self/status` VmHWM; macOS rusage; Windows working set).
  CLI rows sum worker and external-child peaks; these need not occur simultaneously.
  Linux child VmHWM is sampled every 1 ms while the external command runs.
## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | 1.709 s (1.9 ms) | 1.331 s (0.6 ms) | **1.28×** | 30.0 | 25.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 1.718 s (5.7 ms) | 540.5 ms (2.2 ms) | **3.18×** | 29.7 | 33.2 |
| `bam_scan_fields` | threads=1 | 3.090 s (35.5 ms) | 2.634 s (2.9 ms) | **1.17×** | 29.7 | 26.0 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 3.070 s (29.7 ms) | 1.815 s (13.9 ms) | **1.69×** | 29.9 | 33.3 |
| `bam_scan_full` | threads=1 | 1.672 s (2.3 ms) | 1.689 s (7.0 ms) | **0.99×** | 30.1 | 26.1 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 1.670 s (11.5 ms) | 1.606 s (106.3 ms) | **1.04×** | 29.9 | 33.4 |
| `tabix_fetch_100win` | threads=1 | 54.6 ms (0.7 ms) | 20.9 ms (0.1 ms) | **2.61×** | 29.5 | 23.1 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 54.9 ms (0.3 ms) | 21.1 ms (0.0 ms) | **2.60×** | 29.4 | 23.1 |
| `vcf_scan` | threads=1 | 84.8 ms (1.5 ms) | 60.1 ms (0.5 ms) | **1.41×** | 30.0 | 23.8 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 83.3 ms (1.4 ms) | 65.4 ms (0.8 ms) | **1.27×** | 29.9 | 23.7 |
| `bcf_scan` | threads=1 | 84.0 ms (7.4 ms) | 77.3 ms (0.2 ms) | **1.09×** | 29.8 | 23.1 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 84.3 ms (0.3 ms) | 77.9 ms (0.2 ms) | **1.08×** | 29.6 | 23.1 |
| `bam_scan_tags` | threads=1 | 2.449 s (11.3 ms) | 1.767 s (22.4 ms) | **1.39×** | 29.9 | 26.0 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 2.443 s (12.0 ms) | 967.8 ms (12.6 ms) | **2.52×** | 30.0 | 33.3 |
| `bam_fetch_100win` | threads=1 | 3.770 s (30.3 ms) | 2.806 s (26.6 ms) | **1.34×** | 31.1 | 26.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 3.756 s (10.9 ms) | 1.811 s (164.6 ms) | **2.07×** | 30.9 | 39.2 |
| `bam_write_500k` | threads=1 | 4.082 s (1.8 ms) | 4.473 s (40.5 ms) | **0.91×** | 30.9 | 26.7 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 4.097 s (6.6 ms) | 1.894 s (24.0 ms) | **2.16×** | 31.1 | 35.7 |
| `cram_scan_500k` | threads=1 | 859.5 ms (4.2 ms) | 810.2 ms (2.7 ms) | **1.06×** | 41.1 | 49.9 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 863.0 ms (6.5 ms) | 812.3 ms (3.0 ms) | **1.06×** | 40.8 | 49.7 |
| `pileup_10kb_nobaq` | threads=1 | 12.4 ms (0.2 ms) | 14.0 ms (0.3 ms) | **0.88×** | 32.8 | 26.6 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 12.3 ms (0.1 ms) | 15.2 ms (0.2 ms) | **0.81×** | 32.8 | 33.9 |
| `pileup_10kb_baq` | threads=1 | 157.0 ms (0.5 ms) | 140.0 ms (0.1 ms) | **1.12×** | 95.6 | 89.8 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 157.5 ms (1.5 ms) | 143.9 ms (1.9 ms) | **1.09×** | 95.6 | 96.1 |
| `count_coverage_100kb` | threads=1 | 283.2 ms (3.2 ms) | 40.6 ms (0.2 ms) | **6.98×** | 34.1 | 29.9 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 284.1 ms (0.8 ms) | 35.9 ms (0.4 ms) | **7.90×** | 34.1 | 39.1 |
| `faidx_10k_windows` | threads=1 | 73.0 ms (0.3 ms) | 78.4 ms (0.5 ms) | **0.93×** | 31.8 | 24.6 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 74.2 ms (0.3 ms) | 79.5 ms (1.5 ms) | **0.93×** | 31.8 | 24.6 |
| `fastx_500k_gz` | threads=1 | 695.8 ms (9.8 ms) | 650.4 ms (1.0 ms) | **1.07×** | 28.9 | 21.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 699.9 ms (8.8 ms) | 643.7 ms (6.7 ms) | **1.09×** | 29.0 | 21.9 |
| `cli_flagstat_2m` | threads=1 | 1.245 s (194.1 ms) | 1.291 s (544.7 ms) | **0.96×** | 31.0 | 31.4 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 1.334 s (0.2 ms) | 292.7 ms (38.9 ms) | **4.56×** | 29.9 | 37.7 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 27.7 ms (0.3 ms) | 21.2 ms (0.0 ms) | **1.31×** | 25.0 | 18.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.544 s | 1.431 s | **1.08×** |
| `bam_to_polars` | ok | 24.0 ms | 17.8 ms | **1.34×** |
| `coverage_numpy` | ok | 39.2 ms | 23.8 ms | **1.65×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 920.7 ms | 19.0 ms | **48.59×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.188s (1.0×), 2t=0.102s (1.86×), 4t=0.060s (3.15×), 8t=0.063s (3.01×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 138 passed | 99 passed, 1 skipped (gil=False) | match | scan=551ms (4.96×), cov=36.3ms (9.02×) |
| `macos` | arm64 / Py 3.12.9 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=242ms (3.32×), cov=11.7ms (9.88×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 128 passed | 89 passed, 3 skipped (gil=False) | match | scan=768ms, cov=43.9ms |
