# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `2237555` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T22:32:56.495661+00:00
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
| `bam_scan_bare` | threads=1 | 2.741 s (7.1 ms) | 1.350 s (5.0 ms) | **2.03×** | 25.3 | 25.8 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.733 s (10.1 ms) | 564.2 ms (4.2 ms) | **4.84×** | 25.2 | 32.5 |
| `bam_scan_fields` | threads=1 | 4.535 s (9.2 ms) | 2.704 s (40.2 ms) | **1.68×** | 25.2 | 25.9 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.502 s (70.7 ms) | 1.876 s (6.0 ms) | **2.40×** | 25.3 | 33.2 |
| `bam_scan_full` | threads=1 | 2.237 s (8.2 ms) | 1.762 s (0.2 ms) | **1.27×** | 25.2 | 26.0 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.240 s (10.5 ms) | 1.521 s (6.3 ms) | **1.47×** | 25.1 | 31.7 |
| `tabix_fetch_100win` | threads=1 | 67.6 ms (0.3 ms) | 131.8 ms (0.6 ms) | **0.51×** | 24.7 | 23.1 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 67.8 ms (0.6 ms) | 132.9 ms (0.2 ms) | **0.51×** | 25.1 | 23.1 |
| `vcf_scan` | threads=1 | 100.0 ms (1.4 ms) | 107.9 ms (0.7 ms) | **0.93×** | 25.3 | 22.9 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 101.0 ms (1.2 ms) | 108.3 ms (1.4 ms) | **0.93×** | 25.6 | 22.9 |
| `bcf_scan` | threads=1 | 109.8 ms (0.4 ms) | 127.6 ms (0.1 ms) | **0.86×** | 25.5 | 22.9 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 106.7 ms (0.4 ms) | 129.2 ms (0.6 ms) | **0.83×** | 25.4 | 22.8 |
| `bam_scan_tags` | threads=1 | 3.614 s (2.3 ms) | 1.785 s (5.1 ms) | **2.02×** | 25.4 | 25.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.576 s (8.9 ms) | 990.8 ms (1.4 ms) | **3.61×** | 25.3 | 32.4 |
| `bam_fetch_100win` | threads=1 | 6.220 s (15.1 ms) | 2.822 s (17.2 ms) | **2.20×** | 26.1 | 27.1 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.235 s (48.8 ms) | 1.741 s (102.6 ms) | **3.58×** | 26.3 | 39.1 |
| `bam_write_500k` | threads=1 | 6.952 s (9.6 ms) | 4.474 s (4.1 ms) | **1.55×** | 26.1 | 26.6 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.897 s (40.1 ms) | 1.885 s (51.5 ms) | **3.66×** | 25.8 | 37.4 |
| `cram_scan_500k` | threads=1 | 889.1 ms (2.4 ms) | 808.6 ms (0.9 ms) | **1.10×** | 35.5 | 48.6 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 888.3 ms (14.3 ms) | 822.1 ms (12.7 ms) | **1.08×** | 34.3 | 47.5 |
| `pileup_10kb_nobaq` | threads=1 | 15.2 ms (0.1 ms) | 14.3 ms (0.5 ms) | **1.07×** | 28.2 | 26.8 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.0 ms (0.0 ms) | 15.1 ms (0.4 ms) | **0.99×** | 28.0 | 33.9 |
| `pileup_10kb_baq` | threads=1 | 159.1 ms (0.7 ms) | 142.9 ms (0.6 ms) | **1.11×** | 89.1 | 90.1 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 160.6 ms (0.9 ms) | 144.7 ms (0.2 ms) | **1.11×** | 89.6 | 96.1 |
| `count_coverage_100kb` | threads=1 | 321.9 ms (1.5 ms) | 37.2 ms (0.2 ms) | **8.66×** | 27.9 | 29.9 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 322.0 ms (1.3 ms) | 34.0 ms (0.2 ms) | **9.48×** | 28.5 | 39.5 |
| `faidx_10k_windows` | threads=1 | 90.9 ms (2.7 ms) | 85.4 ms (4.2 ms) | **1.06×** | 27.4 | 24.5 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 84.6 ms (0.8 ms) | 80.9 ms (0.2 ms) | **1.05×** | 27.6 | 24.6 |
| `fastx_500k_gz` | threads=1 | 976.6 ms (6.2 ms) | 655.9 ms (1.8 ms) | **1.49×** | 24.6 | 21.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 975.5 ms (2.4 ms) | 661.5 ms (3.2 ms) | **1.48×** | 24.5 | 22.0 |
| `cli_flagstat_2m` | threads=1 | 2.224 s (41.3 ms) | 802.1 ms (1.6 ms) | **2.77×** | 26.7 | 31.3 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.284 s (2.7 ms) | 270.6 ms (0.8 ms) | **8.44×** | 25.1 | 36.5 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 28.7 ms (0.2 ms) | 21.3 ms (0.1 ms) | **1.35×** | 17.2 | 18.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.493 s | 1.438 s | **1.04×** |
| `bam_to_polars` | ok | 24.3 ms | 18.3 ms | **1.33×** |
| `coverage_numpy` | ok | 36.2 ms | 23.6 ms | **1.53×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 924.0 ms | 18.9 ms | **48.76×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.191s (1.0×), 2t=0.101s (1.88×), 4t=0.059s (3.24×), 8t=0.057s (3.34×) |
