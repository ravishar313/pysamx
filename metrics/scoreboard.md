# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `c3c44b7` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T16:24:27.575408+00:00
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
| `bam_scan_bare` | threads=1 | 2.746 s (8.1 ms) | 1.354 s (1.6 ms) | **2.03×** | 25.1 | 25.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.731 s (7.0 ms) | 546.9 ms (4.3 ms) | **4.99×** | 25.4 | 32.4 |
| `bam_scan_fields` | threads=1 | 4.471 s (16.7 ms) | 2.710 s (48.3 ms) | **1.65×** | 25.2 | 26.0 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.498 s (10.6 ms) | 1.854 s (2.9 ms) | **2.43×** | 24.9 | 33.3 |
| `bam_scan_full` | threads=1 | 2.195 s (9.6 ms) | 1.772 s (4.9 ms) | **1.24×** | 25.2 | 26.1 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.230 s (3.1 ms) | 1.515 s (4.8 ms) | **1.47×** | 25.4 | 32.5 |
| `tabix_fetch_100win` | threads=1 | 67.1 ms (0.2 ms) | 131.1 ms (0.1 ms) | **0.51×** | 25.1 | 23.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 67.5 ms (0.5 ms) | 131.3 ms (0.1 ms) | **0.51×** | 25.0 | 23.2 |
| `vcf_scan` | threads=1 | 99.0 ms (1.3 ms) | 113.1 ms (1.7 ms) | **0.88×** | 25.2 | 23.3 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 99.3 ms (0.9 ms) | 109.0 ms (0.6 ms) | **0.91×** | 25.2 | 23.4 |
| `bcf_scan` | threads=1 | 109.6 ms (0.4 ms) | 134.2 ms (0.6 ms) | **0.82×** | 25.4 | 22.9 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 107.7 ms (1.2 ms) | 136.2 ms (0.4 ms) | **0.79×** | 25.6 | 22.9 |
| `bam_scan_tags` | threads=1 | 3.595 s (13.1 ms) | 1.785 s (5.5 ms) | **2.01×** | 25.0 | 26.0 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.588 s (7.3 ms) | 967.1 ms (10.6 ms) | **3.71×** | 25.3 | 32.7 |
| `bam_fetch_100win` | threads=1 | 6.192 s (23.0 ms) | 2.825 s (7.2 ms) | **2.19×** | 26.2 | 26.9 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.251 s (10.4 ms) | 1.543 s (18.5 ms) | **4.05×** | 26.4 | 38.9 |
| `bam_write_500k` | threads=1 | 6.938 s (0.8 ms) | 4.512 s (3.0 ms) | **1.54×** | 26.0 | 26.7 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.907 s (47.3 ms) | 1.820 s (41.0 ms) | **3.79×** | 25.8 | 36.8 |
| `cram_scan_500k` | threads=1 | 890.3 ms (7.2 ms) | 812.5 ms (0.7 ms) | **1.10×** | 34.7 | 48.6 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 878.6 ms (15.2 ms) | 826.4 ms (4.6 ms) | **1.06×** | 36.0 | 46.9 |
| `pileup_10kb_nobaq` | threads=1 | 15.2 ms (0.1 ms) | 13.9 ms (0.7 ms) | **1.09×** | 28.1 | 26.8 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.1 ms (0.2 ms) | 15.9 ms (0.1 ms) | **0.95×** | 28.3 | 33.9 |
| `pileup_10kb_baq` | threads=1 | 159.2 ms (0.7 ms) | 143.4 ms (0.5 ms) | **1.11×** | 90.2 | 89.8 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 158.5 ms (0.2 ms) | 146.4 ms (1.1 ms) | **1.08×** | 89.0 | 96.0 |
| `count_coverage_100kb` | threads=1 | 322.7 ms (0.9 ms) | 36.6 ms (0.2 ms) | **8.81×** | 29.2 | 29.8 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 317.8 ms (0.3 ms) | 33.8 ms (1.1 ms) | **9.41×** | 29.2 | 39.2 |
| `faidx_10k_windows` | threads=1 | 82.8 ms (0.8 ms) | 82.1 ms (0.3 ms) | **1.01×** | 27.5 | 24.5 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 82.0 ms (1.1 ms) | 81.0 ms (0.1 ms) | **1.01×** | 27.4 | 24.6 |
| `fastx_500k_gz` | threads=1 | 982.0 ms (4.7 ms) | 656.5 ms (1.6 ms) | **1.50×** | 24.7 | 21.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 977.5 ms (3.9 ms) | 659.1 ms (0.5 ms) | **1.48×** | 24.5 | 21.9 |
| `cli_flagstat_2m` | threads=1 | 2.192 s (6.0 ms) | 802.2 ms (1.0 ms) | **2.73×** | 26.7 | 31.2 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.284 s (5.5 ms) | 270.8 ms (0.4 ms) | **8.43×** | 25.1 | 36.5 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 29.8 ms (0.2 ms) | 21.2 ms (0.1 ms) | **1.41×** | 17.2 | 17.9 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.491 s | 1.455 s | **1.02×** |
| `bam_to_polars` | ok | 24.1 ms | 18.2 ms | **1.32×** |
| `coverage_numpy` | ok | 35.8 ms | 23.6 ms | **1.51×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 878.8 ms | 18.5 ms | **47.60×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.190s (1.0×), 2t=0.102s (1.87×), 4t=0.058s (3.26×), 8t=0.057s (3.32×) |
