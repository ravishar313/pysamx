# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `327cdd6` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T23:45:19.832648+00:00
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
| `bam_scan_bare` | threads=1 | 2.753 s (9.3 ms) | 1.324 s (1.3 ms) | **2.08×** | 25.0 | 25.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.753 s (7.1 ms) | 533.2 ms (0.8 ms) | **5.16×** | 25.2 | 32.4 |
| `bam_scan_fields` | threads=1 | 4.487 s (20.7 ms) | 2.628 s (3.4 ms) | **1.71×** | 25.2 | 26.0 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.489 s (40.7 ms) | 1.849 s (12.4 ms) | **2.43×** | 25.0 | 32.4 |
| `bam_scan_full` | threads=1 | 2.245 s (3.9 ms) | 1.775 s (2.6 ms) | **1.26×** | 25.2 | 25.9 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.233 s (6.7 ms) | 1.519 s (2.5 ms) | **1.47×** | 25.3 | 32.5 |
| `tabix_fetch_100win` | threads=1 | 67.8 ms (0.2 ms) | 131.9 ms (0.5 ms) | **0.51×** | 24.8 | 23.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 66.9 ms (0.4 ms) | 131.7 ms (0.2 ms) | **0.51×** | 25.0 | 23.2 |
| `vcf_scan` | threads=1 | 101.6 ms (0.7 ms) | 109.9 ms (0.4 ms) | **0.92×** | 25.5 | 22.9 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 99.2 ms (1.1 ms) | 109.4 ms (0.2 ms) | **0.91×** | 25.5 | 22.9 |
| `bcf_scan` | threads=1 | 108.6 ms (0.4 ms) | 130.1 ms (0.5 ms) | **0.83×** | 25.5 | 22.9 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 107.5 ms (0.1 ms) | 129.6 ms (0.3 ms) | **0.83×** | 25.3 | 22.9 |
| `bam_scan_tags` | threads=1 | 3.613 s (8.0 ms) | 1.754 s (2.7 ms) | **2.06×** | 25.2 | 25.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.593 s (12.9 ms) | 950.4 ms (7.8 ms) | **3.78×** | 25.2 | 33.0 |
| `bam_fetch_100win` | threads=1 | 6.200 s (11.1 ms) | 2.860 s (5.8 ms) | **2.17×** | 26.1 | 27.3 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.251 s (26.2 ms) | 1.549 s (12.2 ms) | **4.04×** | 26.5 | 39.0 |
| `bam_write_500k` | threads=1 | 6.921 s (11.8 ms) | 4.513 s (17.4 ms) | **1.53×** | 26.1 | 26.5 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.914 s (15.6 ms) | 1.824 s (96.8 ms) | **3.79×** | 26.2 | 36.8 |
| `cram_scan_500k` | threads=1 | 896.6 ms (5.6 ms) | 809.9 ms (7.7 ms) | **1.11×** | 35.4 | 50.0 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 879.4 ms (16.0 ms) | 808.1 ms (3.4 ms) | **1.09×** | 35.1 | 50.3 |
| `pileup_10kb_nobaq` | threads=1 | 15.2 ms (0.0 ms) | 14.0 ms (0.6 ms) | **1.08×** | 28.3 | 27.0 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.3 ms (0.4 ms) | 15.2 ms (0.1 ms) | **1.00×** | 28.2 | 33.8 |
| `pileup_10kb_baq` | threads=1 | 159.4 ms (0.6 ms) | 143.7 ms (0.2 ms) | **1.11×** | 90.8 | 89.8 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 158.9 ms (2.7 ms) | 145.1 ms (0.9 ms) | **1.09×** | 90.1 | 96.3 |
| `count_coverage_100kb` | threads=1 | 330.4 ms (3.8 ms) | 36.6 ms (0.2 ms) | **9.02×** | 28.5 | 29.8 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 350.8 ms (0.4 ms) | 33.9 ms (0.9 ms) | **10.35×** | 28.6 | 39.6 |
| `faidx_10k_windows` | threads=1 | 81.9 ms (0.0 ms) | 82.1 ms (0.6 ms) | **1.00×** | 27.5 | 24.3 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 82.6 ms (0.8 ms) | 81.1 ms (0.2 ms) | **1.02×** | 27.4 | 24.4 |
| `fastx_500k_gz` | threads=1 | 976.3 ms (2.1 ms) | 636.0 ms (1.5 ms) | **1.53×** | 24.7 | 21.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 979.9 ms (8.9 ms) | 638.1 ms (2.7 ms) | **1.54×** | 24.4 | 21.9 |
| `cli_flagstat_2m` | threads=1 | 2.189 s (4.5 ms) | 801.0 ms (7.5 ms) | **2.73×** | 26.5 | 31.4 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.287 s (17.5 ms) | 270.4 ms (0.9 ms) | **8.46×** | 25.1 | 36.6 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 29.3 ms (0.5 ms) | 21.1 ms (0.1 ms) | **1.39×** | 17.3 | 17.9 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.466 s | 1.428 s | **1.03×** |
| `bam_to_polars` | ok | 24.0 ms | 18.0 ms | **1.34×** |
| `coverage_numpy` | ok | 35.8 ms | 23.8 ms | **1.50×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 919.1 ms | 18.6 ms | **49.37×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.188s (1.0×), 2t=0.102s (1.85×), 4t=0.059s (3.2×), 8t=0.057s (3.29×) |
