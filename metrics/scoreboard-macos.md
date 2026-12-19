# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `2237555` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T22:23:26.537203+00:00
- **Dataset tier:** `custom` (`/private/tmp/pysamx-mac-data`)
- **Mode:** full (warmup=1, runs=5)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `native:/tmp/pysamx-mac-pysam/bin/python`

- **RSS:** per-process peak (Linux `/proc/self/status` VmHWM; macOS rusage; Windows working set).
  CLI rows sum worker and external-child peaks; these need not occur simultaneously.
  Linux child VmHWM is sampled every 1 ms while the external command runs.
## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | 806.8 ms (4.5 ms) | 659.3 ms (16.5 ms) | **1.22×** | 29.3 | 29.1 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 798.6 ms (5.6 ms) | 245.4 ms (7.3 ms) | **3.25×** | 29.2 | 39.9 |
| `bam_scan_fields` | threads=1 | 1.392 s (30.4 ms) | 1.227 s (6.9 ms) | **1.13×** | 29.0 | 29.2 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 1.377 s (5.3 ms) | 842.8 ms (3.6 ms) | **1.63×** | 29.3 | 35.9 |
| `bam_scan_full` | threads=1 | 709.5 ms (18.7 ms) | 696.0 ms (18.9 ms) | **1.02×** | 29.2 | 29.3 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 694.0 ms (10.7 ms) | 572.3 ms (2.8 ms) | **1.21×** | 29.4 | 36.1 |
| `tabix_fetch_100win` | threads=1 | 25.8 ms (0.3 ms) | 72.9 ms (0.0 ms) | **0.35×** | 28.6 | 26.6 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 24.7 ms (0.1 ms) | 72.7 ms (0.2 ms) | **0.34×** | 28.6 | 26.5 |
| `vcf_scan` | threads=1 | 32.3 ms (0.3 ms) | 44.3 ms (0.4 ms) | **0.73×** | 29.2 | 27.5 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 31.7 ms (0.7 ms) | 45.6 ms (0.3 ms) | **0.69×** | 29.3 | 27.6 |
| `bcf_scan` | threads=1 | 31.0 ms (0.6 ms) | 49.0 ms (0.4 ms) | **0.63×** | 29.1 | 27.5 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 30.6 ms (0.8 ms) | 49.5 ms (0.3 ms) | **0.62×** | 29.1 | 27.4 |
| `bam_scan_tags` | threads=1 | 1.069 s (2.8 ms) | 830.9 ms (3.9 ms) | **1.29×** | 29.4 | 29.0 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 1.075 s (2.0 ms) | 426.2 ms (4.6 ms) | **2.52×** | 29.2 | 37.1 |
| `bam_fetch_100win` | threads=1 | 641.8 ms (2.0 ms) | 512.6 ms (0.7 ms) | **1.25×** | 30.2 | 29.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 632.9 ms (2.5 ms) | 476.6 ms (16.8 ms) | **1.33×** | 30.2 | 59.8 |
| `bam_write_500k` | threads=1 | 3.688 s (63.6 ms) | 2.966 s (50.6 ms) | **1.24×** | 30.9 | 30.3 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 3.803 s (12.6 ms) | 1.781 s (3.0 ms) | **2.14×** | 30.9 | 39.4 |
| `cram_scan_500k` | threads=1 | 369.9 ms (0.4 ms) | 348.2 ms (1.2 ms) | **1.06×** | 47.1 | 75.3 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 368.3 ms (2.1 ms) | 347.7 ms (1.7 ms) | **1.06×** | 47.7 | 66.4 |
| `pileup_10kb_nobaq` | threads=1 | 4.8 ms (0.1 ms) | 5.8 ms (0.0 ms) | **0.83×** | 31.2 | 30.4 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 4.8 ms (0.0 ms) | 6.3 ms (0.2 ms) | **0.76×** | 31.0 | 40.9 |
| `pileup_10kb_baq` | threads=1 | 56.3 ms (0.2 ms) | 42.1 ms (0.3 ms) | **1.34×** | 92.9 | 93.1 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 56.3 ms (0.4 ms) | 42.8 ms (0.7 ms) | **1.31×** | 93.2 | 100.1 |
| `count_coverage_100kb` | threads=1 | 119.0 ms (0.8 ms) | 15.5 ms (0.2 ms) | **7.67×** | 33.2 | 34.5 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 119.9 ms (0.7 ms) | 12.1 ms (0.1 ms) | **9.89×** | 33.1 | 45.3 |
| `faidx_10k_windows` | threads=1 | 33.6 ms (0.6 ms) | 39.5 ms (0.2 ms) | **0.85×** | 29.8 | 27.6 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 34.2 ms (0.5 ms) | 39.1 ms (0.4 ms) | **0.87×** | 29.7 | 27.9 |
| `fastx_500k_gz` | threads=1 | 370.4 ms (3.2 ms) | 390.7 ms (5.5 ms) | **0.95×** | 28.4 | 26.1 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 366.1 ms (4.2 ms) | 392.7 ms (1.7 ms) | **0.93×** | 28.3 | 25.9 |
| `cli_flagstat_2m` | threads=1 | 641.9 ms (2.0 ms) | 419.5 ms (0.2 ms) | **1.53×** | 29.7 | 33.1 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 633.7 ms (1.1 ms) | 147.2 ms (0.3 ms) | **4.30×** | 29.0 | 38.8 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 13.2 ms (0.4 ms) | 8.4 ms (0.1 ms) | **1.58×** | 23.2 | 21.2 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 733.8 ms | 706.3 ms | **1.04×** |
| `bam_to_polars` | ok | 11.2 ms | 8.8 ms | **1.27×** |
| `coverage_numpy` | ok | 15.2 ms | 10.0 ms | **1.52×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 314.4 ms | 7.6 ms | **41.17×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.092s (1.0×), 2t=0.053s (1.74×), 4t=0.031s (2.94×), 8t=0.030s (3.1×) |
