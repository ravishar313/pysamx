# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `c3c44b7` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T16:16:02.430853+00:00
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
| `bam_scan_bare` | threads=1 | 823.8 ms (12.4 ms) | 644.3 ms (11.8 ms) | **1.28×** | 29.2 | 29.1 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 829.1 ms (22.6 ms) | 248.0 ms (6.2 ms) | **3.34×** | 29.2 | 36.3 |
| `bam_scan_fields` | threads=1 | 1.351 s (16.1 ms) | 1.240 s (25.9 ms) | **1.09×** | 29.1 | 29.2 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 1.447 s (30.0 ms) | 884.8 ms (10.2 ms) | **1.64×** | 29.3 | 36.0 |
| `bam_scan_full` | threads=1 | 735.0 ms (4.6 ms) | 676.0 ms (5.9 ms) | **1.09×** | 29.2 | 29.4 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 732.6 ms (5.9 ms) | 570.6 ms (2.9 ms) | **1.28×** | 29.4 | 36.2 |
| `tabix_fetch_100win` | threads=1 | 26.2 ms (0.1 ms) | 76.7 ms (0.0 ms) | **0.34×** | 28.6 | 26.6 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 26.0 ms (0.0 ms) | 76.2 ms (0.4 ms) | **0.34×** | 28.6 | 26.6 |
| `vcf_scan` | threads=1 | 32.7 ms (0.3 ms) | 45.0 ms (0.5 ms) | **0.73×** | 29.3 | 27.4 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 33.2 ms (0.6 ms) | 44.0 ms (0.6 ms) | **0.75×** | 29.3 | 27.4 |
| `bcf_scan` | threads=1 | 31.4 ms (0.3 ms) | 51.8 ms (0.8 ms) | **0.61×** | 29.1 | 27.3 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 31.3 ms (0.1 ms) | 51.1 ms (0.1 ms) | **0.61×** | 29.0 | 27.3 |
| `bam_scan_tags` | threads=1 | 1.107 s (13.7 ms) | 835.3 ms (23.1 ms) | **1.32×** | 29.5 | 29.1 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 1.110 s (7.6 ms) | 416.0 ms (7.2 ms) | **2.67×** | 29.3 | 36.3 |
| `bam_fetch_100win` | threads=1 | 663.9 ms (7.8 ms) | 526.7 ms (1.5 ms) | **1.26×** | 29.8 | 29.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 653.8 ms (1.2 ms) | 469.2 ms (5.6 ms) | **1.39×** | 30.1 | 45.9 |
| `bam_write_500k` | threads=1 | 3.726 s (19.9 ms) | 2.923 s (30.4 ms) | **1.27×** | 31.0 | 30.3 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 3.732 s (110.2 ms) | 1.744 s (6.2 ms) | **2.14×** | 30.9 | 40.8 |
| `cram_scan_500k` | threads=1 | 363.2 ms (0.6 ms) | 340.4 ms (1.8 ms) | **1.07×** | 47.2 | 66.5 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 362.9 ms (4.1 ms) | 339.7 ms (4.0 ms) | **1.07×** | 57.5 | 66.5 |
| `pileup_10kb_nobaq` | threads=1 | 4.8 ms (0.1 ms) | 5.7 ms (0.1 ms) | **0.84×** | 31.2 | 30.2 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 4.7 ms (0.1 ms) | 6.4 ms (0.1 ms) | **0.73×** | 31.1 | 37.1 |
| `pileup_10kb_baq` | threads=1 | 55.6 ms (0.3 ms) | 41.8 ms (0.3 ms) | **1.33×** | 92.8 | 92.8 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 55.9 ms (0.1 ms) | 42.7 ms (0.2 ms) | **1.31×** | 93.1 | 99.7 |
| `count_coverage_100kb` | threads=1 | 114.8 ms (0.5 ms) | 15.2 ms (0.1 ms) | **7.58×** | 33.3 | 34.2 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 117.2 ms (0.2 ms) | 12.0 ms (0.2 ms) | **9.73×** | 33.2 | 45.5 |
| `faidx_10k_windows` | threads=1 | 33.2 ms (0.7 ms) | 39.4 ms (0.4 ms) | **0.84×** | 29.6 | 27.7 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 34.2 ms (0.4 ms) | 39.4 ms (0.8 ms) | **0.87×** | 29.8 | 27.5 |
| `fastx_500k_gz` | threads=1 | 360.7 ms (0.9 ms) | 389.4 ms (0.7 ms) | **0.93×** | 28.3 | 25.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 358.6 ms (0.1 ms) | 393.6 ms (5.5 ms) | **0.91×** | 28.2 | 26.2 |
| `cli_flagstat_2m` | threads=1 | 657.5 ms (5.9 ms) | 412.0 ms (1.2 ms) | **1.60×** | 29.4 | 33.3 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 615.6 ms (1.2 ms) | 145.0 ms (0.8 ms) | **4.24×** | 28.9 | 38.8 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 12.6 ms (0.3 ms) | 8.4 ms (1.9 ms) | **1.50×** | 23.1 | 21.1 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 706.7 ms | 671.1 ms | **1.05×** |
| `bam_to_polars` | ok | 10.9 ms | 8.4 ms | **1.29×** |
| `coverage_numpy` | ok | 15.3 ms | 9.7 ms | **1.57×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 294.4 ms | 7.3 ms | **40.54×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.091s (1.0×), 2t=0.053s (1.72×), 4t=0.030s (2.98×), 8t=0.029s (3.08×) |
