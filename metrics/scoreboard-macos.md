# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `fc3d956` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-20T00:28:19.177573+00:00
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
| `bam_scan_bare` | threads=1 | 1.239 s (34.8 ms) | 979.3 ms (17.8 ms) | **1.26×** | 29.0 | 29.1 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 1.246 s (11.3 ms) | 376.0 ms (11.4 ms) | **3.31×** | 29.3 | 36.0 |
| `bam_scan_fields` | threads=1 | 2.119 s (10.5 ms) | 1.831 s (11.8 ms) | **1.16×** | 29.3 | 29.1 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 2.100 s (19.2 ms) | 1.306 s (121.0 ms) | **1.61×** | 29.2 | 36.0 |
| `bam_scan_full` | threads=1 | 1.069 s (10.0 ms) | 1.004 s (6.4 ms) | **1.06×** | 29.4 | 29.3 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 1.018 s (3.7 ms) | 827.7 ms (17.4 ms) | **1.23×** | 29.4 | 36.2 |
| `tabix_fetch_100win` | threads=1 | 37.7 ms (0.2 ms) | 112.8 ms (0.9 ms) | **0.33×** | 28.3 | 26.6 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 39.0 ms (0.2 ms) | 113.0 ms (0.4 ms) | **0.34×** | 28.4 | 26.8 |
| `vcf_scan` | threads=1 | 48.0 ms (0.7 ms) | 66.4 ms (0.9 ms) | **0.72×** | 29.3 | 27.6 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 48.6 ms (0.4 ms) | 66.7 ms (0.2 ms) | **0.73×** | 29.4 | 27.6 |
| `bcf_scan` | threads=1 | 45.5 ms (0.2 ms) | 72.5 ms (0.2 ms) | **0.63×** | 29.1 | 27.4 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 47.1 ms (0.2 ms) | 73.1 ms (0.5 ms) | **0.64×** | 29.1 | 27.4 |
| `bam_scan_tags` | threads=1 | 1.619 s (1.9 ms) | 1.237 s (8.5 ms) | **1.31×** | 29.2 | 29.2 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 1.620 s (28.0 ms) | 625.5 ms (9.5 ms) | **2.59×** | 29.2 | 36.0 |
| `bam_fetch_100win` | threads=1 | 977.7 ms (1.9 ms) | 785.2 ms (1.9 ms) | **1.25×** | 29.9 | 29.7 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 979.0 ms (2.1 ms) | 686.7 ms (1.8 ms) | **1.43×** | 30.0 | 44.0 |
| `bam_write_500k` | threads=1 | 5.809 s (6.8 ms) | 4.544 s (15.9 ms) | **1.28×** | 30.9 | 29.8 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 5.835 s (29.1 ms) | 2.666 s (8.1 ms) | **2.19×** | 31.0 | 38.8 |
| `cram_scan_500k` | threads=1 | 555.5 ms (0.8 ms) | 513.1 ms (2.9 ms) | **1.08×** | 62.8 | 66.2 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 551.0 ms (4.3 ms) | 506.3 ms (1.4 ms) | **1.09×** | 47.3 | 66.2 |
| `pileup_10kb_nobaq` | threads=1 | 7.1 ms (0.1 ms) | 8.3 ms (0.2 ms) | **0.86×** | 31.2 | 30.4 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 7.0 ms (0.1 ms) | 9.1 ms (0.2 ms) | **0.76×** | 31.1 | 37.0 |
| `pileup_10kb_baq` | threads=1 | 82.6 ms (0.3 ms) | 60.2 ms (0.1 ms) | **1.37×** | 92.9 | 92.9 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 82.1 ms (0.2 ms) | 61.3 ms (0.2 ms) | **1.34×** | 93.0 | 99.6 |
| `count_coverage_100kb` | threads=1 | 175.3 ms (0.4 ms) | 22.4 ms (0.1 ms) | **7.82×** | 33.2 | 34.3 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 178.3 ms (2.1 ms) | 17.4 ms (0.4 ms) | **10.24×** | 33.2 | 45.5 |
| `faidx_10k_windows` | threads=1 | 44.0 ms (0.2 ms) | 52.9 ms (0.0 ms) | **0.83×** | 29.7 | 27.6 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 43.8 ms (0.3 ms) | 52.4 ms (0.3 ms) | **0.84×** | 29.9 | 27.7 |
| `fastx_500k_gz` | threads=1 | 547.6 ms (0.6 ms) | 592.1 ms (7.2 ms) | **0.93×** | 28.3 | 26.1 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 542.3 ms (3.9 ms) | 591.8 ms (4.5 ms) | **0.92×** | 28.3 | 26.3 |
| `cli_flagstat_2m` | threads=1 | 914.9 ms (0.6 ms) | 626.0 ms (0.4 ms) | **1.46×** | 29.7 | 33.5 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 971.8 ms (4.1 ms) | 211.6 ms (0.1 ms) | **4.59×** | 28.9 | 38.8 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 18.3 ms (0.1 ms) | 11.7 ms (0.1 ms) | **1.56×** | 23.2 | 21.2 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.088 s | 1.035 s | **1.05×** |
| `bam_to_polars` | ok | 16.2 ms | 12.9 ms | **1.26×** |
| `coverage_numpy` | ok | 22.4 ms | 14.6 ms | **1.53×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 446.7 ms | 11.0 ms | **40.53×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.136s (1.0×), 2t=0.074s (1.85×), 4t=0.043s (3.13×), 8t=0.042s (3.23×) |
