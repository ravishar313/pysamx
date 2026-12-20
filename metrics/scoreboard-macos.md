# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `e44daed` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-20T13:35:01.829927+00:00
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
| `bam_scan_bare` | threads=1 | 803.7 ms (3.0 ms) | 644.8 ms (10.8 ms) | **1.25×** | 29.3 | 29.1 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 805.6 ms (10.6 ms) | 242.3 ms (6.2 ms) | **3.32×** | 29.3 | 36.0 |
| `bam_scan_fields` | threads=1 | 1.410 s (6.9 ms) | 1.234 s (6.5 ms) | **1.14×** | 29.3 | 29.2 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 1.387 s (11.5 ms) | 828.5 ms (2.4 ms) | **1.67×** | 29.2 | 37.1 |
| `bam_scan_full` | threads=1 | 702.7 ms (3.7 ms) | 650.5 ms (3.7 ms) | **1.08×** | 29.3 | 29.3 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 784.4 ms (15.3 ms) | 551.3 ms (1.6 ms) | **1.42×** | 29.4 | 36.2 |
| `tabix_fetch_100win` | threads=1 | 25.3 ms (0.3 ms) | 73.5 ms (0.3 ms) | **0.34×** | 28.6 | 26.7 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 25.2 ms (0.2 ms) | 72.7 ms (0.1 ms) | **0.35×** | 28.5 | 26.7 |
| `vcf_scan` | threads=1 | 31.4 ms (0.8 ms) | 43.3 ms (0.3 ms) | **0.73×** | 29.3 | 27.7 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 32.3 ms (0.2 ms) | 43.7 ms (0.4 ms) | **0.74×** | 29.3 | 27.7 |
| `bcf_scan` | threads=1 | 31.4 ms (0.5 ms) | 49.8 ms (0.9 ms) | **0.63×** | 29.1 | 27.4 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 31.7 ms (0.1 ms) | 50.3 ms (0.1 ms) | **0.63×** | 29.0 | 27.2 |
| `bam_scan_tags` | threads=1 | 1.102 s (9.5 ms) | 852.6 ms (4.5 ms) | **1.29×** | 29.1 | 29.2 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 1.060 s (23.6 ms) | 410.1 ms (1.3 ms) | **2.58×** | 29.3 | 36.2 |
| `bam_fetch_100win` | threads=1 | 633.9 ms (4.7 ms) | 510.8 ms (1.1 ms) | **1.24×** | 29.9 | 29.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 629.4 ms (2.0 ms) | 466.4 ms (2.3 ms) | **1.35×** | 30.1 | 44.4 |
| `bam_write_500k` | threads=1 | 3.715 s (26.5 ms) | 2.864 s (6.8 ms) | **1.30×** | 30.8 | 30.1 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 3.683 s (10.0 ms) | 1.818 s (3.6 ms) | **2.03×** | 30.9 | 39.7 |
| `cram_scan_500k` | threads=1 | 359.4 ms (0.8 ms) | 336.1 ms (1.3 ms) | **1.07×** | 47.2 | 66.4 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 357.4 ms (1.2 ms) | 335.2 ms (0.9 ms) | **1.07×** | 57.7 | 66.5 |
| `pileup_10kb_nobaq` | threads=1 | 4.7 ms (0.0 ms) | 5.5 ms (0.1 ms) | **0.85×** | 31.2 | 30.5 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 4.7 ms (0.2 ms) | 6.2 ms (0.1 ms) | **0.76×** | 31.3 | 37.2 |
| `pileup_10kb_baq` | threads=1 | 55.0 ms (0.8 ms) | 40.9 ms (0.1 ms) | **1.34×** | 92.7 | 93.1 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 55.0 ms (0.6 ms) | 42.5 ms (0.1 ms) | **1.29×** | 92.8 | 99.7 |
| `count_coverage_100kb` | threads=1 | 119.8 ms (1.5 ms) | 14.9 ms (0.1 ms) | **8.03×** | 33.3 | 34.3 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 115.5 ms (0.4 ms) | 11.7 ms (0.1 ms) | **9.88×** | 33.3 | 45.6 |
| `faidx_10k_windows` | threads=1 | 30.8 ms (0.4 ms) | 35.4 ms (0.8 ms) | **0.87×** | 29.6 | 27.8 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 29.9 ms (0.1 ms) | 35.2 ms (0.2 ms) | **0.85×** | 29.9 | 27.6 |
| `fastx_500k_gz` | threads=1 | 360.9 ms (0.7 ms) | 383.0 ms (9.2 ms) | **0.94×** | 28.0 | 26.1 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 353.3 ms (3.8 ms) | 379.4 ms (3.1 ms) | **0.93×** | 28.4 | 26.2 |
| `cli_flagstat_2m` | threads=1 | 659.0 ms (1.0 ms) | 409.8 ms (0.6 ms) | **1.61×** | 29.6 | 33.3 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 612.7 ms (1.4 ms) | 143.6 ms (0.2 ms) | **4.26×** | 28.9 | 38.7 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 13.4 ms (1.0 ms) | 7.9 ms (0.1 ms) | **1.69×** | 23.1 | 21.2 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 707.5 ms | 682.3 ms | **1.04×** |
| `bam_to_polars` | ok | 11.0 ms | 8.5 ms | **1.30×** |
| `coverage_numpy` | ok | 15.0 ms | 9.7 ms | **1.55×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 308.5 ms | 7.4 ms | **41.94×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.090s (1.0×), 2t=0.050s (1.83×), 4t=0.029s (3.08×), 8t=0.028s (3.26×) |
