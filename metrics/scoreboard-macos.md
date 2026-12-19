# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `327cdd6` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-19T23:38:39.459610+00:00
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
| `bam_scan_bare` | threads=1 | 1.237 s (15.4 ms) | 984.2 ms (8.7 ms) | **1.26×** | 29.3 | 29.2 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 1.248 s (7.7 ms) | 356.4 ms (17.4 ms) | **3.50×** | 29.4 | 36.0 |
| `bam_scan_fields` | threads=1 | 2.103 s (24.2 ms) | 1.837 s (5.6 ms) | **1.15×** | 29.3 | 29.3 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 2.119 s (14.0 ms) | 1.283 s (8.5 ms) | **1.65×** | 29.2 | 36.1 |
| `bam_scan_full` | threads=1 | 1.046 s (4.3 ms) | 1.003 s (4.3 ms) | **1.04×** | 29.4 | 29.4 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 1.065 s (3.1 ms) | 842.8 ms (5.8 ms) | **1.26×** | 29.3 | 36.2 |
| `tabix_fetch_100win` | threads=1 | 38.7 ms (0.1 ms) | 115.6 ms (0.1 ms) | **0.34×** | 28.6 | 26.7 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 38.6 ms (0.3 ms) | 117.9 ms (1.2 ms) | **0.33×** | 28.4 | 26.4 |
| `vcf_scan` | threads=1 | 49.3 ms (1.1 ms) | 67.4 ms (0.3 ms) | **0.73×** | 29.1 | 27.5 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 49.5 ms (0.8 ms) | 66.7 ms (1.3 ms) | **0.74×** | 29.3 | 27.8 |
| `bcf_scan` | threads=1 | 46.1 ms (0.2 ms) | 72.7 ms (0.3 ms) | **0.64×** | 29.1 | 27.4 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 45.4 ms (0.6 ms) | 72.9 ms (0.4 ms) | **0.62×** | 28.9 | 27.5 |
| `bam_scan_tags` | threads=1 | 1.629 s (18.2 ms) | 1.261 s (4.1 ms) | **1.29×** | 29.4 | 29.2 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 1.623 s (33.1 ms) | 619.6 ms (1.1 ms) | **2.62×** | 29.3 | 36.1 |
| `bam_fetch_100win` | threads=1 | 1.003 s (0.6 ms) | 787.3 ms (2.2 ms) | **1.27×** | 30.0 | 29.8 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 986.1 ms (0.7 ms) | 687.5 ms (1.0 ms) | **1.43×** | 30.0 | 43.6 |
| `bam_write_500k` | threads=1 | 5.826 s (6.3 ms) | 4.537 s (19.2 ms) | **1.28×** | 30.7 | 30.2 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 5.827 s (12.9 ms) | 2.654 s (6.2 ms) | **2.20×** | 30.9 | 38.9 |
| `cram_scan_500k` | threads=1 | 554.8 ms (1.0 ms) | 511.2 ms (3.1 ms) | **1.08×** | 55.0 | 66.3 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 556.3 ms (3.6 ms) | 511.8 ms (2.2 ms) | **1.09×** | 55.2 | 66.5 |
| `pileup_10kb_nobaq` | threads=1 | 7.0 ms (0.1 ms) | 8.4 ms (0.2 ms) | **0.84×** | 30.8 | 30.6 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 6.9 ms (0.2 ms) | 9.5 ms (0.4 ms) | **0.73×** | 31.2 | 37.5 |
| `pileup_10kb_baq` | threads=1 | 82.6 ms (0.1 ms) | 60.4 ms (0.2 ms) | **1.37×** | 93.1 | 92.9 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 82.8 ms (0.4 ms) | 61.4 ms (0.1 ms) | **1.35×** | 93.0 | 99.7 |
| `count_coverage_100kb` | threads=1 | 183.0 ms (0.0 ms) | 22.4 ms (0.1 ms) | **8.16×** | 33.2 | 34.4 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 170.0 ms (0.2 ms) | 17.2 ms (0.3 ms) | **9.89×** | 33.0 | 45.5 |
| `faidx_10k_windows` | threads=1 | 44.6 ms (0.3 ms) | 53.6 ms (0.2 ms) | **0.83×** | 29.8 | 27.5 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 44.7 ms (0.4 ms) | 53.5 ms (0.5 ms) | **0.83×** | 29.8 | 27.7 |
| `fastx_500k_gz` | threads=1 | 542.4 ms (3.6 ms) | 592.7 ms (6.6 ms) | **0.92×** | 28.2 | 26.3 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 546.2 ms (3.4 ms) | 589.7 ms (2.6 ms) | **0.93×** | 28.3 | 26.2 |
| `cli_flagstat_2m` | threads=1 | 916.5 ms (0.7 ms) | 626.8 ms (0.4 ms) | **1.46×** | 29.6 | 33.4 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 970.2 ms (0.7 ms) | 211.9 ms (0.1 ms) | **4.58×** | 28.8 | 38.6 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 18.6 ms (0.1 ms) | 11.8 ms (0.0 ms) | **1.57×** | 23.2 | 21.2 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.087 s | 1.051 s | **1.03×** |
| `bam_to_polars` | ok | 16.1 ms | 12.9 ms | **1.26×** |
| `coverage_numpy` | ok | 22.7 ms | 14.6 ms | **1.55×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 446.1 ms | 11.1 ms | **40.17×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.136s (1.0×), 2t=0.074s (1.85×), 4t=0.043s (3.15×), 8t=0.040s (3.45×) |
