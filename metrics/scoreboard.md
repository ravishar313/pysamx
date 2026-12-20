# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `e44daed` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-20T13:43:56.912526+00:00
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
| `bam_scan_bare` | threads=1 | 2.731 s (5.0 ms) | 1.351 s (20.8 ms) | **2.02×** | 25.1 | 25.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.762 s (10.2 ms) | 577.5 ms (0.4 ms) | **4.78×** | 25.2 | 32.4 |
| `bam_scan_fields` | threads=1 | 4.429 s (14.8 ms) | 2.648 s (2.8 ms) | **1.67×** | 25.3 | 25.9 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.457 s (14.8 ms) | 1.921 s (19.2 ms) | **2.32×** | 25.4 | 33.0 |
| `bam_scan_full` | threads=1 | 2.260 s (2.8 ms) | 1.745 s (2.2 ms) | **1.29×** | 25.1 | 25.8 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.274 s (14.1 ms) | 1.554 s (11.0 ms) | **1.46×** | 25.5 | 32.4 |
| `tabix_fetch_100win` | threads=1 | 66.8 ms (0.2 ms) | 134.3 ms (0.9 ms) | **0.50×** | 25.2 | 23.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 67.7 ms (0.1 ms) | 130.4 ms (3.2 ms) | **0.52×** | 25.0 | 23.2 |
| `vcf_scan` | threads=1 | 101.7 ms (0.9 ms) | 111.5 ms (0.3 ms) | **0.91×** | 25.5 | 22.9 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 101.2 ms (1.0 ms) | 113.0 ms (0.7 ms) | **0.90×** | 25.5 | 22.9 |
| `bcf_scan` | threads=1 | 110.8 ms (0.2 ms) | 134.3 ms (0.4 ms) | **0.82×** | 25.5 | 22.8 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 109.8 ms (0.2 ms) | 130.5 ms (0.3 ms) | **0.84×** | 25.3 | 22.8 |
| `bam_scan_tags` | threads=1 | 3.586 s (10.2 ms) | 1.809 s (6.3 ms) | **1.98×** | 25.3 | 25.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.705 s (5.4 ms) | 1.007 s (3.8 ms) | **3.68×** | 25.0 | 31.4 |
| `bam_fetch_100win` | threads=1 | 6.176 s (22.0 ms) | 2.933 s (31.1 ms) | **2.11×** | 26.3 | 27.2 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.193 s (16.2 ms) | 1.557 s (4.8 ms) | **3.98×** | 26.3 | 38.7 |
| `bam_write_500k` | threads=1 | 6.919 s (7.1 ms) | 4.482 s (17.3 ms) | **1.54×** | 26.2 | 26.5 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.939 s (34.6 ms) | 1.741 s (8.7 ms) | **3.98×** | 26.0 | 36.5 |
| `cram_scan_500k` | threads=1 | 891.7 ms (7.4 ms) | 824.5 ms (3.2 ms) | **1.08×** | 34.8 | 49.7 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 885.6 ms (5.3 ms) | 818.6 ms (5.5 ms) | **1.08×** | 35.5 | 50.2 |
| `pileup_10kb_nobaq` | threads=1 | 15.1 ms (0.1 ms) | 14.0 ms (0.6 ms) | **1.08×** | 27.9 | 26.9 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 15.1 ms (0.0 ms) | 15.3 ms (0.2 ms) | **0.99×** | 28.3 | 33.2 |
| `pileup_10kb_baq` | threads=1 | 158.5 ms (1.0 ms) | 142.3 ms (0.3 ms) | **1.11×** | 90.7 | 89.4 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 160.2 ms (0.6 ms) | 144.5 ms (0.3 ms) | **1.11×** | 88.5 | 96.0 |
| `count_coverage_100kb` | threads=1 | 326.1 ms (1.6 ms) | 37.1 ms (0.5 ms) | **8.80×** | 29.3 | 30.1 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 318.5 ms (0.2 ms) | 33.6 ms (0.1 ms) | **9.48×** | 29.2 | 39.3 |
| `faidx_10k_windows` | threads=1 | 83.2 ms (2.9 ms) | 83.0 ms (0.1 ms) | **1.00×** | 27.5 | 24.5 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 88.8 ms (3.6 ms) | 82.2 ms (0.4 ms) | **1.08×** | 27.5 | 24.6 |
| `fastx_500k_gz` | threads=1 | 978.3 ms (4.9 ms) | 703.6 ms (1.9 ms) | **1.39×** | 24.5 | 21.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 976.9 ms (5.0 ms) | 704.3 ms (4.6 ms) | **1.39×** | 24.7 | 21.8 |
| `cli_flagstat_2m` | threads=1 | 2.187 s (4.8 ms) | 803.1 ms (3.9 ms) | **2.72×** | 26.6 | 31.5 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.348 s (244.2 ms) | 270.8 ms (0.9 ms) | **8.67×** | 25.3 | 36.8 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 29.7 ms (1.2 ms) | 21.3 ms (0.1 ms) | **1.39×** | 17.1 | 18.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.477 s | 1.411 s | **1.05×** |
| `bam_to_polars` | ok | 24.3 ms | 18.2 ms | **1.33×** |
| `coverage_numpy` | ok | 35.7 ms | 23.6 ms | **1.51×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 956.2 ms | 18.8 ms | **51.00×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.194s (1.0×), 2t=0.101s (1.92×), 4t=0.059s (3.32×), 8t=0.057s (3.4×) |
