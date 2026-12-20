# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `fc3d956` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `False`
- **Generated (UTC):** 2026-12-20T00:35:00.894148+00:00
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
| `bam_scan_bare` | threads=1 | 2.752 s (20.5 ms) | 1.317 s (1.7 ms) | **2.09×** | 25.3 | 25.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | 2.755 s (45.8 ms) | 533.2 ms (1.4 ms) | **5.17×** | 25.4 | 33.2 |
| `bam_scan_fields` | threads=1 | 4.452 s (9.1 ms) | 2.758 s (20.2 ms) | **1.61×** | 25.2 | 26.0 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | 4.468 s (20.4 ms) | 1.856 s (23.9 ms) | **2.41×** | 25.2 | 32.5 |
| `bam_scan_full` | threads=1 | 2.257 s (8.7 ms) | 1.719 s (5.9 ms) | **1.31×** | 25.2 | 26.0 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | 2.253 s (8.0 ms) | 1.533 s (1.4 ms) | **1.47×** | 25.2 | 32.5 |
| `tabix_fetch_100win` | threads=1 | 67.5 ms (0.2 ms) | 132.7 ms (0.2 ms) | **0.51×** | 24.7 | 23.3 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | 70.1 ms (0.1 ms) | 133.1 ms (0.4 ms) | **0.53×** | 25.1 | 23.3 |
| `vcf_scan` | threads=1 | 99.6 ms (2.7 ms) | 110.9 ms (0.5 ms) | **0.90×** | 25.6 | 22.9 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | 106.0 ms (0.6 ms) | 111.9 ms (0.2 ms) | **0.95×** | 25.3 | 22.9 |
| `bcf_scan` | threads=1 | 109.4 ms (0.6 ms) | 129.4 ms (0.4 ms) | **0.85×** | 25.4 | 22.9 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | 108.7 ms (0.4 ms) | 128.9 ms (0.3 ms) | **0.84×** | 25.2 | 22.9 |
| `bam_scan_tags` | threads=1 | 3.652 s (6.2 ms) | 1.928 s (204.9 ms) | **1.89×** | 25.2 | 26.0 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | 3.570 s (19.6 ms) | 977.6 ms (1.7 ms) | **3.65×** | 25.3 | 33.0 |
| `bam_fetch_100win` | threads=1 | 6.219 s (31.9 ms) | 2.846 s (14.7 ms) | **2.19×** | 26.3 | 27.2 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | 6.251 s (50.9 ms) | 1.629 s (6.1 ms) | **3.84×** | 26.4 | 38.9 |
| `bam_write_500k` | threads=1 | 6.952 s (7.7 ms) | 4.500 s (49.0 ms) | **1.54×** | 26.1 | 26.6 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | 6.915 s (39.7 ms) | 1.731 s (6.5 ms) | **4.00×** | 26.1 | 36.5 |
| `cram_scan_500k` | threads=1 | 913.0 ms (7.3 ms) | 821.4 ms (2.3 ms) | **1.11×** | 35.2 | 49.9 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | 882.6 ms (15.8 ms) | 826.1 ms (5.4 ms) | **1.07×** | 35.0 | 50.3 |
| `pileup_10kb_nobaq` | threads=1 | 15.6 ms (0.9 ms) | 14.2 ms (0.6 ms) | **1.10×** | 28.2 | 27.0 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | 16.9 ms (1.0 ms) | 15.1 ms (0.1 ms) | **1.11×** | 28.1 | 33.9 |
| `pileup_10kb_baq` | threads=1 | 192.5 ms (28.9 ms) | 141.9 ms (0.3 ms) | **1.36×** | 88.3 | 89.4 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | 159.8 ms (0.6 ms) | 145.5 ms (0.7 ms) | **1.10×** | 89.4 | 96.0 |
| `count_coverage_100kb` | threads=1 | 322.4 ms (1.3 ms) | 36.9 ms (0.3 ms) | **8.73×** | 28.5 | 29.8 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | 321.0 ms (0.6 ms) | 34.0 ms (0.1 ms) | **9.43×** | 28.3 | 39.0 |
| `faidx_10k_windows` | threads=1 | 83.7 ms (0.9 ms) | 82.2 ms (0.2 ms) | **1.02×** | 27.4 | 24.4 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | 83.3 ms (0.3 ms) | 81.4 ms (0.5 ms) | **1.02×** | 27.4 | 24.5 |
| `fastx_500k_gz` | threads=1 | 969.6 ms (4.3 ms) | 700.6 ms (2.7 ms) | **1.38×** | 24.8 | 22.0 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | 979.9 ms (11.1 ms) | 706.9 ms (1.5 ms) | **1.39×** | 24.7 | 21.9 |
| `cli_flagstat_2m` | threads=1 | 2.269 s (104.3 ms) | 798.3 ms (1.1 ms) | **2.84×** | 26.5 | 31.3 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | 2.293 s (4.9 ms) | 270.8 ms (0.7 ms) | **8.47×** | 25.2 | 36.8 |
| `import_time` | default (pysamx 4t vs pysam 1t) | 29.5 ms (0.4 ms) | 21.1 ms (0.3 ms) | **1.40×** | 17.2 | 18.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.456 s | 1.408 s | **1.03×** |
| `bam_to_polars` | ok | 24.3 ms | 18.4 ms | **1.32×** |
| `coverage_numpy` | ok | 36.3 ms | 24.0 ms | **1.51×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 921.7 ms | 18.7 ms | **49.32×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.188s (1.0×), 2t=0.103s (1.83×), 4t=0.059s (3.19×), 8t=0.058s (3.24×) |
