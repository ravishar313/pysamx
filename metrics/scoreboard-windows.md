# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `e44daed` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `None`
- **Generated (UTC):** 2026-12-20T13:50:33.921713+00:00
- **Dataset tier:** `large` (`C:\large`)
- **Mode:** full (warmup=1, runs=3)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `skipped`

- **RSS:** per-process peak (Linux `/proc/self/status` VmHWM; macOS rusage; Windows working set).
  CLI rows sum worker and external-child peaks; these need not occur simultaneously.
  Linux child VmHWM is sampled every 1 ms while the external command runs.
## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | threads=1 | — | 1.595 s (8.1 ms) | — | — | 23.4 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | — | 767.9 ms (10.5 ms) | — | — | 30.0 |
| `bam_scan_fields` | threads=1 | — | 3.249 s (23.3 ms) | — | — | 23.9 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | — | 2.453 s (36.3 ms) | — | — | 30.1 |
| `bam_scan_full` | threads=1 | — | 2.302 s (11.7 ms) | — | — | 23.9 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | — | 2.077 s (7.8 ms) | — | — | 30.5 |
| `tabix_fetch_100win` | threads=1 | — | 150.0 ms (0.3 ms) | — | — | 21.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 148.1 ms (0.7 ms) | — | — | 21.0 |
| `vcf_scan` | threads=1 | — | 152.7 ms (0.7 ms) | — | — | 21.7 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | — | 157.3 ms (1.6 ms) | — | — | 21.6 |
| `bcf_scan` | threads=1 | — | 180.4 ms (0.7 ms) | — | — | 21.7 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | — | 182.9 ms (1.1 ms) | — | — | 21.5 |
| `bam_scan_tags` | threads=1 | — | 2.142 s (11.3 ms) | — | — | 23.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | — | 1.312 s (19.5 ms) | — | — | 30.4 |
| `bam_fetch_100win` | threads=1 | — | 3.392 s (12.8 ms) | — | — | 24.6 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 2.074 s (48.2 ms) | — | — | 36.8 |
| `bam_write_500k` | threads=1 | — | 4.900 s (60.0 ms) | — | — | 24.0 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | — | 1.999 s (19.2 ms) | — | — | 31.8 |
| `cram_scan_500k` | threads=1 | — | 1.033 s (58.6 ms) | — | — | 44.2 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | — | 1.033 s (69.2 ms) | — | — | 43.5 |
| `pileup_10kb_nobaq` | threads=1 | — | 18.1 ms (0.2 ms) | — | — | 24.6 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | — | 23.5 ms (0.3 ms) | — | — | 31.1 |
| `pileup_10kb_baq` | threads=1 | — | 116.3 ms (0.2 ms) | — | — | 87.1 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | — | 122.6 ms (1.2 ms) | — | — | 93.4 |
| `count_coverage_100kb` | threads=1 | — | 42.7 ms (0.4 ms) | — | — | 26.9 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | — | 43.9 ms (0.7 ms) | — | — | 38.6 |
| `faidx_10k_windows` | threads=1 | — | 132.4 ms (1.6 ms) | — | — | 23.8 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | — | 132.0 ms (4.3 ms) | — | — | 24.3 |
| `fastx_500k_gz` | threads=1 | — | 956.6 ms (26.8 ms) | — | — | 20.6 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | — | 888.4 ms (6.6 ms) | — | — | 20.8 |
| `cli_flagstat_2m` | threads=1 | — | 860.4 ms (7.6 ms) | — | — | 41.6 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | — | 338.0 ms (16.1 ms) | — | — | 38.1 |
| `import_time` | default (pysamx 4t vs pysam 1t) | — | 56.2 ms (1.8 ms) | — | — | 16.7 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.840 s | 1.734 s | **1.06×** |
| `bam_to_polars` | ok | 32.3 ms | 23.2 ms | **1.39×** |
| `coverage_numpy` | ok | 42.9 ms | 27.6 ms | **1.56×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 1.222 s | 25.1 ms | **48.70×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.242s (1.0×), 2t=0.130s (1.86×), 4t=0.085s (2.84×), 8t=0.078s (3.09×) |
