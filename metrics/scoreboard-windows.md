# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `fc3d956` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `None`
- **Generated (UTC):** 2026-12-20T13:12:15.254185+00:00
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
| `bam_scan_bare` | threads=1 | — | 1.601 s (12.0 ms) | — | — | 23.6 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | — | 781.9 ms (17.1 ms) | — | — | 30.1 |
| `bam_scan_fields` | threads=1 | — | 3.204 s (12.0 ms) | — | — | 24.0 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | — | 2.397 s (36.0 ms) | — | — | 30.2 |
| `bam_scan_full` | threads=1 | — | 2.220 s (19.7 ms) | — | — | 23.7 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | — | 2.013 s (10.6 ms) | — | — | 30.1 |
| `tabix_fetch_100win` | threads=1 | — | 181.0 ms (1.8 ms) | — | — | 21.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 147.0 ms (0.2 ms) | — | — | 21.0 |
| `vcf_scan` | threads=1 | — | 153.2 ms (1.0 ms) | — | — | 21.6 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | — | 154.9 ms (1.3 ms) | — | — | 21.7 |
| `bcf_scan` | threads=1 | — | 177.6 ms (0.6 ms) | — | — | 21.5 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | — | 178.1 ms (1.0 ms) | — | — | 21.6 |
| `bam_scan_tags` | threads=1 | — | 2.113 s (13.6 ms) | — | — | 23.8 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | — | 1.291 s (25.9 ms) | — | — | 30.1 |
| `bam_fetch_100win` | threads=1 | — | 3.413 s (6.6 ms) | — | — | 24.4 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 2.108 s (11.0 ms) | — | — | 36.9 |
| `bam_write_500k` | threads=1 | — | 4.933 s (29.7 ms) | — | — | 23.9 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | — | 2.000 s (19.9 ms) | — | — | 31.8 |
| `cram_scan_500k` | threads=1 | — | 1.069 s (50.1 ms) | — | — | 44.0 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | — | 1.085 s (57.1 ms) | — | — | 43.6 |
| `pileup_10kb_nobaq` | threads=1 | — | 18.1 ms (0.2 ms) | — | — | 24.6 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | — | 23.0 ms (0.6 ms) | — | — | 30.8 |
| `pileup_10kb_baq` | threads=1 | — | 118.0 ms (1.0 ms) | — | — | 87.1 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | — | 123.1 ms (0.7 ms) | — | — | 93.7 |
| `count_coverage_100kb` | threads=1 | — | 46.7 ms (1.9 ms) | — | — | 27.4 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | — | 44.4 ms (0.6 ms) | — | — | 38.9 |
| `faidx_10k_windows` | threads=1 | — | 137.6 ms (2.9 ms) | — | — | 24.1 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | — | 135.5 ms (1.6 ms) | — | — | 23.8 |
| `fastx_500k_gz` | threads=1 | — | 860.0 ms (2.0 ms) | — | — | 20.8 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | — | 848.8 ms (5.2 ms) | — | — | 20.7 |
| `cli_flagstat_2m` | threads=1 | — | 880.6 ms (61.4 ms) | — | — | 41.6 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | — | 321.5 ms (29.7 ms) | — | — | 38.0 |
| `import_time` | default (pysamx 4t vs pysam 1t) | — | 57.1 ms (0.2 ms) | — | — | 16.7 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.843 s | 1.723 s | **1.07×** |
| `bam_to_polars` | ok | 33.6 ms | 25.0 ms | **1.35×** |
| `coverage_numpy` | ok | 43.0 ms | 27.9 ms | **1.54×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 1.181 s | 24.8 ms | **47.55×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.244s (1.0×), 2t=0.133s (1.84×), 4t=0.079s (3.11×), 8t=0.074s (3.28×) |
