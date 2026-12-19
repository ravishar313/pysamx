# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `327cdd6` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `None`
- **Generated (UTC):** 2026-12-19T23:52:25.877393+00:00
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
| `bam_scan_bare` | threads=1 | — | 1.621 s (10.3 ms) | — | — | 23.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | — | 758.3 ms (12.9 ms) | — | — | 29.9 |
| `bam_scan_fields` | threads=1 | — | 3.243 s (12.2 ms) | — | — | 23.6 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | — | 2.337 s (28.0 ms) | — | — | 30.0 |
| `bam_scan_full` | threads=1 | — | 2.230 s (3.6 ms) | — | — | 24.0 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | — | 1.996 s (12.9 ms) | — | — | 30.2 |
| `tabix_fetch_100win` | threads=1 | — | 145.7 ms (0.1 ms) | — | — | 21.1 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 145.1 ms (0.1 ms) | — | — | 21.1 |
| `vcf_scan` | threads=1 | — | 152.2 ms (0.6 ms) | — | — | 21.7 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | — | 152.3 ms (1.1 ms) | — | — | 21.7 |
| `bcf_scan` | threads=1 | — | 180.2 ms (0.4 ms) | — | — | 21.4 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | — | 339.9 ms (1.1 ms) | — | — | 21.4 |
| `bam_scan_tags` | threads=1 | — | 2.104 s (3.4 ms) | — | — | 23.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | — | 1.256 s (21.6 ms) | — | — | 30.4 |
| `bam_fetch_100win` | threads=1 | — | 3.407 s (36.8 ms) | — | — | 24.9 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 1.994 s (43.6 ms) | — | — | 36.8 |
| `bam_write_500k` | threads=1 | — | 4.906 s (7.0 ms) | — | — | 24.0 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | — | 1.987 s (10.0 ms) | — | — | 31.5 |
| `cram_scan_500k` | threads=1 | — | 1.026 s (59.1 ms) | — | — | 44.7 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | — | 1.019 s (58.0 ms) | — | — | 43.9 |
| `pileup_10kb_nobaq` | threads=1 | — | 18.9 ms (1.4 ms) | — | — | 24.3 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | — | 23.4 ms (0.2 ms) | — | — | 31.2 |
| `pileup_10kb_baq` | threads=1 | — | 116.2 ms (0.7 ms) | — | — | 87.4 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | — | 121.1 ms (0.9 ms) | — | — | 93.7 |
| `count_coverage_100kb` | threads=1 | — | 42.5 ms (1.2 ms) | — | — | 27.5 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | — | 45.0 ms (0.2 ms) | — | — | 38.6 |
| `faidx_10k_windows` | threads=1 | — | 129.0 ms (0.7 ms) | — | — | 24.0 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | — | 133.9 ms (2.8 ms) | — | — | 23.8 |
| `fastx_500k_gz` | threads=1 | — | 811.3 ms (2.9 ms) | — | — | 20.7 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | — | 813.2 ms (1.3 ms) | — | — | 20.9 |
| `cli_flagstat_2m` | threads=1 | — | 857.3 ms (236.4 ms) | — | — | 41.5 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | — | 314.0 ms (36.2 ms) | — | — | 38.4 |
| `import_time` | default (pysamx 4t vs pysam 1t) | — | 57.8 ms (1.8 ms) | — | — | 17.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.797 s | 1.709 s | **1.05×** |
| `bam_to_polars` | ok | 32.1 ms | 23.0 ms | **1.40×** |
| `coverage_numpy` | ok | 41.6 ms | 26.8 ms | **1.55×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 1.187 s | 24.5 ms | **48.47×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.247s (1.0×), 2t=0.129s (1.91×), 4t=0.083s (2.99×), 8t=0.075s (3.28×) |
