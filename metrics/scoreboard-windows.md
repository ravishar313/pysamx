# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `2237555` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `None`
- **Generated (UTC):** 2026-12-19T22:40:34.897037+00:00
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
| `bam_scan_bare` | threads=1 | — | 1.632 s (50.0 ms) | — | — | 23.6 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | — | 746.9 ms (14.7 ms) | — | — | 30.2 |
| `bam_scan_fields` | threads=1 | — | 3.191 s (23.7 ms) | — | — | 23.9 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | — | 2.372 s (11.6 ms) | — | — | 30.0 |
| `bam_scan_full` | threads=1 | — | 2.204 s (30.5 ms) | — | — | 23.9 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | — | 2.004 s (27.0 ms) | — | — | 30.1 |
| `tabix_fetch_100win` | threads=1 | — | 147.1 ms (1.5 ms) | — | — | 21.0 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 147.1 ms (1.7 ms) | — | — | 21.2 |
| `vcf_scan` | threads=1 | — | 152.8 ms (0.2 ms) | — | — | 21.6 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | — | 151.8 ms (0.1 ms) | — | — | 21.7 |
| `bcf_scan` | threads=1 | — | 176.6 ms (0.7 ms) | — | — | 21.5 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | — | 178.0 ms (0.3 ms) | — | — | 21.4 |
| `bam_scan_tags` | threads=1 | — | 2.096 s (9.6 ms) | — | — | 23.6 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | — | 1.305 s (13.9 ms) | — | — | 30.2 |
| `bam_fetch_100win` | threads=1 | — | 3.405 s (24.6 ms) | — | — | 24.5 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 2.046 s (26.7 ms) | — | — | 37.0 |
| `bam_write_500k` | threads=1 | — | 4.914 s (20.2 ms) | — | — | 24.0 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | — | 1.998 s (15.8 ms) | — | — | 32.0 |
| `cram_scan_500k` | threads=1 | — | 1.025 s (54.2 ms) | — | — | 44.3 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | — | 1.045 s (22.4 ms) | — | — | 43.5 |
| `pileup_10kb_nobaq` | threads=1 | — | 18.4 ms (0.2 ms) | — | — | 24.3 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | — | 23.2 ms (0.1 ms) | — | — | 31.1 |
| `pileup_10kb_baq` | threads=1 | — | 119.8 ms (2.7 ms) | — | — | 87.3 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | — | 122.3 ms (2.5 ms) | — | — | 93.4 |
| `count_coverage_100kb` | threads=1 | — | 41.5 ms (0.4 ms) | — | — | 27.3 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | — | 43.6 ms (0.7 ms) | — | — | 38.6 |
| `faidx_10k_windows` | threads=1 | — | 129.7 ms (4.0 ms) | — | — | 23.5 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | — | 130.4 ms (1.0 ms) | — | — | 23.7 |
| `fastx_500k_gz` | threads=1 | — | 803.6 ms (1.9 ms) | — | — | 20.9 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | — | 799.6 ms (1.2 ms) | — | — | 20.7 |
| `cli_flagstat_2m` | threads=1 | — | 847.0 ms (4.1 ms) | — | — | 41.4 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | — | 376.5 ms (61.5 ms) | — | — | 38.0 |
| `import_time` | default (pysamx 4t vs pysam 1t) | — | 55.6 ms (0.9 ms) | — | — | 16.9 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.776 s | 1.704 s | **1.04×** |
| `bam_to_polars` | ok | 32.1 ms | 23.3 ms | **1.38×** |
| `coverage_numpy` | ok | 42.3 ms | 26.8 ms | **1.58×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 1.178 s | 24.4 ms | **48.29×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.240s (1.0×), 2t=0.133s (1.8×), 4t=0.085s (2.81×), 8t=0.081s (2.95×) |
