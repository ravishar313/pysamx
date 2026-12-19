# pysamx vs pysam 0.24.1 Scoreboard

- **Git:** `c3c44b7` (dirty=False)
- **pysam HAVE_LIBDEFLATE:** `None`
- **Generated (UTC):** 2026-12-19T16:34:59.386421+00:00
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
| `bam_scan_bare` | threads=1 | — | 1.633 s (3.0 ms) | — | — | 23.9 |
| `bam_scan_bare` | default (pysamx 4t vs pysam 1t) | — | 806.7 ms (12.6 ms) | — | — | 30.1 |
| `bam_scan_fields` | threads=1 | — | 3.182 s (70.7 ms) | — | — | 23.6 |
| `bam_scan_fields` | default (pysamx 4t vs pysam 1t) | — | 2.330 s (14.6 ms) | — | — | 30.0 |
| `bam_scan_full` | threads=1 | — | 2.225 s (3.1 ms) | — | — | 23.8 |
| `bam_scan_full` | default (pysamx 4t vs pysam 1t) | — | 2.011 s (7.1 ms) | — | — | 30.1 |
| `tabix_fetch_100win` | threads=1 | — | 147.8 ms (0.9 ms) | — | — | 21.2 |
| `tabix_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 146.9 ms (0.8 ms) | — | — | 21.1 |
| `vcf_scan` | threads=1 | — | 148.7 ms (0.3 ms) | — | — | 21.6 |
| `vcf_scan` | default (pysamx 4t vs pysam 1t) | — | 155.3 ms (4.2 ms) | — | — | 21.7 |
| `bcf_scan` | threads=1 | — | 182.8 ms (0.3 ms) | — | — | 21.6 |
| `bcf_scan` | default (pysamx 4t vs pysam 1t) | — | 181.5 ms (0.4 ms) | — | — | 21.3 |
| `bam_scan_tags` | threads=1 | — | 2.151 s (2.0 ms) | — | — | 23.9 |
| `bam_scan_tags` | default (pysamx 4t vs pysam 1t) | — | 1.310 s (5.4 ms) | — | — | 30.2 |
| `bam_fetch_100win` | threads=1 | — | 3.393 s (19.8 ms) | — | — | 24.5 |
| `bam_fetch_100win` | default (pysamx 4t vs pysam 1t) | — | 2.081 s (12.5 ms) | — | — | 36.7 |
| `bam_write_500k` | threads=1 | — | 4.920 s (15.4 ms) | — | — | 24.1 |
| `bam_write_500k` | default (pysamx 4t vs pysam 1t) | — | 2.031 s (16.6 ms) | — | — | 32.0 |
| `cram_scan_500k` | threads=1 | — | 1.032 s (53.4 ms) | — | — | 43.9 |
| `cram_scan_500k` | default (pysamx 4t vs pysam 1t) | — | 1.035 s (53.0 ms) | — | — | 44.2 |
| `pileup_10kb_nobaq` | threads=1 | — | 17.8 ms (0.1 ms) | — | — | 24.2 |
| `pileup_10kb_nobaq` | default (pysamx 4t vs pysam 1t) | — | 23.2 ms (1.3 ms) | — | — | 30.8 |
| `pileup_10kb_baq` | threads=1 | — | 116.4 ms (2.9 ms) | — | — | 87.0 |
| `pileup_10kb_baq` | default (pysamx 4t vs pysam 1t) | — | 121.4 ms (2.1 ms) | — | — | 93.7 |
| `count_coverage_100kb` | threads=1 | — | 42.2 ms (0.7 ms) | — | — | 27.4 |
| `count_coverage_100kb` | default (pysamx 4t vs pysam 1t) | — | 44.0 ms (0.6 ms) | — | — | 38.6 |
| `faidx_10k_windows` | threads=1 | — | 137.5 ms (4.1 ms) | — | — | 24.1 |
| `faidx_10k_windows` | default (pysamx 4t vs pysam 1t) | — | 141.7 ms (5.0 ms) | — | — | 23.9 |
| `fastx_500k_gz` | threads=1 | — | 849.0 ms (7.4 ms) | — | — | 20.8 |
| `fastx_500k_gz` | default (pysamx 4t vs pysam 1t) | — | 847.6 ms (1.4 ms) | — | — | 20.8 |
| `cli_flagstat_2m` | threads=1 | — | 1.030 s (100.8 ms) | — | — | 41.6 |
| `cli_flagstat_2m` | default (pysamx 4t vs pysam 1t) | — | 301.9 ms (8.4 ms) | — | — | 38.2 |
| `import_time` | default (pysamx 4t vs pysam 1t) | — | 57.8 ms (0.6 ms) | — | — | 17.0 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 1.827 s | 1.736 s | **1.05×** |
| `bam_to_polars` | ok | 32.1 ms | 23.3 ms | **1.38×** |
| `coverage_numpy` | ok | 42.5 ms | 27.1 ms | **1.57×** |
| `multi_region_bed (500 regions, threads=1)` | ok | 1.130 s | 24.8 ms | **45.59×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.242s (1.0×), 2t=0.133s (1.82×), 4t=0.084s (2.89×), 8t=0.076s (3.2×) |
