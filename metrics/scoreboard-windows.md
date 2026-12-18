# pysamx vs pysam 0.24.1 Scoreboard

- **Generated (UTC):** 2026-12-18T22:02:34.481361+00:00
- **Dataset tier:** `large` (`C:\large`)
- **Mode:** full (warmup=1, runs=3)
- **CPU pinning:** `none` (taskset=False)
- **Oracle image:** `skipped`

## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | 1 | — | 1.597 s (19.5 ms) | — | — | 19.1 |
| `bam_scan_bare` | default | — | 789.7 ms (51.8 ms) | — | — | 25.4 |
| `bam_scan_fields` | 1 | — | 2.316 s (104.7 ms) | — | — | 0.0 |
| `bam_scan_fields` | default | — | 1.360 s (4.4 ms) | — | — | 0.0 |
| `bam_scan_tags` | 1 | — | 2.115 s (14.9 ms) | — | — | 0.0 |
| `bam_scan_tags` | default | — | 1.256 s (85.7 ms) | — | — | 0.0 |
| `bam_fetch_100win` | 1 | — | 3.374 s (42.2 ms) | — | — | 0.0 |
| `bam_fetch_100win` | default | — | 2.247 s (525.2 ms) | — | — | 32.2 |
| `bam_write_500k` | 1 | — | 6.054 s (563.6 ms) | — | — | 0.0 |
| `bam_write_500k` | default | — | 2.272 s (196.7 ms) | — | — | 0.0 |
| `cram_scan_500k` | 1 | — | 1.223 s (191.7 ms) | — | — | 0.0 |
| `cram_scan_500k` | default | — | 1.218 s (41.7 ms) | — | — | 0.0 |
| `pileup_10kb_nobaq` | 1 | — | 30.3 ms (1.2 ms) | — | — | 0.0 |
| `pileup_10kb_nobaq` | default | — | 44.1 ms (1.6 ms) | — | — | 0.0 |
| `pileup_10kb_baq` | 1 | — | 154.9 ms (18.0 ms) | — | — | 91.9 |
| `pileup_10kb_baq` | default | — | 160.3 ms (10.7 ms) | — | — | 0.0 |
| `count_coverage_100kb` | 1 | — | 46.3 ms (5.3 ms) | — | — | 0.0 |
| `count_coverage_100kb` | default | — | 49.2 ms (4.2 ms) | — | — | 33.8 |
| `faidx_10k_windows` | 1 | — | 146.2 ms (22.6 ms) | — | — | 0.0 |
| `faidx_10k_windows` | default | — | 138.6 ms (8.3 ms) | — | — | 0.0 |
| `fastx_500k_gz` | 1 | — | 752.1 ms (13.8 ms) | — | — | 0.0 |
| `fastx_500k_gz` | default | — | 807.4 ms (41.3 ms) | — | — | 0.0 |
| `cli_flagstat_2m` | 1 | — | 1.204 s (47.4 ms) | — | — | 0.0 |
| `cli_flagstat_2m` | default | — | 425.4 ms (10.9 ms) | — | — | 0.0 |
| `import_time` | default | — | 50.8 ms (1.9 ms) | — | — | 16.9 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 945.9 ms | 830.4 ms | **1.14×** |
| `bam_to_polars` | ok | 34.2 ms | 22.4 ms | **1.53×** |
| `coverage_numpy` | ok | 43.9 ms | 31.3 ms | **1.40×** |
| `multi_region_bed` | ok | 62.580 s | 1.428 s | **43.82×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.296s (1.0×), 2t=0.168s (1.77×), 4t=0.135s (2.19×), 8t=0.089s (3.33×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 102 passed | 64 passed (gil=False) | match | scan=488ms (5.56×), cov=34.1ms (9.54×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 100 passed | 62 passed (gil=False) | match | scan=790ms, cov=49.2ms |
