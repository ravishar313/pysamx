# pysamx vs pysam 0.24.1 Scoreboard

- **Generated (UTC):** 2026-12-18T18:58:51.836690+00:00
- **Dataset tier:** `large` (`/data/shared/samx-data/large`)
- **Mode:** full (warmup=1, runs=5)
- **CPU pinning:** `40-47` (taskset=True)
- **Oracle image:** `pysamx-reference:0.24.1`

## Track A — 1:1 pysam parity

| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `bam_scan_bare` | 1 | 2.727 s (13.4 ms) | 1.286 s (1.7 ms) | **2.12×** | 20.2 | 22.3 |
| `bam_scan_bare` | default | 2.715 s (12.3 ms) | 488.2 ms (0.9 ms) | **5.56×** | 20.2 | 29.1 |
| `bam_scan_fields` | 1 | 3.342 s (16.8 ms) | 1.737 s (10.0 ms) | **1.92×** | 21.0 | 22.2 |
| `bam_scan_fields` | default | 3.353 s (4.6 ms) | 957.5 ms (4.9 ms) | **3.50×** | 19.9 | 28.7 |
| `bam_scan_tags` | 1 | 3.617 s (7.0 ms) | 1.741 s (2.3 ms) | **2.08×** | 20.2 | 22.3 |
| `bam_scan_tags` | default | 3.583 s (11.5 ms) | 890.2 ms (11.4 ms) | **4.03×** | 19.1 | 29.5 |
| `bam_fetch_100win` | 1 | 6.154 s (34.0 ms) | 2.743 s (4.7 ms) | **2.24×** | 21.8 | 23.2 |
| `bam_fetch_100win` | default | 6.167 s (6.1 ms) | 1.472 s (16.1 ms) | **4.19×** | 20.6 | 35.6 |
| `bam_write_500k` | 1 | 6.901 s (30.5 ms) | 4.451 s (3.9 ms) | **1.55×** | 20.4 | 22.6 |
| `bam_write_500k` | default | 6.923 s (1.6 ms) | 1.711 s (9.3 ms) | **4.04×** | 21.4 | 32.1 |
| `cram_scan_500k` | 1 | 879.2 ms (19.2 ms) | 811.9 ms (2.7 ms) | **1.08×** | 31.9 | 44.0 |
| `cram_scan_500k` | default | 881.0 ms (13.0 ms) | 805.1 ms (1.0 ms) | **1.09×** | 31.0 | 47.5 |
| `pileup_10kb_nobaq` | 1 | 15.1 ms (0.2 ms) | 17.7 ms (0.2 ms) | **0.85×** | 23.2 | 31.9 |
| `pileup_10kb_nobaq` | default | 15.1 ms (0.1 ms) | 24.8 ms (3.5 ms) | **0.61×** | 22.8 | 81.9 |
| `pileup_10kb_baq` | 1 | 158.2 ms (0.7 ms) | 159.8 ms (0.4 ms) | **0.99×** | 86.9 | 95.3 |
| `pileup_10kb_baq` | default | 160.1 ms (2.6 ms) | 170.0 ms (4.4 ms) | **0.94×** | 85.9 | 140.1 |
| `count_coverage_100kb` | 1 | 326.2 ms (0.6 ms) | 36.3 ms (1.5 ms) | **8.99×** | 24.4 | 26.7 |
| `count_coverage_100kb` | default | 325.2 ms (2.4 ms) | 34.1 ms (1.7 ms) | **9.54×** | 25.1 | 36.1 |
| `faidx_10k_windows` | 1 | 75.0 ms (0.3 ms) | 74.8 ms (0.2 ms) | **1.00×** | 22.1 | 22.1 |
| `faidx_10k_windows` | default | 74.2 ms (0.1 ms) | 75.0 ms (0.4 ms) | **0.99×** | 22.5 | 21.8 |
| `fastx_500k_gz` | 1 | 970.1 ms (3.2 ms) | 609.9 ms (0.7 ms) | **1.59×** | 19.5 | 20.2 |
| `fastx_500k_gz` | default | 972.5 ms (7.8 ms) | 610.8 ms (0.6 ms) | **1.59×** | 19.9 | 20.2 |
| `cli_flagstat_2m` | 1 | 2.185 s (110.7 ms) | 849.0 ms (0.9 ms) | **2.57×** | 20.6 | 20.2 |
| `cli_flagstat_2m` | default | 2.284 s (0.9 ms) | 287.9 ms (0.3 ms) | **7.93×** | 20.2 | 20.2 |
| `import_time` | default | 29.3 ms (0.3 ms) | 17.8 ms (0.1 ms) | **1.65×** | 19.1 | 17.6 |

## Track B — Fast Paths & Free-threaded 3.14t Scaling

| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |
|---|---|---:|---:|---|
| `filtered_scan` | ok | 615.6 ms | 509.4 ms | **1.21×** |
| `bam_to_polars` | ok | 20.6 ms | 11.4 ms | **1.81×** |
| `coverage_numpy` | ok | 34.3 ms | 19.1 ms | **1.80×** |
| `multi_region_bed` | ok | 42.871 s | 1.211 s | **35.40×** |
| `ft314_scaling` | ok (gil=False) | — | — | 1t=0.187s (1.0×), 2t=0.100s (1.87×), 4t=0.058s (3.24×), 8t=0.056s (3.32×) |

## Cross-Platform Verification

| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |
|---|---|---:|---:|---|---|---|
| `linux` | x86_64 / Py 3.12.16 | pass | 102 passed | 64 passed (gil=False) | match | scan=488ms (5.56×), cov=34.1ms (9.54×) |
| `macos` | arm64 / Py 3.12.9 | pass | 100 passed | 62 passed (gil=False) | match | scan=353ms (5.85×), cov=17.8ms (9.57×) |
| `windows` | AMD64 / Py 3.12.16 | pass | 100 passed | 62 passed (gil=False) | match | scan=790ms, cov=49.2ms |
