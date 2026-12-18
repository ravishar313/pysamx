# pysamx

**A fast, memory-safe, Rust/PyO3 drop-in replacement for `pysam` — built on [`samx-core`](https://github.com/ravishar313/samx) and `noodles`, with native prebuilt wheels for Windows, macOS, Linux, and free-threaded Python (`3.13t`/`3.14t`).**

## Highlights

- **Native Windows, macOS, and Linux wheels** (`pip install pysamx` / `uv add pysamx`) — no C compiler, no `htslib`, no WSL required.
- **Drop-in `pysam` API parity:** `AlignmentFile`, `AlignmentHeader`, `AlignedSegment`, `PileupColumn`/`PileupRead`, `FastaFile`, `FastxFile`, `BGZFile`, `TabixFile`, `VariantFile`, and `samtools` CLI wrappers (`import pysamx as pysam` or `pysamx.install_as_pysam()`).
- **Memory-safe & multiprocessing-friendly:** Clean Python exceptions instead of C segfaults, picklable records, native `io.BytesIO` support, and true GIL-free execution on free-threaded Python.
- **Additive Rust fast paths:** Pushed-down `fetch()`/`pileup()` filtering, zero-copy Arrow (`__arrow_c_stream__`) into Polars/DuckDB/PyArrow, direct NumPy coverage/pileup arrays, and sorted multi-region BED queries.

## Build & Verify (Dev via `helium`)

```sh
scripts/hx 'maturin develop --release && pytest'
scripts/hx 'PYTHONPATH=harness python -m pysamx_harness run'
```
