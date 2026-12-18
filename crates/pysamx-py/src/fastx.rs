//! `FastxFile` & `FastqProxy` PyO3 bindings backed by `samx_core::fastq` (Phase 1D).

use pyo3::prelude::*;

pub fn register(_m: &Bound<'_, PyModule>) -> PyResult<()> {
    Ok(())
}
