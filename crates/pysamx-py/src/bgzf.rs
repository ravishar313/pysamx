//! `BGZFile` PyO3 binding backed by `samx_core` BGZF reader/writer (Phase 1D).

use pyo3::prelude::*;

pub fn register(_m: &Bound<'_, PyModule>) -> PyResult<()> {
    Ok(())
}
