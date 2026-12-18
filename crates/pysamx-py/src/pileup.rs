//! `PileupColumn` & `PileupRead` PyO3 bindings (Phase 1C).

use pyo3::prelude::*;

pub fn register(_m: &Bound<'_, PyModule>) -> PyResult<()> {
    Ok(())
}
