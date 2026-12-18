//! Additive Rust fast paths: Arrow C Data Interface, NumPy matrices, pushed-down filters,
//! and sorted multi-region BED queries (Phase 2B).

use pyo3::prelude::*;

pub fn register(_m: &Bound<'_, PyModule>) -> PyResult<()> {
    Ok(())
}
