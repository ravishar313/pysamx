//! `VariantFile`, `VariantHeader`, `VariantRecord` VCF/BCF PyO3 bindings (Phase 3).

use pyo3::prelude::*;

pub fn register(_m: &Bound<'_, PyModule>) -> PyResult<()> {
    Ok(())
}
