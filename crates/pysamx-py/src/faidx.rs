//! `FastaFile` PyO3 binding backed by `samx_core::faidx` (Phase 1D).

use pyo3::prelude::*;

#[pyclass(name = "FastaFile", module = "pysamx")]
pub struct PyFastaFile {
    pub(crate) filename: String,
    pub(crate) inner: std::sync::Mutex<Option<samx_core::faidx::Faidx>>,
}

impl PyFastaFile {
    pub(crate) fn filename_str(&self) -> &str {
        &self.filename
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyFastaFile>()?;
    Ok(())
}
