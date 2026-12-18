//! `AlignmentHeader` PyO3 binding (Phase 1A).

use std::sync::Arc;

use pyo3::prelude::*;
use samx_core::header::Header;

#[pyclass(name = "AlignmentHeader", module = "pysamx")]
#[derive(Clone)]
pub struct PyAlignmentHeader {
    pub(crate) inner: Arc<Header>,
}

impl PyAlignmentHeader {
    pub(crate) fn from_core(header: Header) -> Self {
        Self {
            inner: Arc::new(header),
        }
    }

    pub(crate) fn from_arc(inner: Arc<Header>) -> Self {
        Self { inner }
    }

    pub(crate) fn as_core(&self) -> &Header {
        &self.inner
    }

    pub(crate) fn arc(&self) -> Arc<Header> {
        Arc::clone(&self.inner)
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyAlignmentHeader>()?;
    Ok(())
}
