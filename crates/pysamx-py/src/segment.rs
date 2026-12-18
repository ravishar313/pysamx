//! `AlignedSegment` PyO3 binding (Phase 1A).

use std::sync::Arc;

use pyo3::prelude::*;
use samx_core::header::Header;
use samx_core::pileup::bam::Bam;

use crate::shared::{empty_bam, io_err};

#[pyclass(name = "AlignedSegment", module = "pysamx")]
#[derive(Clone)]
pub struct PyAlignedSegment {
    pub(crate) bam: Bam,
    pub(crate) header: Option<Arc<Header>>,
}

impl PyAlignedSegment {
    pub(crate) fn from_bam(bam: Bam, header: Option<Arc<Header>>) -> Self {
        Self { bam, header }
    }

    pub(crate) fn from_raw(raw: Vec<u8>, header: Option<Arc<Header>>) -> PyResult<Self> {
        let mut bam = Bam::default();
        bam.load(raw).map_err(io_err)?;
        Ok(Self { bam, header })
    }

    pub(crate) fn empty(header: Option<Arc<Header>>) -> Self {
        Self {
            bam: empty_bam(),
            header,
        }
    }

    pub(crate) fn bam(&self) -> &Bam {
        &self.bam
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyAlignedSegment>()?;
    Ok(())
}
