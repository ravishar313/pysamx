//! PyO3 extension module `_pysamx` exposing pysam-compatible classes backed by `samx-core`
//! and `pysamx-core`.

use pyo3::prelude::*;

pub mod alignment_file;
pub mod bgzf;
pub mod faidx;
pub mod fastx;
pub mod header;
pub mod pileup;
pub mod segment;
pub mod shared;
pub mod tags;

#[pyfunction]
fn version() -> &'static str {
    pysamx_core::VERSION
}

#[pyfunction]
fn samtools_version() -> &'static str {
    "1.25"
}

#[pyfunction]
fn htslib_version() -> &'static str {
    "1.25"
}

#[pyfunction]
fn get_verbosity() -> i32 {
    pysamx_core::verbosity::get_verbosity()
}

#[pyfunction]
fn set_verbosity(level: i32) -> i32 {
    pysamx_core::verbosity::set_verbosity(level)
}

#[pymodule(gil_used = false)]
fn _pysamx(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(samtools_version, m)?)?;
    m.add_function(wrap_pyfunction!(htslib_version, m)?)?;
    m.add_function(wrap_pyfunction!(get_verbosity, m)?)?;
    m.add_function(wrap_pyfunction!(set_verbosity, m)?)?;

    header::register(m)?;
    segment::register(m)?;
    alignment_file::register(m)?;
    pileup::register(m)?;
    faidx::register(m)?;
    fastx::register(m)?;
    bgzf::register(m)?;

    Ok(())
}
