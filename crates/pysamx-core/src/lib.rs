//! Core Rust building blocks for `pysamx`, extending `samx-core` with Python-friendly
//! stream I/O, Tabix, VCF/BCF, and columnar Arrow/NumPy helpers.

pub use noodles;
pub use samx_core;

pub mod arrow;
pub mod io_bridge;
pub mod numpy;
pub mod tabix;
pub mod vcf;
pub mod verbosity;

pub const VERSION: &str = env!("CARGO_PKG_VERSION");
