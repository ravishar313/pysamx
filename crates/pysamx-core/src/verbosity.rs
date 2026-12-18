//! Shared verbosity level matching htslib / pysam (`set_verbosity` / `get_verbosity`).

use std::sync::atomic::{AtomicI32, Ordering};

static VERBOSITY: AtomicI32 = AtomicI32::new(3); // HTS_LOG_WARNING

pub fn get_verbosity() -> i32 {
    VERBOSITY.load(Ordering::Relaxed)
}

pub fn set_verbosity(level: i32) -> i32 {
    let prev = VERBOSITY.swap(level, Ordering::Relaxed);
    samx_core::faidx::index::set_verbosity(level);
    prev
}
