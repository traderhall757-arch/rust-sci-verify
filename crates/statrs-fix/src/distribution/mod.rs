//! The distributions whose cdf and sf call the patched `erfc`.

pub mod log_normal;
pub mod normal;

pub use log_normal::LogNormal;
pub use normal::Normal;
