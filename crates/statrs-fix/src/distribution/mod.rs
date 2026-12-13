//! The distributions whose cdf and sf call the patched `erfc`, `gamma_lr`
//! or `gamma_ur`.

pub mod chi;
pub mod chi_squared;
pub mod erlang;
pub mod gamma;
pub mod inverse_gamma;
pub mod log_normal;
pub mod normal;
pub mod poisson;

pub use chi::Chi;
pub use chi_squared::ChiSquared;
pub use erlang::Erlang;
pub use gamma::Gamma;
pub use inverse_gamma::InverseGamma;
pub use log_normal::LogNormal;
pub use normal::Normal;
pub use poisson::Poisson;
