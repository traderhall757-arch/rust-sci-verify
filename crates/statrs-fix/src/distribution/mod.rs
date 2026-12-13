//! The distributions whose cdf and sf call the patched `erfc`, `gamma_lr`,
//! `gamma_ur` or `beta_reg`.

pub mod beta;
pub mod binomial;
pub mod chi;
pub mod chi_squared;
pub mod erlang;
pub mod fisher_snedecor;
pub mod gamma;
pub mod inverse_gamma;
pub mod log_normal;
pub mod negative_binomial;
pub mod normal;
pub mod poisson;
pub mod students_t;

pub use beta::Beta;
pub use binomial::Binomial;
pub use chi::Chi;
pub use chi_squared::ChiSquared;
pub use erlang::Erlang;
pub use fisher_snedecor::FisherSnedecor;
pub use gamma::Gamma;
pub use inverse_gamma::InverseGamma;
pub use log_normal::LogNormal;
pub use negative_binomial::NegativeBinomial;
pub use normal::Normal;
pub use poisson::Poisson;
pub use students_t::StudentsT;
