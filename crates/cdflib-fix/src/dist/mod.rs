//! The distributions, each in a file with the path of the upstream one.

mod beta;
mod binomial;
mod chi_squared;
mod fisher_snedecor;
mod gamma;
mod normal;
mod students_t;

pub use beta::Beta;
pub use binomial::Binomial;
pub use chi_squared::ChiSquared;
pub use fisher_snedecor::FisherSnedecor;
pub use gamma::Gamma;
pub use normal::Normal;
pub use students_t::StudentsT;
