//! Points where the statrs fix is known to be wrong, one list per finding.
//!
//! Each list is exact: CI fails if a listed point stops failing or a failing
//! point is not listed. What is left are quantiles of discrete distributions (part 77): the
//! lower tail at q = 5e-324 (finding 066) and p = 1 (finding 069, where `try_inverse_cdf`
//! reports an error). The lists of `SKEWTEST` (029) and `LN_GAMMA` (030) went in part 128, which
//! fixed every point.

/// `statrs_fix::distribution::Poisson::inverse_cdf`, finding 066's lower tail at
/// q = 5e-324 (its section "Fix"): 4 points, inputs (lambda, p).
pub(crate) const POISSON_PPF: &[&[f64]] = &[
    &[10000.0, 5e-324],
    &[100000.0, 5e-324],
    &[1000000.0, 5e-324],
    &[100000000.0, 5e-324],
];

/// `statrs_fix::distribution::Poisson::inverse_cdf` at p = 1, finding 069 (the
/// answer is infinite, which a `u64` cannot hold): 20 points, inputs (lambda, p).
pub(crate) const POISSON_PPF_AT_ONE: &[&[f64]] = &[
    &[1e-300, 1.0],
    &[1e-100, 1.0],
    &[1e-10, 1.0],
    &[0.001, 1.0],
    &[0.1, 1.0],
    &[0.5, 1.0],
    &[1.0, 1.0],
    &[1.5, 1.0],
    &[2.5, 1.0],
    &[5.0, 1.0],
    &[10.0, 1.0],
    &[20.0, 1.0],
    &[50.0, 1.0],
    &[100.0, 1.0],
    &[500.0, 1.0],
    &[1000.0, 1.0],
    &[10000.0, 1.0],
    &[100000.0, 1.0],
    &[1000000.0, 1.0],
    &[100000000.0, 1.0],
];

/// `statrs_fix::distribution::Binomial::inverse_cdf`, finding 066's lower tail at
/// q = 5e-324: 9 points, inputs (n, p, q).
pub(crate) const BINOM_PPF: &[&[f64]] = &[
    &[10000.0, 0.5, 5e-324],
    &[1000000.0, 0.001, 5e-324],
    &[1000000.0, 0.1, 5e-324],
    &[1000000.0, 0.5, 5e-324],
    &[1000000.0, 0.9, 5e-324],
    &[100000000.0, 0.001, 5e-324],
    &[100000000.0, 0.1, 5e-324],
    &[100000000.0, 0.5, 5e-324],
    &[100000000.0, 0.9, 5e-324],
];

/// `statrs_fix::distribution::NegativeBinomial::inverse_cdf`, finding 066's lower
/// tail at q = 5e-324: 6 points, inputs (r, p, q).
pub(crate) const NBINOM_PPF: &[&[f64]] = &[
    &[1000.0, 0.001, 5e-324],
    &[1000.0, 0.1, 5e-324],
    &[100000.0, 0.001, 5e-324],
    &[100000.0, 0.1, 5e-324],
    &[100000.0, 0.5, 5e-324],
    &[100000.0, 0.9, 5e-324],
];

/// `statrs_fix::distribution::NegativeBinomial::inverse_cdf` at q = 1, finding
/// 069: 42 points, inputs (r, p, q).
pub(crate) const NBINOM_PPF_AT_ONE: &[&[f64]] = &[
    &[0.01, 1e-10, 1.0],
    &[0.01, 0.001, 1.0],
    &[0.01, 0.1, 1.0],
    &[0.01, 0.5, 1.0],
    &[0.01, 0.9, 1.0],
    &[0.01, 0.999, 1.0],
    &[0.01, 0.9999999999, 1.0],
    &[0.5, 1e-10, 1.0],
    &[0.5, 0.001, 1.0],
    &[0.5, 0.1, 1.0],
    &[0.5, 0.5, 1.0],
    &[0.5, 0.9, 1.0],
    &[0.5, 0.999, 1.0],
    &[0.5, 0.9999999999, 1.0],
    &[1.0, 1e-10, 1.0],
    &[1.0, 0.001, 1.0],
    &[1.0, 0.1, 1.0],
    &[1.0, 0.5, 1.0],
    &[1.0, 0.9, 1.0],
    &[1.0, 0.999, 1.0],
    &[1.0, 0.9999999999, 1.0],
    &[10.0, 1e-10, 1.0],
    &[10.0, 0.001, 1.0],
    &[10.0, 0.1, 1.0],
    &[10.0, 0.5, 1.0],
    &[10.0, 0.9, 1.0],
    &[10.0, 0.999, 1.0],
    &[10.0, 0.9999999999, 1.0],
    &[1000.0, 1e-10, 1.0],
    &[1000.0, 0.001, 1.0],
    &[1000.0, 0.1, 1.0],
    &[1000.0, 0.5, 1.0],
    &[1000.0, 0.9, 1.0],
    &[1000.0, 0.999, 1.0],
    &[1000.0, 0.9999999999, 1.0],
    &[100000.0, 1e-10, 1.0],
    &[100000.0, 0.001, 1.0],
    &[100000.0, 0.1, 1.0],
    &[100000.0, 0.5, 1.0],
    &[100000.0, 0.9, 1.0],
    &[100000.0, 0.999, 1.0],
    &[100000.0, 0.9999999999, 1.0],
];

/// `statrs_fix::distribution::Hypergeometric::inverse_cdf`, finding 066's lower tail at
/// q = 5e-324: 2 points, inputs (N, K, n, q).
pub(crate) const HYPERGEOM_PPF: &[&[f64]] = &[
    &[100000.0, 30000.0, 20000.0, 5e-324],
    &[1000000000.0, 500000000.0, 10000.0, 5e-324],
];

/// `statrs_fix::distribution::Geometric::inverse_cdf` at q = 1, finding 069:
/// 15 points, inputs (p, q).
pub(crate) const GEOM_PPF_AT_ONE: &[&[f64]] = &[
    &[1e-300, 1.0],
    &[1e-100, 1.0],
    &[1e-20, 1.0],
    &[1e-17, 1.0],
    &[1e-10, 1.0],
    &[1e-5, 1.0],
    &[0.001, 1.0],
    &[0.01, 1.0],
    &[0.1, 1.0],
    &[0.25, 1.0],
    &[0.5, 1.0],
    &[0.75, 1.0],
    &[0.9, 1.0],
    &[0.99, 1.0],
    &[0.9999999999, 1.0],
];
