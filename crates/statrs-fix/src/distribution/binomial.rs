//! The binomial distribution's cdf and sf on the patched `beta_reg`, given p
//! and 1 - p separately (findings 019 and 067), and its pmf and log pmf in
//! Loader's saddle-point form (finding 067, fix part 79).

use super::{DiscreteCDF, internal};
use crate::function::beta;
use statrs::consts;
use statrs::distribution::BinomialError;
use statrs::distribution::Discrete;
use statrs::statistics::{Max, Min};

/// The binomial distribution, as `statrs::distribution::Binomial` but with the
/// patched `beta_reg` in its `cdf` and `sf` and the patched `pmf` and
/// `ln_pmf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Binomial {
    p: f64,
    n: u64,
}

#[rustfmt::skip]
impl Binomial {
    /// A binomial distribution with success probability `p` and `n` trials; an
    /// error if `p` is NaN or outside [0, 1].
    pub fn new(p: f64, n: u64) -> Result<Binomial, BinomialError> {
        if p.is_nan() || !(0.0..=1.0).contains(&p) {
            Err(BinomialError::ProbabilityInvalid)
        } else {
            Ok(Binomial { p, n })
        }
    }

    /// The success probability.
    pub fn p(&self) -> f64 {
        self.p
    }
}

/// `pmf` and `ln_pmf` (fix part 79). For 0 < p < 1 and k <= n the log pmf is
/// Loader's form (C. Loader, "Fast and Accurate Computation of Binomial
/// Probabilities", 2000)
///
/// ```text
/// ln(n / (2 pi k (n - k))) / 2 + delta(n) - delta(k) - delta(n - k)
///     - D(k, n p) - D(n - k, n (1 - p))
/// ```
///
/// with delta the remainder of Stirling's formula and D(x, m) = x ln(x / m) +
/// m - x, so no large terms cancel; n ln_1p(-p) at k = 0 and n ln(p) at k = n.
/// Verified accuracy: `binom_pmf` within 5.3e-14 relative, `binom_logpmf`
/// within 2.3e-16 (`crates/check-statrs-fix`).
#[rustfmt::skip]
impl Discrete<u64, f64> for Binomial {
    fn pmf(&self, x: u64) -> f64 {
        if x > self.n {
            0.0
        } else if self.p == 0.0 {
            if x == 0 { 1.0 } else { 0.0 }
        } else if self.p == 1.0 {
            if x == self.n { 1.0 } else { 0.0 }
        } else {
            let (hi, lo) = ln_pmf_split(self.n, self.p, x);
            let pmf = hi.exp();
            pmf.mul_add(lo, pmf)
        }
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        if x > self.n {
            f64::NEG_INFINITY
        } else if self.p == 0.0 {
            if x == 0 { 0.0 } else { f64::NEG_INFINITY }
        } else if self.p == 1.0 {
            if x == self.n { 0.0 } else { f64::NEG_INFINITY }
        } else {
            let (hi, lo) = ln_pmf_split(self.n, self.p, x);
            hi + lo
        }
    }
}
/// The log pmf at `x <= n` for `0 < p < 1` as an unevaluated sum `hi + lo`,
/// with n p formed exactly and the sums carried in two doubles, so `pmf` can
/// exponentiate it without the rounding of a log probability near -745.
#[rustfmt::skip]
fn ln_pmf_split(n: u64, p: f64, x: u64) -> (f64, f64) {
    if x == 0 || x == n {
        // ln(1 - p) as ln_1p(-p), and ln(p) as ln_1p(p - 1) where p - 1 is
        // exact (p >= 1/2).
        let ln_q = if x == 0 {
            (-p).ln_1p()
        } else if p >= 0.5 {
            (p - 1.0).ln_1p()
        } else {
            p.ln()
        };
        let n = n as f64;
        let hi = n * ln_q;
        return (hi, n.mul_add(ln_q, -hi));
    }
    let n_k = (n - x) as f64;
    let n = n as f64;
    let k = x as f64;
    // n p = np + np_lo exactly, so n p - k and n (1 - p) are formed from p
    // itself, with no rounding of 1 - p.
    let np = n * p;
    let np_lo = n.mul_add(p, -np);
    let (d, d_err) = internal::two_sum(np, -k);
    let d = internal::two_sum(d, d_err + np_lo);
    let (nq, nq_err) = internal::two_sum(n, -np);
    let nq = internal::two_sum(nq, nq_err - np_lo);
    let small = 0.5 * (n / (k * n_k)).ln() - consts::LN_SQRT_2PI
        + (internal::stirling_remainder(n)
            - internal::stirling_remainder(k)
            - internal::stirling_remainder(n_k));
    let dev_k = internal::deviance(k, (np, np_lo), d);
    let dev_n_k = internal::deviance(n_k, nq, (-d.0, -d.1));
    let (hi, lo) = internal::two_sum(small, -dev_k.0);
    let (hi, lo2) = internal::two_sum(hi, -dev_n_k.0);
    internal::two_sum(hi, lo + lo2 - dev_k.1 - dev_n_k.1)
}
#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Binomial {
    fn cdf(&self, x: u64) -> f64 {
        if x >= self.n {
            1.0
        } else {
            let k = x;
            beta::beta_reg_xy((self.n - k) as f64, k as f64 + 1.0, 1.0 - self.p, self.p).0
        }
    }

    fn sf(&self, x: u64) -> f64 {
        if x >= self.n {
            0.0
        } else {
            let k = x;
            beta::beta_reg_xy(k as f64 + 1.0, (self.n - k) as f64, self.p, 1.0 - self.p).0
        }
    }
}

#[rustfmt::skip]
impl Min<u64> for Binomial {
    fn min(&self) -> u64 {
        0
    }
}

#[rustfmt::skip]
impl Max<u64> for Binomial {
    fn max(&self) -> u64 {
        self.n
    }
}
