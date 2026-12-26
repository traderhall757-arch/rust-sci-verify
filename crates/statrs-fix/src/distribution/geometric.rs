//! The geometric distribution: its probabilities from `1 - p` with its rounding error, its
//! quantile from 1 on (finding 068), and a quantile that reports an error where no count
//! holds it (finding 069).

use super::{DiscreteCDF, InverseCdfError, internal};
use num_traits::{One, Zero};
use statrs::distribution::{Discrete, GeometricError};
use statrs::statistics::{Max, Min};

/// The number of trials up to the first success, as `statrs::distribution::Geometric`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Geometric {
    p: f64,
}

#[rustfmt::skip]
impl Geometric {
    /// A geometric distribution with success probability `p`; an error unless `p` is in (0, 1].
    pub fn new(p: f64) -> Result<Geometric, GeometricError> {
        if p <= 0.0 || p > 1.0 || p.is_nan() {
            Err(GeometricError::ProbabilityInvalid)
        } else {
            Ok(Geometric { p })
        }
    }

    /// The quantile at `0 < x <= 1` for `p < 1`, before it is made a count.
    fn real_quantile(&self, x: f64) -> f64 {
        ((-x).ln_1p() / (-self.p).ln_1p()).ceil().max(1.0)
    }

    /// `(x - 1) ln(1 - p)` for `x > 0` and `p < 1`, with its rounding error and that of `x - 1`.
    fn ln_failures(&self, x: u64) -> (f64, f64) {
        internal::sum_product(internal::split_count(x - 1), ((-self.p).ln_1p(), 0.0))
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Geometric {
    fn cdf(&self, x: u64) -> f64 {
        if x == 0 {
            0.0
        } else {
            // 1 - (1 - p) ^ x = 1 - exp(log(1 - p)*x)
            //                 = -expm1(log1p(-p)*x))
            //                 = -((-p).ln_1p() * x).exp_m1()
            -((-self.p).ln_1p() * (x as f64)).exp_m1()
        }
    }

    fn sf(&self, x: u64) -> f64 {
        // (1-p) ^ x = exp(log(1-p)*x)
        //           = exp(log1p(-p) * x)
        if x == 0 {
            1.0
        } else {
            ((-self.p).ln_1p() * (x as f64)).exp()
        }
    }

    fn inverse_cdf(&self, x: f64) -> u64 {
        if x == <f64>::zero() {
            return self.min();
        }
        if x == <f64>::one() {
            // iCDF(1) = +∞; saturate to supremum of u64 domain
            return self.max();
        }
        if !(<f64>::zero()..=<f64>::one()).contains(&x) {
            panic!("x must be in [0, 1]");
        }
        if self.p == 1.0 {
            // degenerate distribution: all mass at k=1
            return self.min();
        }
        let k = self.real_quantile(x);
        if !k.is_finite() {
            panic!(
                "inverse_cdf: intermediate value overflowed f64; p ({}) is too small",
                self.p
            );
        }
        if k >= u64::MAX as f64 {
            panic!(
                "inverse_cdf: result exceeds u64::MAX; p ({}) is too small for x ({})",
                self.p, x
            );
        }
        k as u64
    }

    fn try_inverse_cdf(&self, x: f64) -> Result<u64, InverseCdfError> {
        if !(0.0..=1.0).contains(&x) {
            return Err(InverseCdfError::ArgumentOutOfRange);
        }
        if x == 0.0 || self.p == 1.0 {
            return Ok(self.min());
        }
        let k = self.real_quantile(x);
        if k < u64::MAX as f64 {
            Ok(k as u64)
        } else {
            Err(InverseCdfError::QuantileOutOfRange)
        }
    }
}

#[rustfmt::skip]
impl Min<u64> for Geometric {
    fn min(&self) -> u64 {
        1
    }
}

#[rustfmt::skip]
impl Max<u64> for Geometric {
    fn max(&self) -> u64 {
        if self.p == 1.0 { 1 } else { u64::MAX }
    }
}

#[rustfmt::skip]
impl Discrete<u64, f64> for Geometric {
    fn pmf(&self, x: u64) -> f64 {
        if x == 0 {
            0.0
        } else if self.p == 1.0 {
            if x == 1 { 1.0 } else { 0.0 }
        } else if x <= 64 {
            // (1 - p)^(x - 1) by squaring in two doubles, which gives the nearest
            // `f64` for short waits.
            let mut square = internal::two_sum(1.0, -self.p);
            let mut failures = (1.0, 0.0);
            let mut n = x - 1;
            while n > 0 {
                if n % 2 == 1 {
                    failures = internal::sum_product(failures, square);
                }
                square = internal::sum_product(square, square);
                n /= 2;
            }
            let (pmf, rest) = internal::sum_product(failures, (self.p, 0.0));
            pmf + rest
        } else {
            let (hi, lo) = self.ln_failures(x);
            let failures = hi.exp();
            failures.mul_add(lo, failures) * self.p
        }
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        if x == 0 {
            f64::NEG_INFINITY
        } else if self.p == 1.0 && x == 1 {
            0.0
        } else if self.p == 1.0 {
            f64::NEG_INFINITY
        } else {
            self.ln_failures(x).0 + self.p.ln()
        }
    }
}
