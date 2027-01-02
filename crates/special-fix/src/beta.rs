#![allow(clippy::manual_range_contains)]

use crate::internal::beta as internal;

/// Beta functions.
pub trait Beta {
    /// Compute the regularized incomplete beta function.
    ///
    /// The last argument, `p.ln_beta(q)`, is not used. Its rounding error alone would cost up to
    /// seven digits for large parameters.
    ///
    /// The implementation follows [Algorithm 708][1] by Armido R. DiDonato and Alfred H. Morris: a
    /// continued fraction, and asymptotic expansions where one or both parameters are large.
    ///
    /// The relative error is below 5e-13 for parameters up to 1e5, and NaN is returned for an
    /// argument outside the domain.
    ///
    /// [1]: https://doi.org/10.1145/131766.131776
    fn inc_beta(self, p: Self, q: Self, ln_beta: Self) -> Self;

    /// Compute the inverse of the regularized incomplete beta function.
    ///
    /// The last argument, `p.ln_beta(q)`, is not used.
    ///
    /// The implementation is Newton’s method on the logarithm of the smaller tail, as a function of
    /// ln(x / (1 - x)). For large parameters it starts from the approximation in [Algorithm AS
    /// 109][1].
    ///
    /// The relative error is below 2e-13, also for the smallest results, but for a parameter below
    /// 0.01, which magnifies the rounding error of the probability by its reciprocal. NaN is
    /// returned for an argument outside the domain.
    ///
    /// [1]: http://www.jstor.org/stable/2346887
    fn inv_inc_beta(self, p: Self, q: Self, ln_beta: Self) -> Self;

    /// Compute the natural logarithm of the beta function.
    ///
    /// The logarithms of the gamma functions are not subtracted from one another, because most of
    /// their digits would cancel for large arguments.
    fn ln_beta(self, other: Self) -> Self;
}

macro_rules! implement {
    ($kind:ident) => {
        impl Beta for $kind {
            #[inline]
            fn inc_beta(self, p: Self, q: Self, _: Self) -> Self {
                debug_assert!(self >= 0.0 && self <= 1.0 && p > 0.0 && q > 0.0);
                internal::inc_beta(p as f64, q as f64, self as f64) as $kind
            }

            #[inline]
            fn inv_inc_beta(self, p: Self, q: Self, _: Self) -> Self {
                debug_assert!(self >= 0.0 && self <= 1.0 && p > 0.0 && q > 0.0);
                internal::inv_inc_beta(p as f64, q as f64, self as f64) as $kind
            }

            #[inline]
            fn ln_beta(self, other: Self) -> Self {
                debug_assert!(self > 0.0 && other > 0.0);
                internal::ln_beta(self as f64, other as f64) as $kind
            }
        }
    };
}

implement!(f32);
implement!(f64);
