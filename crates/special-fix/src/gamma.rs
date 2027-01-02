#![allow(unstable_name_collisions)]

use crate::internal::gamma as internal;
use crate::primitive::Primitive;

/// Gamma functions.
pub trait Gamma
where
    Self: Sized,
{
    /// Compute the gamma function.
    fn gamma(self) -> Self;

    /// Compute the real-valued digamma function.
    ///
    /// The formula is as follows:
    ///
    /// ```math
    ///        d ln(Γ(p))
    /// ψ(p) = ----------
    ///            dp
    /// ```
    ///
    /// where Γ is the gamma function. The computation is based on an approximation as described in
    /// the reference below, a Taylor series next to the positive root, and the reflection formula
    /// for negative arguments. The value at the poles is negative infinity.
    ///
    /// ## Examples
    ///
    /// ```
    /// use special::Gamma;
    ///
    /// const EULER_MASCHERONI: f64 = 0.57721566490153286060651209008240243104215933593992;
    /// assert!((1.0.digamma() + EULER_MASCHERONI).abs() < 1e-15);
    /// ```
    ///
    /// ## References
    ///
    /// 1. M. J. Beal, Variational algorithms for approximate Bayesian
    ///    inference. University of London, 2003, pp. 265–266.
    fn digamma(self) -> Self;

    /// Compute the trigamma function.
    ///
    /// The implementation is based on a [Julia implementation][1]. The value at the poles is
    /// infinity.
    ///
    /// [1]: https://github.com/JuliaMath/SpecialFunctions.jl
    fn trigamma(&self) -> Self;

    /// Compute the regularized lower incomplete gamma function.
    ///
    /// The formula is as follows:
    ///
    /// ```math
    ///           γ(x, p)    1   x
    /// P(x, p) = ------- = ---- ∫ t^(p - 1) e^(-t) dt
    ///            Γ(p)     Γ(p) 0
    /// ```
    ///
    /// where γ is the incomplete lower gamma function, and Γ is the complete gamma function.
    ///
    /// The implementation uses a series and a continued fraction, with their common factor in the
    /// form given by [DiDonato and Morris][1], and [Temme’s uniform asymptotic expansion][2] for a
    /// large p and an x close to it.
    ///
    /// The relative error is below 5e-13, and NaN is returned for an argument outside the domain.
    ///
    /// [1]: https://doi.org/10.1145/22721.23109
    /// [2]: https://doi.org/10.1137/0510071
    fn inc_gamma(self, p: Self) -> Self;

    /// Compute the natural logarithm of the gamma function.
    fn ln_gamma(self) -> (Self, i32);
}

macro_rules! implement {
    ($kind:ty) => {
        impl Gamma for $kind {
            #[inline]
            fn gamma(self) -> Self {
                self.tgamma()
            }

            #[inline]
            fn digamma(self) -> Self {
                internal::digamma(self as f64) as $kind
            }

            #[inline]
            fn trigamma(&self) -> Self {
                internal::trigamma(*self as f64) as $kind
            }

            #[inline]
            fn inc_gamma(self, p: Self) -> Self {
                debug_assert!(self >= 0.0 && p > 0.0);
                internal::inc_gamma(p as f64, self as f64) as $kind
            }

            #[inline]
            fn ln_gamma(self) -> (Self, i32) {
                self.lgamma()
            }
        }
    };
}

implement!(f32);
implement!(f64);
