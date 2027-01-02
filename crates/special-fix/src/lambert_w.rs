use crate::internal::lambert_w as internal;

/// Lambert W functions.
pub trait LambertW
where
    Self: Sized,
{
    /// Compute the real-valued parts of the princial branch of the Lambert W function.
    ///
    /// This function is the inverse of the function
    ///
    /// ```math
    /// f(w) = we^w
    /// ```
    ///
    /// when w >= -1.
    ///
    /// The implementation is based on [lambert_w][1] by Johanna Sörngård, with a series next to -1/e
    /// and next to 0, where it loses digits.
    ///
    /// ## Examples
    ///
    /// ```
    /// use special::LambertW;
    ///
    /// let Ω: f64 = 0.5671432904097838;
    /// assert!((1.0.lambert_w0() - Ω).abs() < 1e-15);
    /// ```
    ///
    /// ## References
    ///
    /// 1. T. Fukushima, Precise and fast computation of Lambert W function by piecewise minimax
    ///    rational function approximation with variable transformation.
    ///
    /// [1]: https://crates.io/crates/lambert_w
    fn lambert_w0(self) -> Self;

    /// Compute the real-valued parts of the secondary branch of the Lambert W function.
    ///
    /// This function is the inverse of the function
    ///
    /// ```math
    /// f(w) = we^w
    /// ```
    ///
    /// when w < -1.
    ///
    /// The implementation is based on [lambert_w][1] by Johanna Sörngård, with a series next to
    /// -1/e, where it loses digits.
    ///
    /// ## Examples
    ///
    /// ```
    /// use special::LambertW;
    ///
    /// assert!(((-f64::ln(2.0) / 2.0).lambert_wm1() + f64::ln(4.0)).abs() < 1e-15);
    /// ```
    ///
    /// ## References
    ///
    /// 1. T. Fukushima, Precise and fast computation of Lambert W function by piecewise minimax
    ///    rational function approximation with variable transformation.
    ///
    /// [1]: https://crates.io/crates/lambert_w
    fn lambert_wm1(self) -> Self;
}

macro_rules! implement {
    ($kind:ty) => {
        impl LambertW for $kind {
            #[inline]
            fn lambert_w0(self) -> Self {
                internal::lambert_w0(self as f64) as $kind
            }

            #[inline]
            fn lambert_wm1(self) -> Self {
                internal::lambert_wm1(self as f64) as $kind
            }
        }
    };
}

implement!(f32);
implement!(f64);
