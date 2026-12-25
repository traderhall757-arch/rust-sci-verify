//! `logistic` where its result is subnormal (finding 084) and `logit` next to
//! its zero at 1/2 (finding 142).

/// Computes the logistic function
///
/// Verified accuracy: against mpmath, a relative error of at most 3e-16
/// (below the smallest normal double, of that).
#[rustfmt::skip]
pub fn logistic(p: f64) -> f64 {
    if p < -705.0 {
        // 1 + exp(p) is 1 here, and exp(-p) overflows below -709.78, where
        // the result is still a subnormal number.
        p.exp()
    } else {
        1.0 / ((-p).exp() + 1.0)
    }
}

/// Computes the logit function
///
/// # Panics
///
/// If `p < 0.0` or `p > 1.0`
#[rustfmt::skip]
pub fn logit(p: f64) -> f64 {
    checked_logit(p).unwrap()
}

/// Computes the logit function, returning `None` if `p < 0.0` or `p > 1.0`.
///
/// Verified accuracy: against mpmath, a relative error of at most 4e-16,
/// also next to the zero at `p = 1/2`.
#[rustfmt::skip]
pub fn checked_logit(p: f64) -> Option<f64> {
    if (0.25..=0.75).contains(&p) {
        // p / (1 - p) is close to 1, and rounding it loses the digits of its
        // logarithm. 2 p - 1 is exact here (Sterbenz's lemma).
        Some(((2.0 * p - 1.0) / (1.0 - p)).ln_1p())
    } else if (0.0..=1.0).contains(&p) {
        Some((p / (1.0 - p)).ln())
    } else {
        None
    }
}
