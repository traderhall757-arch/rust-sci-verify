//! The quantiles of a count on the continuous extension of its distribution.

/// The *s* in [0 . . *n*] with *excess*(*s*) = 0, for an *excess* that does not fall with
/// *s* and is not negative at the whole number *n*; `None` if it is positive at 0.
///
/// Bisection finds the whole number *k* with *excess*(*k* − 1) < 0 ≤ *excess*(*k*), so that
/// *s* rounded up is right to the last count, and the method of false position
/// in its Illinois form (M. Dowell and P. Jarratt, BIT 11 (1971), 168-174) finds *s* between
/// them.
pub(crate) fn count_quantile(n: f64, excess: impl Fn(f64) -> f64) -> Option<f64> {
    let at_zero = excess(0.0);
    if at_zero >= 0.0 {
        return (at_zero == 0.0).then_some(0.0);
    }
    let (mut low, mut high) = (0.0, n);
    while high - low > 1.0 {
        let middle = (0.5 * (low + high)).floor();
        if excess(middle) < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    let (below, k) = (low, high);
    let (mut f_low, mut f_high) = (excess(low), excess(high));
    let mut last = 0.0;
    for _ in 0..100 {
        let share = f_low / (f_low - f_high);
        // An end where the tail is 0 has no finite excess.
        let share = if share > 0.0 { share } else { 0.5 };
        let s = low + share * (high - low);
        let f = excess(s);
        if f.abs() <= 1e-15 || s <= low || high <= s {
            high = s;
            break;
        }
        // The value at an end that stays twice is halved.
        if f < 0.0 {
            f_high *= if last < 0.0 { 0.5 } else { 1.0 };
            (low, f_low) = (s, f);
        } else {
            f_low *= if last > 0.0 { 0.5 } else { 1.0 };
            (high, f_high) = (s, f);
        }
        last = f;
    }
    // Not at the count below, which would be rounded up to itself.
    Some(high.clamp(below + f64::EPSILON * k, k))
}
