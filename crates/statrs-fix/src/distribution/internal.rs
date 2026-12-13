//! The bisection over whole numbers behind the default `inverse_cdf`, and the
//! Stirling remainder, deviance and two-sum behind the binomial pmf.

use num_traits::Num;

/// The smallest `k` in `(lb, ub]` with `reached(k)` (fix 0005); `ub` when
/// no smaller count is reached. The midpoint never leaves the range of `K`.
#[rustfmt::skip]
pub(crate) fn integral_search<K: Num + Ord + Clone>(
    reached: impl Fn(&K) -> bool,
    lb: K,
    ub: K,
) -> K {
    let two = K::one() + K::one();
    let mut lb = lb;
    let mut ub = ub;
    while lb.clone() + K::one() < ub {
        let mid = lb.clone() / two.clone()
            + ub.clone() / two.clone()
            + (lb.clone() % two.clone() + ub.clone() % two.clone()) / two.clone();
        if reached(&mid) {
            ub = mid;
        } else {
            lb = mid;
        }
    }
    ub
}

/// The smallest `k` in `min..=max` with `reached(k)` (fix 0005), or `max`:
/// doubling from 2 (capped at `max`) brackets it for [`integral_search`].
#[rustfmt::skip]
pub(crate) fn integral_quantile<K: Num + Ord + Clone>(
    reached: impl Fn(&K) -> bool,
    min: K,
    max: K,
) -> K {
    if reached(&min) {
        return min;
    }
    let two = K::one() + K::one();
    let mut lb = min.clone();
    let mut ub = two.clone().clamp(min, max.clone());
    while ub < max && !reached(&ub) {
        lb = ub.clone();
        ub = if ub > max.clone() / two.clone() {
            max.clone()
        } else {
            ub * two.clone()
        };
    }
    integral_search(reached, lb, ub)
}

/// delta(k) = ln(k!) - ln(sqrt(2 pi k) (k / e)^k) for k = 1 to 15, from
/// mpmath at 60 digits (Loader 2000).
#[rustfmt::skip]
const STIRLING_REMAINDER: [f64; 15] = [
    0.08106146679532726,
    0.0413406959554093,
    0.02767792568499834,
    0.020790672103765093,
    0.016644691189821193,
    0.013876128823070748,
    0.01189670994589177,
    0.010411265261972096,
    0.009255462182712733,
    0.00833056343336287,
    0.007573675487951841,
    0.00694284010720953,
    0.006408994188004207,
    0.0059513701127588475,
    0.005554733551962801,
];

/// The remainder delta(k) of Stirling's formula for a whole k >= 1: the table,
/// then the asymptotic series DLMF 5.11.1 (six terms).
#[rustfmt::skip]
pub(crate) fn stirling_remainder(k: f64) -> f64 {
    if k <= 15.0 {
        return STIRLING_REMAINDER[k as usize - 1];
    }
    let u = 1.0 / (k * k);
    (1.0 / 12.0
        - u * (1.0 / 360.0
            - u * (1.0 / 1260.0
                - u * (1.0 / 1680.0 - u * (1.0 / 1188.0 - u * (691.0 / 360360.0))))))
        / k
}
/// a + b as the rounded sum and its exact error (Knuth, TAOCP vol. 2, 4.2.2
/// Theorem B).
#[rustfmt::skip]
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let b_part = s - a;
    (s, (a - (s - b_part)) + (b - b_part))
}
/// The deviance D(x, m) = x ln(x / m) + m - x as a pair of doubles, for m and
/// d = m - x given as pairs: the series in v = d / (m + x) (DLMF 4.6.4) for
/// |v| < 1/2, otherwise x ln(x / m) + d (Loader 2000).
#[rustfmt::skip]
pub(crate) fn deviance(x: f64, m: (f64, f64), d: (f64, f64)) -> (f64, f64) {
    let (s, s_err) = two_sum(m.0, x);
    let (s, s_lo) = two_sum(s, s_err + m.1);
    let v = d.0 / s;
    if v.abs() < 0.5 {
        // d / (m + x) = v + v_lo.
        let v_lo = ((-v).mul_add(s, d.0) + d.1 - v * s_lo) / s;
        let dv = d.0 * v;
        let dv_lo = d.0.mul_add(v, -dv) + d.0 * v_lo + d.1 * v;
        let v2 = v * v;
        let mut term = 2.0 * x * v;
        let mut sum = 0.0;
        let mut j = 3.0;
        loop {
            term *= v2;
            let next = sum + term / j;
            if next == sum {
                break;
            }
            sum = next;
            j += 2.0;
        }
        let (hi, lo) = two_sum(dv, -sum);
        return (hi, lo + dv_lo);
    }
    let ratio = x / m.0;
    let (ln_ratio, ratio_lo) = if ratio.is_finite() {
        // x / m = ratio (1 + ratio_lo).
        (
            ratio.ln(),
            ((-ratio).mul_add(m.0, x) - ratio * m.1) / (ratio * m.0),
        )
    } else {
        (x.ln() - m.0.ln(), 0.0)
    };
    let prod = x * ln_ratio;
    let prod_lo = x.mul_add(ln_ratio, -prod) + x * ratio_lo;
    let (hi, lo) = two_sum(prod, d.0);
    (hi, lo + prod_lo + d.1)
}
