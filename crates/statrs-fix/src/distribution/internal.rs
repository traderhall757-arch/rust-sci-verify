//! The bisection over whole numbers behind the default `inverse_cdf`.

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
