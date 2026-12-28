//! `scirs2_stats::quantile_simd` and `quickselect_simd` with the fix. The
//! sort behind `quantiles_simd` and `gini_simd` takes the same `partition` and is not copied.

use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::{ArrayBase, DataMut, Ix1};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::simd_ops::SimdUnifiedOps;

/// SIMD-optimized quickselect algorithm for finding the k-th smallest element
///
/// This implementation uses SIMD operations for partitioning when beneficial.
#[rustfmt::skip]
pub fn quickselect_simd<F>(arr: &mut [F], k: usize) -> F
where
    F: Float + NumCast + SimdUnifiedOps + std::fmt::Display,
{
    if arr.len() == 1 {
        return arr[0];
    }

    let mut left = 0;
    let mut right = arr.len() - 1;

    while left < right {
        let pivot_idx = partition(arr, left, right);

        if k == pivot_idx {
            return arr[k];
        } else if k < pivot_idx {
            right = pivot_idx - 1;
        } else {
            left = pivot_idx + 1;
        }
    }

    arr[k]
}

/// Partitions `arr[left..=right]` around the median of its first, middle and last value, and returns the index at which
/// that value ends up: nothing before it is larger, and nothing behind it is smaller.
#[rustfmt::skip]
fn partition<F: Float>(arr: &mut [F], left: usize, right: usize) -> usize {
    // The pivot waits at the right end.
    let mid = left + (right - left) / 2;
    if arr[mid] < arr[left] {
        arr.swap(mid, left);
    }
    if arr[right] < arr[left] {
        arr.swap(right, left);
    }
    if arr[mid] < arr[right] {
        arr.swap(mid, right);
    }
    let pivot = arr[right];

    // Both scans stop at values equal to the pivot, which keeps the parts balanced where values repeat.
    let (mut i, mut j) = (left, right);
    loop {
        while arr[i] < pivot {
            i += 1;
        }
        while j > i {
            j -= 1;
            if arr[j] <= pivot {
                break;
            }
        }
        if i >= j {
            break;
        }
        arr.swap(i, j);
        i += 1;
    }
    arr.swap(i, right);
    i
}

/// How a quantile between two values of the sample is chosen, by the names NumPy gives the methods.
#[derive(Clone, Copy)]
#[rustfmt::skip]
pub(crate) enum Interpolation {
    Linear,
    Lower,
    Higher,
    Midpoint,
    Nearest,
}

#[rustfmt::skip]
impl Interpolation {
    pub(crate) fn new(name: &str) -> Option<Self> {
        match name {
            "linear" => Some(Interpolation::Linear),
            "lower" => Some(Interpolation::Lower),
            "higher" => Some(Interpolation::Higher),
            "midpoint" => Some(Interpolation::Midpoint),
            "nearest" => Some(Interpolation::Nearest),
            _ => None,
        }
    }

    /// As [`new`](Self::new), with an error for an unknown name.
    pub(crate) fn named(name: &str) -> StatsResult<Self> {
        Self::new(name).ok_or_else(|| {
            StatsError::invalid_argument(format!("Unknown interpolation method: {}", name))
        })
    }

    /// The weight of the upper one of the two neighbours of a position that lies `fraction` behind the
    /// value with the index `index`.
    fn weight<F: Float>(self, index: usize, fraction: F) -> F {
        let half = F::one() / (F::one() + F::one());
        let upper = match self {
            Interpolation::Linear => return fraction,
            Interpolation::Midpoint if fraction > F::zero() => return half,
            Interpolation::Midpoint | Interpolation::Lower => false,
            Interpolation::Higher => fraction > F::zero(),
            // Halfway the neighbour with the even index, as NumPy does.
            Interpolation::Nearest => fraction > half || (fraction == half && index % 2 == 1),
        };
        if upper {
            F::one()
        } else {
            F::zero()
        }
    }
}

/// The value between `lower` and `upper` for the `weight` of `upper`.
#[rustfmt::skip]
fn between<F: Float>(lower: F, upper: F, weight: F) -> F {
    if weight == F::zero() {
        lower
    } else if weight == F::one() {
        upper
    } else {
        lower + weight * (upper - lower)
    }
}

/// The distance between the quartiles of a sample of `n` values, given its order statistics
/// `value(0) <= value(1) <= ...`.
///
/// It is formed from differences of the values: rounding each quartile to a number of the size of the data
/// first costs digits for data far from 0.
#[rustfmt::skip]
pub(crate) fn quartile_range<F: Float>(
    n: usize,
    method: Interpolation,
    mut value: impl FnMut(usize) -> F,
) -> F {
    // The quartiles lie at (n - 1) / 4 and 3 (n - 1) / 4.
    let mut quartile = |quarters: usize| {
        let (index, rest) = (quarters / 4, quarters % 4);
        let two = F::one() + F::one();
        let fraction = [F::zero(), F::one(), two, two + F::one()][rest] / (two * two);
        let lower = value(index);
        let upper = if rest == 0 { lower } else { value(index + 1) };
        (lower, upper, method.weight(index, fraction))
    };
    let (a, b, first) = quartile(n - 1);
    let (c, d, third) = quartile(3 * (n - 1));
    let range = |unit: F| {
        let [a, b, c, d] = [a, b, c, d].map(|v| v / unit);
        ((c - a) + (third * (d - c) - first * (b - a))) * unit
    };
    let plain = range(F::one());
    if plain.is_finite() {
        plain
    } else {
        // A difference may have overflowed where the range does not.
        let two = F::one() + F::one();
        range(two * two)
    }
}

/// SIMD-optimized quantile computation
///
/// Computes the q-th quantile of the input array using SIMD-accelerated
/// selection algorithms when beneficial.
///
/// # Arguments
///
/// * `x` - Input array (will be modified)
/// * `q` - Quantile to compute (0.0 to 1.0)
/// * `method` - Interpolation method ("linear", "lower", "higher", "midpoint", "nearest")
///
/// # Returns
///
/// The q-th quantile of the input data
#[rustfmt::skip]
pub fn quantile_simd<F, D>(x: &mut ArrayBase<D, Ix1>, q: F, method: &str) -> StatsResult<F>
where
    F: Float + NumCast + SimdUnifiedOps + std::fmt::Display,
    D: DataMut<Elem = F>,
{
    let n = x.len();
    if n == 0 {
        return Err(StatsError::invalid_argument(
            "Cannot compute quantile of empty array",
        ));
    }

    if q < F::zero() || q > F::one() {
        return Err(StatsError::invalid_argument(
            "Quantile must be between 0 and 1",
        ));
    }

    // A value that is no number has no place in the order.
    if x.iter().any(|v| v.is_nan()) {
        return Ok(F::nan());
    }

    // Special cases
    if n == 1 {
        return Ok(x[0]);
    }
    if q == F::zero() {
        return Ok(*x
            .iter()
            .min_by(|a, b| a.partial_cmp(b).expect("Operation failed"))
            .expect("Operation failed"));
    }
    if q == F::one() {
        return Ok(*x
            .iter()
            .max_by(|a, b| a.partial_cmp(b).expect("Operation failed"))
            .expect("Operation failed"));
    }

    // Get mutable slice for in-place operations
    let data = x.as_slice_mut().expect("Operation failed");

    // Calculate the exact position
    let pos = q * F::from(n - 1).expect("Failed to convert to float");
    let lower_idx = pos.floor().to_usize().expect("Operation failed");
    let upper_idx = pos.ceil().to_usize().expect("Operation failed");
    let fraction = pos - pos.floor();

    // Use quickselect to find the required elements
    let weight = Interpolation::named(method)?.weight(lower_idx, fraction);
    let lower_val = quickselect_simd(data, lower_idx);
    let upper_val = quickselect_simd(data, upper_idx);
    Ok(between(lower_val, upper_val, weight))
}
