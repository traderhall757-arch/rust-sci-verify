//! `lfilter_zi_dyn` with the fix.

use core::iter::Sum;
use core::ops::SubAssign;

use nalgebra::{DMatrix, RealField, Scalar};
use num_traits::{One, Zero};

use crate::linalg::companion_dyn;

/// The state of the filter `b`, `a` in the steady state of its step response
/// (`scipy.signal.lfilter_zi`), one value fewer than the filter's length:
/// none for a pure gain.
///
/// Within 5e-15 of the reference on `lfilter_zi`, relative to
/// max(|value|, scale).
///
/// # Panics
///
/// If `b` and `a` have different lengths or every `a` is 0.
#[rustfmt::skip]
pub fn lfilter_zi_dyn<F>(b: &[F], a: &[F]) -> Vec<F>
where
    F: RealField + Copy + PartialEq + Scalar + Zero + One + Sum + SubAssign,
{
    assert!(b.len() == a.len());
    let m = b.len();

    let ai0 = a
        .iter()
        .enumerate()
        .find(|(_, ai)| **ai != F::zero())
        .expect("There must be at least one nonzero `a` coefficient.")
        .0;

    if m == 1 {
        return Vec::new();
    }

    // Mormalize to a[0] == 1
    let mut a = a.iter().skip(ai0).cloned().collect::<Vec<_>>();
    let mut b = b.to_vec();
    let a0 = a[0];
    if a0 != F::one() {
        a = a.iter_mut().map(|xi| *xi / a0).collect();
        b = b.iter_mut().map(|xi| *xi / a0).collect();
    }

    // Pad with zeros to match length
    while a.len() < m {
        a.push(F::zero());
    }

    // Solve zi = A*zi + B
    let mut compa: DMatrix<_> = companion_dyn(a.iter(), m);
    compa.transpose_mut();
    let i_minus_a = DMatrix::from_diagonal_element(m - 1, m - 1, F::one()) - compa;
    let mut zi = vec![F::zero(); m - 1];
    let b0 = b[0];
    let bsum = b
        .iter()
        .skip(1)
        .zip(a.iter().skip(1))
        .map(|(bi, ai)| *bi - *ai * b0)
        .sum::<F>();
    let z0 = bsum / i_minus_a.column(0).sum();
    zi[0] = z0;

    let mut asum = F::one();
    let mut csum = F::zero();
    let b0 = b[0];
    for ((zik, ak), bk) in zi.iter_mut().zip(&a).zip(&b).skip(1) {
        asum += *ak;
        csum += *bk - *ak * b0;
        *zik = asum * z0 - csum;
    }

    zi
}
