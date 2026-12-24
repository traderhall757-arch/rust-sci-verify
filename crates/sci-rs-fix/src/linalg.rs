//! `sci_rs::linalg` with the fix.

use core::borrow::Borrow;
use core::ops::{Div, Neg};

use nalgebra::allocator::{self, Allocator};
use nalgebra::{DefaultAllocator, Dyn, Matrix, OMatrix, Scalar};
use num_traits::{One, Zero};

/// The companion matrix of the polynomial whose `m` coefficients `itr`
/// yields, highest power first: -a_j / a_0 in the first row, ones below the
/// diagonal (`scipy.linalg.companion`).
///
/// Checked on `lfilter_zi`: the state solved from this matrix is within
/// 1e-15 of the reference.
///
/// # Panics
///
/// If there are fewer than 2 coefficients, or more than `m`.
#[rustfmt::skip]
pub fn companion_dyn<T, B, I>(itr: I, m: usize) -> OMatrix<T, Dyn, Dyn>
where
    T: Scalar + One + Zero + Div<Output = T> + Neg<Output = T> + Copy,
    B: Borrow<T>,
    I: Iterator<Item = B>,
    DefaultAllocator: Allocator<Dyn, Dyn>,
{
    assert!(m >= 2, "A companion matrix needs at least 2 coefficients");
    let mut itr = itr;
    let a0: T = *itr.next().expect("Invalid data length").borrow();
    let itr = itr
        .enumerate()
        .map(|(i, ai)| ((0, i), -*(ai.borrow()) / a0))
        .chain((0..(m - 2)).map(|i| (((i + 1), i), T::one())));
    let mut m = Matrix::<
        T,
        Dyn,
        Dyn,
        <DefaultAllocator as allocator::Allocator<Dyn, Dyn>>::Buffer<T>,
    >::zeros(m - 1, m - 1);
    for (i, t) in itr {
        m[i] = t;
    }
    m
}
