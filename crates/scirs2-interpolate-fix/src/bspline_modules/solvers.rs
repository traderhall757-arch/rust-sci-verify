//! `scirs2_interpolate`'s least-squares solver for weights of very different size.

mod entry;

pub(crate) use entry::solve_banded_least_squares_givens;

use super::twofold::Twofold;
use entry::check_rank;
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_core::numeric::Float;
use scirs2_interpolate::error::{InterpolateError, InterpolateResult};
use std::fmt::Debug;

/// [`rotate_banded`] with twice the working precision.
#[rustfmt::skip]
fn rotate_banded_twofold<T>(
    n: usize,
    offsets: &[usize],
    values: &Array2<T>,
    rhs: &[T],
) -> InterpolateResult<Array1<T>>
where
    T: Float + Debug,
{
    let width = values.ncols();
    if rhs.len() != offsets.len() {
        return Err(InterpolateError::invalid_input(
            "banded least squares: the right-hand side does not match the rows".to_string(),
        ));
    }
    let zero = Twofold::new(T::zero());
    let mut r = Array2::from_elem((n, width), zero);
    let mut z = vec![zero; n];

    for (i, &off) in offsets.iter().enumerate() {
        if off + width > n || (i > 0 && off < offsets[i - 1]) {
            return Err(InterpolateError::invalid_input(
                "banded least squares: row offsets out of range or not sorted".to_string(),
            ));
        }
        let mut row: Vec<_> = values.row(i).iter().map(|&v| Twofold::new(v)).collect();
        let mut b = Twofold::new(rhs[i]);
        for p in 0..width {
            if row[p].is_zero() {
                continue;
            }
            let col = off + p;
            let d = r[[col, 0]].hypot(row[p]);
            let c = r[[col, 0]].div(d);
            let s = row[p].div(d);
            r[[col, 0]] = d;
            for q in 1..(width - p) {
                let (rv, xv) = (r[[col, q]], row[p + q]);
                r[[col, q]] = c.mul(rv).add(s.mul(xv));
                row[p + q] = c.mul(xv).sub(s.mul(rv));
            }
            let zv = z[col];
            z[col] = c.mul(zv).add(s.mul(b));
            b = c.mul(b).sub(s.mul(zv));
        }
    }
    check_rank(offsets.len(), (0..n).map(|j| r[[j, 0]].round()).collect())?;

    let mut c = vec![zero; n];
    for j in (0..n).rev() {
        let mut sum = z[j];
        for q in 1..width.min(n - j) {
            sum = sum.sub(r[[j, q]].mul(c[j + q]));
        }
        c[j] = sum.div(r[[j, 0]]);
    }
    Ok(c.into_iter().map(Twofold::round).collect())
}
