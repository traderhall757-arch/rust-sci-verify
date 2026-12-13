//! Student's t distribution's cdf and sf on the patched `beta_reg`, with
//! both of its arguments unrounded (finding 010).

use crate::function::beta;
use statrs::distribution::{ContinuousCDF, StudentsTError};
use statrs::statistics::{Max, Min};

/// Student's t distribution, as `statrs::distribution::StudentsT` but with the
/// patched `beta_reg` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct StudentsT {
    location: f64,
    scale: f64,
    freedom: f64,
}

#[rustfmt::skip]
impl StudentsT {
    /// A Student's t distribution with location `location`, scale `scale` and
    /// `freedom` degrees of freedom; an error if a parameter is NaN or the scale
    /// or the degrees of freedom are not positive.
    pub fn new(location: f64, scale: f64, freedom: f64) -> Result<StudentsT, StudentsTError> {
        if location.is_nan() {
            return Err(StudentsTError::LocationInvalid);
        }

        if scale.is_nan() || scale <= 0.0 {
            return Err(StudentsTError::ScaleInvalid);
        }

        if freedom.is_nan() || freedom <= 0.0 {
            return Err(StudentsTError::FreedomInvalid);
        }

        Ok(StudentsT {
            location,
            scale,
            freedom,
        })
    }
}

/// `I_h(v / 2, 1 / 2)` with `h = v / (v + k^2)` for finite `v > 0`: twice
/// the probability beyond `|k|` of the standard t distribution.
///
/// `h` and `1 - h = k^2 / (v + k^2)` are both passed to the incomplete
/// beta function, so neither is formed as 1 minus the other (which loses
/// every digit of `1 - h` for `k^2` below about `1e-16 v`). Far in the
/// tails, where `h = (sqrt(v) / |k|)^2` can underflow and `k^2` can
/// overflow (`|k| > 1.34e154`), `beta::beta_reg_small_x` takes `sqrt(v)`
/// and `|k|` themselves.
#[rustfmt::skip]
fn tail_beta_reg(freedom: f64, k: f64) -> f64 {
    let a = freedom / 2.0;
    let (root, size) = (freedom.sqrt(), k.abs());
    if let Some(i) = beta::beta_reg_small_x(a, 0.5, root, size) {
        return i;
    }
    let k2 = k * k;
    let sum = freedom + k2;
    let (h, g) = if sum.is_finite() {
        (freedom / sum, k2 / sum)
    } else {
        let q = (root / size) * (root / size);
        (q / (1.0 + q), 1.0 / (1.0 + q))
    };
    beta::beta_reg_xy(a, 0.5, h, g).0
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for StudentsT {
    fn cdf(&self, x: f64) -> f64 {
        if self.freedom.is_infinite() {
            super::normal::cdf_unchecked(x, self.location, self.scale)
        } else {
            let k = (x - self.location) / self.scale;
            let ib = 0.5 * tail_beta_reg(self.freedom, k);
            if x <= self.location { ib } else { 1.0 - ib }
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if self.freedom.is_infinite() {
            super::normal::sf_unchecked(x, self.location, self.scale)
        } else {
            let k = (x - self.location) / self.scale;
            let ib = 0.5 * tail_beta_reg(self.freedom, k);
            if x <= self.location { 1.0 - ib } else { ib }
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for StudentsT {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

#[rustfmt::skip]
impl Max<f64> for StudentsT {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
