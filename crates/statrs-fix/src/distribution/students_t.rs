//! Student's t distribution's cdf and sf on the patched `beta_reg`, with
//! both of its arguments unrounded (finding 010), and its quantile from the
//! patched `inv_beta_reg_odds` without cancellation (finding 011).

use crate::function::beta;
use core::f64::consts as f64_consts;
use statrs::distribution::{ContinuousCDF, StudentsTError};
use statrs::function::erf;
use statrs::statistics::{Max, Min};

/// Student's t distribution, as `statrs::distribution::StudentsT` but with the
/// patched `beta_reg` in its `cdf` and `sf` and the patched quantile.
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

    fn inverse_cdf(&self, x: f64) -> f64 {
        // first calculate inverse_cdf for normal Student's T
        assert!((0.0..=1.0).contains(&x));
        if self.freedom.is_infinite() {
            // the normal quantile, as in `Normal::inverse_cdf`
            return self.location - self.scale * f64_consts::SQRT_2 * erf::erfc_inv(2.0 * x);
        }
        // With z = I^{-1}_{2 min(x, 1 - x)}(df / 2, 1 / 2), |t| = sqrt(df (1 - z) / z).
        // The solver returns z, 1 - z and ln(z / (1 - z)) to full relative
        // accuracy, so 1 - z is never formed by subtraction, and where z
        // or 1 - z underflows |t| comes from the logarithm.
        let x1 = if x >= 0.5 { 1.0 - x } else { x };
        let (z, y, s) = beta::inv_beta_reg_odds(0.5 * self.freedom, 0.5, 2.0 * x1);
        let size = if z >= f64::MIN_POSITIVE && y >= f64::MIN_POSITIVE {
            self.freedom.sqrt() * (y / z).sqrt()
        } else {
            (0.5 * (self.freedom.ln() - s)).exp()
        };
        let y = if x >= 0.5 { size } else { -size };
        // generalised Student's T is related to normal Student's T by `Y = μ + σ X`
        // where `X` is distributed as Student's T, so this result has to be scaled and shifted back
        // formally: F_Y(t) = P(Y <= t) = P(X <= (t - μ) / σ) = F_X((t - μ) / σ)
        // F_Y^{-1}(p) = inf { t' | F_Y(t') >= p } = inf { t' = μ + σ t | F_X((t' - μ) / σ) >= p }
        // because scale is positive: loc + scale * t is strictly monotonic function
        // = μ + σ inf { t | F_X(t) >= p } = μ + σ F_X^{-1}(p)
        self.location + self.scale * y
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
