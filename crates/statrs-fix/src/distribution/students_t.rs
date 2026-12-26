//! Student's t distribution's cdf and sf on the patched `beta_reg`, both arguments unrounded (finding 010),
//! its quantile without cancellation (011) and its density at every finite df (083, 163).

use super::internal::{self, SplitDensity};
use crate::function::beta;
use core::f64::consts as f64_consts;
use statrs::distribution::{Continuous, ContinuousCDF, StudentsTError};
use statrs::function::erf;
use statrs::statistics::{Distribution, Max, Min};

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

// Part 122 of the project (patch 0003); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// Verified accuracy: against mpmath, for location 0 and scale 1, a relative
/// error of at most 2e-13 for `pdf` and 1e-14 for `ln_pdf` over the whole range
/// of `f64`; 4e-13 for `pdf` at other locations and scales.
#[rustfmt::skip]
impl Continuous<f64, f64> for StudentsT {
    fn pdf(&self, x: f64) -> f64 {
        if x.is_infinite() {
            0.0
        } else if self.freedom.is_infinite() {
            super::normal::pdf_unchecked(x, self.location, self.scale)
        } else {
            density_split(self.freedom, x - self.location, self.scale).value()
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if x.is_infinite() {
            f64::NEG_INFINITY
        } else if self.freedom.is_infinite() {
            super::normal::ln_pdf_unchecked(x, self.location, self.scale)
        } else {
            density_split(self.freedom, x - self.location, self.scale).ln()
        }
    }
}

/// The density at the distance `d` from the location, for a finite
/// `v = freedom`. With `k = d / scale` it is `c exp(-e) / scale`,
///
/// `c = 1 / (sqrt(v) B(v / 2, 1 / 2))`, `e = (v + 1) / 2 ln(1 + k^2 / v)`
///
/// (DLMF 5.12.1 for the ratio of the gamma functions). `beta::beta` forms
/// `c` without the difference of `ln_gamma((v + 1) / 2)` and `ln_gamma(v / 2)`,
/// whose rounding errors grow with `v`, and `ln_1p` keeps the digits of a
/// small `k^2 / v`, so no switch to the normal density is needed. `e` magnifies
/// the rounding errors of `k^2`, of its quotient and of `v + 1` by up to 745, so
/// they are put back.
#[rustfmt::skip]
fn density_split(v: f64, d: f64, scale: f64) -> SplitDensity {
    let c = if v < 1e-17 {
        // B(v / 2, 1 / 2) is 2 / v to rounding, and can overflow.
        0.5 * v.sqrt()
    } else {
        1.0 / (v.sqrt() * beta::beta(0.5 * v, 0.5))
    };
    let k = d / scale;
    let k2 = k * k;
    let (w, w_lo) = if (1e-290..=1e300).contains(&k2) {
        let u = k2 / v;
        let u_lo = ((-u).mul_add(v, k2) + k.mul_add(k, -k2)) / v;
        (u.ln_1p(), u_lo / (1.0 + u))
    } else {
        // k^2 can overflow or lose its digits: k / sqrt(v) first.
        let root = k.abs() / v.sqrt();
        ((root * root).ln_1p(), 0.0)
    };
    let (w, w_lo) = if w.is_finite() {
        (w, w_lo)
    } else {
        // ln(1 + k^2 / v) = ln(k^2 / v) to rounding.
        (2.0 * (d.abs().ln() - scale.ln()) - v.ln(), 0.0)
    };
    let (n, n_lo) = internal::two_sum(v, 1.0);
    let (h, h_lo) = (0.5 * n, 0.5 * n_lo);
    let e = h * w;
    let e_lo = h.mul_add(w, -e) + h_lo * w + h * w_lo;
    SplitDensity {
        factor: c / scale,
        ln_factor: c.ln() - scale.ln(),
        exponent: internal::normalize(e, e_lo),
    }
}

// Part 123 of the project.

/// Verified accuracy: against mpmath, a relative error of at most 4e-16 for the
/// variance and the standard deviation over the whole range of `f64`; infinite or 0
/// only where the true value is out of that range. `mean` and `skewness` are
/// unchanged.
#[rustfmt::skip]
impl Distribution<f64> for StudentsT {
    fn mean(&self) -> Option<f64> {
        if self.freedom <= 1.0 {
            None
        } else {
            Some(self.location)
        }
    }

    fn variance(&self) -> Option<f64> {
        if self.freedom.is_infinite() {
            Some(self.scale * self.scale)
        } else if self.freedom > 2.0 {
            // In this order no intermediate result overflows or underflows
            // unless the variance does.
            Some(self.scale * (self.freedom / (self.freedom - 2.0)) * self.scale)
        } else {
            None
        }
    }

    fn std_dev(&self) -> Option<f64> {
        if self.freedom.is_infinite() {
            Some(self.scale)
        } else if self.freedom > 2.0 {
            Some(self.scale * (self.freedom / (self.freedom - 2.0)).sqrt())
        } else {
            None
        }
    }

    fn skewness(&self) -> Option<f64> {
        if self.freedom <= 3.0 { None } else { Some(0.0) }
    }
}
