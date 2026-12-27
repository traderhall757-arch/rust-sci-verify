//! The Gumbel distribution's cdf, sf, quantile and density (findings 042, 043 and 292).

use super::ContinuousCDF;
use super::internal::{SplitDensity, standardize, two_sum};
use core::f64::consts::E;
use statrs::distribution::{Continuous, GumbelError};
use statrs::statistics::{Max, Min};

/// The Gumbel distribution, as `statrs::distribution::Gumbel` but
/// with a standardized
/// argument that does not overflow and a quantile that does not cancel next to `1 / e`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Gumbel {
    location: f64,
    scale: f64,
}

#[rustfmt::skip]
impl Gumbel {
    /// A Gumbel distribution with location `location` and scale `scale`; an error if the
    /// location is NaN or the scale is not positive.
    pub fn new(location: f64, scale: f64) -> Result<Self, GumbelError> {
        if location.is_nan() {
            return Err(GumbelError::LocationInvalid);
        }

        if scale.is_nan() || scale <= 0.0 {
            return Err(GumbelError::ScaleInvalid);
        }

        Ok(Self { location, scale })
    }
}

/// `e` less the `f64` nearest to it.
#[rustfmt::skip]
const E_LO: f64 = 1.4456468917292502e-16;

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Gumbel {
    fn cdf(&self, x: f64) -> f64 {
        let (z, z_lo) = standardize(x, self.location, self.scale);
        let w = (-z).exp();
        let value = (-w).exp();
        // The condition number in z is w |z|, up to 4,600.
        if value > 0.0 {
            value * (1.0 + w * z_lo)
        } else {
            value
        }
    }

    fn sf(&self, x: f64) -> f64 {
        let (z, z_lo) = standardize(x, self.location, self.scale);
        -(-(-z).exp() * (1.0 - z_lo)).exp_m1()
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if p <= 0.0 {
            f64::NEG_INFINITY
        } else if p >= 1.0 {
            f64::INFINITY
        } else {
            // Next to p = 1 / e, ln(-ln(p)) = ln(1 - ln(e p)) with e p - 1 from
            // e in two doubles, as ln p is close to -1.
            let product = p * E;
            let ln_ln = if (0.75..=1.25).contains(&product) {
                let rest = p.mul_add(E, -product) + p * E_LO;
                (-((product - 1.0) + rest).ln_1p()).ln_1p()
            } else {
                (-(p.ln())).ln()
            };
            // One rounding, and no overflow where the sum does not.
            (-self.scale).mul_add(ln_ln, self.location)
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Gumbel {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

#[rustfmt::skip]
impl Max<f64> for Gumbel {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

#[rustfmt::skip]
impl Continuous<f64, f64> for Gumbel {
    fn pdf(&self, x: f64) -> f64 {
        self.density_split(x).value()
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        self.density_split(x).ln_of_value()
    }
}

#[rustfmt::skip]
impl Gumbel {
    fn density_split(&self, x: f64) -> SplitDensity {
        let (z, z_lo) = standardize(x, self.location, self.scale);
        let w = (-z).exp();
        let (e, e_lo) = two_sum(z, w);
        let exponent = if w.is_infinite() {
            (f64::INFINITY, 0.0)
        } else {
            (e, e_lo + z_lo * (1.0 - w))
        };
        SplitDensity::new(1.0, self.scale, exponent)
    }
}
