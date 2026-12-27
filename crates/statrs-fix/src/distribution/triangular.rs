//! The triangular distribution's cdf, sf, quantile and density (findings 073, 074 and 296).

use super::ContinuousCDF;
use super::internal::BOOST;
use statrs::distribution::{Continuous, TriangularError};
use statrs::statistics::{Max, Min};

/// The triangular distribution, as `statrs::distribution::Triangular` but
/// with ratios and
/// roots in place of products that leave the range of `f64`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Triangular {
    min: f64,
    max: f64,
    mode: f64,
}

#[rustfmt::skip]
impl Triangular {
    /// A triangular distribution on `[min, max]` with the mode `mode`; an error if one is not
    /// finite, the mode lies outside or the ends are equal.
    pub fn new(min: f64, max: f64, mode: f64) -> Result<Triangular, TriangularError> {
        if !min.is_finite() {
            return Err(TriangularError::MinInvalid);
        }

        if !max.is_finite() {
            return Err(TriangularError::MaxInvalid);
        }

        if !mode.is_finite() {
            return Err(TriangularError::ModeInvalid);
        }

        if max < mode || mode < min {
            return Err(TriangularError::ModeOutOfRange);
        }

        if min == max {
            return Err(TriangularError::MinEqualsMax);
        }

        Ok(Triangular { min, max, mode })
    }
}

/// The probability below `x` for the support `[a, b]` with the mode `c`: below
/// the mode a product of two ratios of at most 1, which neither overflows nor
/// underflows before the result does; above it the part below the mode and the
/// rest, a sum without cancellation.
#[rustfmt::skip]
fn probability_below(x: f64, a: f64, b: f64, c: f64) -> f64 {
    if x <= a {
        return 0.0;
    }
    if x >= b {
        return 1.0;
    }
    // Halves, where the width overflows.
    let unit = if (b - a).is_finite() { 1.0 } else { 0.5 };
    let (x, a, b, c) = (unit * x, unit * a, unit * b, unit * c);
    let width = b - a;
    if x <= c {
        ((x - a) / width) * ((x - a) / (c - a))
    } else {
        (c - a) / width + ((x - c) / width) * (1.0 + (b - x) / (b - c))
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Triangular {
    fn cdf(&self, x: f64) -> f64 {
        probability_below(x, self.min, self.max, self.mode)
    }

    fn sf(&self, x: f64) -> f64 {
        // The mirror image, which is exact.
        probability_below(-x, -self.max, -self.min, -self.mode)
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("x must be in [0, 1]");
        }

        // Halves, where the width overflows.
        let unit = if (self.max - self.min).is_finite() {
            1.0
        } else {
            0.5
        };
        let (a, b, c) = (unit * self.min, unit * self.max, unit * self.mode);
        let width = b - a;
        // The distances of the quantile from both ends. The one that is a square
        // root comes from the roots of its factors, as their product can leave the
        // range of f64; the other from their sum, the width, without cancelling.
        let (from_a, from_b) = if p < (c - a) / width {
            let near = (c - a).sqrt() * width.sqrt() * p.sqrt();
            let rest = (b - c) + (c - a) * (1.0 - p);
            (near, rest / (1.0 + near / width))
        } else {
            let near = (b - c).sqrt() * width.sqrt() * (1.0 - p).sqrt();
            let rest = (c - a) + (b - c) * p;
            (rest / (1.0 + near / width), near)
        };
        if from_a <= from_b {
            (a + from_a) / unit
        } else {
            (b - from_b) / unit
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Triangular {
    fn min(&self) -> f64 {
        self.min
    }
}

#[rustfmt::skip]
impl Max<f64> for Triangular {
    fn max(&self) -> f64 {
        self.max
    }
}

#[rustfmt::skip]
impl Continuous<f64, f64> for Triangular {
    fn pdf(&self, x: f64) -> f64 {
        let (distance, side, half_range) = self.height(x);
        let ratio = distance / side;
        if ratio.is_normal() {
            ratio / half_range
        } else {
            BOOST * distance / side / half_range / BOOST
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        let value = self.pdf(x);
        if value.is_normal() {
            value.ln()
        } else {
            let (distance, side, half_range) = self.height(x);
            distance.ln() - side.ln() - half_range.ln()
        }
    }
}

#[rustfmt::skip]
impl Triangular {
    fn height(&self, x: f64) -> (f64, f64, f64) {
        // Differences of halves do not overflow.
        let unit = if (self.max - self.min).is_finite() {
            1.0
        } else {
            0.5
        };
        let minus = |a: f64, b: f64| unit * a - unit * b;
        let (distance, side) = if x < self.min || x > self.max || x.is_nan() {
            (0.0, 1.0)
        } else if x == self.mode {
            // The mode may be an end of the support.
            (1.0, 1.0)
        } else if x < self.mode {
            (minus(x, self.min), minus(self.mode, self.min))
        } else {
            (minus(self.max, x), minus(self.max, self.mode))
        };
        (distance, side, 0.5 / unit * minus(self.max, self.min))
    }
}
