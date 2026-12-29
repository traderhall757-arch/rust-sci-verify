//! Written here, not copied: what the patch leaves as it is of the PCHIP curve, without upstream's numbers
//! of extended range. Values inside the data are scirs2-interpolate's own.

use scirs2_core::ndarray::{Array1, ArrayView1};
use scirs2_core::numeric::{Float, FromPrimitive};
use scirs2_interpolate::error::{InterpolateError, InterpolateResult};
use scirs2_interpolate::interp1d::pchip as release;
use std::fmt::Debug;

pub use release::PchipExtrapolateMode;

/// scirs2-interpolate's `PchipInterpolator`
#[derive(Debug, Clone)]
pub struct PchipInterpolator<F: Float> {
    pub(super) x: Array1<F>,
    pub(super) y: Array1<F>,
    pub(super) pieces: Pieces<F>,
    pub(super) extrapolate: bool,
    pub(super) extrapolate_mode: PchipExtrapolateMode,
}

impl<F: Float + FromPrimitive + Debug> PchipInterpolator<F> {
    /// The curve through the points, whose abscissae increase.
    ///
    /// # Errors
    ///
    /// Those of scirs2-interpolate.
    pub fn new(x: &ArrayView1<F>, y: &ArrayView1<F>, extrapolate: bool) -> InterpolateResult<Self> {
        Ok(Self {
            pieces: Pieces {
                inside: release::PchipInterpolator::new(x, y, false)?,
                slopes: slopes(x, y),
            },
            x: x.to_owned(),
            y: y.to_owned(),
            extrapolate,
            extrapolate_mode: PchipExtrapolateMode::Linear,
        })
    }

    /// The same curve, continued in another way.
    #[must_use]
    pub fn with_extrapolate_mode(mut self, mode: PchipExtrapolateMode) -> Self {
        self.extrapolate_mode = mode;
        self
    }

    pub(super) fn segment(&self, index: usize) -> Segment<F> {
        Segment {
            index,
            xl: self.x[index],
            xr: self.x[index + 1],
            yl: self.y[index],
            yr: self.y[index + 1],
        }
    }
}

/// The cubics between the points
#[derive(Debug, Clone)]
pub(super) struct Pieces<F: Float> {
    inside: release::PchipInterpolator<F>,
    /// The derivatives at the points
    slopes: Vec<F>,
}

impl<F: Float + FromPrimitive + Debug> Pieces<F> {
    /// The derivative at the first or at the last point.
    pub(super) fn end_slope(&self, right: bool) -> F {
        self.slopes[if right { self.slopes.len() - 1 } else { 0 }]
    }

    /// The value of one piece.
    pub(super) fn value(&self, form: Form, part: &Segment<F>, Point::At(x): Point<F>) -> F {
        if form == Form::Basis {
            return self.inside.evaluate(x).unwrap_or_else(|_| F::nan());
        }
        let width = part.xr - part.xl;
        let u = (x - part.xl) / width;
        let [a, b] = [0, 1].map(|end| self.slopes[part.index + end] * width);
        let rise = part.yr - part.yl;
        let q2 = whole::<F>(3) * rise - whole::<F>(2) * a - b;
        let q3 = a + b - whole::<F>(2) * rise;
        part.yl + u * (a + u * (q2 + u * q3))
    }
}

/// The way of forming the value: from the values and slopes with the basis functions, or as a polynomial.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Form {
    Basis,
    Power,
}

/// The points at both ends of a piece
pub(super) struct Segment<F> {
    index: usize,
    xl: F,
    xr: F,
    yl: F,
    yr: F,
}

pub(super) enum Point<F> {
    At(F),
}

fn whole<F: Float>(n: u8) -> F {
    F::from(n).expect("a small number")
}

/// The derivatives at the points: between two pieces the harmonic mean of F. N. Fritsch and J. Butland,
/// SIAM J. Sci. Stat. Comput. 5 (1984) 300-304, at the ends the three-point formula that C. Moler limits in
/// Numerical Computing with MATLAB, SIAM 2004, section 3.4.
fn slopes<F: Float>(x: &ArrayView1<F>, y: &ArrayView1<F>) -> Vec<F> {
    let pieces = x.len() - 1;
    let h: Vec<F> = (0..pieces).map(|i| x[i + 1] - x[i]).collect();
    let rise: Vec<F> = (0..pieces).map(|i| (y[i + 1] - y[i]) / h[i]).collect();
    if pieces == 1 {
        return vec![rise[0]; 2];
    }
    let two = whole::<F>(2);
    let end = |i: usize, next: usize| {
        let d = ((two * h[i] + h[next]) * rise[i] - h[i] * rise[next]) / (h[i] + h[next]);
        let limit = whole::<F>(3) * rise[i];
        if !same_sign(d, rise[i]) {
            F::zero()
        } else if !same_sign(rise[i], rise[next]) && d.abs() > limit.abs() {
            limit
        } else {
            d
        }
    };
    let mut out = vec![end(0, 1)];
    out.extend((1..pieces).map(|i| {
        let (before, after) = (rise[i - 1], rise[i]);
        if !same_sign(before, after) {
            return F::zero();
        }
        let (w1, w2) = (two * h[i] + h[i - 1], h[i] + two * h[i - 1]);
        (w1 + w2) / (w1 / before + w2 / after)
    }));
    out.push(end(pieces - 1, pieces - 2));
    out
}

/// Whether both are above, or both below zero.
fn same_sign<F: Float>(a: F, b: F) -> bool {
    a.min(b) > F::zero() || a.max(b) < F::zero()
}

/// The number of the piece for `x`, the first or last one outside.
pub(super) fn find_segment<F: Float>(points: &Array1<F>, x: F) -> usize {
    let before = points.iter().filter(|&&v| v <= x).count();
    before.clamp(1, points.len() - 1) - 1
}

pub(super) fn tangent_value<F: Float>(y: F, slope: F, x0: F, x: F) -> F {
    y + slope * (x - x0)
}

pub(super) fn reject_nan<F: Float>(v: F, what: &str) -> InterpolateResult<()> {
    if v.is_nan() {
        return Err(InterpolateError::invalid_input(format!(
            "the {what} is NaN"
        )));
    }
    Ok(())
}

pub(super) fn in_range<F: Float>(v: F, what: &str) -> InterpolateResult<F> {
    if v.is_finite() {
        Ok(v)
    } else {
        Err(InterpolateError::overflow(format!(
            "the {what} is too large"
        )))
    }
}
