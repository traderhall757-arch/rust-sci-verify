//! Tanh-sinh quadrature (double exponential formula)
//!
//! This module provides the tanh-sinh quadrature method, also known as the double-exponential formula,
//! which is particularly effective for improper integrals and functions with endpoint singularities.
//!
//! The method uses a change of variable x = tanh(π/2 · sinh(t)) which transforms the interval [-1, 1]
//! to (-∞, ∞) and clusters the quadrature points near the endpoints (Takahasi and Mori, Publ. RIMS 9
//! (1974) 721-741). Infinite ranges have changes of variable of their own of the same kind. A
//! range with a peak, a kink or a jump inside is split, so that the difficulty comes to lie at an end.

use crate::error::{IntegrateError, IntegrateResult};
pub use scirs2_integrate::tanhsinh::{TanhSinhOptions, TanhSinhResult};
use std::cell::Cell;
use std::f64::consts::PI;

/// The rule at level l has nodes at the multiples of 2^-l in t up to here. The last ones are at 1e-304 of
/// the length from an end, or at 1e304.
#[rustfmt::skip]
const T_MAX: f64 = 6.1;

/// The level to which every part of the range is refined at once.
#[rustfmt::skip]
const FIRST_LEVEL: usize = 3;

/// The level from which a part is split unless its error falls fast.
#[rustfmt::skip]
const SPLIT_LEVEL: usize = 4;

/// A part of the range of integration
#[derive(Clone, Copy, Debug)]
#[rustfmt::skip]
enum Span {
    /// From a to b
    Finite(f64, f64),
    /// From a point to infinity in the direction of the sign of the second number, the distance of
    /// the node in the middle
    HalfLine(f64, f64),
    /// From -∞ to ∞
    Line,
}

#[rustfmt::skip]
impl Span {
    /// The point x at t, and dx/dt divided by π cosh(t). The distance from the nearer end is formed
    /// by itself: near the end, 1 - |tanh| would have few digits or none.
    fn at(self, t: f64) -> (f64, f64) {
        let u = PI * t.sinh();
        match self {
            Span::Finite(a, b) => {
                let share = 1.0 / (1.0 + u.abs().exp());
                let distance = (b - a) * share;
                let x = if t < 0.0 { a + distance } else { b - distance };
                (x, distance * (1.0 - share))
            }
            Span::HalfLine(point, scale) => {
                let distance = scale * u.exp();
                (point + distance, distance.abs())
            }
            Span::Line => (u.sinh() / 2.0, u.cosh() / 2.0),
        }
    }

    /// Whether x, rounded, is inside: at an end the function may be infinite
    fn contains(self, x: f64) -> bool {
        x.is_finite()
            && match self {
                Span::Finite(a, b) => a < x && x < b,
                Span::HalfLine(point, _) => x != point,
                Span::Line => true,
            }
    }

    /// Two parts, unless the numbers in them would be too few
    fn split(self) -> Option<[Self; 2]> {
        match self {
            Span::Finite(a, b) => {
                let middle = a + (b - a) / 2.0;
                let fine = b - a > 1000.0 * f64::EPSILON * a.abs().max(b.abs());
                fine.then_some([Span::Finite(a, middle), Span::Finite(middle, b)])
            }
            Span::HalfLine(point, scale) => {
                let middle = point + scale;
                let near = Span::Finite(point.min(middle), point.max(middle));
                (middle.is_finite() && middle != point)
                    .then_some([near, Span::HalfLine(middle, 2.0 * scale)])
            }
            Span::Line => Some([Span::HalfLine(0.0, -1.0), Span::HalfLine(0.0, 1.0)]),
        }
    }
}

/// `amount * e^exponent`. The exponent is 0 unless the integrand is given by its logarithm.
#[derive(Clone, Copy, Debug)]
#[rustfmt::skip]
struct Scaled {
    amount: f64,
    exponent: f64,
}

#[rustfmt::skip]
impl Scaled {
    fn zero(log: bool) -> Self {
        Self {
            amount: 0.0,
            exponent: if log { f64::NEG_INFINITY } else { 0.0 },
        }
    }

    /// The amount for another exponent
    fn relative_to(self, exponent: f64) -> f64 {
        if self.amount == 0.0 || self.exponent == exponent {
            self.amount
        } else {
            self.amount * (self.exponent - exponent).exp()
        }
    }

    fn add(&mut self, other: Self) {
        let exponent = self.exponent.max(other.exponent);
        self.amount = self.relative_to(exponent) + other.relative_to(exponent);
        self.exponent = exponent;
    }

    fn abs(self) -> Self {
        Self {
            amount: self.amount.abs(),
            ..self
        }
    }

    fn times(self, factor: f64) -> Self {
        Self {
            amount: self.amount * factor,
            ..self
        }
    }
}

/// The integral over a part of the range
#[rustfmt::skip]
struct Piece {
    span: Span,
    /// The level of the sum; the next one is 0 before the first.
    next_level: usize,
    sum: Scaled,
    /// The sum of the absolute values
    size: Scaled,
    /// The difference from the level before, and that of the level before
    change: Scaled,
    previous_change: Scaled,
    /// At each end, t of the last node and an estimate of the integral beyond it
    ends: [(f64, Scaled); 2],
    /// Set once the piece can be made no better
    finished: bool,
}

#[rustfmt::skip]
impl Piece {
    fn new(span: Span, log: bool) -> Self {
        let unknown = Scaled {
            amount: f64::INFINITY,
            exponent: 0.0,
        };
        Self {
            span,
            next_level: 0,
            sum: Scaled::zero(log),
            size: Scaled::zero(log),
            change: unknown,
            previous_change: unknown,
            ends: [(0.0, Scaled::zero(log)); 2],
            finished: false,
        }
    }

    /// The error: the change from the last level, what lies beyond the last nodes, and a guess from
    /// the changes before, because one change can be small by chance. At a jump or a kink the change
    /// falls by a factor of two or four from level to level; for a smooth function the number of
    /// right digits nearly doubles.
    fn error(&self) -> Scaled {
        let before = self.digits(self.previous_change);
        let guess = self.size.times((before / 4.0).min(4.0 * before.powf(1.5)));
        let mut error = self.change;
        for other in [guess, self.ends[0].1, self.ends[1].1] {
            error.add(other);
        }
        error
    }

    /// A change relative to the sum of the absolute values
    fn digits(&self, change: Scaled) -> f64 {
        if change.amount == 0.0 {
            0.0
        } else {
            change.relative_to(self.size.exponent) / self.size.amount
        }
    }

    /// Whether the change falls faster than at a jump or a kink
    fn converges(&self) -> bool {
        self.digits(self.change) <= 0.1 * self.digits(self.previous_change)
    }

    /// Goes to the next level, which halves the step, and returns the number of evaluations
    fn refine<F: Fn(f64) -> f64>(&mut self, f: &F, log: bool) -> usize {
        let step = 0.5_f64.powi(self.next_level as i32);
        // The even multiples are the nodes of the level before.
        let stride = if self.next_level == 0 { 1 } else { 2 };
        let last = (T_MAX / step) as i32;
        let mut new = Scaled::zero(log);
        let mut new_size = Scaled::zero(log);
        let mut evaluations = 0;
        for j in (-last..=last).filter(|j| stride == 1 || j % 2 != 0) {
            let t = f64::from(j) * step;
            let (x, slope) = self.span.at(t);
            if !self.span.contains(x) || !slope.is_normal() {
                continue;
            }
            evaluations += 1;
            let value = f(x);
            let term = if log {
                Scaled {
                    amount: 1.0,
                    exponent: value + slope.ln(),
                }
            } else {
                Scaled {
                    amount: value * slope,
                    exponent: 0.0,
                }
            };
            new.add(term.times(PI * t.cosh()));
            new_size.add(term.times(PI * t.cosh()).abs());
            let end = &mut self.ends[usize::from(t > 0.0)];
            if t.abs() >= end.0.abs() {
                // For a power d^p of the distance, the integral beyond is this without the 10,
                // divided by p + 1.
                *end = (t, term.times(10.0).abs());
            }
        }
        // The sums of the level before are 0 at level 0.
        let halved = |before: Scaled, new: Scaled| {
            let mut sum = before.times(0.5);
            sum.add(new.times(step));
            sum
        };
        let mut change = self.sum.times(-1.0);
        self.sum = halved(self.sum, new);
        self.size = halved(self.size, new_size);
        change.add(self.sum);
        // With no number inside the range yet, the error stays unknown.
        if self.size.amount != 0.0 || evaluations > 0 {
            self.previous_change = self.change;
            self.change = change.abs();
        }
        self.next_level += 1;
        evaluations
    }
}

/// Estimates an integral using the tanh-sinh quadrature method.
///
/// Tanh-sinh quadrature is particularly effective for integrals with endpoint
/// singularities and improper integrals. It uses a change of variable
/// x = tanh(π/2 · sinh(t)) which clusters the quadrature points near the endpoints.
/// The function is not evaluated at `a` and `b`.
///
/// The step in t is halved from level to level up to `max_level`. Where that does not help, the
/// range is split, as long as there are fewer evaluations than all levels up to `max_level` take.
///
/// # Parameters
///
/// * `f` - Function to integrate
/// * `a` - Lower bound of integration, which may be infinite
/// * `b` - Upper bound of integration, which may be infinite
/// * `options` - Integration options (optional). With `log`, `f` gives the logarithm of the
///   integrand and the result is the logarithm of the integral; its error is then the
///   relative error of the integral.
///
/// # Returns
///
/// A result containing the integral estimate, error, and other information.
#[rustfmt::skip]
pub fn tanhsinh<F>(
    f: F,
    a: f64,
    b: f64,
    options: Option<TanhSinhOptions>,
) -> IntegrateResult<TanhSinhResult<f64>>
where
    F: Fn(f64) -> f64,
{
    // Get options or use defaults
    let options = options.unwrap_or_default();

    // Validate inputs
    if a.is_nan() || b.is_nan() {
        return Err(IntegrateError::ValueError(
            "Integration limits must be numbers".to_string(),
        ));
    }
    if a == b && a.is_infinite() {
        return Err(IntegrateError::ValueError(
            "Both integration limits cannot be infinite in the same direction".to_string(),
        ));
    }

    // Return 0 for empty ranges
    if a == b {
        return Ok(TanhSinhResult {
            integral: if options.log { f64::NEG_INFINITY } else { 0.0 },
            error: 0.0,
            nfev: 0,
            max_level: 0,
            success: true,
        });
    }

    if a > b {
        if options.log {
            return Err(IntegrateError::ValueError(
                "The integral from b to a < b has no logarithm".to_string(),
            ));
        }
        let mut result = tanhsinh(f, b, a, Some(options))?;
        result.integral = -result.integral;
        return Ok(result);
    }

    let span = match (a.is_finite(), b.is_finite()) {
        (true, true) => Span::Finite(a, b),
        (true, false) => Span::HalfLine(a, 1.0),
        (false, true) => Span::HalfLine(b, -1.0),
        (false, false) => Span::Line,
    };

    let first_level = options.min_level.max(FIRST_LEVEL).min(options.max_level);
    let most = 2.0 * T_MAX * 2.0_f64.powi(options.max_level as i32 + 1);
    let nfev = Cell::new(0);
    let mut begin = |span: Span| {
        let mut piece = Piece::new(span, options.log);
        while piece.next_level <= first_level {
            nfev.set(nfev.get() + piece.refine(&f, options.log));
        }
        piece
    };
    let mut pieces = vec![begin(span)];
    loop {
        let mut sum = Scaled::zero(options.log);
        let mut errors = Scaled::zero(options.log);
        for piece in &pieces {
            sum.add(piece.sum);
            errors.add(piece.error());
        }
        let (integral, error, unit) = if options.log {
            let error = errors.relative_to(sum.exponent) / sum.amount;
            let integral = sum.exponent + sum.amount.ln();
            (integral, error, integral.abs().max(1.0))
        } else {
            (sum.amount, errors.amount, sum.amount.abs())
        };
        let success = error <= options.atol || error <= options.rtol * unit;

        let size = |piece: &Piece| {
            let error = piece.error().relative_to(sum.exponent);
            if error.is_nan() {
                f64::INFINITY
            } else {
                error
            }
        };
        let worst = (0..pieces.len())
            .filter(|&i| !pieces[i].finished)
            .max_by(|&i, &j| size(&pieces[i]).total_cmp(&size(&pieces[j])));
        let worst = match worst {
            Some(worst) if !success && (nfev.get() as f64) < most => worst,
            _ => {
                return Ok(TanhSinhResult {
                    integral,
                    error,
                    nfev: nfev.get(),
                    max_level: pieces.iter().map(|p| p.next_level - 1).max().unwrap_or(0),
                    success,
                });
            }
        };

        let piece = &mut pieces[worst];
        let deeper = piece.next_level <= options.max_level;
        if deeper && (piece.next_level <= SPLIT_LEVEL || piece.converges()) {
            nfev.set(nfev.get() + piece.refine(&f, options.log));
        } else if let Some(halves) = piece.span.split() {
            pieces.swap_remove(worst);
            pieces.extend(halves.map(&mut begin));
        } else {
            piece.finished = true;
        }
    }
}
