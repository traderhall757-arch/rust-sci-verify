//! Adaptive multidimensional integration using cubature methods
//!
//! This module provides implementations of adaptive multidimensional integration,
//! similar to SciPy's `nquad` function. It uses recursive application of adaptive 1D
//! quadrature for dimensions greater than 1. The error of the inner integrals is carried
//! along, so that the error of the result covers every dimension.

use crate::IntegrateFloat;
use crate::error::{IntegrateError, IntegrateResult};
use crate::panels::{self, G7, GK15, GK21, Panel, Rule};
use scirs2_core::ndarray::Array1;
pub use scirs2_integrate::cubature::{Bound, CubatureOptions, CubatureResult};
use std::cell::{Cell, RefCell};

/// The range of integration in one dimension, in the variable t for an infinite one: x is
/// `a + (1 - t) / t`, `b - (1 - t) / t`, or on the whole line `(1 - |t|) / t`, so that infinity is
/// at t = 0, where floating-point numbers are dense.
#[derive(Debug, Clone, Copy)]
#[rustfmt::skip]
enum Axis<F> {
    Finite(F, F),
    From(F),
    UpTo(F),
    Line,
}

#[rustfmt::skip]
impl<F: IntegrateFloat> Axis<F> {
    fn new(lower: Bound<F>, upper: Bound<F>) -> IntegrateResult<Self> {
        let message = match (lower, upper) {
            (Bound::PosInf, _) => "Lower bound cannot be positive infinity",
            (_, Bound::NegInf) => "Upper bound cannot be negative infinity",
            (Bound::Finite(a), Bound::Finite(b)) if a >= b => {
                "Upper bound must be greater than lower bound"
            }
            (Bound::Finite(a), Bound::Finite(b)) => return Ok(Axis::Finite(a, b)),
            (Bound::Finite(a), Bound::PosInf) => return Ok(Axis::From(a)),
            (Bound::NegInf, Bound::Finite(b)) => return Ok(Axis::UpTo(b)),
            (Bound::NegInf, Bound::PosInf) => return Ok(Axis::Line),
        };
        Err(IntegrateError::ValueError(message.to_string()))
    }

    /// The panels to begin with, in t for an infinite range
    fn panels(self) -> Vec<Panel<F>> {
        match self {
            Axis::Finite(a, b) => vec![Panel::new(a, b)],
            Axis::From(_) | Axis::UpTo(_) => vec![Panel::new(F::zero(), F::one())],
            Axis::Line => vec![
                Panel::new(-F::one(), F::zero()),
                Panel::new(F::zero(), F::one()),
            ],
        }
    }

    /// Their length together
    fn length(self) -> F {
        match self {
            Axis::Finite(a, b) => b - a,
            Axis::From(_) | Axis::UpTo(_) => F::one(),
            Axis::Line => panels::real(2.0),
        }
    }

    /// The point x at t and dx/dt
    fn at(self, t: F) -> (F, F) {
        let one = F::one();
        match self {
            Axis::Finite(..) => (t, one),
            Axis::From(a) => (a + (one - t) / t, one / (t * t)),
            Axis::UpTo(b) => (b - (one - t) / t, one / (t * t)),
            Axis::Line => ((one - t.abs()) / t, one / (t * t)),
        }
    }
}

/// Perform multidimensional integration using adaptive cubature methods
///
/// # Arguments
///
/// * `f` - The function to integrate
/// * `bounds` - Array of integration bounds (lower, upper) for each dimension
/// * `options` - Optional integration parameters
///
/// # Returns
///
/// * `IntegrateResult<CubatureResult<F>>` - Result of the integration
#[rustfmt::skip]
pub fn cubature<F, Func>(
    f: Func,
    bounds: &[(Bound<F>, Bound<F>)],
    options: Option<CubatureOptions<F>>,
) -> IntegrateResult<CubatureResult<F>>
where
    F: IntegrateFloat,
    Func: Fn(&Array1<F>) -> F,
{
    let opts = options.unwrap_or_default();
    let ndim = bounds.len();

    if ndim == 0 {
        return Err(IntegrateError::ValueError(
            "At least one dimension is required for integration".to_string(),
        ));
    }

    let mut axes = Vec::with_capacity(ndim);
    for &(lower, upper) in bounds {
        axes.push(Axis::new(lower, upper)?);
    }

    // The largest rule for which `max_evals` is enough, with some more for the splits of the first
    let rule = if once(GK21, &axes) <= opts.max_evals / 4 {
        GK21
    } else if once(GK15, &axes) <= opts.max_evals {
        GK15
    } else {
        G7
    };

    let nested = Nested {
        f: &f,
        axes: &axes,
        rule,
        max_depth: opts.max_recursion_depth,
        log: opts.log,
        point: RefCell::new(Array1::zeros(ndim)),
        n_evals: Cell::new(0),
    };
    let (value, abs_error) = nested.integrate(0, opts.abs_tol, opts.rel_tol, opts.max_evals);

    Ok(CubatureResult {
        value,
        abs_error,
        n_evals: nested.n_evals.get(),
        converged: abs_error <= opts.abs_tol + opts.rel_tol * value.abs(),
    })
}

/// The evaluations for one application of a rule in every dimension
#[rustfmt::skip]
fn once<F: IntegrateFloat>(rule: &Rule, axes: &[Axis<F>]) -> usize {
    axes.iter().fold(1, |product: usize, axis| {
        product.saturating_mul(axis.panels().len() * panels::samples(rule))
    })
}

/// An integral over several dimensions as nested integrals over one
#[rustfmt::skip]
struct Nested<'a, F, Func> {
    f: &'a Func,
    axes: &'a [Axis<F>],
    rule: &'a Rule,
    max_depth: usize,
    log: bool,
    point: RefCell<Array1<F>>,
    n_evals: Cell<usize>,
}

#[rustfmt::skip]
impl<F, Func> Nested<'_, F, Func>
where
    F: IntegrateFloat,
    Func: Fn(&Array1<F>) -> F,
{
    /// The integral over the dimensions from `dim` on, at the current point of the others, and its
    /// error, with about `budget` evaluations at most.
    ///
    /// The inner integrals are asked for a quarter of the error that this one may have,
    /// and each gets such a part of the evaluations that a rule never uses up what is left.
    fn integrate(&self, dim: usize, abs_tol: F, rel_tol: F, budget: usize) -> (F, F) {
        let Some(&axis) = self.axes.get(dim) else {
            self.n_evals.set(self.n_evals.get() + 1);
            let value = (self.f)(&self.point.borrow());
            // Handle log-space integration if requested
            return (if self.log { value.exp() } else { value }, F::zero());
        };
        let end = self.n_evals.get().saturating_add(budget);
        let samples = panels::samples(self.rule);
        let split = once(self.rule, &self.axes[dim + 1..]).saturating_mul(2 * samples);
        let quarter = panels::real::<F>(0.25);
        let total = panels::integrate(
            &axis.panels(),
            self.max_depth,
            |panel| {
                // The second component is the error of the inner integrals.
                let mut part = panels::apply(self.rule, panel, 2, |t, values| {
                    let (x, slope) = axis.at(t);
                    self.point.borrow_mut()[dim] = x;
                    let left = end.saturating_sub(self.n_evals.get());
                    let (value, error) = self.integrate(
                        dim + 1,
                        abs_tol * quarter / (axis.length() * slope),
                        rel_tol * quarter,
                        left / (2 * samples),
                    );
                    // Far out the slope can overflow, where the function is 0.
                    let slope = if value == F::zero() { F::one() } else { slope };
                    values.extend([value * slope, error * slope]);
                });
                let inner = part.integral[1];
                part.error[0] += inner;
                part.rounding += inner;
                part
            },
            |error| error[0],
            |error, value| error <= abs_tol + rel_tol * value[0].abs(),
            |_| self.n_evals.get().saturating_add(split) <= end,
        );
        (total.integral[0], total.error[0])
    }
}

/// Perform multidimensional integration with a nested set of 1D integrals
///
/// This function provides a more direct interface similar to SciPy's nquad function.
/// It accepts a sequence of 1D integrand functions for each level of nesting.
///
/// # Arguments
///
/// * `func` - The innermost function to integrate over all variables
/// * `ranges` - List of integration ranges, each a tuple (lower, upper)
/// * `options` - Optional integration parameters
///
/// # Returns
///
/// * `IntegrateResult<CubatureResult<F>>` - Result of the integration
#[rustfmt::skip]
pub fn nquad<F, Func>(
    func: Func,
    ranges: &[(F, F)],
    options: Option<CubatureOptions<F>>,
) -> IntegrateResult<CubatureResult<F>>
where
    F: IntegrateFloat,
    Func: Fn(&[F]) -> F,
{
    // Convert regular ranges to Bound type
    let bounds: Vec<(Bound<F>, Bound<F>)> = ranges
        .iter()
        .map(|(a, b)| (Bound::Finite(*a), Bound::Finite(*b)))
        .collect();

    // Adapter function that converts array to slice
    let f_adapter = |x: &Array1<F>| {
        let slice = x.as_slice().expect("Test/example failed");
        func(slice)
    };

    cubature(f_adapter, &bounds, options)
}
