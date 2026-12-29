//! Numerical quadrature methods for integration
//!
//! This module provides implementations of various numerical quadrature methods
//! for approximating the definite integral of a function.

use crate::IntegrateFloat;
use crate::error::{IntegrateError, IntegrateResult};
use crate::panels::{self, GK21, Panel};
pub use scirs2_integrate::quad::{QuadOptions, QuadResult};
use std::cell::Cell;

/// A sum with the rounding error of every addition added back at the end (Ogita, Rump and Oishi,
/// SIAM J. Sci. Comput. 26 (2005) 1955-1988). Plain sums of a long run of nearly equal values
/// round the same way every time, so that the errors add up.
#[rustfmt::skip]
struct CompensatedSum<F> {
    sum: F,
    correction: F,
    /// What the terms are multiplied by: 1, or 2^-64 once they are so large that their sum could
    /// overflow, although its product with the step does not.
    unit: F,
}

#[rustfmt::skip]
impl<F: IntegrateFloat> CompensatedSum<F> {
    fn new() -> Self {
        Self {
            sum: F::zero(),
            correction: F::zero(),
            unit: F::one(),
        }
    }

    /// Adds `value * weight`, for a weight of at most 4.
    fn add(&mut self, value: F, weight: F) {
        let limit = F::max_value() / panels::real(16.0);
        if self.unit == F::one() && (value.abs() > limit || self.sum.abs() > limit) {
            self.unit = panels::real(2.0_f64.powi(-64));
            self.sum *= self.unit;
            self.correction *= self.unit;
        }
        let term = value * self.unit * weight;
        let sum = self.sum + term;
        let added = sum - self.sum;
        self.correction += (self.sum - (sum - added)) + (term - added);
        self.sum = sum;
    }

    /// The sum times `step`.
    fn times(&self, step: F) -> F {
        let sum = if self.sum.is_finite() {
            self.sum + self.correction
        } else {
            self.sum
        };
        sum * step / self.unit
    }
}

/// Compute the definite integral of a function using the composite trapezoid rule
///
/// # Arguments
///
/// * `f` - The function to integrate
/// * `a` - Lower bound of integration
/// * `b` - Upper bound of integration
/// * `n` - Number of intervals to use (default: 100)
///
/// # Returns
///
/// * The approximate value of the integral
#[rustfmt::skip]
pub fn trapezoid<F, Func>(f: Func, a: F, b: F, n: usize) -> F
where
    F: IntegrateFloat,
    Func: Fn(F) -> F,
{
    if n == 0 {
        return F::zero();
    }

    let h = (b - a) / F::from_usize(n).expect("Operation failed");
    let mut sum = CompensatedSum::new();
    sum.add(f(a), F::one());
    sum.add(f(b), F::one());

    for i in 1..n {
        let x = a + F::from_usize(i).expect("Operation failed") * h;
        sum.add(f(x), panels::real(2.0));
    }

    sum.times(h / panels::real(2.0))
}

/// Compute the definite integral of a function using the composite Simpson's rule
///
/// # Arguments
///
/// * `f` - The function to integrate
/// * `a` - Lower bound of integration
/// * `b` - Upper bound of integration
/// * `n` - Number of intervals to use (must be even, default: 100)
///
/// # Returns
///
/// * `Result<F, IntegrateError>` - The approximate value of the integral or an error
#[rustfmt::skip]
pub fn simpson<F, Func>(mut f: Func, a: F, b: F, n: usize) -> IntegrateResult<F>
where
    F: IntegrateFloat,
    Func: FnMut(F) -> F,
{
    if n == 0 {
        return Ok(F::zero());
    }

    if !n.is_multiple_of(2) {
        return Err(IntegrateError::ValueError(
            "Number of intervals must be even".to_string(),
        ));
    }

    let h = (b - a) / F::from_usize(n).expect("Operation failed");
    let mut sum = CompensatedSum::new();

    for i in 1..n {
        let x = a + F::from_usize(i).expect("Operation failed") * h;
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum.add(f(x), panels::real(weight));
    }
    sum.add(f(a), F::one());
    sum.add(f(b), F::one());

    Ok(sum.times(h / panels::real(3.0)))
}

/// Compute the definite integral of a function using adaptive quadrature
///
/// The range is split where the error is largest, and every part is integrated by the 21-point
/// Gauss-Kronrod rule. The function is not evaluated at `a` and `b`, so it may be infinite there.
///
/// # Arguments
///
/// * `f` - The function to integrate
/// * `a` - Lower bound of integration
/// * `b` - Upper bound of integration
/// * `options` - Optional integration parameters
///
/// # Returns
///
/// * `IntegrateResult<QuadResult<F>>` - The result of the integration, or an error if
///   `max_evals` evaluations (or parts as small as rounding allows) do not give the accuracy
#[rustfmt::skip]
pub fn quad<F, Func>(
    f: Func,
    a: F,
    b: F,
    options: Option<QuadOptions<F>>,
) -> IntegrateResult<QuadResult<F>>
where
    F: IntegrateFloat,
    Func: Fn(F) -> F + Copy,
{
    let opts = options.unwrap_or_default();

    if opts.use_simpson {
        // Use Simpson's rule with a reasonable number of intervals
        let n = 1000; // Even number for Simpson's rule
        let result = simpson(f, a, b, n)?;

        return Ok(QuadResult {
            value: result,
            abs_error: F::from_f64(1e-8).expect("Operation failed"), // Rough estimate
            n_evals: n + 1, // n+1 evaluations for n intervals
            converged: true,
        });
    }

    if !(a.is_finite() && b.is_finite()) {
        return Err(IntegrateError::ValueError(
            "Integration limits must be finite; tanhsinh takes infinite ones".to_string(),
        ));
    }

    let evaluations = Cell::new(0);
    let split = 2 * panels::samples(GK21);
    let total = panels::integrate(
        &[Panel::new(a, b)],
        usize::MAX,
        |panel| {
            evaluations.set(evaluations.get() + panels::samples(GK21));
            panels::apply(GK21, panel, 1, |x, values| values.push(f(x)))
        },
        |error| error[0],
        |error, value| {
            let relative = if opts.use_abs_error {
                F::zero()
            } else {
                opts.rel_tol * value[0].abs()
            };
            error <= opts.abs_tol + relative
        },
        |_| evaluations.get() + split <= opts.max_evals,
    );
    let n_evals = evaluations.get();
    if !total.met {
        return Err(IntegrateError::ConvergenceError(format!(
            "Failed to converge after {n_evals} function evaluations: {:e} with an error of about {:e}",
            total.integral[0], total.error[0]
        )));
    }

    Ok(QuadResult {
        value: total.integral[0],
        abs_error: total.error[0],
        n_evals,
        converged: true,
    })
}
