//! Vector-valued integration
//!
//! This module provides integration methods for vector-valued functions.
//! These methods are useful when you need to integrate a function that
//! returns arrays rather than scalar values.

use crate::error::{IntegrateError, IntegrateResult};
use crate::panels::{self, GK15, GK21, Panel, Part};
use scirs2_core::ndarray::Array1;
pub use scirs2_integrate::quad_vec::{NormType, QuadRule, QuadVecOptions, QuadVecResult};
use std::cell::Cell;
use std::cmp::Ordering;

/// Compute a norm for error estimation
#[rustfmt::skip]
fn compute_norm(array: &Array1<f64>, normtype: NormType) -> f64 {
    match normtype {
        NormType::Max => {
            let mut max_abs = 0.0;
            for &val in array.iter() {
                let abs_val = val.abs();
                if abs_val > max_abs {
                    max_abs = abs_val;
                }
            }
            max_abs
        }
        NormType::L2 => {
            let mut sum_squares: f64 = 0.0;
            for &val in array.iter() {
                sum_squares += val * val;
            }
            sum_squares.sqrt()
        }
    }
}

/// Integration of a vector-valued function.
///
/// This function is similar to `quad`, but for functions that return
/// arrays (vectors) rather than scalars. The subinterval with the largest error is
/// split next, until the norm of the summed errors meets one of the two tolerances
/// or there are `limit` subintervals.
///
/// # Parameters
///
/// * `f` - Function to integrate. Should take a float and return an array.
/// * `a` - Lower bound of integration.
/// * `b` - Upper bound of integration.
/// * `options` - Integration options (optional).
///
/// # Returns
///
/// A result containing the integral estimate, error, and other information.
#[rustfmt::skip]
pub fn quad_vec<F>(
    f: F,
    a: f64,
    b: f64,
    options: Option<QuadVecOptions>,
) -> IntegrateResult<QuadVecResult<f64>>
where
    F: Fn(f64) -> Array1<f64>,
{
    let options = options.unwrap_or_default();

    // Validate inputs
    if !a.is_finite() || !b.is_finite() {
        return Err(IntegrateError::ValueError(
            "Integration limits must be finite".to_string(),
        ));
    }

    // Check if interval is effectively zero
    if (b - a).abs() <= f64::EPSILON * a.abs().max(b.abs()) {
        // Evaluate at midpoint to get vector dimension
        let fval = f((a + b) / 2.0);
        let zeros = Array1::zeros(fval.len());

        return Ok(QuadVecResult {
            integral: zeros.clone(),
            error: zeros,
            nfev: 1,
            nintervals: 0,
            success: true,
        });
    }

    // Determine initial intervals
    let intervals = if let Some(ref points) = options.points {
        // Start with the user-supplied breakpoints inside the range, in order and once each
        let mut inside: Vec<f64> = points
            .iter()
            .copied()
            .filter(|&point| a.min(b) < point && point < a.max(b))
            .collect();
        inside.sort_by(|x, y| x.partial_cmp(y).unwrap_or(Ordering::Equal));
        inside.dedup();
        if a > b {
            inside.reverse();
        }

        let starts = std::iter::once(a).chain(inside.iter().copied());
        let ends = inside.iter().copied().chain(std::iter::once(b));
        starts.zip(ends).collect()
    } else {
        // Just use the whole interval
        vec![(a, b)]
    };

    // Evaluate function once to determine output size
    let fval = f((intervals[0].0 + intervals[0].1) / 2.0);
    let output_size = fval.len();

    let nfev = Cell::new(1); // We've already evaluated f once
    let panels: Vec<Panel<f64>> = intervals.iter().map(|&(a, b)| Panel::new(a, b)).collect();
    let total = panels::integrate(
        &panels,
        usize::MAX,
        |panel| {
            let (part, evals) = evaluate_interval(&f, panel, output_size, options.rule);
            nfev.set(nfev.get() + evals);
            part
        },
        |error| compute_norm(error, options.norm),
        |error, integral| {
            error <= options.epsabs
                || error <= options.epsrel * compute_norm(integral, options.norm)
        },
        |count| count < options.limit,
    );

    Ok(QuadVecResult {
        integral: total.integral,
        error: total.error,
        nfev: nfev.get(),
        nintervals: total.panels,
        success: total.met,
    })
}

/// The number of steps of the trapezoidal rule, an even number.
#[rustfmt::skip]
const STEPS: u32 = 14;

/// Evaluate the integral on a specific interval, with the number of function evaluations
#[rustfmt::skip]
fn evaluate_interval<F>(
    f: &F,
    panel: Panel<f64>,
    output_size: usize,
    rule: QuadRule,
) -> (Part<f64>, usize)
where
    F: Fn(f64) -> Array1<f64>,
{
    let mut evals = 0;
    let mut sample = |x: f64, values: &mut Vec<f64>| {
        evals += 1;
        values.extend(f(x));
    };
    let part = match rule {
        QuadRule::GK15 => panels::apply(GK15, panel, output_size, sample),
        QuadRule::GK21 => panels::apply(GK21, panel, output_size, sample),
        QuadRule::Trapezoid => {
            let step = 2.0 / f64::from(STEPS);
            let mut integral = Array1::zeros(output_size);
            let mut every_other = Array1::zeros(output_size);
            for j in 0..=STEPS {
                let (x, length) = panel.at(f64::from(j) * step - 1.0);
                let mut values = Vec::new();
                sample(x, &mut values);
                let weight = if j == 0 || j == STEPS { 0.5 } else { 1.0 };
                let term = Array1::from(values) * (weight * step * length);
                if j % 2 == 0 {
                    every_other.scaled_add(2.0, &term);
                }
                integral += &term;
            }
            Part {
                panel,
                error: (&integral - &every_other).mapv(f64::abs),
                integral,
                size: 0.0,
                rounding: 0.0,
            }
        }
    };
    (part, evals)
}
