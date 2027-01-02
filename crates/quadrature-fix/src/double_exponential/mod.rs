//! The double exponential algorithm is naturally adaptive, it stops calling the integrand when the error is reduced to below the desired threshold.
//! It also does not allocate. No box, no vec, etc.
//! It has a hard coded maximum of 200 parts of the range and approximately 80,000 function evaluations. This guarantees that the algorithm will return.
//! The error in the algorithm decreases exponentially in the number of function evaluations, specifically O(exp(-cN/log(N))), if the function is smooth between the limits. It may be infinite at the limits. At a jump, a kink or a narrow peak between them the range is split until the error is small enough, which takes more evaluations: about 1,500 for an accuracy of 1e-10. If the programmer knows such a place, two integrals with a limit there are faster.
//!
//! This is a port of the [Fast Numerical Integration](https://www.codeproject.com/kb/recipes/fastnumericalintegration.aspx) from c++ to rust. The original code is by John D. Cook, and is licensed under the [BSD](https://opensource.org/licenses/bsd-license.php). The nodes near the limits, the error estimate and the splitting are not part of the original.

#![allow(
    clippy::redundant_field_names,
    clippy::legacy_numeric_constants,
    clippy::approx_constant,
    unreachable_pub,
    clippy::needless_range_loop,
    clippy::cast_precision_loss,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::excessive_precision,
    clippy::float_cmp
)]

mod constants;

use self::constants::*;

use quadrature::Output;

/// The last level of the rule.
const LAST_LEVEL: usize = 6;

/// The level up to which the rule is applied at once.
const FIRST_LEVEL: usize = 3;

/// The level from which on a part is split, unless its error falls fast.
const SPLIT_LEVEL: usize = 4;

/// The largest number of parts.
const PARTS: usize = 200;

/// A value of the function.
#[rustfmt::skip]
#[derive(Clone, Copy)]
struct Sample {
    node: usize,
    /// The distance from the nearer end.
    distance: f64,
    value: f64,
}

/// The integral over a part of the range.
#[rustfmt::skip]
#[derive(Clone, Copy)]
struct Part {
    a: f64,
    b: f64,
    /// The next level, 0 before the first.
    level: usize,
    integral: f64,
    /// The integral of the absolute value.
    size: f64,
    /// By how much the last level changed the integral, and by how much the one before.
    change: f64,
    previous_change: f64,
    /// For each end: the two outermost nodes with a value, the last one first.
    outermost: [[Sample; 2]; 2],
    /// For each end: whether nodes beyond those are rounded to it.
    rounded: [bool; 2],
    /// For each end: no node after this one matters.
    reach: [usize; 2],
    /// Set once the part can be made no better.
    finished: bool,
}

#[rustfmt::skip]
impl Part {
    fn new(a: f64, b: f64) -> Self {
        Part {
            a: a,
            b: b,
            level: 0,
            integral: 0.0,
            size: 0.0,
            change: ::std::f64::INFINITY,
            previous_change: ::std::f64::INFINITY,
            outermost: [[Sample { node: 0, distance: 0.0, value: 0.0 }; 2]; 2],
            rounded: [false; 2],
            reach: [NODES.len() - 1; 2],
            finished: false,
        }
    }

    /// The change from the last level, what lies beyond the last nodes, and a guess from the change
    /// before, because one change can be small by chance. At a jump or a kink the change falls by a
    /// factor of two or four from level to level; for a smooth function the number of right digits
    /// nearly doubles.
    fn error(&self) -> f64 {
        let before = if self.previous_change == 0.0 {
            0.0
        } else {
            self.previous_change / self.size
        };
        let guess = self.size * (before / 4.0).min(4.0 * before.powf(1.5));
        let error = self.change + guess + self.beyond(0) + self.beyond(1);
        // Infinity as long as there is no number to go by.
        if error.is_nan() {
            ::std::f64::INFINITY
        } else {
            error
        }
    }

    /// The error of the integral between an end and the last node. For a power d^p of the distance d
    /// from the end, the integral there is d f(d) / (p + 1).
    fn beyond(&self, end: usize) -> f64 {
        let (last, previous) = (self.outermost[end][0], self.outermost[end][1]);
        // Nodes that are rounded to the end have the last value.
        let value = if self.rounded[end] {
            last.value - previous.value
        } else {
            last.value
        };
        20.0 * (last.distance * value).abs()
    }

    /// Goes to the next level, which halves the step, and returns the number of evaluations.
    fn refine<F>(&mut self, f: &F) -> u32
        where F: Fn(f64) -> f64
    {
        let step = STEPS >> self.level;
        // The even multiples of the step are the nodes of the level before.
        let stride = if self.level == 0 { step } else { 2 * step };
        let share = step as f64 / STEPS as f64;
        // Half of the range, because the range itself can overflow.
        let half = 0.5 * self.b - 0.5 * self.a;
        let (mut sum, mut size, mut evaluations, mut numbers) = (0.0, 0.0, 0, 0);
        for end in 0..2 {
            // The node in the middle, of level 0, belongs to one of the sides.
            let mut j = if self.level == 0 && end == 0 { 0 } else { step };
            let mut needed = 0;
            while j <= self.reach[end] {
                let (distance, weight) = NODES[j];
                let distance = 2.0 * distance * half;
                let x = if end == 0 {
                    self.a + distance
                } else {
                    self.b - distance
                };
                // Rounded to the end, where the function may be infinite.
                let value = if x == self.a || x == self.b {
                    self.rounded[end] = true;
                    self.outermost[end][0].value
                } else {
                    let value = f(x);
                    evaluations += 1;
                    if value.is_finite() {
                        numbers += 1;
                        let sample = Sample { node: j, distance: distance, value: value };
                        let (last, previous) = (self.outermost[end][0], self.outermost[end][1]);
                        if j >= last.node {
                            self.outermost[end] = [sample, last];
                        } else if j > previous.node {
                            self.outermost[end][1] = sample;
                        }
                    }
                    value
                };
                if value.is_finite() {
                    let term = weight * half * value * 2.0;
                    sum += term;
                    size += term.abs();
                    if term.abs() * share > NEGLIGIBLE * self.size {
                        needed = j;
                    }
                }
                j += stride;
            }
            self.reach[end] = ::std::cmp::min(self.reach[end], needed + stride);
        }
        if numbers > 0 {
            let integral = 0.5 * self.integral + share * sum;
            self.size = 0.5 * self.size + share * size;
            self.previous_change = self.change;
            self.change = (integral - self.integral).abs();
            self.integral = integral;
        }
        self.level += 1;
        evaluations
    }

    /// Goes to the first level at which the error says something, and returns the number of evaluations.
    fn begin<F>(&mut self, f: &F) -> u32
        where F: Fn(f64) -> f64
    {
        (0..FIRST_LEVEL + 1).fold(0, |evaluations, _| evaluations + self.refine(f))
    }

    /// Whether there is another level, and the change falls faster than at a jump or a kink.
    fn can_refine(&self) -> bool {
        self.level <= LAST_LEVEL &&
        (self.level < SPLIT_LEVEL || self.change <= 0.1 * self.previous_change)
    }

    /// Two parts, unless they would have too few numbers in them.
    fn split(&self) -> Option<[Self; 2]> {
        let middle = 0.5 * self.a + 0.5 * self.b;
        if (self.b - self.a).abs() > 1000.0 * ::std::f64::EPSILON * self.a.abs().max(self.b.abs()) {
            Some([Part::new(self.a, middle), Part::new(middle, self.b)])
        } else {
            None
        }
    }
}

/// A term of this size compared with the sum does not change it, and neither do those after it, which
/// are smaller still.
const NEGLIGIBLE: f64 = 1e-19;

/// Integrate a function over a finite interval.
/// f is the function to be integrated. It is not evaluated at a and b, so it may be infinite there.
/// a is left limit of integration.
/// b is right limit of integration
/// target_absolute_error is the desired bound on error
///
/// If the error_estimate of the result is larger than that, the target was not met.
///
/// # Examples
///
/// ```
/// use quadrature_fix::double_exponential::integrate;
/// fn integrand(x: f64) -> f64 {
///     (-x / 5.0).exp() * x.powf(-1.0 / 3.0)
/// }
/// let o = integrate(integrand , 0.0, 10.0, 1e-6);
/// assert!((o.integral - 3.6798142583691758).abs() <= 1e-6);
/// ```
#[rustfmt::skip]
pub fn integrate<F>(f: F, a: f64, b: f64, target_absolute_error: f64) -> Output
    where F: Fn(f64) -> f64
{
    if a == b {
        return Output {
            num_function_evaluations: 0,
            error_estimate: 0.0,
            integral: 0.0,
        };
    }
    let mut part = Part::new(a, b);
    let mut evaluations = part.begin(&f);
    while !is_enough(part.error(), part.size, target_absolute_error) {
        if !part.can_refine() {
            return integrate_parts(&f, part, evaluations, target_absolute_error);
        }
        evaluations += part.refine(&f);
    }
    Output {
        num_function_evaluations: evaluations,
        error_estimate: part.error(),
        integral: part.integral,
    }
}

/// Rounding leaves an error of about the second size, whatever is asked for.
#[rustfmt::skip]
fn is_enough(error: f64, size: f64, target: f64) -> bool {
    error <= target.max(10.0 * ::std::f64::EPSILON * size)
}

/// Splits the part with the largest error until the sum of the errors is small enough. The first part is
/// the whole range at its last level.
#[rustfmt::skip]
fn integrate_parts<F>(f: &F, first: Part, evaluations: u32, target: f64) -> Output
    where F: Fn(f64) -> f64
{
    let mut num_function_evaluations = evaluations;
    let mut parts = [first; PARTS];
    let mut count = 1;
    loop {
        let (mut integral, mut size, mut error_estimate) = (0.0, 0.0, 0.0);
        let mut worst = None;
        let mut largest = 0.0;
        for (i, part) in parts[..count].iter().enumerate() {
            integral += part.integral;
            size += part.size;
            let error = part.error();
            error_estimate += error;
            if !part.finished && error > largest {
                worst = Some(i);
                largest = error;
            }
        }
        let worst = match worst {
            Some(worst) if !is_enough(error_estimate, size, target) => worst,
            _ => {
                return Output {
                    num_function_evaluations: num_function_evaluations,
                    error_estimate: error_estimate,
                    integral: integral,
                }
            }
        };

        if parts[worst].can_refine() {
            num_function_evaluations += parts[worst].refine(f);
            continue;
        }
        match parts[worst].split() {
            Some(halves) if count < PARTS => {
                parts[worst] = halves[0];
                parts[count] = halves[1];
                num_function_evaluations += parts[worst].begin(f) + parts[count].begin(f);
                count += 1;
            }
            _ => parts[worst].finished = true,
        }
    }
}
