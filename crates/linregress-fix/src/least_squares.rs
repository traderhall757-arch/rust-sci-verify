//! The least squares solution in twice the working precision.
//!
//! Solving with the matrix of the regressors as it is loses digits in two ways. Columns of very
//! different sizes, or far from zero compared with their spread, make the matrix nearly singular,
//! although the solution does not depend on either. And the sum of the squared residuals overflows or
//! underflows where the statistics made from it are ordinary numbers.
//!
//! So each column is taken relative to its first value, if there is an intercept to make up for that,
//! and in units of a power of two near its size. Both are exact. The columns are then made orthogonal
//! in turn (modified Gram-Schmidt, each step done twice) with numbers that have twice the digits of a
//! double (T. J. Dekker, Numer. Math. 18 (1971) 224-242).

use linregress::Error;
use std::ops::{Add, Div, Mul, Sub};

/// A number with twice the digits of a double: the unevaluated sum of a double and the rest that
/// rounding to it left out.
#[derive(Debug, Clone, Copy)]
struct Twofold {
    hi: f64,
    lo: f64,
}

impl Twofold {
    const ZERO: Self = Twofold { hi: 0., lo: 0. };
    const ONE: Self = Twofold { hi: 1., lo: 0. };

    /// `a + b` without rounding (Knuth's two-sum).
    fn sum(a: f64, b: f64) -> Self {
        let hi = a + b;
        let part = hi - a;
        let lo = (a - (hi - part)) + (b - part);
        Twofold { hi, lo }
    }

    /// `a * b` without rounding, by Dekker's splitting of the factors.
    fn product(a: f64, b: f64) -> Self {
        let split = |v: f64| {
            let c = 134_217_729. * v; // 2^27 + 1
            let high = c - (c - v);
            (high, v - high)
        };
        let hi = a * b;
        let ((a_high, a_low), (b_high, b_low)) = (split(a), split(b));
        let lo = ((a_high * b_high - hi) + a_high * b_low + a_low * b_high) + a_low * b_low;
        Twofold { hi, lo }
    }

    /// The number times 2^exponent, which is exact.
    fn scaled(self, exponent: i32) -> Self {
        Twofold {
            hi: times_power_of_two(self.hi, exponent),
            lo: times_power_of_two(self.lo, exponent),
        }
    }
}

impl Add for Twofold {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let high = Twofold::sum(self.hi, other.hi);
        Twofold::sum(high.hi, high.lo + (self.lo + other.lo))
    }
}

impl Sub for Twofold {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        let negative = Twofold {
            hi: -other.hi,
            lo: -other.lo,
        };
        self + negative
    }
}

impl Mul for Twofold {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let p = Twofold::product(self.hi, other.hi);
        Twofold::sum(p.hi, p.lo + (self.hi * other.lo + self.lo * other.hi))
    }
}

impl Div for Twofold {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        let quotient = Twofold::sum(self.hi / other.hi, 0.);
        let rest = self - other * quotient;
        Twofold::sum(quotient.hi, rest.hi / other.hi)
    }
}

/// `v * 2^exponent`, in steps, because the power alone can overflow or underflow where the
/// product does not.
fn times_power_of_two(v: f64, exponent: i32) -> f64 {
    let third = exponent / 3;
    v * 2f64.powi(third) * 2f64.powi(third) * 2f64.powi(exponent - 2 * third)
}

/// The exponent of a power of two near the largest value in size, or 0 if all are 0.
fn size(values: impl Iterator<Item = f64>) -> i32 {
    let largest = values.fold(0., |m: f64, v| m.max(v.abs()));
    if largest == 0. {
        0
    } else {
        largest.log2() as i32
    }
}

fn dot(a: &[Twofold], b: &[Twofold]) -> Twofold {
    a.iter()
        .zip(b)
        .fold(Twofold::ZERO, |sum, (&a, &b)| sum + a * b)
}

/// `a - factor * b`
fn subtract(a: &mut [Twofold], factor: Twofold, b: &[Twofold]) {
    for (a, &b) in a.iter_mut().zip(b) {
        *a = *a - factor * b;
    }
}

/// A column of data as `first + values * 2^exponent`, with the first value in the same unit.
struct Column {
    values: Vec<Twofold>,
    first: f64,
    exponent: i32,
}

impl Column {
    /// Takes the values relative to the first one if `shift` is true, and as they are otherwise.
    fn new(column: &[f64], shift: bool) -> Self {
        // In units of its own size no difference of two values overflows.
        let exponent = size(column.iter().copied());
        let values: Vec<f64> = column
            .iter()
            .map(|&v| times_power_of_two(v, -exponent))
            .collect();
        let first = if shift { values[0] } else { 0. };
        let values: Vec<_> = values.iter().map(|&v| Twofold::sum(v, -first)).collect();
        let spread = size(values.iter().map(|v| v.hi));
        Column {
            values: values.iter().map(|v| v.scaled(-spread)).collect(),
            first: times_power_of_two(first, -spread),
            exponent: exponent + spread,
        }
    }
}

/// A least squares solution with the sums that the statistics need.
#[derive(Debug, Clone)]
pub(crate) struct LeastSquares {
    /// One for each regressor. If the regressors depend on each other, the solution with the smallest
    /// sum of squares of them.
    pub(crate) parameters: Vec<f64>,
    /// The number of observations minus the number of independent regressors.
    pub(crate) degrees_of_freedom: usize,
    /// The regressand minus the prediction; 0 for points that lie on the fit, whatever is left by
    /// rounding.
    pub(crate) residuals: Vec<f64>,
    /// The sum of the squared residuals.
    pub(crate) ssr: f64,
    /// `ssr` divided by the sum of the squares of the regressand about its mean.
    pub(crate) unexplained: f64,
    /// The standard error of each parameter times the square root of the degrees of freedom.
    pub(crate) spreads: Vec<f64>,
    /// Each parameter divided by the spread, which is a double even where the two are not; 0 for 0 / 0.
    pub(crate) ratios: Vec<f64>,
}

/// Two columns are taken for the same direction if they differ by less than this fraction of their
/// size. Columns of doubles that are not the same differ by more.
const SAME: f64 = 1e-25;

/// What rounding leaves of a sum of terms of size 1 that is 0, divided by the number of terms.
const ROUNDING: f64 = 1e-30;

/// Solves `regressand = sum_j parameters[j] * regressors[j]` in the sense of least squares.
///
/// The first regressor is the intercept if it has the same value, not 0, for every observation.
pub(crate) fn solve(regressand: &[f64], regressors: &[&[f64]]) -> Result<LeastSquares, Error> {
    let constant = |column: &[f64]| column.iter().all(|&v| v == column[0]);
    let intercept = constant(regressors[0]) && regressors[0][0] != 0.;
    // Any slope of a constant regressor fits as well as any other.
    ensure!(
        !(intercept && regressors[1..].iter().any(|c| constant(c))),
        Error::ModelFittingError(
            "A regressor is the same for every observation, so its slope is undefined".into()
        )
    );
    let n = regressand.len();
    let limit = ROUNDING * n as f64;
    let y = Column::new(regressand, intercept);
    let columns: Vec<Column> = regressors
        .iter()
        .enumerate()
        .map(|(j, c)| Column::new(c, intercept && j > 0))
        .collect();

    // x_k = v_k + sum_(j < k) r_jk v_j with orthogonal v, so b = sum_k (y v_k / v_k^2) inverse_k with the
    // columns of the inverse of the triangular matrix r. A column that depends on those before it
    // gives a vector of parameters that predicts 0 everywhere.
    let mut orthogonal: Vec<Vec<Twofold>> = vec![];
    let mut squares = vec![];
    let mut inverse: Vec<Vec<Twofold>> = vec![];
    let mut undetermined: Vec<Vec<Twofold>> = vec![];
    for (k, column) in columns.iter().enumerate() {
        let mut v = column.values.clone();
        let mut row = vec![Twofold::ZERO; columns.len()];
        row[k] = Twofold::ONE;
        for _ in 0..2 {
            for ((q, &square), inverse) in orthogonal.iter().zip(&squares).zip(&inverse) {
                let r = dot(q, &v) / square;
                subtract(&mut v, r, q);
                subtract(&mut row, r, inverse);
            }
        }
        let square = dot(&v, &v);
        if square.hi <= SAME * SAME {
            undetermined.push(row);
        } else {
            orthogonal.push(v);
            squares.push(square);
            inverse.push(row);
        }
    }

    let mut residuals = y.values.clone();
    let mut coefficients = vec![Twofold::ZERO; squares.len()];
    for _ in 0..2 {
        for ((q, &square), c) in orthogonal.iter().zip(&squares).zip(&mut coefficients) {
            let part = dot(q, &residuals) / square;
            subtract(&mut residuals, part, q);
            *c = *c + part;
        }
    }
    // Columns of size 1, from which all but a small part was subtracted, times the coefficients.
    let size = coefficients.iter().fold(1., |sum, c| sum + c.hi.abs());
    for r in &mut residuals {
        if r.hi.abs() <= limit * size {
            *r = Twofold::ZERO;
        }
    }

    let mut parameters = vec![Twofold::ZERO; columns.len()];
    for (inverse, &c) in inverse.iter().zip(&coefficients) {
        for (p, &v) in parameters.iter_mut().zip(inverse) {
            *p = *p + c * v;
        }
    }

    // The intercept at 0 instead of at the first observation. Where the terms cancel, what rounding
    // leaves of them is taken for 0.
    let to_origin = |parameters: &mut Vec<Twofold>| {
        let (mut sum, mut size) = (parameters[0], parameters[0].hi.abs());
        for (column, &p) in columns.iter().zip(parameters.iter()).skip(1) {
            let term = Twofold::sum(column.first, 0.) / columns[0].values[0] * p;
            sum = sum - term;
            size += term.hi.abs();
        }
        parameters[0] = if sum.hi.abs() <= limit * size {
            Twofold::ZERO
        } else {
            sum
        };
    };
    if intercept {
        parameters[0] = parameters[0] + Twofold::sum(y.first, 0.) / columns[0].values[0];
        to_origin(&mut parameters);
        inverse.iter_mut().for_each(to_origin);
        undetermined.iter_mut().for_each(to_origin);
    }

    remove_undetermined(
        undetermined,
        inverse.iter_mut().chain([&mut parameters]).collect(),
        &columns,
    );
    let mut variances = vec![Twofold::ZERO; columns.len()];
    for (inverse, &square) in inverse.iter().zip(&squares) {
        for (variance, &v) in variances.iter_mut().zip(inverse) {
            *variance = *variance + v * v / square;
        }
    }
    let ssr = dot(&residuals, &residuals);
    let total = {
        let mean =
            y.values.iter().fold(Twofold::ZERO, |sum, &v| sum + v) / Twofold::sum(n as f64, 0.);
        let deviations: Vec<_> = y.values.iter().map(|&v| v - mean).collect();
        dot(&deviations, &deviations)
    };
    let spreads: Vec<f64> = variances.iter().map(|&v| (ssr * v).hi.sqrt()).collect();
    // The terms of a parameter are not larger than about the root of its variance, so rounding leaves
    // a small part of that where a parameter is 0.
    for (p, v) in parameters.iter_mut().zip(&variances) {
        if p.hi.abs() <= limit * v.hi.sqrt() {
            *p = Twofold::ZERO;
        }
    }
    let unit = |j: usize| y.exponent - columns[j].exponent;
    Ok(LeastSquares {
        degrees_of_freedom: n - orthogonal.len(),
        residuals: residuals.iter().map(|r| r.scaled(y.exponent).hi).collect(),
        ssr: times_power_of_two(ssr.hi, 2 * y.exponent),
        unexplained: (ssr / total).hi,
        ratios: parameters
            .iter()
            .zip(&spreads)
            .map(|(p, s)| if p.hi == 0. { 0. } else { p.hi / s })
            .collect(),
        parameters: parameters
            .iter()
            .enumerate()
            .map(|(j, p)| p.scaled(unit(j)).hi)
            .collect(),
        spreads: spreads
            .iter()
            .enumerate()
            .map(|(j, &s)| times_power_of_two(s, unit(j)))
            .collect(),
    })
}

/// Takes the directions in `undetermined` out of the vectors of parameters. Of all solutions that
/// gives the one with the smallest sum of squares of the parameters, as the pseudo inverse does.
fn remove_undetermined(
    mut undetermined: Vec<Vec<Twofold>>,
    mut vectors: Vec<&mut Vec<Twofold>>,
    columns: &[Column],
) {
    // The sum of squares is that of the parameters in the units of the caller.
    let smallest = columns.iter().map(|c| c.exponent).min().unwrap_or(0);
    let weights: Vec<i32> = columns
        .iter()
        .map(|c| 2 * (smallest - c.exponent).max(-250))
        .collect();
    while let Some(direction) = undetermined.pop() {
        let weighted: Vec<Twofold> = direction
            .iter()
            .zip(&weights)
            .map(|(v, &w)| v.scaled(w))
            .collect();
        let square = dot(&weighted, &direction);
        for v in undetermined
            .iter_mut()
            .chain(vectors.iter_mut().map(|v| &mut **v))
        {
            let r = dot(&weighted, v) / square;
            subtract(v, r, &direction);
        }
    }
}
