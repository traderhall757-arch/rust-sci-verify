//! `scirs2_stats::contingency::chi2_contingency` with the fix.

use crate::centered::to_f64;
use crate::error::{StatsError, StatsResult};
use scirs2_core::arithmetic::DoubleDouble;
use scirs2_core::ndarray::{Array2, ArrayView2, Axis};
use scirs2_core::numeric::Float;
use scirs2_core::numeric::gammainc::chi2_sf;

/// A contingency table with its sums `R` of the rows, `C` of the columns and `N` of all
/// cells, in double-double arithmetic (without rounding for counts).
///
/// The tests compare the observed `O` with the expected `E = R C / N`. Near independence `O - E`
/// is much smaller than `O`, and a rounded `E` leaves few digits of it. `O N - R C`, which is
/// `N (O - E)`, needs no division, and is exact for counts.
#[rustfmt::skip]
pub(crate) struct Table {
    cells: Array2<f64>,
    rows: Vec<DoubleDouble>,
    columns: Vec<DoubleDouble>,
    total: DoubleDouble,
}

#[rustfmt::skip]
impl Table {
    /// The table, or an error if a row or a column is empty: then an expected value is 0, and no test
    /// of independence is defined.
    pub(crate) fn new(cells: Array2<f64>) -> StatsResult<Self> {
        let sums = |axis| -> Vec<DoubleDouble> {
            cells
                .axis_iter(axis)
                .map(|line| {
                    line.iter()
                        .fold(DoubleDouble::ZERO, |sum, &v| sum + DoubleDouble::new(v))
                })
                .collect()
        };
        let (rows, columns) = (sums(Axis(0)), sums(Axis(1)));
        if rows.iter().chain(&columns).any(|sum| sum.hi <= 0.0) {
            return Err(StatsError::InvalidArgument(
                "Every row and every column of a contingency table needs a positive sum: \
                 expected frequencies must be positive"
                    .to_string(),
            ));
        }
        let total = rows.iter().fold(DoubleDouble::ZERO, |sum, &row| sum + row);
        Ok(Table {
            cells,
            rows,
            columns,
            total,
        })
    }

    /// The expected frequencies `E = R C / N` under independence.
    pub(crate) fn expected<F: Float>(&self) -> Array2<F> {
        Array2::from_shape_fn(self.cells.raw_dim(), |(i, j)| {
            let e = (self.rows[i] * self.columns[j] / self.total).hi;
            F::from(e).unwrap_or_else(F::nan)
        })
    }

    /// For every cell `R C` and `N (O - E)`; Yates's `correction` moves `O` by 1/2 towards `E`, but
    /// not past it.
    fn distances(&self, correction: bool) -> impl Iterator<Item = (f64, f64)> + '_ {
        let half = self.total.mul_f64(0.5);
        self.cells.indexed_iter().map(move |((i, j), &o)| {
            let product = self.rows[i] * self.columns[j];
            let mut distance = self.total.mul_f64(o) - product;
            if correction {
                let sign = distance.hi.signum();
                let rest = distance.abs() - half;
                distance = if rest.hi <= 0.0 {
                    DoubleDouble::ZERO
                } else {
                    rest.mul_f64(sign)
                };
            }
            (product.hi, distance.hi)
        })
    }

    /// Pearson's statistic, the sum of `(O - E)^2 / E`.
    pub(crate) fn chi_square(&self, correction: bool) -> f64 {
        let sum: f64 = self
            .distances(correction)
            .map(|(product, distance)| distance / product * distance)
            .sum();
        sum / self.total.hi
    }

    /// The statistic of the G-test, `2 sum O ln(O / E)`. The sum of `O - E` is 0, so it is also
    /// `2 sum E ((1 + d) ln(1 + d) - d)` with `d = (O - E) / E`, whose terms are not negative and
    /// do not cancel.
    pub(crate) fn log_likelihood(&self, correction: bool) -> f64 {
        let sum: f64 = self
            .distances(correction)
            .map(|(product, distance)| product * entropy_term(distance / product))
            .sum();
        2.0 * sum / self.total.hi
    }
}

/// `(1 + d) ln(1 + d) - d` for `d >= -1`, by its series `sum_(k>=2) (-d)^k / (k (k - 1))` next to 0.
#[rustfmt::skip]
fn entropy_term(d: f64) -> f64 {
    if d <= -1.0 {
        return 1.0;
    }
    if d.abs() >= 0.2 {
        return (1.0 + d) * d.ln_1p() - d;
    }
    let (mut power, mut sum) = (1.0, 0.0);
    for k in 2..30 {
        let k = f64::from(k);
        sum += power / (k * (k - 1.0));
        power *= -d;
    }
    d * d * sum
}

/// Chi-square test of independence
///
/// # Arguments
///
/// * `observed` - Contingency table in the form of a 2D array
/// * `correction` - If true, apply Yates' correction for continuity
/// * `lambda_` - Optional parameter for log-likelihood ratio (use "log-likelihood" for G-test)
///
/// # Returns
///
/// * Tuple containing (chi2 statistic, p-value, degrees of freedom, expected frequencies)
#[rustfmt::skip]
pub fn chi2_contingency<F>(
    observed: &ArrayView2<F>,
    correction: bool,
    lambda_: Option<&str>,
) -> StatsResult<(F, F, usize, Array2<F>)>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + std::fmt::Debug
        + std::marker::Send
        + std::marker::Sync
        + 'static
        + std::fmt::Display,
{
    // Check input dimensions
    if observed.ndim() != 2 {
        return Err(StatsError::InvalidArgument(format!(
            "observed must be a 2D array, got {}D",
            observed.ndim()
        )));
    }

    let nrows = observed.nrows();
    let ncols = observed.ncols();

    if nrows < 2 || ncols < 2 {
        return Err(StatsError::InvalidArgument(format!(
            "observed contingency table must be at least 2x2, got {}x{}",
            nrows, ncols
        )));
    }

    // Calculate the total sum
    let total: F = observed.iter().copied().sum();

    // Check if the total is zero
    if total <= F::zero() {
        return Err(StatsError::InvalidArgument(
            "The contingency table is empty or contains only zeros".to_string(),
        ));
    }

    let table = Table::new(observed.mapv(to_f64))?;

    // Yates' correction applies to 2x2 tables only
    let correction = correction && nrows == 2 && ncols == 2;
    let chi2 = match lambda_ {
        None => table.chi_square(correction),
        Some("log-likelihood") => table.log_likelihood(correction),
        Some(other) => {
            return Err(StatsError::InvalidArgument(format!(
                "lambda_ must be \"log-likelihood\" or None, got {:?}",
                other
            )));
        }
    };

    // Calculate degrees of freedom
    let dof = (nrows - 1) * (ncols - 1);

    // The upper tail of the chi-square distribution, evaluated directly (not `1 - cdf`)
    let p_value = chi2_sf(chi2, dof as f64);

    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    Ok((convert(chi2), convert(p_value), dof, table.expected()))
}
