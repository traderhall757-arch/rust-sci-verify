//! `fit_low_level_regression_model` of linregress 0.5.4 with the fix in `fixes/linregress/` applied, so the harness can
//! verify it before it is offered upstream. Root causes and evidence: `findings/101-linregress-p-values.md`,
//! `findings/175-linregress-extreme-size.md` and `findings/176-linregress-constant-x.md`.
//!
//! The patch solves the least squares problem anew, in `least_squares.rs`: every column relative to its first value and
//! in units of its own size, made orthogonal with twice the digits of a double. And it has a new tail of Student's t
//! distribution, in `stats.rs`. A regressor that is the same for every observation is an error now.
//!
//! **Left out:** `FormulaRegressionBuilder`, which puts the columns together, and the function without statistics. Both
//! call `fit_ols` like the one here; the patch changes only that call of theirs, and the upstream tests cover them.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from linregress 0.5.4 (<https://github.com/n1m3/linregress>, the crates.io source) after applying the patch.
//! linregress is licensed MIT (`LICENSE-MIT-linregress`). The two new files are written here and copy no code of others.
//! Their sources: T. J. Dekker, Numer. Math. 18 (1971) 224-242 (twice the working precision); DLMF 8.17.20, 5.11.14, and
//! A. R. DiDonato and A. H. Morris, ACM Trans. Math. Softw. 18 (1992) 360-373 (Student's t); C. Chiarella and
//! A. Reichel, Math. Comp. 22 (1968) 137-143, and D. B. Hunter and T. Regan, Math. Comp. 26 (1972) 539-541 (erfc).
//!
//! **Verified accuracy** (`reports/linregress-fix-0.1.0.md`): every point, worst error 6.6e-15 for the p-value, 2.9e-16 for everything else. Off the grid, with one to four regressors:
//! finding 101, "Fix".
#![allow(clippy::float_cmp)]

use linregress::Error;
use nalgebra::DMatrix;

use crate::least_squares::{LeastSquares, solve};
use crate::stats::students_t_two_tails;

macro_rules! ensure {
    ($predicate:expr, $error:expr) => {
        if !$predicate {
            return Err($error);
        }
    };
}

#[rustfmt::skip]
mod least_squares;
#[rustfmt::skip]
mod stats;

/// A fitted regression model
///
/// Is the result of [`fit_low_level_regression_model`].
///
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub struct LowLevelRegressionModel {
    /// The model's intercept and slopes (also known as betas).
    parameters: Vec<f64>,
    /// The standard errors of the parameter estimates.
    se: Vec<f64>,
    /// Sum of squared residuals.
    ssr: f64,
    /// R-squared of the model.
    rsquared: f64,
    /// Adjusted R-squared of the model.
    rsquared_adj: f64,
    /// The two-tailed p-values for the t-statistics of the params.
    pvalues: Vec<f64>,
    /// The residuals of the model.
    residuals: Vec<f64>,
    ///  A scale factor for the covariance matrix.
    ///
    ///  Note that the square root of `scale` is often
    ///  called the standard error of the regression.
    scale: f64,
}

impl LowLevelRegressionModel {
    #[rustfmt::skip]
    fn from_low_level_regression(low_level_result: LeastSquares) -> Result<Self, Error> {
        let n = low_level_result.residuals.len();
        let df_resid = low_level_result.degrees_of_freedom;
        ensure!(
            df_resid >= 1,
            Error::ModelFittingError(
                "There are not enough residual degrees of freedom to perform statistics on this model".into()));
        let ssr = low_level_result.ssr;
        let scale = ssr / df_resid as f64;
        let root = (df_resid as f64).sqrt();
        let se = low_level_result.spreads.iter().map(|s| s / root).collect();
        let rsquared = 1. - low_level_result.unexplained;
        let rsquared_adj = 1. - (n - 1) as f64 / df_resid as f64 * low_level_result.unexplained;
        let pvalues = low_level_result
            .ratios
            .iter()
            .map(|ratio| students_t_two_tails(ratio.abs(), df_resid as f64))
            .collect();
        let parameters = low_level_result.parameters;
        let residuals = low_level_result.residuals;
        Ok(Self {
            parameters,
            se,
            ssr,
            rsquared,
            rsquared_adj,
            pvalues,
            residuals,
            scale,
        })
    }

    /// The two-tailed p-values for the t-statistics of the parameters
    #[inline]
    #[rustfmt::skip]
    pub fn p_values(&self) -> &[f64] {
        &self.pvalues
    }

    /// The residuals of the model
    #[inline]
    #[rustfmt::skip]
    pub fn residuals(&self) -> &[f64] {
        &self.residuals
    }

    /// The model's intercept and slopes (also known as betas)
    #[inline]
    #[rustfmt::skip]
    pub fn parameters(&self) -> &[f64] {
        &self.parameters
    }

    /// The standard errors of the parameter estimates
    #[inline]
    #[rustfmt::skip]
    pub fn se(&self) -> &[f64] {
        &self.se
    }

    /// Sum of squared residuals
    #[inline]
    #[rustfmt::skip]
    pub fn ssr(&self) -> f64 {
        self.ssr
    }

    /// R-squared of the model
    #[inline]
    #[rustfmt::skip]
    pub fn rsquared(&self) -> f64 {
        self.rsquared
    }

    /// Adjusted R-squared of the model
    #[inline]
    #[rustfmt::skip]
    pub fn rsquared_adj(&self) -> f64 {
        self.rsquared_adj
    }

    /// A scale factor for the covariance matrix
    ///
    /// Note that the square root of `scale` is often
    /// called the standard error of the regression.
    #[inline]
    #[rustfmt::skip]
    pub fn scale(&self) -> f64 {
        self.scale
    }
}

/// Fit a regression model directly on a matrix of input data
///
/// Expects a matrix in the format
///
/// | regressand | intercept | regressor 1 | regressor 2 | …   |
/// |------------|-----------|-------------|-------------|-----|
/// | value      | 1.0       | value       | value       | …   |
/// | ⋮          | ⋮         | ⋮           | ⋮           | ⋮   |
///
/// in row major order.
///
/// # Note
/// - The matrix should already contain the `intercept` column consisting of only the value `1.0`.
/// - No validation of the data is performed, except for a simple dimension consistency check.
///
/// # Example
/// ```
/// # fn main() -> Result<(), linregress::Error> {
/// use linregress::assert_slices_almost_eq;
/// use linregress_fix::fit_low_level_regression_model;
///
/// let data_row_major: Vec<f64> = vec![
///     1., 1.0, 1., 7.,
///     3., 1.0, 2., 6.,
///     4., 1.0, 3., 5.,
///     5., 1.0, 4., 4.,
///     2., 1.0, 5., 3.,
///     3., 1.0, 6., 2.,
///     4., 1.0, 7., 1.,
/// ];
/// let model = fit_low_level_regression_model(&data_row_major, 7, 4)?;
/// let params = [
///     0.09523809523809518f64,
///     0.5059523809523807,
///     0.2559523809523811,
/// ];
/// assert_slices_almost_eq!(model.parameters(), &params);
/// # Ok(())
/// # }
/// ```
#[rustfmt::skip]
pub fn fit_low_level_regression_model(
    data_row_major: &[f64],
    num_rows: usize,
    num_columns: usize,
) -> Result<LowLevelRegressionModel, Error> {
    let regression = get_low_level_regression(data_row_major, num_rows, num_columns)?;
    let model = LowLevelRegressionModel::from_low_level_regression(regression)?;
    Ok(model)
}

#[rustfmt::skip]
fn get_low_level_regression(
    data_row_major: &[f64],
    num_rows: usize,
    num_columns: usize,
) -> Result<LeastSquares, Error> {
    ensure!(
        !data_row_major.is_empty() && num_rows * num_columns == data_row_major.len(),
        Error::InconsistentVectors
    );
    let data = DMatrix::from_row_slice(num_rows, num_columns, data_row_major);
    let inputs = data.view((0, 0), (num_rows, 1));
    let inputs: Vec<f64> = inputs.iter().copied().collect();
    let outputs: DMatrix<f64> = data.view((0, 1), (num_rows, num_columns - 1)).into_owned();
    fit_ols(&inputs, &outputs)
}

/// Performs ordinary least squared linear regression
#[rustfmt::skip]
fn fit_ols(inputs: &[f64], outputs: &DMatrix<f64>) -> Result<LeastSquares, Error> {
    ensure!(
        !inputs.is_empty(),
        Error::ModelFittingError(
            "Fitting the model failed because the input vector is empty".into()
        )
    );
    ensure!(
        outputs.nrows() >= 1 && outputs.ncols() >= 1,
        Error::ModelFittingError(
            "Fitting the model failed because the output matrix is empty".into()
        )
    );
    ensure!(
        outputs.ncols() >= 2,
        Error::ModelFittingError("Invalid parameter matrix".into())
    );
    // nalgebra stores the matrix by columns.
    let columns: Vec<&[f64]> = outputs.as_slice().chunks(outputs.nrows()).collect();
    solve(inputs, &columns)
}
