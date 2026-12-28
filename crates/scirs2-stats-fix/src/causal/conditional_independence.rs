//! `scirs2_stats`'s G test of conditional independence with the fix.

use crate::contingency::Table;
use crate::error::StatsResult;
use scirs2_core::ndarray::{Array2, ArrayView2, Axis};
use scirs2_core::numeric::gammainc::chi2_sf;
use scirs2_stats::causal::conditional_independence::{CITestResult, ConditionalIndependenceTest};

/// G-squared (likelihood-ratio) conditional independence test for discrete data.
///
/// Tests X independent Y | Z using G^2 = 2 * sum N_{xyz} * ln(N_{xyz} * N_{z} / (N_{xz} * N_{yz}))
/// which is asymptotically chi-squared distributed.
///
/// Data values are discretised by rounding to nearest integer.
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub struct GSquaredTest {
    /// Significance level (default 0.05).
    pub alpha: f64,
    /// Number of discretisation bins (0 = use raw integer values).
    pub n_bins: usize,
}

#[rustfmt::skip]
impl GSquaredTest {
    /// Create a G-squared test with the given significance level and bin count.
    pub fn new(alpha: f64, n_bins: usize) -> Self {
        Self { alpha, n_bins }
    }

    /// Discretise continuous data into integer levels.
    fn discretise(&self, data: ArrayView2<f64>) -> Array2<i64> {
        let (n, p) = data.dim();
        let mut result = Array2::<i64>::zeros((n, p));

        if self.n_bins == 0 {
            // Use raw rounding
            for i in 0..n {
                for j in 0..p {
                    result[[i, j]] = data[[i, j]].round() as i64;
                }
            }
        } else {
            // Quantile-based binning per column
            for j in 0..p {
                let mut col_vals: Vec<f64> = (0..n).map(|i| data[[i, j]]).collect();
                col_vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let min_v = col_vals.first().copied().unwrap_or(0.0);
                let max_v = col_vals.last().copied().unwrap_or(1.0);
                let range = (max_v - min_v).max(f64::EPSILON);
                for i in 0..n {
                    let bin = ((data[[i, j]] - min_v) / range * self.n_bins as f64) as i64;
                    result[[i, j]] = bin.min(self.n_bins as i64 - 1).max(0);
                }
            }
        }
        result
    }
}

#[rustfmt::skip]
impl ConditionalIndependenceTest for GSquaredTest {
    fn test(
        &self,
        x: usize,
        y: usize,
        z_set: &[usize],
        data: ArrayView2<f64>,
    ) -> StatsResult<CITestResult> {
        let n = data.nrows();
        let discrete = self.discretise(data);

        // Collect unique levels for each variable
        let x_levels = unique_levels(&discrete, x);
        let y_levels = unique_levels(&discrete, y);

        // Build Z-configurations
        let z_configs = if z_set.is_empty() {
            vec![vec![0i64]] // single dummy config
        } else {
            cartesian_z_configs(&discrete, z_set)
        };

        let mut g2 = 0.0_f64;
        let mut df = 0_usize;

        for z_config in &z_configs {
            // The counts of the observations with this z-config
            let mut counts = Array2::<f64>::zeros((x_levels.len(), y_levels.len()));
            for i in 0..n {
                let matches = z_set
                    .iter()
                    .zip(z_config)
                    .all(|(&zj, &level)| discrete[[i, zj]] == level);
                let position =
                    |levels: &[i64], j| levels.iter().position(|&v| v == discrete[[i, j]]);
                if let (true, Some(a), Some(b)) =
                    (matches, position(&x_levels, x), position(&y_levels, y))
                {
                    counts[[a, b]] += 1.0;
                }
            }

            // Levels that do not occur here add nothing to the statistic.
            let used = |axis| -> Vec<usize> {
                let lines = counts.axis_iter(axis).enumerate();
                lines
                    .filter(|(_, line)| line.sum() > 0.0)
                    .map(|(k, _)| k)
                    .collect()
            };
            let (rows, columns) = (used(Axis(0)), used(Axis(1)));
            if rows.is_empty() {
                continue;
            }
            let table = counts.select(Axis(0), &rows).select(Axis(1), &columns);
            g2 += Table::new(table)?.log_likelihood(false);
            df += (x_levels.len().saturating_sub(1)) * (y_levels.len().saturating_sub(1));
        }
        if df == 0 {
            return Ok(CITestResult {
                statistic: 0.0,
                p_value: 1.0,
                reject: false,
            });
        }

        // Chi-squared p-value approximation
        let p_value = chi2_sf(g2, df as f64);

        Ok(CITestResult {
            statistic: g2,
            p_value,
            reject: p_value <= self.alpha,
        })
    }
}

/// Unique integer levels in a column of a discrete matrix.
#[rustfmt::skip]
fn unique_levels(data: &Array2<i64>, col: usize) -> Vec<i64> {
    let mut levels: Vec<i64> = data.column(col).iter().copied().collect();
    levels.sort();
    levels.dedup();
    levels
}

/// Build all unique Z-configurations observed in the data.
#[rustfmt::skip]
fn cartesian_z_configs(data: &Array2<i64>, z_set: &[usize]) -> Vec<Vec<i64>> {
    let n = data.nrows();
    let mut configs = std::collections::HashSet::new();
    for i in 0..n {
        let config: Vec<i64> = z_set.iter().map(|&zj| data[[i, zj]]).collect();
        configs.insert(config);
    }
    configs.into_iter().collect()
}
