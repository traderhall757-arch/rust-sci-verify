//! `scirs2_stats::kde` with the fix: the estimates and the two rules of thumb for the bandwidth. The
//! kernels are scirs2-stats's own.

use crate::centered::{center, compensated_sum, times_power_of_two};
use crate::error::{StatsError, StatsResult};
use crate::quantile_simd::{Interpolation, quartile_range};
use scirs2_stats::kde::Kernel;

/// One-dimensional kernel density estimate.
#[rustfmt::skip]
pub struct KernelDensityEstimate {
    data: Vec<f64>,
    bandwidth: f64,
    kernel: Kernel,
    weights: Option<Vec<f64>>,
}

#[rustfmt::skip]
impl KernelDensityEstimate {
    /// Create a new 1-D KDE with automatic bandwidth (Silverman's rule).
    ///
    /// Panics will not occur; if data is empty, bandwidth is set to 1.0 as a fallback. For data without
    /// spread (one value, or equal ones) the rule gives a bandwidth of 0, and the density is NaN.
    pub fn new(data: &[f64], kernel: Kernel) -> Self {
        Self {
            data: data.to_vec(),
            bandwidth: silverman_bandwidth(data),
            kernel,
            weights: None,
        }
    }

    /// Create a KDE with a user-specified bandwidth.
    ///
    /// The density is NaN for a bandwidth of 0; one that is negative is taken for NaN.
    pub fn with_bandwidth(data: &[f64], bandwidth: f64, kernel: Kernel) -> Self {
        Self {
            data: data.to_vec(),
            bandwidth: if bandwidth >= 0.0 {
                bandwidth
            } else {
                f64::NAN
            },
            kernel,
            weights: None,
        }
    }

    /// Create a weighted KDE.
    ///
    /// `weights` must have the same length as `data` and all entries must be non-negative.
    pub fn with_weights(data: &[f64], weights: &[f64], kernel: Kernel) -> StatsResult<Self> {
        if data.len() != weights.len() {
            return Err(StatsError::DimensionMismatch(format!(
                "data length ({}) != weights length ({})",
                data.len(),
                weights.len()
            )));
        }
        if weights.iter().any(|&w| w < 0.0) {
            return Err(StatsError::InvalidArgument(
                "Weights must be non-negative".to_string(),
            ));
        }
        Ok(Self {
            data: data.to_vec(),
            bandwidth: silverman_bandwidth(data),
            kernel,
            weights: Some(weights.to_vec()),
        })
    }

    /// Return the selected bandwidth.
    pub fn bandwidth(&self) -> f64 {
        self.bandwidth
    }

    /// Evaluate the density estimate at a single point.
    pub fn evaluate(&self, x: f64) -> f64 {
        let n = self.data.len();
        if n == 0 {
            return 0.0;
        }
        let h = self.bandwidth;
        let radius = self.kernel.support_radius();

        match &self.weights {
            None => {
                let sum = compensated_sum(
                    self.data
                        .iter()
                        .filter(|&&xi| radius.is_infinite() || ((x - xi) / h).abs() <= radius)
                        .map(|&xi| self.kernel.evaluate((x - xi) / h)),
                );
                sum / (n as f64 * h)
            }
            Some(w) => {
                let w_sum = compensated_sum(w.iter().copied());
                if w_sum <= 0.0 {
                    return 0.0;
                }
                let sum = compensated_sum(
                    self.data
                        .iter()
                        .zip(w.iter())
                        .filter(|&(&xi, _)| radius.is_infinite() || ((x - xi) / h).abs() <= radius)
                        .map(|(&xi, &wi)| wi * self.kernel.evaluate((x - xi) / h)),
                );
                sum / (w_sum * h)
            }
        }
    }

    /// Evaluate the density at multiple points (vectorised).
    pub fn evaluate_batch(&self, xs: &[f64]) -> Vec<f64> {
        xs.iter().map(|&x| self.evaluate(x)).collect()
    }
}

/// Silverman's rule-of-thumb bandwidth.
///
/// h = 0.9 * min(sigma, IQR/1.34) * n^{-1/5}: 0 for data without spread, and 1 for no data.
#[rustfmt::skip]
pub fn silverman_bandwidth(data: &[f64]) -> f64 {
    let n = data.len();
    if n == 0 {
        return 1.0;
    }
    let sigma = sample_std(data);
    let iqr = interquartile_range(data);
    let a = if iqr > 0.0 {
        sigma.min(iqr / 1.34)
    } else {
        sigma
    };
    0.9 * a * (n as f64).powf(-0.2)
}

/// Scott's rule-of-thumb bandwidth.
///
/// h = 1.059 * sigma * n^{-1/5}: 0 for data without spread, and 1 for no data.
#[rustfmt::skip]
pub fn scott_bandwidth(data: &[f64]) -> f64 {
    let n = data.len();
    if n == 0 {
        return 1.0;
    }
    let sigma = sample_std(data);
    1.059 * sigma * (n as f64).powf(-0.2)
}

/// Two-dimensional kernel density estimator.
#[rustfmt::skip]
pub struct KDE2D {
    x_data: Vec<f64>,
    y_data: Vec<f64>,
    bandwidth_x: f64,
    bandwidth_y: f64,
    kernel: Kernel,
}

#[rustfmt::skip]
impl KDE2D {
    /// Create a 2D KDE from paired data vectors.
    ///
    /// Bandwidths are selected automatically (Silverman's rule for each marginal). Data without spread
    /// in one of the directions, for which there is none, are an error.
    pub fn new(x: &[f64], y: &[f64], kernel: Kernel) -> StatsResult<Self> {
        Self::with_bandwidths(x, y, silverman_bandwidth(x), silverman_bandwidth(y), kernel)
    }

    /// Create a 2D KDE with explicit bandwidths.
    pub fn with_bandwidths(
        x: &[f64],
        y: &[f64],
        bandwidth_x: f64,
        bandwidth_y: f64,
        kernel: Kernel,
    ) -> StatsResult<Self> {
        if x.len() != y.len() {
            return Err(StatsError::DimensionMismatch(format!(
                "x length ({}) != y length ({})",
                x.len(),
                y.len()
            )));
        }
        if x.is_empty() {
            return Err(StatsError::InvalidArgument(
                "Data arrays must not be empty".to_string(),
            ));
        }
        if bandwidth_x <= 0.0 || bandwidth_y <= 0.0 {
            return Err(StatsError::InvalidArgument(
                "Bandwidths must be positive".to_string(),
            ));
        }

        Ok(Self {
            x_data: x.to_vec(),
            y_data: y.to_vec(),
            bandwidth_x,
            bandwidth_y,
            kernel,
        })
    }

    /// Evaluate the 2D density estimate at a single point (x, y).
    ///
    /// Uses the product kernel: K_h(x, y) = K(u_x / h_x) * K(u_y / h_y) / (h_x h_y).
    pub fn evaluate(&self, x: f64, y: f64) -> f64 {
        let n = self.x_data.len();
        if n == 0 {
            return 0.0;
        }
        let hx = self.bandwidth_x;
        let hy = self.bandwidth_y;
        let radius = self.kernel.support_radius();

        let sum = compensated_sum(
            self.x_data
                .iter()
                .zip(self.y_data.iter())
                .filter(|&(&xi, &yi)| {
                    if radius.is_infinite() {
                        true
                    } else {
                        ((x - xi) / hx).abs() <= radius && ((y - yi) / hy).abs() <= radius
                    }
                })
                .map(|(&xi, &yi)| {
                    let kx = self.kernel.evaluate((x - xi) / hx);
                    let ky = self.kernel.evaluate((y - yi) / hy);
                    kx * ky
                }),
        );

        sum / (n as f64 * hx * hy)
    }
}

/// 0 exactly for equal values, whatever their mean rounds to.
#[rustfmt::skip]
fn sample_std(data: &[f64]) -> f64 {
    let n = data.len();
    if n < 2 {
        return 0.0;
    }
    let (samples, exponent) = center(&[data]);
    let variance = samples[0].squares_about_mean() / (n as f64 - 1.0);
    times_power_of_two(variance.sqrt(), exponent)
}

#[rustfmt::skip]
fn interquartile_range(data: &[f64]) -> f64 {
    if data.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    let mut sorted = data.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    quartile_range(sorted.len(), Interpolation::Linear, |i| sorted[i])
}
