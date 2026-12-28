//! `scirs2_stats::KernelDensityEstimator` and `kernel_density_estimation` with the fix.

use super::{GmmFloat, f64_to_f};
use crate::centered::{compensated_sum, to_f64};
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::{Array1, Array2, ArrayView1, ArrayView2};
use scirs2_core::validation::checkarray_finite;
use scirs2_stats::{BandwidthMethod, KDEConfig, KernelType};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_2_SQRT_PI, PI};
use std::marker::PhantomData;

/// Kernel Density Estimation
#[rustfmt::skip]
pub struct KernelDensityEstimator<F> {
    /// Kernel type
    pub kernel: KernelType,
    /// Bandwidth
    pub bandwidth: F,
    /// Configuration
    pub config: KDEConfig,
    /// Training data
    pub trainingdata: Option<Array2<F>>,
    _phantom: PhantomData<F>,
}

#[rustfmt::skip]
impl<F: GmmFloat> KernelDensityEstimator<F> {
    /// Create new KDE
    pub fn new(kernel: KernelType, bandwidth: F, config: KDEConfig) -> Self {
        Self {
            kernel,
            bandwidth,
            config,
            trainingdata: None,
            _phantom: PhantomData,
        }
    }

    /// Fit KDE to data
    pub fn fit(&mut self, data: &ArrayView2<F>) -> StatsResult<()> {
        checkarray_finite(data, "data")?;

        if data.is_empty() {
            return Err(StatsError::InvalidArgument(
                "Data cannot be empty".to_string(),
            ));
        }

        if self.config.bandwidth_method != BandwidthMethod::Fixed {
            self.bandwidth = self.select_bandwidth_scalar(data)?;
        }

        self.trainingdata = Some(data.to_owned());
        Ok(())
    }

    fn select_bandwidth_scalar(&self, data: &ArrayView2<F>) -> StatsResult<F> {
        let (n, d) = data.dim();

        match self.config.bandwidth_method {
            BandwidthMethod::Scott => {
                let exp: F = f64_to_f(-1.0 / (d as f64 + 4.0), "scott_exp")?;
                let n_f: F = f64_to_f(n as f64, "n_scott")?;
                Ok(n_f.powf(exp))
            }
            BandwidthMethod::Silverman => {
                let factor_exp: F = f64_to_f(1.0 / (d as f64 + 4.0), "silv_exp")?;
                let factor_base: F = f64_to_f(4.0 / (d as f64 + 2.0), "silv_base")?;
                let n_exp: F = f64_to_f(-1.0 / (d as f64 + 4.0), "silv_n_exp")?;
                let n_f: F = f64_to_f(n as f64, "n_silv")?;
                Ok(factor_base.powf(factor_exp) * n_f.powf(n_exp))
            }
            BandwidthMethod::CrossValidation => self.cross_validation_bandwidth(data),
            BandwidthMethod::Fixed => Ok(self.bandwidth),
        }
    }

    fn cross_validation_bandwidth(&self, data: &ArrayView2<F>) -> StatsResult<F> {
        let (n, d) = data.dim();
        let exp: F = f64_to_f(-1.0 / (d as f64 + 4.0), "cv_exp")?;
        let n_f: F = f64_to_f(n as f64, "n_cv")?;
        Ok(n_f.powf(exp))
    }

    /// Evaluate density at given points
    pub fn score_samples(&self, points: &ArrayView2<F>) -> StatsResult<Array1<F>> {
        let trainingdata = self.trainingdata.as_ref().ok_or_else(|| {
            StatsError::InvalidArgument("KDE must be fitted before evaluation".into())
        })?;
        checkarray_finite(points, "points")?;

        if points.ncols() != trainingdata.ncols() {
            return Err(StatsError::DimensionMismatch(format!(
                "Points dimension ({}) must match training data dimension ({})",
                points.ncols(),
                trainingdata.ncols()
            )));
        }

        let h = to_f64(self.bandwidth);
        if h.is_nan() || h <= 0.0 {
            return Err(StatsError::InvalidArgument(
                "Bandwidth must be positive".to_string(),
            ));
        }

        let density = |point: ArrayView1<F>| {
            let distances = trainingdata.rows().into_iter().map(|row| {
                let squares = point.iter().zip(row).map(|(&x, &y)| {
                    // In units of the bandwidth, whose square can overflow or underflow.
                    let u = (to_f64(x) - to_f64(y)) / h;
                    u * u
                });
                squares.sum::<f64>()
            });
            F::from(self.density(distances.collect(), h, trainingdata.ncols()))
                .unwrap_or_else(F::nan)
        };
        Ok(points.rows().into_iter().map(density).collect())
    }

    /// The density from the squared distances to the training points, in units of the bandwidth `h`, in
    /// `d` dimensions. The kernel is a function of the distance, so its integral, which has to be 1, depends
    /// on the number of dimensions.
    fn density(&self, squares: Vec<f64>, h: f64, d: usize) -> f64 {
        let n = squares.len() as f64;
        let dimensions = d as f64;
        if self.kernel == KernelType::Gaussian {
            // Relative to the nearest point: the exponential can underflow where the density, for a small
            // bandwidth in many dimensions, does not.
            let nearest = squares.iter().copied().fold(f64::INFINITY, f64::min);
            if nearest == f64::INFINITY {
                return 0.0;
            }
            let sum = compensated_sum(squares.iter().map(|s| (0.5 * (nearest - s)).exp()));
            let height = 0.5 * FRAC_2_SQRT_PI * FRAC_1_SQRT_2 / h;
            let (peak, decay) = (height.powf(dimensions), (-0.5 * nearest).exp());
            return if peak.is_normal() && decay.is_normal() {
                sum / n * decay * peak
            } else {
                sum / n * (dimensions * height.ln() - 0.5 * nearest).exp()
            };
        }

        // The volume of the unit ball: pi^(d/2) / Gamma(d/2 + 1).
        let steps = (2..=d).rev().step_by(2);
        let volume = steps.fold(if d % 2 == 1 { 2.0 } else { 1.0 }, |v, k| {
            v * 2.0 * PI / k as f64
        });
        let profile = |u: f64| match self.kernel {
            KernelType::Epanechnikov => 1.0 - u * u,
            KernelType::Triangular => 1.0 - u,
            KernelType::Cosine => (0.5 * PI * u).cos(),
            KernelType::Uniform | KernelType::Gaussian => 1.0,
        };
        // The mean of the profile over the ball.
        let mean = match self.kernel {
            KernelType::Epanechnikov => 2.0 / (dimensions + 2.0),
            KernelType::Triangular => 1.0 / (dimensions + 1.0),
            KernelType::Cosine => mean_cosine(dimensions),
            KernelType::Uniform | KernelType::Gaussian => 1.0,
        };
        let inside = squares.iter().filter(|&&s| s <= 1.0);
        let sum = compensated_sum(inside.map(|s| profile(s.sqrt())));
        sum / (n * volume * mean) * h.powf(-dimensions)
    }
}

/// `d` times the integral of `cos(pi r / 2) r^(d - 1)` over `r` from 0 to 1. In `1 - r` the cosine is a
/// sine, whose power series gives the terms `(-1)^k (pi / 2)^(2k + 1) d! / (d + 2k + 1)!`.
#[rustfmt::skip]
fn mean_cosine(d: f64) -> f64 {
    let mut term = 0.5 * PI / (d + 1.0);
    let mut sum = 0.0;
    for k in 1..12 {
        sum += term;
        let k = 2.0 * f64::from(k);
        term *= -0.25 * PI * PI / ((d + k) * (d + k + 1.0));
    }
    sum
}

/// Evaluate KDE density at query points
#[rustfmt::skip]
pub fn kernel_density_estimation<F: GmmFloat>(
    data: &ArrayView2<F>,
    points: &ArrayView2<F>,
    kernel: Option<KernelType>,
    bandwidth: Option<F>,
) -> StatsResult<Array1<F>> {
    let kernel = kernel.unwrap_or(KernelType::Gaussian);
    let bandwidth = match bandwidth {
        Some(b) => b,
        None => {
            let n = data.nrows();
            let d = data.ncols();
            let exp: F = f64_to_f(-1.0 / (d as f64 + 4.0), "default_bw_exp")?;
            let n_f: F = f64_to_f(n as f64, "default_bw_n")?;
            n_f.powf(exp)
        }
    };

    // Any other method would replace the bandwidth.
    let config = KDEConfig {
        bandwidth_method: BandwidthMethod::Fixed,
        ..KDEConfig::default()
    };
    let mut kde = KernelDensityEstimator::new(kernel, bandwidth, config);
    kde.fit(data)?;
    kde.score_samples(points)
}
