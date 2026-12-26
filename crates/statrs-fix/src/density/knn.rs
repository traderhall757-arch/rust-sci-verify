//! The nearest-neighbour density estimate, unchanged but for the neighbours that it takes.

use super::nearest_neighbors;
use crate::function::gamma::gamma;
use core::f64::consts::PI;
use statrs::density::{Container, DensityError};

/// The density at `x`: the share of `samples` among the neighbours over the volume of the ball
/// that holds them.
#[rustfmt::skip]
pub fn knn_pdf<X, S>(x: &X, samples: &S, bandwidth: Option<f64>) -> Result<f64, DensityError>
where
    S: AsRef<[X]> + Container,
    X: AsRef<[f64]> + Container + PartialEq,
{
    let n_samples = samples.length() as f64;
    let (neighbors, k) = nearest_neighbors(x, samples, bandwidth)?;
    if neighbors.is_empty() {
        Err(DensityError::EmptyNeighborhood)
    } else {
        let radius = neighbors.last().unwrap().sqrt();
        let d = x.length() as f64;
        Ok((k / n_samples) * (gamma(d / 2. + 1.) / (PI.powf(d / 2.) * radius.powf(d))))
    }
}
