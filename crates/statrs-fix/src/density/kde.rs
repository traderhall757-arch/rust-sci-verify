//! The kernel density estimate, unchanged but for the neighbours that it takes.

use super::nearest_neighbors;
use kdtree::distance::squared_euclidean;
use statrs::density::{Container, DensityError};
use statrs::function::kernel::{Gaussian, Kernel as _};

/// The density at `x` from `samples` with a Gaussian kernel as wide as the distance of the
/// farthest of the neighbours.
#[rustfmt::skip]
pub fn kde_pdf<S, X>(x: &X, samples: &S, bandwidth: Option<f64>) -> Result<f64, DensityError>
where
    S: AsRef<[X]> + Container,
    X: AsRef<[f64]> + Container + PartialEq,
{
    let n_samples = samples.length() as f64;
    let neighbors = nearest_neighbors(x, samples, bandwidth)?.0;
    if neighbors.is_empty() {
        Err(DensityError::EmptyNeighborhood)
    } else {
        let radius = neighbors.last().unwrap().sqrt(); // safe to unwrap here since `neighbors` is not empty
        let d = x.length() as i32;
        Ok((1. / (n_samples * radius.powi(d)))
            * samples
                .as_ref()
                .iter()
                .map(|xi| {
                    Gaussian.evaluate(squared_euclidean(x.as_ref(), xi.as_ref()).sqrt() / radius)
                        / crate::consts::SQRT_2PI.powi(d - 1)
                })
                .sum::<f64>())
    }
}
