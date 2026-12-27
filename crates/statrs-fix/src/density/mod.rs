//! The density estimates with a bandwidth that is a distance, as documented (finding 241).

pub mod kde;
pub mod knn;
use kdtree::{KdTree, distance::squared_euclidean};
use statrs::density::{Container, DensityError, NearestNeighbors};

/// The number of neighbours by Orava's formula, unchanged.
#[rustfmt::skip]
fn orava_optimal_k(n_samples: f64) -> f64 {
    // Adapted from K-nearest neighbour kernel density estimation, the choice of optimal k; Jan Orava 2012
    (0.587 * n_samples.powf(4.0 / 5.0)).round().max(1.)
}

/// The squared distances of the samples within `bandwidth` of `x`, or of the nearest ones without
/// a bandwidth, and their number.
#[rustfmt::skip]
pub(crate) fn nearest_neighbors<S, X>(
    x: &X,
    samples: &S,
    bandwidth: Option<f64>,
) -> Result<NearestNeighbors, DensityError>
where
    S: AsRef<[X]> + Container,
    X: AsRef<[f64]> + Container + PartialEq,
{
    if samples.length() == 0 {
        return Err(DensityError::EmptySample);
    }
    let n_samples = samples.length() as f64;
    let d = x.length();
    let mut tree = KdTree::with_capacity(d, 2usize.pow(n_samples.log2() as u32));
    for (position, sample) in samples.as_ref().iter().enumerate() {
        tree.add(sample.clone(), position)?;
    }
    if let Some(bandwidth) = bandwidth {
        // The tree compares squares of distances. The sign stays, so that nothing
        // lies within a negative bandwidth.
        let radius = bandwidth * bandwidth.abs();
        let neighbors = tree.within(x.as_ref(), radius, &squared_euclidean)?;
        let k = neighbors.len() as f64;
        Ok((neighbors.into_iter().map(|r| r.0).collect(), k))
    } else {
        let k = orava_optimal_k(n_samples);
        Ok((
            tree.nearest(x.as_ref(), k as usize, &squared_euclidean)?
                .into_iter()
                .map(|r| r.0)
                .collect(),
            k,
        ))
    }
}
