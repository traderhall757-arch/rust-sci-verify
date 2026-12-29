//! `scirs2_interpolate`'s nearest-point interpolation, for distances of any size. Upstream's tree is left out: the
//! points are compared one after the other, which finds the same one.

mod exact_kdtree;

use exact_kdtree::{ExactKdTree, Norm};
use scirs2_core::ndarray::{Array1, ArrayView1, ArrayView2};

/// scirs2-interpolate's interpolator of the same name
#[derive(Debug, Clone)]
pub struct NearestNeighborInterpolator {
    tree: ExactKdTree,
    values: Array1<f64>,
}

/// `scipy.interpolate.NearestNDInterpolator(points, values)`
#[must_use]
pub fn make_nearest_neighbor_interpolator(
    points: &ArrayView2<f64>,
    values: &ArrayView1<f64>,
) -> NearestNeighborInterpolator {
    let points: Vec<Vec<f64>> = points.rows().into_iter().map(|p| p.to_vec()).collect();
    NearestNeighborInterpolator {
        tree: ExactKdTree::new(points),
        values: values.to_owned(),
    }
}

impl NearestNeighborInterpolator {
    /// The value of the point nearest to each of the queries, the first of several; NaN without points.
    #[must_use]
    pub fn evaluate(&self, queries: &ArrayView2<f64>) -> Array1<f64> {
        let nearest = |q: ArrayView1<f64>| {
            let found = self.tree.k_nearest(&q.to_vec(), 1, Norm::L2);
            found.first().map_or(f64::NAN, |&(i, _)| self.values[i])
        };
        queries.rows().into_iter().map(nearest).collect()
    }
}
