//! `scirs2_interpolate`'s Clough-Tocher interpolation. The triangles are the release's.

mod clough_tocher;

use clough_tocher::{estimate_gradients, evaluate_in_triangle};
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_interpolate::error::InterpolateResult;
use scirs2_interpolate::triangulation_interp::{DelaunayTriangulation, Triangle};

/// scirs2-interpolate's `TriangulationInterpolator` with the method of Clough and Tocher and NaN outside the triangles
#[derive(Debug, Clone)]
pub struct TriangulationInterpolator {
    triangles: DelaunayNd,
    values: Vec<f64>,
    gradients: Vec<[f64; 2]>,
    /// How often the estimate of the gradients went over all points
    pub sweeps: usize,
}

impl TriangulationInterpolator {
    /// `scipy.interpolate.CloughTocher2DInterpolator(points, values, tol=tol, maxiter=maxiter)`
    ///
    /// # Errors
    ///
    /// Those of scirs2-interpolate: no triangles, or gradients that do not settle.
    pub fn clough_tocher_with_options(
        points: &Array2<f64>,
        values: &Array1<f64>,
        tol: f64,
        maxiter: usize,
    ) -> InterpolateResult<Self> {
        let points: Vec<[f64; 2]> = points.rows().into_iter().map(|p| [p[0], p[1]]).collect();
        let triangles = DelaunayNd(DelaunayTriangulation::new(&points)?);
        let values = values.to_vec();
        let estimate = estimate_gradients(&triangles, &values, tol, maxiter)?;
        Ok(Self {
            triangles,
            values,
            gradients: estimate.gradients,
            sweeps: estimate.sweeps,
        })
    }

    /// The value at a point, NaN outside the triangles.
    #[must_use]
    pub fn evaluate_point(&self, x: f64, y: f64) -> f64 {
        let found = self.triangles.0.find_containing_triangle(x, y);
        found.map_or(f64::NAN, |(s, weights)| {
            evaluate_in_triangle(&self.triangles, s, &weights, &self.values, &self.gradients)
        })
    }
}

/// The triangles by upstream's names for them in any number of dimensions
#[derive(Debug, Clone)]
struct DelaunayNd(DelaunayTriangulation<f64>);

impl DelaunayNd {
    fn n_points(&self) -> usize {
        self.0.points().len()
    }

    fn n_simplices(&self) -> usize {
        self.0.num_triangles()
    }

    fn point(&self, i: usize) -> &[f64] {
        &self.0.points()[i]
    }

    fn simplex(&self, s: usize) -> &[usize] {
        let Triangle { vertices } = &self.0.triangles()[s];
        vertices
    }

    fn neighbor(&self, s: usize, k: usize) -> Option<usize> {
        self.0.neighbor(s, k)
    }
}
