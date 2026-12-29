//! Written here, not copied: the points in a list, where upstream has a tree.

use super::l2;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Debug, Clone)]
pub(crate) struct ExactKdTree {
    points: Vec<Vec<f64>>,
    /// The largest coordinate, in absolute value
    pub(super) largest: f64,
    /// The numbers of the points
    pub(super) perm: Vec<usize>,
    /// Upstream's branches: here one
    pub(super) nodes: Vec<()>,
}

impl ExactKdTree {
    pub(crate) fn new(points: Vec<Vec<f64>>) -> Self {
        let sizes = points.iter().flatten().map(|v| v.abs());
        Self {
            largest: sizes.fold(0.0, f64::max),
            perm: (0..points.len()).collect(),
            nodes: vec![()],
            points,
        }
    }

    /// Puts the points in `heap`, by their distances from `q` for coordinates multiplied by `shrink`. All of
    /// them: the first `k` in order are what upstream leaves.
    pub(super) fn search(
        &self,
        node: usize,
        q: &[f64],
        norm: Norm,
        shrink: f64,
        _k: usize,
        heap: &mut BinaryHeap<Candidate>,
    ) {
        let () = self.nodes[node];
        for (index, p) in self.points.iter().enumerate() {
            let p: Vec<f64> = p.iter().map(|v| v * shrink).collect();
            let dist = match norm {
                Norm::L2 => l2(&p, q),
            };
            heap.push(Candidate { dist, index });
        }
    }
}

/// The norms that upstream offers, as far as they are used here
#[derive(Debug, Clone, Copy)]
pub(crate) enum Norm {
    L2,
}

/// A point by its distance, of which the smaller number comes first among equal ones
#[derive(PartialEq)]
pub(super) struct Candidate {
    pub(super) dist: f64,
    pub(super) index: usize,
}

impl Eq for Candidate {}

impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        let by_distance = self.dist.total_cmp(&other.dist);
        by_distance.then(self.index.cmp(&other.index))
    }
}
