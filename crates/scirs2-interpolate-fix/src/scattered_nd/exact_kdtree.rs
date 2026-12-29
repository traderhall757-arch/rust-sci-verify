//! `scirs2_interpolate`'s nearest points for distances of any size.

mod list;

pub(crate) use list::{ExactKdTree, Norm};

use list::Candidate;
use std::collections::BinaryHeap;

/// The Euclidean distance.
#[rustfmt::skip]
fn l2(a: &[f64], b: &[f64]) -> f64 {
    let square = a
        .iter()
        .zip(b.iter())
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>();
    if square.is_normal() {
        square.sqrt()
    } else {
        scaled_l2(a, b)
    }
}

/// 2^1000: from here on the distance of two points may exceed the largest number.
#[rustfmt::skip]
const HUGE: f64 = 1.071_508_607_186_267_3e301;

/// 2^-20
#[rustfmt::skip]
const SHRINK: f64 = 1.0 / 1_048_576.0;

/// The Euclidean distance where the squares leave the range of numbers (distances above about
/// 1e154 or below 1e-154, and 0): the differences are first divided by the size of the largest.
#[cold]
#[rustfmt::skip]
fn scaled_l2(a: &[f64], b: &[f64]) -> f64 {
    let differences = || a.iter().zip(b.iter()).map(|(x, y)| x - y);
    let largest = differences().fold(0.0, |m, d| f64::max(m, d.abs()));
    // the power of two at or below `largest`, a normal number: its exponent bits alone
    let size = largest.clamp(f64::MIN_POSITIVE, f64::MAX);
    let unit = f64::from_bits(size.to_bits() & f64::INFINITY.to_bits());
    let square: f64 = differences().map(|d| (d / unit) * (d / unit)).sum();
    square.sqrt() * unit
}

#[rustfmt::skip]
impl ExactKdTree {
    /// The `k` nearest points to `q` as `(index, distance)`, ordered by `(distance, index)`.
    pub(crate) fn k_nearest(&self, q: &[f64], k: usize, norm: Norm) -> Vec<(usize, f64)> {
        let k = k.min(self.perm.len());
        if k == 0 || self.nodes.is_empty() {
            return Vec::new();
        }
        let mut heap = BinaryHeap::with_capacity(k + 1);
        // near the largest number a distance may not be representable although its order is
        // well defined: points and query are then compared 2^-20 times their size
        let largest = q.iter().fold(self.largest, |m, v| m.max(v.abs()));
        if largest < HUGE {
            self.search(0, q, norm, 1.0, k, &mut heap);
        } else {
            let q: Vec<f64> = q.iter().map(|v| v * SHRINK).collect();
            self.search(0, &q, norm, SHRINK, k, &mut heap);
        }
        let mut out: Vec<Candidate> = heap.into_vec();
        out.sort();
        let unit = if largest < HUGE { 1.0 } else { SHRINK };
        out.into_iter().map(|c| (c.index, c.dist / unit)).collect()
    }
}
