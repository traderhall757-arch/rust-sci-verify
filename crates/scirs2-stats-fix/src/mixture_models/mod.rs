//! What `scirs2_stats`'s kernel density estimator takes from its module for mixture models.

use crate::error::{StatsError, StatsResult};
use scirs2_core::numeric::{Float, FromPrimitive};

pub mod kde;

/// The numbers of the estimator, `f32` and `f64`.
pub trait GmmFloat: Float + FromPrimitive + std::iter::Sum + std::fmt::Display {}

impl<F: Float + FromPrimitive + std::iter::Sum + std::fmt::Display> GmmFloat for F {}

#[rustfmt::skip]
fn f64_to_f<F: Float + FromPrimitive>(v: f64, ctx: &str) -> StatsResult<F> {
    F::from(v).ok_or_else(|| {
        StatsError::ComputationError(format!("Failed to convert f64 ({v}) to float ({ctx})"))
    })
}
