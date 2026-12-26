//! The patched statistics, with the traits that they implement.

mod iter_statistics;
pub mod online;

pub use online::{OnlineMoments, OnlineSkewness};
pub use statrs::statistics::Accumulate;

/// The patched method of `statrs::statistics::Statistics`.
pub trait Statistics<T> {
    /// The geometric mean: NaN for no data, a NaN or a negative value.
    fn geometric_mean(self) -> T;
}
