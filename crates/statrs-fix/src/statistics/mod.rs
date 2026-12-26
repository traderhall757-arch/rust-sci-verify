//! The patched statistics, with the traits that they implement.

mod iter_statistics;
pub mod online;
mod slice_statistics;

pub use online::{OnlineMoments, OnlineSkewness};
pub use slice_statistics::{Data, OrderStatistics, RankTieBreaker};
pub use statrs::statistics::Accumulate;

/// The patched methods of `statrs::statistics::Statistics`.
pub trait Statistics<T> {
    /// The geometric mean: NaN for no data, a NaN or a negative value.
    fn geometric_mean(self) -> T;
    /// The harmonic mean: NaN for no data, a NaN or a negative value, 0 if a value is 0.
    fn harmonic_mean(self) -> T;
}
