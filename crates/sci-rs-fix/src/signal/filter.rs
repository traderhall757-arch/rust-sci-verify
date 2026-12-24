//! `sci_rs::signal::filter` with the fix.

pub mod design;
mod lfilter_zi;
mod sosfiltfilt;

pub use lfilter_zi::lfilter_zi_dyn;
pub use sosfiltfilt::{SignalTooShort, sosfiltfilt_dyn, try_sosfiltfilt_dyn};
