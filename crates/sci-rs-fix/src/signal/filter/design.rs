//! `sci_rs::signal::filter::design` with the fix.

mod butter;
mod iirfilter;

pub use butter::butter_dyn;
pub use iirfilter::iirfilter_dyn;

// The copies name these as items of this module.
use sci_rs::signal::filter::design::{
    DigitalFilter, FilterBandType, FilterOutputType, FilterType, ZpkFormatFilter, bilinear_zpk_dyn,
    lp2bp_zpk_dyn, lp2bs_zpk_dyn, lp2hp_zpk_dyn, lp2lp_zpk_dyn, zpk2sos_dyn, zpk2tf_dyn,
};
