//! `scirs2_signal::filter::iir::bessel` with the fix.

use std::fmt::Debug;

use scirs2_core::numeric::{Complex64, Float, NumCast};
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::filter::{
    FilterCoefficients, FilterType, FilterTypeParam, convert_filter_type,
    validate_cutoff_frequency, validate_order,
};

use super::design_from_prototype;
use crate::filter::application::find_polynomial_roots;

/// A Bessel filter with one edge: `scipy.signal.bessel(order, cutoff, btype)` (norm "phase"). A
/// bandpass or bandstop filter gets a band around it.
///
/// Within 2e-14 of the reference on the lowpass and highpass filters of `bessel` (orders up to 10),
/// relative to max(|value|, scale), and within 3.3e-14 of the largest coefficient on 2,000 random
/// designs up to order 12, as SciPy is (finding 252, "Fix"). The poles of higher orders lose digits:
/// 1.1e-13 at orders up to 25.
///
/// # Errors
///
/// If the order is 0 or the cutoff is not between 0 and 1.
#[rustfmt::skip]
pub fn bessel<T>(
    order: usize,
    cutoff: T,
    filter_type: impl Into<FilterTypeParam>,
) -> SignalResult<FilterCoefficients>
where
    T: Float + NumCast + Debug,
{
    validate_order(order)?;
    let wn = validate_cutoff_frequency(cutoff)?;
    let filter_type = convert_filter_type(filter_type.into())?;

    // One edge gives no band: a bandpass or bandstop filter gets one around it
    let edges = match filter_type {
        FilterType::Bandpass | FilterType::Bandstop => {
            let half_bw = (wn * 0.1).max(0.05).min(wn.min(1.0 - wn) * 0.4);
            [(wn - half_bw).max(1e-4), (wn + half_bw).min(1.0 - 1e-4)]
        }
        _ => [wn, wn],
    };

    let (poles, gain) = bessel_prototype(order)?;
    design_from_prototype(&[], &poles, gain, filter_type, edges)
}

/// Poles and gain of `scipy.signal.besselap(order, norm="phase")`.
#[rustfmt::skip]
fn bessel_prototype(order: usize) -> SignalResult<(Vec<Complex64>, f64)> {
    // The coefficients of theta, from s^n down: whole numbers, each one from the one before. The
    // last one, theta(0), is 1 * 3 * 5 * ... * (2 n - 1)
    let mut coefficient = 1.0;
    let mut coefficients = vec![coefficient];
    for k in 0..order {
        coefficient *= ((order + k + 1) * (order - k)) as f64;
        coefficient /= (2 * (k + 1)) as f64;
        coefficients.push(coefficient);
    }

    let scale = coefficient.powf(1.0 / order as f64);
    let poles: Vec<_> = find_polynomial_roots(&coefficients)?
        .iter()
        .map(|root| root / scale)
        .collect();
    let gain = poles.iter().map(|p| -p).product::<Complex64>().re;
    Ok((poles, gain))
}

/// A Bessel bandpass or bandstop filter: `scipy.signal.bessel(order, [low_freq, high_freq], btype)`.
///
/// Within 1e-15 of the reference on the band filters of `bessel`, relative to max(|value|,
/// scale), and on the random designs of finding 252.
///
/// # Errors
///
/// If the order is 0, the edges are not increasing between 0 and 1, or the type is another.
#[rustfmt::skip]
pub fn bessel_bandpass_bandstop(
    order: usize,
    low_freq: f64,
    high_freq: f64,
    filter_type: FilterType,
) -> SignalResult<FilterCoefficients> {
    validate_order(order)?;
    let low_wn = validate_cutoff_frequency(low_freq)?;
    let high_wn = validate_cutoff_frequency(high_freq)?;

    if !matches!(filter_type, FilterType::Bandpass | FilterType::Bandstop) {
        return Err(SignalError::ValueError(
            "Filter type must be Bandpass or Bandstop".to_string(),
        ));
    }
    if low_wn >= high_wn {
        return Err(SignalError::ValueError(
            "Low frequency must be less than high frequency".to_string(),
        ));
    }

    let (poles, gain) = bessel_prototype(order)?;
    design_from_prototype(&[], &poles, gain, filter_type, [low_wn, high_wn])
}
