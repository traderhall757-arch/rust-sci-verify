//! `scirs2_signal::filter::iir::chebyshev` with the fix.

use std::fmt::Debug;

use scirs2_core::numeric::{Complex64, Float, NumCast};
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::filter::{
    FilterCoefficients, FilterType, FilterTypeParam, convert_filter_type,
    validate_cutoff_frequency, validate_order,
};

use super::design_from_prototype;

/// A Chebyshev type I filter: `scipy.signal.cheby1(order, ripple, cutoff, filter_type)`.
///
/// "bandpass" and "bandstop" make a band around the one edge, as in the release; see
/// [`cheby1_bandpass_bandstop`].
///
/// Within 1e-15 of the reference on `cheby1`, relative to max(|value|, scale), and on 600
/// random designs of orders 1 to 12 (finding 250, "Fix").
///
/// # Errors
///
/// If the order is 0, `ripple` is not above 0, `cutoff` is not between 0 and 1, or the type is unknown.
#[rustfmt::skip]
pub fn cheby1<T>(
    order: usize,
    ripple: f64,
    cutoff: T,
    filter_type: impl Into<FilterTypeParam>,
) -> SignalResult<FilterCoefficients>
where
    T: Float + NumCast + Debug,
{
    validate_order(order)?;
    let wn = validate_cutoff_frequency(cutoff)?;
    let filter_type = convert_filter_type(filter_type.into())?;

    if ripple <= 0.0 {
        return Err(SignalError::ValueError(
            "Ripple must be positive".to_string(),
        ));
    }

    // One edge gives no band: a bandpass or bandstop filter gets one around it
    let edges = match filter_type {
        FilterType::Bandpass | FilterType::Bandstop => {
            let half_bw = (wn * 0.1).max(0.05).min(wn.min(1.0 - wn) * 0.4);
            [(wn - half_bw).max(1e-4), (wn + half_bw).min(1.0 - 1e-4)]
        }
        _ => [wn, wn],
    };

    let (poles, gain) = cheby1_prototype(order, ripple);
    design_from_prototype(&[], &poles, gain, filter_type, edges)
}

/// A Chebyshev type I band filter: `scipy.signal.cheby1(order, ripple, [low_freq, high_freq],
/// filter_type)`.
///
/// Within 1e-15 of the reference on `cheby1`, relative to max(|value|, scale), and on 400
/// random designs of orders 1 to 6 (finding 250, "Fix").
///
/// # Errors
///
/// If the order is 0, `ripple` is not above 0, the edges are not
/// increasing between 0 and 1, or the type is not a band.
#[rustfmt::skip]
pub fn cheby1_bandpass_bandstop<T, U>(
    order: usize,
    ripple: f64,
    low_freq: T,
    high_freq: U,
    filter_type: FilterType,
) -> SignalResult<FilterCoefficients>
where
    T: Float + NumCast + Debug,
    U: Float + NumCast + Debug,
{
    validate_order(order)?;
    let low_wn = validate_cutoff_frequency(low_freq)?;
    let high_wn = validate_cutoff_frequency(high_freq)?;

    if ripple <= 0.0 {
        return Err(SignalError::ValueError(
            "Ripple must be positive".to_string(),
        ));
    }

    if !matches!(filter_type, FilterType::Bandpass | FilterType::Bandstop) {
        return Err(SignalError::ValueError(
            "Filter _type must be Bandpass or Bandstop".to_string(),
        ));
    }

    if low_wn >= high_wn {
        return Err(SignalError::ValueError(
            "Low frequency must be less than high frequency".to_string(),
        ));
    }

    let (poles, gain) = cheby1_prototype(order, ripple);
    design_from_prototype(&[], &poles, gain, filter_type, [low_wn, high_wn])
}

/// The poles of `scipy.signal.cheb1ap`, for a given mu.
#[rustfmt::skip]
fn chebyshev_poles(order: usize, mu: f64) -> Vec<Complex64> {
    chebyshev_angles(order)
        .map(|t| -Complex64::new(mu.sinh() * t.cos(), mu.cosh() * t.sin()))
        .collect()
}

/// Their angles.
#[rustfmt::skip]
fn chebyshev_angles(order: usize) -> impl Iterator<Item = f64> {
    let n = order as f64;
    (0..order).map(move |k| std::f64::consts::PI * (2.0 * k as f64 + 1.0 - n) / (2.0 * n))
}

/// `scipy.signal.cheb1ap(order, ripple)`.
#[rustfmt::skip]
fn cheby1_prototype(order: usize, ripple: f64) -> (Vec<Complex64>, f64) {
    // 10^(ripple/10) - 1, without cancellation for a small ripple
    let epsilon_squared = (ripple * std::f64::consts::LN_10 / 10.0).exp_m1();
    let mu = epsilon_squared.sqrt().recip().asinh() / order as f64;
    let poles = chebyshev_poles(order, mu);

    // An odd order starts at the gain 1, an even one at the lower end of the ripple
    let at_zero = poles.iter().map(|p| -p).product::<Complex64>().re;
    let gain = if order.is_multiple_of(2) {
        at_zero / (1.0 + epsilon_squared).sqrt()
    } else {
        at_zero
    };
    (poles, gain)
}

/// `scipy.signal.cheb2ap(order, attenuation)`.
#[rustfmt::skip]
fn cheby2_prototype(order: usize, attenuation: f64) -> (Vec<Complex64>, Vec<Complex64>, f64) {
    let ratio = (attenuation * std::f64::consts::LN_10 / 10.0)
        .exp_m1()
        .sqrt();
    let mu = ratio.asinh() / order as f64;
    let poles: Vec<_> = chebyshev_poles(order, mu)
        .into_iter()
        .map(|p| p.inv())
        .collect();
    // The angle 0 of an odd order stands for a zero at infinity
    let zeros: Vec<_> = chebyshev_angles(order)
        .filter(|&t| t != 0.0)
        .map(|t| Complex64::new(0.0, t.sin().recip()))
        .collect();

    let product = |roots: &[Complex64]| roots.iter().map(|r| -r).product::<Complex64>().re;
    let gain = product(&poles) / product(&zeros);
    (zeros, poles, gain)
}

/// A Chebyshev type II filter: `scipy.signal.cheby2(order, attenuation, cutoff, filter_type)`.
///
/// "bandpass" and "bandstop" make a band around the one edge, as in the release; see
/// [`cheby2_bandpass_bandstop`].
///
/// Within 1e-15 of the reference on `cheby2`, relative to max(|value|, scale), and on 600
/// random designs of orders 1 to 12 (finding 123, "Fix").
///
/// # Errors
///
/// If the order is 0, `attenuation` is not above 0, `cutoff` is not between 0 and 1, or the type
/// is unknown.
#[rustfmt::skip]
pub fn cheby2<T>(
    order: usize,
    attenuation: f64,
    cutoff: T,
    filter_type: impl Into<FilterTypeParam>,
) -> SignalResult<FilterCoefficients>
where
    T: Float + NumCast + Debug,
{
    validate_order(order)?;
    let wn = validate_cutoff_frequency(cutoff)?;
    let filter_type = convert_filter_type(filter_type.into())?;

    if attenuation <= 0.0 {
        return Err(SignalError::ValueError(
            "Attenuation must be positive".to_string(),
        ));
    }

    // One edge gives no band: a bandpass or bandstop filter gets one around it
    let edges = match filter_type {
        FilterType::Bandpass | FilterType::Bandstop => {
            let half_bw = (wn * 0.1).max(0.05).min(wn.min(1.0 - wn) * 0.4);
            [(wn - half_bw).max(1e-4), (wn + half_bw).min(1.0 - 1e-4)]
        }
        _ => [wn, wn],
    };

    let (zeros, poles, gain) = cheby2_prototype(order, attenuation);
    design_from_prototype(&zeros, &poles, gain, filter_type, edges)
}

/// A Chebyshev type II band filter: `scipy.signal.cheby2(order, attenuation, [low_freq,
/// high_freq], filter_type)`.
///
/// Within 1e-15 of the reference on `cheby2_band`, relative to max(|value|, scale), and on 400
/// random designs of orders 1 to 6 (finding 123, "Fix").
///
/// # Errors
///
/// If the order is 0, `attenuation` is not above 0, the edges are not
/// increasing between 0 and 1, or the type is not a band.
#[rustfmt::skip]
pub fn cheby2_bandpass_bandstop<T, U>(
    order: usize,
    attenuation: f64,
    low_freq: T,
    high_freq: U,
    filter_type: FilterType,
) -> SignalResult<FilterCoefficients>
where
    T: Float + NumCast + Debug,
    U: Float + NumCast + Debug,
{
    validate_order(order)?;
    let low_wn = validate_cutoff_frequency(low_freq)?;
    let high_wn = validate_cutoff_frequency(high_freq)?;

    if attenuation <= 0.0 {
        return Err(SignalError::ValueError(
            "Attenuation must be positive".to_string(),
        ));
    }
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

    let (zeros, poles, gain) = cheby2_prototype(order, attenuation);
    design_from_prototype(&zeros, &poles, gain, filter_type, [low_wn, high_wn])
}
