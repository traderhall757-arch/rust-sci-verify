//! `iirfilter_dyn` with the fix.

use core::f64::consts::PI;
use core::iter::Sum;

use nalgebra::{Complex, RealField};
use num_traits::Float;

use super::{
    DigitalFilter, FilterBandType, FilterOutputType, FilterType, ZpkFormatFilter, lp2bp_zpk_dyn,
    lp2bs_zpk_dyn, lp2hp_zpk_dyn, lp2lp_zpk_dyn, zpk2sos_dyn, zpk2tf_dyn,
};

/// Digital and analog filter design (`scipy.signal.iirfilter`), for the
/// Butterworth type, the only one sci-rs has; bandpass and the b, a output
/// unless given.
///
/// Within 1e-14 of the reference on `iirfilter` (zeros, poles and gain),
/// relative to max(|value|, scale).
///
/// # Panics
///
/// On the inputs that SciPy refuses, and for every other filter type.
// The release's own `todo!()` for the types it does not have yet.
#[allow(clippy::todo, clippy::too_many_arguments, unused, unreachable_code)]
#[rustfmt::skip]
pub fn iirfilter_dyn<F>(
    order: usize,
    wn: Vec<F>,
    rp: Option<F>,
    rs: Option<F>,
    btype: Option<FilterBandType>,
    ftype: Option<FilterType>,
    analog: Option<bool>,
    output: Option<FilterOutputType>,
    fs: Option<F>,
) -> DigitalFilter<F>
where
    F: RealField + Float + Sum,
{
    use super::bilinear_zpk_dyn;

    let analog = analog.unwrap_or(false);
    let mut wn = wn;

    if wn.len() > 2 {
        panic!("Wn may be of len 1 or 2");
    }

    if let Some(fs) = fs {
        if analog {
            panic!("fs cannot be specified for an analog filter");
        }

        wn.iter_mut().for_each(|wni| {
            *wni = F::from(2.).unwrap() * *wni / fs;
        });
    }

    if wn.iter().any(|wi| *wi <= F::zero()) {
        panic!("filter critical frequencies must be greater than 0");
    }

    if wn.len() > 1 && wn[0] >= wn[1] {
        panic!("Wn[0] must be less than Wn[1]");
    }

    if let Some(rp) = rp {
        if rp < F::zero() {
            panic!("passband ripple (rp) must be positive");
        }
    }

    if let Some(rs) = rs {
        if rs < F::zero() {
            panic!("stopband attenuation (rs) must be positive");
        }
    }

    // Get analog lowpass prototype
    let ftype = ftype.unwrap_or(FilterType::Butterworth);
    let zpk: ZpkFormatFilter<F> = match ftype {
        FilterType::Butterworth => buttap_dyn(order),
        FilterType::ChebyshevI => {
            if rp.is_none() {
                panic!("passband ripple (rp) must be provided to design a Chebyshev I filter");
            }
            // cheb1ap::<N>(rp)
            todo!()
        }
        FilterType::ChebyshevII => {
            if rp.is_none() {
                panic!(
                    "stopband attenuation (rs) must be provided to design an Chebyshev II filter."
                );
            }
            // cheb2ap::<N>(rs)
            todo!()
        }
        FilterType::CauerElliptic => {
            if rs.is_none() || rp.is_none() {
                panic!("Both rp and rs must be provided to design an elliptic filter.");
            }
            // ellipap::<N>(rp, rs)
            todo!()
        }
        FilterType::BesselThomson(norm) => {
            // besselap::<N>(norm = norm),
            todo!()
        }
    };

    // Pre-warp frequencies for digital filter design
    let (fs, warped) = if !analog {
        if wn.iter().any(|wi| *wi <= F::zero() || *wi >= F::one()) {
            if let Some(fs) = fs {
                panic!(
                    "Digital filter critical frequencies must be 0 < Wn < fs/2 (fs={} -> fs/2={})",
                    fs,
                    fs / F::from(2.).unwrap()
                );
            }
            panic!("Digital filter critical frequencies must be 0 < Wn < 1");
        }
        let fs = F::from(2.).unwrap();
        let mut warped = wn
            .iter()
            .map(|wni| F::from(2.).unwrap() * fs * Float::tan(F::from(PI).unwrap() * *wni / fs))
            .collect::<Vec<_>>();
        (fs, warped)
    } else {
        (fs.unwrap_or_else(F::one), wn.clone())
    };

    // transform to lowpass, bandpass, highpass, or bandstop
    let btype = btype.unwrap_or(FilterBandType::Bandpass);
    let zpk = match btype {
        FilterBandType::Lowpass => {
            if wn.len() != 1 {
                panic!(
                    "Must specify a single critical frequency Wn for lowpass or highpass filter"
                );
            }

            lp2lp_zpk_dyn(zpk, Some(warped[0]))
        }
        FilterBandType::Highpass => {
            if wn.len() != 1 {
                panic!(
                    "Must specify a single critical frequency Wn for lowpass or highpass filter"
                );
            }
            lp2hp_zpk_dyn(zpk, Some(warped[0]))
        }
        FilterBandType::Bandpass => {
            if wn.len() != 2 {
                panic!(
                    "Wn must specify start and stop frequencies for bandpass or bandstop filter"
                );
            }

            let bw = warped[1] - warped[0];
            let wo = Float::sqrt(warped[0] * warped[1]);
            lp2bp_zpk_dyn(zpk, Some(wo), Some(bw))
        }
        FilterBandType::Bandstop => {
            if wn.len() != 2 {
                panic!(
                    "Wn must specify start and stop frequencies for bandpass or bandstop filter"
                );
            }

            let bw = warped[1] - warped[0];
            let wo = Float::sqrt(warped[0] * warped[1]);
            lp2bs_zpk_dyn(zpk, Some(wo), Some(bw))
        }
    };

    // Find discrete equivalent if necessary
    let zpk = if !analog {
        bilinear_zpk_dyn(zpk, fs)
    } else {
        zpk
    };

    // Transform to proper out type (pole-zero, state-space, numer-denom)
    let output = output.unwrap_or(FilterOutputType::Ba);
    match output {
        FilterOutputType::Zpk => DigitalFilter::Zpk(zpk),
        FilterOutputType::Ba => {
            // One coefficient more than there are zeros in b, and poles in a,
            // as in SciPy: only bandpass and bandstop filters have 2 * order.
            let mut ba = zpk2tf_dyn(zpk.p.len(), &zpk.z, &zpk.p, zpk.k);
            ba.b.truncate(zpk.z.len() + 1);
            DigitalFilter::Ba(ba)
        }
        FilterOutputType::Sos => DigitalFilter::Sos(zpk2sos_dyn(order, zpk, None, Some(analog))),
    }
}

/// The analog lowpass prototype of order `order`, private in sci-rs. The
/// same formula as there, but not a verbatim copy: sci-rs converts its
/// constants with `unwrap_unchecked`, and this workspace forbids `unsafe`.
fn buttap_dyn<F: Float + RealField>(order: usize) -> ZpkFormatFilter<F> {
    let n = i32::try_from(order).expect("a filter order");
    let p = (1 - n..n)
        .step_by(2)
        .map(|i| {
            let num = F::from(PI).unwrap() * F::from(i).unwrap();
            let denom = F::from(2 * n).unwrap();
            -Complex::new(F::zero(), num / denom).exp()
        })
        .collect();
    ZpkFormatFilter::new(Vec::new(), p, F::one())
}
