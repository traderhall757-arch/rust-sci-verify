//! The fix in `fixes/scirs2-signal/` (`scirs2_signal_fix`) on the same data as
//! the scirs2-signal originals it replaces, on what the datasets leave out
//! (long signals, other parameters), and against scirs2-signal itself where the
//! fix must not change anything.

use harness::{Check, Outcome, Point, finish};
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_core::numeric::Complex64;
use scirs2_signal::detrend::detrend as release_detrend;
use scirs2_signal::error::SignalResult;
use scirs2_signal::filter::{self as release_filter, FilterCoefficients, FilterType};
use scirs2_signal::parallel_filtering_v2::parallel_savgol_filter as release_parallel_savgol_filter;
use scirs2_signal::resampling::{
    ResamplingConfig, ResamplingQuality, WindowType, resample_poly as release_resample_poly,
};
use scirs2_signal::savgol_filter as release_savgol_filter;
use scirs2_signal::spectral::legacy as release_spectral;
use scirs2_signal::wiener::{self as release_wiener, WienerConfig};
use scirs2_signal::window as release;
use scirs2_signal_fix::denoise_enhanced::algorithms::denoise_wiener_1d;
use scirs2_signal_fix::detrend::{detrend, detrend_axis};
use scirs2_signal_fix::filter::analysis::{
    check_filter_stability, find_poles_zeros, frequency_response,
};
use scirs2_signal_fix::filter::application::{
    evaluate_transfer_function, find_polynomial_roots, minimum_phase,
};
use scirs2_signal_fix::filter::fir::firwin;
use scirs2_signal_fix::filter::iir::bessel::{bessel, bessel_bandpass_bandstop};
use scirs2_signal_fix::filter::iir::butterworth::butter_bandpass_bandstop;
use scirs2_signal_fix::filter::iir::chebyshev::{
    cheby1, cheby1_bandpass_bandstop, cheby2, cheby2_bandpass_bandstop,
};
use scirs2_signal_fix::filter::transform::tf_to_zpk;
use scirs2_signal_fix::higher_order::{bicoherence, bispectrum, skewness_spectrum};
use scirs2_signal_fix::hilbert::hilbert;
use scirs2_signal_fix::parallel_filtering_v2::parallel_savgol_filter;
use scirs2_signal_fix::resampling::resample_poly;
use scirs2_signal_fix::savgol::{savgol_coeffs, savgol_filter};
use scirs2_signal_fix::spectral::legacy::{periodogram, spectrogram, stft, welch};
use scirs2_signal_fix::time_frequency::{instantaneous_amplitude, reassigned_spectrogram};
use scirs2_signal_fix::wiener::{
    iterative_wiener_filter, psd_wiener_filter, spectral_subtraction, wiener_filter,
    wiener_filter_freq,
};
use scirs2_signal_fix::window::families::cosine::{barthann, cosine, nuttall};
use scirs2_signal_fix::window::families::exponential::{
    kaiser as family_kaiser, sinc_window, tukey,
};
use scirs2_signal_fix::window::families::triangular::{bartlett, parzen, triang};
use scirs2_signal_fix::window::{
    get_window, get_window_with_params, kaiser, kaiser_bessel_derived,
};

use crate::verify::{
    KAISER_BETA, WINDOWS, butter_bands, density, density_inputs, derived_window, design,
    fir_window_design, higher_order_inputs, little_noise, matrix, one_pass_with_variance, outcome,
    parallel_smoothing, parts, points_with_edges, polyphase_resample, reassignment, response,
    savitzky_golay, scipy_filter, scipy_filter_for_the_release, smoothing_points, spectrum,
    subtraction_of_the_start, two_sided_welch, unpadded_points, wiener_by_config,
    wiener_by_estimation, wiener_by_noise_power, wiener_by_spectra, wiener_by_subtraction,
    wiener_by_variance, wiener_points, window_inputs, window_points, with_gain, zeros_poles_gain,
};

/// The dataset's type codes.
fn detrend_type(p: &Point) -> &'static str {
    if p.scalar("type") > 0.5 {
        "linear"
    } else {
        "constant"
    }
}

/// A window function of the fix, which takes the length and whether the window
/// is symmetric, at a point of `get_window`.
fn at(p: &Point, window: impl Fn(usize, bool) -> SignalResult<Vec<f64>>) -> Outcome {
    let (_, m, periodic) = window_inputs(p);
    outcome(window(m, !periodic))
}

/// The Savitzky-Golay filter by its definition, from the weights of `savgol_coeffs`
/// alone: each output is the sum of the samples of its window times the weights in the
/// samples' order. In the mode "interp" the outputs at the edges take the first or
/// last window and the weights for their position in it; in the others the
/// window reaches beyond the signal (by less than its length in the dataset).
fn filter_by_weights(
    x: &[f64],
    window: usize,
    order: usize,
    deriv: Option<usize>,
    delta: Option<f64>,
    mode: Option<&str>,
    cval: Option<f64>,
) -> SignalResult<Vec<f64>> {
    let (n, half) = (x.len(), window / 2);
    let mode = mode.expect("a mode");
    // The signal with `half` samples more on both sides.
    let before = |k: usize| match mode {
        "mirror" => x[k],
        "nearest" => x[0],
        "wrap" => x[n - k],
        _ => cval.expect("a constant"),
    };
    let after = |k: usize| match mode {
        "mirror" => x[n - 1 - k],
        "nearest" => x[n - 1],
        "wrap" => x[k - 1],
        _ => cval.expect("a constant"),
    };
    let extended: Vec<f64> = (1..=half)
        .rev()
        .map(before)
        .chain(x.iter().copied())
        .chain((1..=half).map(after))
        .collect();
    (0..n)
        .map(|i| {
            let start = if mode == "interp" {
                i.clamp(half, n - 1 - half)
            } else {
                i
            };
            let position = f64::from(u32::try_from(i + half - start).expect("a position"));
            let weights = savgol_coeffs(window, order, deriv, delta, Some(position), Some(false))?;
            let samples = &extended[start..start + window];
            Ok(weights.iter().zip(samples).map(|(w, x)| w * x).sum())
        })
        .collect()
}

/// `periodogram` from the one segment of `stft` that is the whole signal: its squared magnitudes
/// over the window's sum of squares, twice for the bins that have a negative frequency.
fn density_by_stft(p: &Point) -> Outcome {
    let (x, window, detrend) = density_inputs(p);
    let n = x.len();
    let (f, times, rows) = stft(
        x,
        None,
        Some(window),
        Some(n),
        Some(0),
        None,
        Some(detrend),
        Some("none"),
        None,
    )
    .expect("a transform");
    assert_eq!(times, [small(n / 2)]);
    let power: f64 = get_window(window, n, false)
        .expect("a window")
        .iter()
        .map(|w| w * w)
        .sum();
    let psd = rows
        .iter()
        .enumerate()
        .map(|(k, row)| {
            assert_eq!(row.len(), 1);
            let sides = if k == 0 || 2 * k == n { 1.0 } else { 2.0 };
            sides * row[0].norm_sqr() / power
        })
        .collect();
    Outcome::Value(vec![f, psd])
}

/// `periodogram` from `spectrogram`, which puts half a segment of zeros before the signal: the second
/// of the segments that start half a segment apart is the signal.
fn density_by_spectrogram(p: &Point) -> Outcome {
    let (x, window, detrend) = density_inputs(p);
    let n = x.len();
    let (f, times, rows) = spectrogram(
        x,
        None,
        Some(window),
        Some(n),
        Some(n - n / 2),
        None,
        Some(detrend),
        None,
        None,
    )
    .expect("a spectrogram");
    assert_eq!(times, [0.0, small(n / 2), small(n / 2 * 2)]);
    Outcome::Value(vec![f, rows.iter().map(|row| row[1]).collect()])
}

/// Every point passes, so no expected failures are listed. The bounds are the
/// verified accuracy documented in `scirs2_signal_fix`; the tolerance of all
/// datasets is 1e-13.
#[test]
fn scirs2_signal_fix_matches_reference() {
    let results = [
        Check {
            function: "scirs2_signal_fix::window::get_window",
            dataset: "get_window",
            expected: &[],
        }
        .run(|p| {
            let (name, m, periodic) = window_inputs(p);
            outcome(get_window(name, m, periodic))
        }),
        Check {
            function: "scirs2_signal_fix::window::get_window_with_params",
            dataset: "get_window",
            expected: &[],
        }
        .run(|p| {
            let (name, m, periodic) = window_inputs(p);
            outcome(get_window_with_params(name, m, &[], !periodic))
        }),
        Check {
            function: "scirs2_signal_fix::window::families::triangular::bartlett",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("bartlett"), |p| at(p, bartlett)),
        Check {
            function: "scirs2_signal_fix::window::families::triangular::triang",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("triang"), |p| at(p, triang)),
        Check {
            function: "scirs2_signal_fix::window::families::triangular::parzen",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("parzen"), |p| at(p, parzen)),
        Check {
            function: "scirs2_signal_fix::window::families::cosine::nuttall",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("nuttall"), |p| at(p, nuttall)),
        Check {
            function: "scirs2_signal_fix::window::families::cosine::cosine",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("cosine"), |p| at(p, cosine)),
        Check {
            function: "scirs2_signal_fix::window::families::cosine::barthann",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("barthann"), |p| at(p, barthann)),
        Check {
            function: "scirs2_signal_fix::window::families::exponential::kaiser",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("kaiser"), |p| {
            at(p, |m, sym| family_kaiser(m, KAISER_BETA, sym))
        }),
        Check {
            function: "scirs2_signal_fix::window::families::exponential::tukey",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("tukey"), |p| {
            at(p, |m, sym| tukey(m, 0.5, sym))
        }),
        Check {
            function: "scirs2_signal_fix::window::families::exponential::sinc_window",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("lanczos"), |p| at(p, sinc_window)),
        Check {
            function: "scirs2_signal_fix::window::kaiser",
            dataset: "get_window",
            expected: &[],
        }
        .run_on(window_points("kaiser"), |p| {
            at(p, |m, sym| kaiser(m, KAISER_BETA, sym))
        }),
        Check {
            function: "scirs2_signal_fix::hilbert::hilbert",
            dataset: "hilbert",
            expected: &[],
        }
        .run(|p| {
            let z = hilbert(&p.inputs["x"]);
            outcome(z.map(|z| z.iter().flat_map(|c| [c.re, c.im]).collect()))
        }),
        Check {
            function: "scirs2_signal_fix::time_frequency::instantaneous_amplitude",
            dataset: "envelope",
            expected: &[],
        }
        .run(|p| outcome(instantaneous_amplitude(&p.inputs["x"]))),
        Check {
            function: "scirs2_signal_fix::wiener::wiener_filter_freq",
            dataset: "wiener_spectrum",
            expected: &[],
        }
        .run(|p| wiener_by_noise_power(p, wiener_filter_freq)),
        Check {
            function: "scirs2_signal_fix::wiener::wiener_filter",
            dataset: "wiener_filter",
            expected: &[],
        }
        .run_on(wiener_points(39, one_pass_with_variance), |p| {
            wiener_by_variance(p, wiener_filter)
        }),
        Check {
            function: "scirs2_signal_fix::wiener::wiener_filter_freq",
            dataset: "wiener_filter",
            expected: &[],
        }
        .run_on(wiener_points(78, |p| p.scalar("iterations") < 1.5), |p| {
            wiener_by_config(p, wiener_filter_freq)
        }),
        Check {
            function: "scirs2_signal_fix::wiener::iterative_wiener_filter",
            dataset: "wiener_filter",
            expected: &[],
        }
        .run(|p| wiener_by_config(p, iterative_wiener_filter)),
        Check {
            function: "scirs2_signal_fix::denoise_enhanced::denoise_wiener_1d",
            dataset: "wiener_filter",
            expected: &[],
        }
        .run_on(unpadded_points(), |p| {
            wiener_by_estimation(p, denoise_wiener_1d)
        }),
        Check {
            function: "scirs2_signal_fix::wiener::spectral_subtraction",
            dataset: "spectral_subtraction",
            expected: &[],
        }
        .run(|p| subtraction_of_the_start(p, spectral_subtraction)),
        Check {
            function: "scirs2_signal_fix::higher_order::bispectrum",
            dataset: "bispectrum",
            expected: &[],
        }
        .run(|p| {
            let (x, nfft, window, fs) = higher_order_inputs(p);
            matrix(bispectrum(&x, nfft, window, None, fs))
        }),
        Check {
            function: "scirs2_signal_fix::higher_order::bicoherence",
            dataset: "bicoherence",
            expected: &[],
        }
        .run(|p| {
            let (x, nfft, window, fs) = higher_order_inputs(p);
            matrix(bicoherence(&x, nfft, window, None, fs).map(|(b, (f1, f2))| (b, f1, f2)))
        }),
        Check {
            function: "scirs2_signal_fix::higher_order::skewness_spectrum",
            dataset: "skewness_spectrum",
            expected: &[],
        }
        .run(|p| {
            let (x, nfft, window, fs) = higher_order_inputs(p);
            spectrum(skewness_spectrum(&x, nfft, window, fs))
        }),
        Check {
            function: "scirs2_signal_fix::time_frequency::reassigned_spectrogram",
            dataset: "reassigned_spectrogram",
            expected: &[],
        }
        .run(|p| reassignment(p, reassigned_spectrogram)),
        Check {
            function: "scirs2_signal_fix::wiener::psd_wiener_filter",
            dataset: "wiener_spectrum",
            expected: &[],
        }
        .run(|p| wiener_by_spectra(p, psd_wiener_filter)),
        Check {
            function: "scirs2_signal_fix::wiener::spectral_subtraction",
            dataset: "wiener_spectrum",
            expected: &[],
        }
        .run_on(little_noise(), |p| {
            wiener_by_subtraction(p, spectral_subtraction)
        }),
        Check {
            function: "scirs2_signal_fix::detrend::detrend",
            dataset: "detrend",
            expected: &[],
        }
        .run(|p| outcome(detrend(&p.inputs["x"], Some(detrend_type(p))))),
        Check {
            function: "scirs2_signal_fix::detrend::detrend_axis",
            dataset: "detrend",
            expected: &[],
        }
        .run(|p| {
            // As the only column, and as the only row, of a matrix.
            let x = &p.inputs["x"];
            let column = Array2::from_shape_vec((x.len(), 1), x.clone()).expect("a column");
            let row = column.t().to_owned();
            let kind = Some(detrend_type(p));
            let along = |x, axis| {
                detrend_axis(x, kind, axis).map(|y| y.iter().copied().collect::<Vec<f64>>())
            };
            let (down, across) = (along(&column, 0), along(&row, 1));
            assert_eq!(down.as_ref().ok(), across.as_ref().ok());
            outcome(down)
        }),
        Check {
            function: "scirs2_signal_fix::savgol::savgol_filter",
            dataset: "savgol_filter",
            expected: &[],
        }
        .run(|p| savitzky_golay(p, savgol_filter)),
        Check {
            function: "scirs2_signal_fix::savgol::savgol_filter",
            dataset: "savgol_filter_high",
            expected: &[],
        }
        .run(|p| savitzky_golay(p, savgol_filter)),
        Check {
            function: "scirs2_signal_fix::savgol::savgol_coeffs",
            dataset: "savgol_filter",
            expected: &[],
        }
        .run(|p| savitzky_golay(p, filter_by_weights)),
        Check {
            function: "scirs2_signal_fix::resampling::resample_poly",
            dataset: "resample_poly",
            expected: &[],
        }
        .run(|p| polyphase_resample(p, |_, _| scipy_filter(), resample_poly)),
        Check {
            function: "scirs2_signal_fix::filter::analysis::frequency_response",
            dataset: "freqz",
            expected: &[],
        }
        .run(|p| response(p, frequency_response)),
        Check {
            function: "scirs2_signal_fix::filter::application::evaluate_transfer_function",
            dataset: "freqz",
            expected: &[],
        }
        .run(|p| {
            let (b, a, f) = (&p.inputs["b"], &p.inputs["a"], &p.inputs["f"]);
            let h = |f: &f64| evaluate_transfer_function(b, a, f * std::f64::consts::PI);
            Outcome::Value(vec![parts(&f.iter().map(h).collect::<Vec<_>>())])
        }),
        Check {
            function: "scirs2_signal_fix::filter::transform::tf_to_zpk",
            dataset: "tf2zpk",
            expected: &[],
        }
        .run(|p| zeros_poles_gain(p, tf_to_zpk)),
        Check {
            function: "scirs2_signal_fix::filter::analysis::find_poles_zeros",
            dataset: "tf2zpk",
            expected: &[],
        }
        .run(|p| zeros_poles_gain(p, |b, a| Ok(with_gain(b, a, find_poles_zeros(b, a)?)))),
        Check {
            function: "scirs2_signal_fix::filter::application::find_polynomial_roots",
            dataset: "tf2zpk",
            expected: &[],
        }
        .run(|p| {
            zeros_poles_gain(p, |b, a| {
                let both = (find_polynomial_roots(b)?, find_polynomial_roots(a)?);
                Ok(with_gain(b, a, both))
            })
        }),
        Check {
            function: "scirs2_signal_fix::filter::analysis::check_filter_stability",
            dataset: "tf2zpk",
            expected: &[],
        }
        .run(|p| {
            // Every root of the grid is inside the unit circle.
            zeros_poles_gain(p, |b, a| {
                let poles = |c: &[f64]| {
                    check_filter_stability(c).map(|found| {
                        assert!(found.is_stable, "{c:?}");
                        found.poles
                    })
                };
                Ok(with_gain(b, a, (poles(b)?, poles(a)?)))
            })
        }),
        Check {
            function: "scirs2_signal_fix::filter::application::minimum_phase",
            dataset: "tf2zpk",
            expected: &[],
        }
        .run(|p| {
            // As every root is inside the unit circle, the filters are of minimum phase already.
            zeros_poles_gain(p, |b, a| {
                tf_to_zpk(&minimum_phase(b, true)?, &minimum_phase(a, true)?)
            })
        }),
        Check {
            function: "scirs2_signal_fix::filter::fir::firwin",
            dataset: "firwin",
            expected: &[],
        }
        .run(|p| fir_window_design(p, firwin)),
        Check {
            function: "scirs2_signal_fix::filter::iir::chebyshev::cheby2",
            dataset: "cheby2",
            expected: &[],
        }
        .run(|p| design(p, |n, t| cheby2(n, p.scalar("rs"), p.scalar("wn"), t))),
        Check {
            function: "scirs2_signal_fix::filter::iir::chebyshev::cheby2_bandpass_bandstop",
            dataset: "cheby2_band",
            expected: &[],
        }
        .run(|p| {
            let (rs, wn) = (p.scalar("rs"), &p.inputs["wn"]);
            design(p, |n, t| cheby2_bandpass_bandstop(n, rs, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal_fix::filter::iir::chebyshev::cheby1",
            dataset: "cheby1",
            expected: &[],
        }
        .run_on(points_with_edges("cheby1", 1), |p| {
            design(p, |n, t| cheby1(n, p.scalar("rp"), p.inputs["wn"][0], t))
        }),
        Check {
            function: "scirs2_signal_fix::filter::iir::chebyshev::cheby1_bandpass_bandstop",
            dataset: "cheby1",
            expected: &[],
        }
        .run_on(points_with_edges("cheby1", 2), |p| {
            let (rp, wn) = (p.scalar("rp"), &p.inputs["wn"]);
            design(p, |n, t| cheby1_bandpass_bandstop(n, rp, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal_fix::filter::iir::butterworth::butter_bandpass_bandstop",
            dataset: "butter",
            expected: &[],
        }
        .run_on(butter_bands(), |p| {
            let wn = &p.inputs["wn"];
            design(p, |n, t| butter_bandpass_bandstop(n, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal_fix::filter::iir::bessel::bessel",
            dataset: "bessel",
            expected: &[],
        }
        .run_on(points_with_edges("bessel", 1), |p| {
            design(p, |n, t| bessel(n, p.inputs["wn"][0], t))
        }),
        Check {
            function: "scirs2_signal_fix::filter::iir::bessel::bessel_bandpass_bandstop",
            dataset: "bessel",
            expected: &[],
        }
        .run_on(points_with_edges("bessel", 2), |p| {
            let wn = &p.inputs["wn"];
            design(p, |n, t| bessel_bandpass_bandstop(n, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal_fix::window::kaiser_bessel_derived",
            dataset: "kaiser_bessel_derived",
            expected: &[],
        }
        .run(|p| derived_window(p, kaiser_bessel_derived)),
        Check {
            function: "scirs2_signal_fix::spectral::legacy::periodogram",
            dataset: "periodogram",
            expected: &[],
        }
        .run(|p| {
            let (x, window, detrend) = density_inputs(p);
            density(periodogram(
                x,
                None,
                Some(window),
                None,
                Some(detrend),
                None,
            ))
        }),
        Check {
            function: "scirs2_signal_fix::spectral::legacy::stft",
            dataset: "periodogram",
            expected: &[],
        }
        .run(density_by_stft),
        Check {
            function: "scirs2_signal_fix::spectral::legacy::spectrogram",
            dataset: "periodogram",
            expected: &[],
        }
        .run(density_by_spectrogram),
        Check {
            function: "scirs2_signal_fix::spectral::legacy::welch",
            dataset: "welch",
            expected: &[],
        }
        .run(|p| two_sided_welch(p, welch)),
        Check {
            function: "scirs2_signal_fix::parallel_filtering_v2::parallel_savgol_filter",
            dataset: "savgol_filter",
            expected: &[],
        }
        .run_on(smoothing_points(), |p| {
            parallel_smoothing(p, parallel_savgol_filter)
        }),
    ];
    let results: Vec<_> = results
        .into_iter()
        .chain(crate::roots::of_the_fix())
        .chain(crate::distributions::of_the_fix())
        .collect();
    finish("scirs2-signal-fix", &results);
    for result in &results {
        // The transforms of `hilbert` and the filters take other paths on other processors; `minimum_phase` is
        // checked by the roots of the coefficients that it makes from the roots; the poles of
        // Bessel filters of high order are sensitive roots.
        let bound = if result.check.function.ends_with("bessel::bessel") {
            2e-14
        } else if ["hilbert", "envelope", "wiener_spectrum", "root_music"]
            .contains(&result.check.dataset)
            || result.check.function.ends_with("minimum_phase")
        {
            2e-15
        } else if result.check.dataset == "savgol_filter_high" {
            // Polynomials up to degree 7 on 101 samples: more operations than anywhere else here.
            1.5e-15
        } else {
            1e-15
        };
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{} on {}: worst error {worst:e} > {bound:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// The value, or the error's message.
pub(crate) fn text<T>(result: SignalResult<T>) -> Result<T, String> {
    result.map_err(|e| e.to_string())
}

/// The windows the patch does not change are the release's, bit for bit, by
/// every name `get_window` knows, and so are its errors.
#[test]
fn other_windows_are_those_of_the_release() {
    let changed = [
        "barthann", "bartlett", "cosine", "kaiser", "lanczos", "nuttall", "parzen", "triang",
        "tukey",
    ];
    let more = [
        "hanning",
        "rectangular",
        "welch",
        "poisson",
        "dpss",
        "slepian",
        "Hamming",
        "no such window",
    ];
    let names = WINDOWS.iter().chain(&more);
    let mut compared = 0;
    for name in names.filter(|n| !changed.contains(n)) {
        for (m, periodic) in (0..20).flat_map(|m| [(m, false), (m, true)]) {
            let expected = text(release::get_window(name, m, periodic));
            assert_eq!(expected.is_ok(), m > 0 && *name != "no such window");
            assert_eq!(expected, text(get_window(name, m, periodic)), "{name} {m}");
            let without = get_window_with_params(name, m, &[], !periodic);
            assert_eq!(expected, text(without), "{name} {m}");
        }
        compared += 1;
    }
    assert_eq!(compared, 17);
    // The changed windows refuse the length 0 and give [1] for 1, as before.
    for name in changed {
        for periodic in [false, true] {
            for m in [0, 1] {
                let expected = text(release::get_window(name, m, periodic));
                assert_eq!(expected, text(get_window(name, m, periodic)), "{name} {m}");
            }
        }
    }
}

/// With parameters, the windows the patch does not change (the Lanczos kernel
/// among them) are the release's, and a parameter out of range is refused with the
/// same message.
#[test]
fn parameters_are_those_of_the_release() {
    let cases: [(&str, &[f64]); 14] = [
        ("gaussian", &[2.5]),
        ("exponential", &[0.7]),
        ("poisson", &[3.0]),
        ("dpss", &[2.0]),
        ("slepian", &[2.0]),
        ("lanczos", &[2.0]),
        ("lanczos", &[3.0]),
        ("triangular_general", &[]),
        ("triangular_general", &[2.0, 1.0]),
        ("exponential_general", &[]),
        ("exponential_general", &[1.0, 3.0, 0.2]),
        ("hann", &[1.0]),
        ("kaiser", &[-1.0]),
        ("tukey", &[1.5]),
    ];
    for (i, (name, parameters)) in cases.into_iter().enumerate() {
        for (m, sym) in (0..12).flat_map(|m| [(m, false), (m, true)]) {
            let expected = text(release::get_window_with_params(name, m, parameters, sym));
            assert_eq!(
                expected.is_ok(),
                i < 12 && m > 0,
                "{name} {parameters:?} {m}"
            );
            let fix = text(get_window_with_params(name, m, parameters, sym));
            assert_eq!(expected, fix, "{name} {parameters:?} {m}");
        }
    }
    assert!(tukey(5, -0.1, true).is_err());
}

fn assert_close(window: SignalResult<Vec<f64>>, expected: &[f64], relative: f64) {
    let window = window.expect("a window");
    assert_eq!(window.len(), expected.len());
    for (w, e) in window.iter().zip(expected) {
        assert!(
            (w - e).abs() <= relative * e.abs(),
            "{window:?} {expected:?}"
        );
    }
}

/// The Kaiser window for other beta than the dataset's: the ends are 1/I0(beta)
/// (true values from mpmath at 40 digits), on both sides of 20, where I0 changes its
/// method, and up to where I0 itself is above the largest double.
#[test]
fn kaiser_ends_are_right_for_every_beta() {
    let ends = [
        (0.0, 1.0),
        (0.001, 0.999_999_750_000_046_9),
        (1.0, 0.789_848_314_825_112),
        (5.0, 0.036_710_892_271_286_67),
        (14.0, 7.726_866_835_270_368e-6),
        (19.5, 3.736_847_417_233_944e-8),
        (20.0, 2.295_774_629_389_451e-8),
        (20.5, 1.409_982_425_043_009_6e-8),
        (30.0, 1.279_308_481_039_694e-12),
        (100.0, 9.313_140_024_446_35e-43),
        (700.0, 6.537_685_336_576_912e-303),
        (800.0, 0.0),
    ];
    for (beta, end) in ends {
        // e^-beta alone has a relative error of up to beta 2^-53.
        let relative = 3e-15 + beta * 2f64.powi(-53);
        for m in [2, 3] {
            let expected = &[end, 1.0, end][3 - m..];
            let expected = if m == 2 { &[end, end][..] } else { expected };
            assert_close(kaiser(m, beta, true), expected, relative);
            assert_close(kaiser(m, -beta, true), expected, relative);
            assert_close(family_kaiser(m, beta, true), expected, relative);
            assert_close(
                get_window_with_params("kaiser", m, &[beta], true),
                expected,
                relative,
            );
        }
    }
    // I0(-beta) is I0(beta); the function in `families` refuses it, as before.
    assert!(family_kaiser(3, -1.0, true).is_err());
}

/// A taper of 0 gives ones, and one of 1 the Hann window.
#[test]
fn tukey_ends_at_the_boxcar_and_the_hann_window() {
    for m in 2..30 {
        assert_eq!(tukey(m, 0.0, true).expect("a window"), vec![1.0; m]);
        let hann = release::get_window("hann", m, false).expect("a window");
        let full = get_window_with_params("tukey", m, &[1.0], true).expect("a window");
        for (a, b) in full.iter().zip(&hann) {
            assert!((a - b).abs() <= 1e-15, "{m}: {full:?} {hann:?}");
        }
    }
}

/// The longest signal in finding 127: 1e12, a slow ramp and noise from a 64-bit
/// linear congruential generator, 100,000 samples.
fn long_signal() -> Vec<f64> {
    let mut s = 2u64;
    (0..100_000)
        .map(|i| {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            // 53 random bits: the conversion is exact.
            #[allow(clippy::cast_precision_loss)]
            let u = (s >> 11) as f64 / 9_007_199_254_740_992.0;
            1e12 + 1e-3 * f64::from(i) + 1e-2 * (u - 0.5)
        })
        .collect()
}

/// The largest error of `y` as `x` without its mean ("constant") or its
/// least-squares line ("linear"), in units of the allowance 1e-13 max(|r_i|, s_i)
/// of rule C, with the scale s_i of the dataset's header. The true values r_i are
/// exact fractions: near 1e12 every double is a whole number of 2^-13, and
/// with t = 2 i - (n - 1),
/// r_i = (n S_tt x_i - S_tt S_x - n S_tx t_i) / (n S_tt).
#[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
fn worst_of_allowance(x: &[f64], kind: &str, y: &[f64]) -> f64 {
    let unit = 8192.0;
    let n = i128::try_from(x.len()).expect("a length");
    let whole: Vec<i128> = x.iter().map(|v| (v * unit) as i128).collect();
    for (w, v) in whole.iter().zip(x) {
        assert_eq!((*w as f64 / unit).to_bits(), v.to_bits());
    }
    let t = |i: usize| 2 * i128::try_from(i).expect("an index") - (n - 1);
    let sum: i128 = whole.iter().sum();
    let s_tt: i128 = (0..x.len()).map(|i| t(i) * t(i)).sum();
    let s_tx: i128 = whole.iter().enumerate().map(|(i, w)| t(i) * w).sum();
    let mean_size = x.iter().map(|v| v.abs()).sum::<f64>() / n as f64;
    let slope_size = (0..x.len())
        .map(|i| t(i).abs() as f64 * x[i].abs())
        .sum::<f64>();
    let mut worst = 0.0f64;
    for (i, (v, w)) in y.iter().zip(&whole).enumerate() {
        let (numerator, denominator, scale) = if kind == "linear" {
            let r = n * s_tt * w - s_tt * sum - n * s_tx * t(i);
            let s = t(i).abs() as f64 * slope_size / s_tt as f64;
            (r, n * s_tt, x[i].abs() + mean_size + s)
        } else {
            (n * w - sum, n, x[i].abs() + mean_size)
        };
        let r = numerator as f64 / denominator as f64 / unit;
        worst = worst.max((v - r).abs() / (1e-13 * r.abs().max(scale)));
    }
    worst
}

/// The input of finding 127, which is too long for the dataset: the release is
/// 1.70 times the allowance off, the fix less than a hundredth of it.
#[test]
fn a_long_signal_with_a_large_offset_is_detrended() {
    let x = long_signal();
    for kind in ["constant", "linear"] {
        let release = release_detrend(&x, Some(kind)).expect("a signal");
        let worst = worst_of_allowance(&x, kind, &release);
        assert!((1.6..1.8).contains(&worst), "{kind}: release {worst}");
        let fix = detrend(&x, Some(kind)).expect("a signal");
        let worst = worst_of_allowance(&x, kind, &fix);
        assert!(worst < 0.01, "{kind}: fix {worst}");
    }
}

/// Up to 128 samples, one block of the summation, the fix gives the release's
/// bits, for both types, the default and "none", and refuses what it refuses.
#[test]
fn short_signals_are_detrended_as_by_the_release() {
    // Divided by 3, so that the sums are rounded and their order shows.
    let x: Vec<f64> = long_signal()[..128].iter().map(|v| v / 3.0).collect();
    for n in 1..=128 {
        for kind in [None, Some("linear"), Some("constant"), Some("none")] {
            let release = release_detrend(&x[..n], kind).expect("a signal");
            let fix = detrend(&x[..n], kind).expect("a signal");
            assert_eq!(release, fix, "{n} {kind:?}");
        }
    }
    let none: [f64; 0] = [];
    for (x, kind) in [(&none[..], None), (&x[..], Some("quadratic"))] {
        let release = text(release_detrend(x, kind)).expect_err("a refusal");
        assert_eq!(release, text(detrend(x, kind)).expect_err("a refusal"));
    }
    // Any float type: the values are converted first.
    let single = detrend(&[1.0f32, 2.0, 4.0], Some("constant")).expect("a signal");
    assert_eq!(
        single,
        detrend(&[1.0, 2.0, 4.0], Some("constant")).expect("a signal")
    );
}

/// Every column or row of a matrix is detrended by itself.
#[test]
fn a_matrix_is_detrended_line_by_line() {
    let long = long_signal();
    let x = Array2::from_shape_fn((200, 3), |(i, j)| long[300 * j + i]);
    for kind in [None, Some("linear"), Some("constant"), Some("none")] {
        let columns = detrend_axis(&x, kind, 0).expect("a matrix");
        let rows = detrend_axis(&x.t().to_owned(), kind, 1).expect("a matrix");
        for j in 0..3 {
            let line = detrend(&x.column(j).to_vec(), kind).expect("a signal");
            assert_eq!(columns.column(j).to_vec(), line, "{kind:?}");
            assert_eq!(rows.row(j).to_vec(), line, "{kind:?}");
        }
    }
    let refused =
        |x: &Array2<f64>, kind, axis| text(detrend_axis(x, kind, axis)).expect_err("a refusal");
    assert!(refused(&Array2::zeros((0, 3)), None, 0).contains("empty"));
    assert!(refused(&x, None, 2).contains("Axis must be 0 or 1"));
    assert!(refused(&x, Some("quadratic"), 0).contains("quadratic"));
}

/// An empty signal is refused, and any float type is taken.
#[test]
fn the_analytic_signal_of_nothing_and_of_single_precision() {
    let none: [f64; 0] = [];
    assert!(
        text(hilbert(&none))
            .expect_err("a refusal")
            .contains("empty")
    );
    let single = hilbert(&[1.0f32, -2.0, 0.5]).expect("a signal");
    assert_eq!(single, hilbert(&[1.0, -2.0, 0.5]).expect("a signal"));
}

/// The signal of 19 whole numbers in turn that the filters below take.
pub(crate) fn whole_numbers(n: usize) -> Array1<f64> {
    (0..n)
        .map(|k| f64::from(u32::try_from((7919 * k) % 19).expect("a number")) - 9.0)
        .collect()
}

/// At a power of two the release gives its transforms the right length, so the filters are the
/// release's there, bit for bit, once the noise is given on the scale that the release takes: the
/// power in a bin.
#[test]
fn spectral_filters_at_powers_of_two_are_those_of_the_release() {
    let squares = |n| (0..n).map(|k| f64::from(k) * f64::from(k)).collect();
    let signals = (0..=12).flat_map(|k| [whole_numbers(1 << k), squares(1 << k)]);
    for x in signals {
        let n = x.len();
        let config = |noise_power| WienerConfig {
            noise_power: Some(noise_power),
            regularization: 0.125,
            ..WienerConfig::default()
        };
        let bins = f64::from(u32::try_from(n).expect("a length"));
        assert_eq!(
            text(wiener_filter_freq(&x, &config(20.0))),
            text(release_wiener::wiener_filter_freq(&x, &config(20.0 * bins))),
        );
        // Spectra of the full length, one that ends early, and none.
        let rising: Array1<f64> = whole_numbers(n / 2 + 1).mapv(|v| v + 9.0);
        let short = Array1::from(vec![30.0]);
        let none = Array1::zeros(n / 2 + 1);
        for noise in [Some(&rising), Some(&short), Some(&none)] {
            for (alpha, beta) in [(None, None), (Some(1.5), Some(0.25))] {
                assert_eq!(
                    text(spectral_subtraction(&x, noise, alpha, beta)),
                    text(release_wiener::spectral_subtraction(&x, noise, alpha, beta)),
                    "{n}"
                );
            }
            for signal in [None, Some(&rising), Some(&short), Some(&none)] {
                assert_eq!(
                    text(psd_wiener_filter(&x, signal, noise)),
                    text(release_wiener::psd_wiener_filter(&x, signal, noise)),
                    "{n}"
                );
            }
        }
    }
}

/// A flat spectrum of the signal and none of the noise change nothing, at any length; the release
/// changes the signal at every length that is not a power of two (but 3).
#[test]
fn spectral_filters_without_noise_return_the_signal() {
    for n in 1..=130 {
        let x = whole_numbers(n);
        let (flat, none) = (Array1::ones(n / 2 + 1), Array1::zeros(n / 2 + 1));
        let far = |y: SignalResult<Array1<f64>>| {
            let y = y.expect("a signal");
            distance(&y.to_vec(), &x.to_vec()) > 1e-13
        };
        assert!(!far(psd_wiener_filter(&x, Some(&flat), Some(&none))));
        assert!(!far(spectral_subtraction(&x, Some(&none), None, None)));
        let wrong = !n.is_power_of_two() && n != 3;
        assert_eq!(
            wrong,
            far(release_wiener::psd_wiener_filter(
                &x,
                Some(&flat),
                Some(&none)
            ))
        );
        assert_eq!(
            wrong,
            far(release_wiener::spectral_subtraction(
                &x,
                Some(&none),
                None,
                None
            ))
        );
    }
}

/// What the filters and the envelope refuse.
#[test]
fn spectral_filters_refuse_what_they_cannot_take() {
    let subtract = |n| text(spectral_subtraction(&whole_numbers(n), None, None, None));
    assert!(subtract(79).expect_err("too short").contains("too short"));
    assert_eq!(subtract(80).expect("a signal").len(), 80);
    let empty = Array1::zeros(0);
    let config = WienerConfig {
        noise_power: Some(1.0),
        ..WienerConfig::default()
    };
    let refused = |y| text(y).expect_err("a refusal");
    assert!(refused(wiener_filter_freq(&empty, &config)).contains("empty"));
    assert!(refused(spectral_subtraction(&empty, Some(&empty), None, None)).contains("empty"));
    assert!(refused(psd_wiener_filter(&empty, None, None)).contains("empty"));
    assert!(text(instantaneous_amplitude(&[1.0])).is_err());
}

/// Largest |v - e| of two lists of one length.
pub(crate) fn distance(v: &[f64], e: &[f64]) -> f64 {
    assert_eq!(v.len(), e.len(), "{v:?} {e:?}");
    v.iter()
        .zip(e)
        .map(|(v, e)| (v - e).abs())
        .fold(0.0, f64::max)
}

/// The weights themselves, which no dataset holds, are the exact fractions of the
/// reference's rational least squares (`_sg_weights` in
/// `reference/rsv_reference/functions.py`), also at other positions than the middle.
#[test]
fn savgol_weights_are_the_exact_fractions() {
    // Window, order, derivative, spacing, position; numerators in the order of the
    // samples, and denominator.
    type Case<'a> = (usize, usize, usize, f64, Option<f64>, &'a [f64], f64);
    let cases: [Case; 10] = [
        (1, 0, 0, 1.0, None, &[1.0], 1.0),
        (3, 1, 0, 1.0, None, &[1.0, 1.0, 1.0], 3.0),
        (5, 2, 0, 1.0, None, &[-3.0, 12.0, 17.0, 12.0, -3.0], 35.0),
        (5, 2, 0, 1.0, Some(0.0), &[31.0, 9.0, -3.0, -5.0, 3.0], 35.0),
        (
            5,
            2,
            0,
            1.0,
            Some(2.5),
            &[-6.0, 11.0, 18.0, 15.0, 2.0],
            40.0,
        ),
        (5, 2, 1, 0.25, None, &[-4.0, -2.0, 0.0, 2.0, 4.0], 5.0),
        (5, 2, 2, 1.0, None, &[2.0, -1.0, -2.0, -1.0, 2.0], 7.0),
        (
            5,
            4,
            3,
            2.0,
            Some(4.0),
            &[3.0, -14.0, 24.0, -18.0, 5.0],
            16.0,
        ),
        (
            7,
            3,
            1,
            1.0,
            Some(0.75),
            &[-2429.0, 629.0, 1421.0, 864.0, -125.0, -629.0, 269.0],
            4032.0,
        ),
        (
            9,
            5,
            3,
            1.0,
            None,
            &[
                100.0, -457.0, 256.0, 459.0, 0.0, -459.0, -256.0, 457.0, -100.0,
            ],
            1144.0,
        ),
    ];
    for (window, order, deriv, delta, position, numerators, denominator) in cases {
        let expected: Vec<f64> = numerators.iter().map(|n| n / denominator).collect();
        let weights = |convolution| {
            savgol_coeffs(
                window,
                order,
                Some(deriv),
                Some(delta),
                position,
                Some(convolution),
            )
            .expect("weights")
            .to_vec()
        };
        let mut samples = weights(false);
        let error = distance(&samples, &expected);
        assert!(
            error <= 2e-15,
            "{window} {order} {deriv}: {samples:?} {error:e}"
        );
        samples.reverse();
        assert_eq!(samples, weights(true));
    }
    // The defaults, and a derivative above the order: zeros whatever the spacing.
    let default = savgol_coeffs(5, 2, None, None, None, None).expect("weights");
    let explicit = savgol_coeffs(5, 2, Some(0), Some(1.0), Some(2.0), Some(true));
    assert_eq!(default, explicit.expect("weights"));
    let zeros = savgol_coeffs(5, 2, Some(3), Some(0.0), None, None).expect("weights");
    assert_eq!(zeros.to_vec(), [0.0; 5]);
}

/// Windows and positions that are refused, and the first that is not.
#[test]
fn savgol_arguments_are_checked_as_by_the_release() {
    for (window, order, position, message) in [
        (5, 5, None, "polyorder"),
        (4, 2, None, "odd"),
        (7, 4, Some(-0.5), "pos"),
        (7, 4, Some(7.0), "pos"),
    ] {
        let refused = text(savgol_coeffs(window, order, None, None, position, None));
        let release = scirs2_signal::savgol_coeffs(window, order, None, None, position, None);
        let refused = refused.expect_err("a refusal");
        assert!(refused.contains(message), "{refused}");
        assert_eq!(refused, text(release).expect_err("a refusal"));
    }
    let x = [1.0, 2.0, 4.0, 3.0];
    for (n, window, order, mode, message) in [
        (0, 3, 1, None, "empty"),
        (4, 2, 1, None, "odd"),
        (4, 3, 3, None, "polyorder"),
        (4, 5, 2, None, "interp"),
        (4, 5, 4, Some("interp"), "interp"),
        (4, 3, 2, Some("reflect"), "reflect"),
    ] {
        let refused = text(savgol_filter(
            &x[..n],
            window,
            order,
            None,
            None,
            mode,
            None,
        ));
        let release = release_savgol_filter(&x[..n], window, order, None, None, mode, None);
        let refused = refused.expect_err("a refusal");
        assert!(refused.contains(message), "{refused}");
        assert_eq!(refused, text(release).expect_err("a refusal"));
    }
    // A window as long as the signal is allowed; any float type is taken.
    let y = savgol_filter(&x[..3], 3, 1, None, None, None, None).expect("a signal");
    assert!(
        distance(&y, &[5.0 / 6.0, 7.0 / 3.0, 23.0 / 6.0]) <= 2e-15,
        "{y:?}"
    );
    let single = savgol_filter(&[1.0f32, 2.0, 4.0], 3, 1, None, None, None, None);
    assert_eq!(single.expect("a signal"), y);
}

/// Derivatives at the edges and in every mode, on signals longer and shorter than the
/// window, against exact fractions (the reference's `_sg_exact`, rounded).
#[test]
fn savgol_derivatives_and_short_signals_are_right() {
    let x = [1.0, -2.0, 4.0, 0.5, 3.0, -1.5, 2.0, 5.0];
    type Case<'a> = (usize, usize, usize, f64, &'a str, &'a [f64]);
    let cases: [Case; 11] = [
        (
            7,
            3,
            1,
            0.5,
            "interp",
            &[
                3.0238095238095237,
                1.3928571428571428,
                0.2619047619047619,
                -0.36904761904761907,
                -3.2063492063492065,
                -1.0873015873015872,
                4.698412698412699,
                14.15079365079365,
            ],
        ),
        (
            5,
            2,
            2,
            0.5,
            "interp",
            &[
                0.8571428571428571,
                0.8571428571428571,
                0.8571428571428571,
                -8.571428571428571,
                4.0,
                5.142857142857143,
                5.142857142857143,
                5.142857142857143,
            ],
        ),
        (
            7,
            3,
            3,
            2.0,
            "interp",
            &[
                0.03125,
                0.03125,
                0.03125,
                0.03125,
                0.22916666666666666,
                0.22916666666666666,
                0.22916666666666666,
                0.22916666666666666,
            ],
        ),
        (
            7,
            2,
            1,
            0.5,
            "mirror",
            &[
                0.0,
                0.35714285714285715,
                0.5714285714285714,
                0.21428571428571427,
                1.0714285714285714,
                0.14285714285714285,
                -0.10714285714285714,
                0.0,
            ],
        ),
        (
            7,
            2,
            1,
            0.5,
            "constant",
            &[
                -3.75,
                -2.642857142857143,
                -2.0,
                0.21428571428571427,
                1.0714285714285714,
                1.8571428571428572,
                3.5,
                3.7142857142857144,
            ],
        ),
        (
            7,
            2,
            1,
            0.5,
            "nearest",
            &[
                0.10714285714285714,
                0.5714285714285714,
                -0.07142857142857142,
                0.21428571428571427,
                1.0714285714285714,
                0.7857142857142857,
                1.7142857142857142,
                1.5714285714285714,
            ],
        ),
        (
            7,
            2,
            1,
            0.5,
            "wrap",
            &[
                0.21428571428571427,
                -0.21428571428571427,
                -0.9285714285714286,
                0.21428571428571427,
                1.0714285714285714,
                -0.07142857142857142,
                -0.35714285714285715,
                0.07142857142857142,
            ],
        ),
        // The first three samples only: the extension repeats or leaves out samples.
        (7, 2, 1, 0.5, "mirror", &[0.0, -0.42857142857142855, 0.0]),
        (
            7,
            2,
            1,
            0.5,
            "constant",
            &[-1.7142857142857142, 0.21428571428571427, 2.142857142857143],
        ),
        (
            7,
            2,
            1,
            0.5,
            "nearest",
            &[0.8571428571428571, 1.2857142857142858, 1.5],
        ),
        (
            7,
            2,
            1,
            0.5,
            "wrap",
            &[
                0.42857142857142855,
                -0.21428571428571427,
                -0.21428571428571427,
            ],
        ),
    ];
    for (window, order, deriv, delta, mode, expected) in cases {
        let y = savgol_filter(
            &x[..expected.len()],
            window,
            order,
            Some(deriv),
            Some(delta),
            Some(mode),
            Some(10.0),
        )
        .expect("a signal");
        assert!(distance(&y, expected) <= 2e-14, "{mode}: {y:?}");
    }
    for mode in ["mirror", "nearest", "wrap"] {
        let y = savgol_filter(&[5.0], 7, 0, None, None, Some(mode), None).expect("a signal");
        assert!(distance(&y, &[5.0]) <= 2e-15, "{mode}: {y:?}");
    }
    for mode in ["interp", "mirror", "constant", "nearest", "wrap"] {
        // A derivative above the order is 0, whatever the spacing.
        let y = savgol_filter(&x, 5, 2, Some(3), Some(0.0), Some(mode), None);
        assert_eq!(y.expect("a signal"), [0.0; 8]);
        // The polynomial of the highest order goes through the samples, also where
        // they differ by 18 orders of magnitude.
        let steep = [1e-9, 3.0, -7.0, 0.3, 1e9, 0.1];
        let y = savgol_filter(&steep, 5, 4, None, None, Some(mode), None);
        assert_eq!(y.expect("a signal"), steep);
    }
}

/// Orders up to one below the highest: a polynomial of the filter's order comes back,
/// at the edges as well. The normal equations of the release have no solution there.
#[test]
fn savgol_keeps_polynomials_of_high_order() {
    for (window, order) in [(9, 7), (25, 12), (25, 23), (101, 40)] {
        let x: Vec<f64> = (0..=window)
            .map(|i| {
                let t = 2.0 * small(i) / small(window) - 1.0;
                t.powi(i32::try_from(order).expect("an order"))
            })
            .collect();
        let y = savgol_filter(&x, window, order, None, None, None, None).expect("a signal");
        let error = distance(&x, &y);
        assert!(error <= 3e-15, "{window} {order}: {error:e}");
    }
}

/// A small whole number as a double.
pub(crate) fn small(i: usize) -> f64 {
    f64::from(u32::try_from(i).expect("a small number"))
}

/// Factors above 100 (finding 248): the release keeps its cutoff at 0.01, so its
/// filter is another one. True values from mpmath at 50 and 100 digits.
#[test]
fn large_factors_get_their_own_cutoff() {
    for (down, true_value) in [
        (100, 0.010_006_750_776_284_438),
        (101, 0.009_907_674_047_878_05),
        (150, 0.006_671_167_411_110_016),
        (200, 0.005_003_375_617_898_589),
        (400, 0.002_501_687_837_668_524_2),
    ] {
        let one = |y: SignalResult<Vec<f64>>| {
            let y = y.expect("a signal");
            assert_eq!(y.len(), 1);
            y[0] / true_value - 1.0
        };
        let fix = one(resample_poly(&[1.0], 1, down, Some(&scipy_filter())));
        assert!(fix.abs() <= 3e-15, "{down}: fix {fix:e}");
        let config = scipy_filter_for_the_release(1, down);
        let release = one(release_resample_poly(&[1.0], 1, down, Some(&config)));
        assert_eq!(
            release.abs() > 0.01,
            down > 100,
            "{down}: release {release:e}"
        );
    }
    let y = resample_poly(&[1.0, 2.0], 160, 147, Some(&scipy_filter()));
    let expected = [1.0006751149639155, 2.0652955029810247, 0.2873825670406204];
    assert!(distance(&y.expect("a signal"), &expected) <= 2e-15);
    let y = resample_poly(&[1.0], 200, 1, Some(&scipy_filter())).expect("a signal");
    assert_eq!(y.len(), 200);
    assert!((y[100] - 0.6335004972228462).abs() <= 3e-15, "{}", y[100]);
}

/// The crate's own filter (cutoff 0.9, beta 6), whose outermost taps are not 0, against
/// mpmath at 50 and 100 digits.
#[test]
fn the_default_filter_resamples_right() {
    let y = resample_poly(&[1.0, -2.0, 4.0], 6, 4, None).expect("a signal");
    let expected = [
        0.37345419282663805,
        -1.6259635028935309,
        0.12032361974690299,
        3.3240507992408728,
        2.240855660022146,
    ];
    assert!(distance(&y, &expected) <= 1e-14, "{y:?}");
    let short = |half| ResamplingConfig {
        filter_half_length: Some(half),
        ..ResamplingConfig::default()
    };
    let x = [1.0, -2.0, 4.0, 3.0, 0.5, 7.0];
    let y = resample_poly(&x, 2, 1, Some(&short(2))).expect("a signal");
    let expected = [
        0.8044226339095971,
        -0.6564240553080178,
        -1.5764441348947238,
        0.9393131352338558,
        3.668210280586063,
        3.770078649853811,
        2.924990103223057,
        1.5192863281985212,
        0.9252337904602328,
        3.8959592325091394,
        6.359090386549647,
        3.707822820623448,
    ];
    assert!(distance(&y, &expected) <= 1e-14, "{y:?}");
    let y = resample_poly(&x, 1, 2, Some(&short(1))).expect("a signal");
    let expected = [0.19764926196628674, 2.586199297355965, 2.3125543438896328];
    assert!(distance(&y, &expected) <= 1e-14, "{y:?}");
    // A filter of one tap, 1 before the gain `up`: the samples with zeros between them.
    let y = resample_poly(&[1.0, -2.0], 3, 1, Some(&short(0))).expect("a signal");
    assert_eq!(y, [3.0, 0.0, 0.0, -6.0, 0.0, 0.0]);
    // The quality presets stand for these lengths.
    for (quality, half) in [
        (ResamplingQuality::Draft, 4),
        (ResamplingQuality::Standard, 10),
        (ResamplingQuality::High, 20),
        (ResamplingQuality::Audiophile, 40),
    ] {
        let preset = ResamplingConfig {
            quality,
            ..ResamplingConfig::default()
        };
        assert_eq!(
            text(resample_poly(&x, 5, 3, Some(&preset))),
            text(resample_poly(&x, 5, 3, Some(&short(half))))
        );
    }
}

/// Where the release is right (downsampling by a whole factor up to 90, with a filter as long as
/// documented; equal factors) the fix gives its bits, with every window; both refuse the same inputs.
#[test]
fn whole_downsampling_is_that_of_the_release() {
    let long = long_signal();
    let x: Vec<f64> = long[..300].iter().map(|v| v - 1e12).collect();
    for window in [
        WindowType::Rectangular,
        WindowType::Hann,
        WindowType::Hamming,
        WindowType::Blackman,
        WindowType::Kaiser { beta: 6.0 },
    ] {
        let config = ResamplingConfig {
            window,
            ..ResamplingConfig::default()
        };
        for (up, down) in [(1, 2), (1, 3), (2, 14), (1, 40), (1, 90), (3, 3)] {
            for n in [1, 2, 17, 300] {
                let longer = ResamplingConfig {
                    filter_half_length: Some(10 * down / up),
                    ..config.clone()
                };
                let release = release_resample_poly(&x[..n], up, down, Some(&longer));
                let fix = resample_poly(&x[..n], up, down, Some(&config));
                assert_eq!(text(release), text(fix), "{window:?} {up}/{down} {n}");
            }
        }
    }
    for (n, up, down) in [(0, 2, 1), (3, 0, 1), (3, 1, 0)] {
        let release = text(release_resample_poly(&x[..n], up, down, None));
        let fix = text(resample_poly(&x[..n], up, down, None));
        assert!(fix.is_err());
        assert_eq!(release, fix);
    }
    // A filter that lets nothing through, for which the release took the cutoff 0.01.
    let closed = ResamplingConfig {
        cutoff: 0.0,
        ..ResamplingConfig::default()
    };
    assert!(release_resample_poly(&x, 2, 1, Some(&closed)).is_ok());
    let refused = text(resample_poly(&x, 2, 1, Some(&closed))).expect_err("a refusal");
    assert!(refused.contains("Cutoff"), "{refused}");
}

/// A tone above the new Nyquist frequency is removed by the default filter (finding 256). The
/// release's is as long as for no downsampling and lets it through.
#[test]
fn downsampling_removes_what_the_new_rate_cannot_hold() {
    for (down, let_through) in [(2, 0.0), (8, 0.19), (16, 0.57), (50, 0.94)] {
        let step = 1.5 * std::f64::consts::PI / small(down);
        let x: Vec<f64> = (0..100 * down).map(|i| (step * small(i)).cos()).collect();
        let worst = |y: SignalResult<Vec<f64>>| {
            let y = y.expect("a signal");
            assert_eq!(y.len(), 100);
            y[15..85].iter().map(|v| v.abs()).fold(0.0, f64::max)
        };
        let fix = worst(resample_poly(&x, 1, down, None));
        assert!(fix < 5e-4, "{down}: {fix}");
        let release = worst(release_resample_poly(&x, 1, down, None));
        assert!((release - let_through).abs() < 0.01, "{down}: {release}");
    }
}

/// Where the denominator alone is 0 the response is infinite, where both are 0 it has no
/// value; a small denominator is neither. The release gives infinity for all three.
#[test]
fn small_and_zero_denominators_are_told_apart() {
    let at_zero = |b: &[f64], a: &[f64]| evaluate_transfer_function(b, a, 0.0);
    let infinite = Complex64::new(f64::INFINITY, 0.0);
    assert_eq!(at_zero(&[1.0], &[1.0, -1.0]), infinite);
    assert_eq!(at_zero(&[3.0], &[1e-14]), Complex64::new(3.0 / 1e-14, 0.0));
    assert!(at_zero(&[1.0, 0.0, -1.0], &[1.0, -1.0]).is_nan());
    for a in [&[1.0, -1.0][..], &[1e-14]] {
        let release = release_filter::application::evaluate_transfer_function(&[3.0], a, 0.0);
        assert_eq!(release, infinite);
    }
}

/// The inputs that the release refuses are refused with its messages, and the last ones
/// that it takes are taken.
#[test]
fn filter_arguments_are_checked_as_by_the_release() {
    use release_filter::{analysis, iir, transform};
    fn same<T: std::fmt::Debug, U>(fix: SignalResult<T>, release: SignalResult<U>, message: &str) {
        let fix = text(fix).expect_err("a refusal");
        assert!(fix.contains(message), "{fix}");
        assert_eq!(Some(fix), text(release).err());
    }
    for a in [&[][..], &[0.0, 1.0], &[1e-16, 1.0]] {
        let b = [1.0];
        let message = "denominator";
        same(
            frequency_response(&b, a, &[0.1]),
            analysis::frequency_response(&b, a, &[0.1]),
            message,
        );
        same(
            check_filter_stability(a),
            analysis::check_filter_stability(a),
            message,
        );
        same(
            find_poles_zeros(&b, a),
            analysis::find_poles_zeros(&b, a),
            message,
        );
        same(tf_to_zpk(&b, a), transform::tf_to_zpk(&b, a), message);
    }
    for a in [1e-15, -1e-15, -1.0] {
        assert!(frequency_response(&[1.0], &[a], &[0.0, 1.0]).is_ok());
        assert!(tf_to_zpk(&[1.0], &[a]).is_ok());
        assert!(find_poles_zeros(&[1.0], &[a]).is_ok());
        assert!(check_filter_stability(&[a]).is_ok());
    }
    for f in [-0.1, 1.1] {
        same(
            frequency_response(&[1.0], &[1.0], &[f]),
            analysis::frequency_response(&[1.0], &[1.0], &[f]),
            "between 0 and 1",
        );
    }
    same(
        minimum_phase(&[], true),
        release_filter::minimum_phase(&[], true),
        "empty",
    );
    let band = FilterType::Bandpass;
    for (order, limit, message) in [
        (0, 1.0, "order"),
        (2, 0.0, "positive"),
        (2, -1.0, "positive"),
    ] {
        same(
            cheby1(order, limit, 0.3, "lowpass"),
            iir::cheby1(order, limit, 0.3, "lowpass"),
            message,
        );
        same(
            cheby2(order, limit, 0.3, "lowpass"),
            iir::cheby2(order, limit, 0.3, "lowpass"),
            message,
        );
        same(
            cheby1_bandpass_bandstop(order, limit, 0.3, 0.4, band),
            iir::cheby1_bandpass_bandstop(order, limit, 0.3, 0.4, band),
            message,
        );
        same(
            cheby2_bandpass_bandstop(order, limit, 0.3, 0.4, band),
            iir::cheby2_bandpass_bandstop(order, limit, 0.3, 0.4, band),
            message,
        );
    }
    for (low, high, kind) in [
        (0.0, 0.4, band),
        (0.3, 1.0, band),
        (0.4, 0.3, band),
        (0.3, 0.3, band),
        (0.3, 0.4, FilterType::Lowpass),
    ] {
        same(
            cheby1_bandpass_bandstop(2, 1.0, low, high, kind),
            iir::cheby1_bandpass_bandstop(2, 1.0, low, high, kind),
            "",
        );
        same(
            cheby2_bandpass_bandstop(2, 1.0, low, high, kind),
            iir::cheby2_bandpass_bandstop(2, 1.0, low, high, kind),
            "",
        );
        same(
            butter_bandpass_bandstop(2, low, high, kind),
            iir::butter_bandpass_bandstop(2, low, high, kind),
            "",
        );
    }
    same(
        butter_bandpass_bandstop(0, 0.3, 0.4, band),
        iir::butter_bandpass_bandstop(0, 0.3, 0.4, band),
        "order",
    );
    same(
        cheby1(2, 1.0, 0.3, "no such type"),
        iir::cheby1(2, 1.0, 0.3, "no such type"),
        "no such type",
    );
    for (n, cutoff, window, message) in [
        (2, 0.3, "hann", "at least 3"),
        (5, 1.0, "hann", "Cutoff"),
        (5, 0.3, "kaiser", "kaiser"),
    ] {
        same(
            firwin(n, cutoff, window, true),
            release_filter::firwin(n, cutoff, window, true),
            message,
        );
    }
}

/// With one edge, a band filter gets the band around it that the release chooses: a tenth of
/// the edge to both sides, but at least 0.05, at most 0.4 times the distance to 0 or 1, and
/// not beyond 0.0001 and 0.9999.
#[test]
fn one_edge_makes_the_band_of_the_release() {
    for (edge, low, high) in [
        (0.3, 0.3 - 0.05, 0.3 + 0.05),
        (0.7, 0.7 - 0.7 * 0.1, 0.7 + 0.7 * 0.1),
        (0.05, 0.05 - 0.05 * 0.4, 0.05 + 0.05 * 0.4),
        (0.96, 0.96 - (1.0 - 0.96) * 0.4, 0.96 + (1.0 - 0.96) * 0.4),
        (0.0001, 0.0001, 0.0001 + 0.0001 * 0.4),
        (0.9999, 0.9999 - (1.0 - 0.9999) * 0.4, 0.9999),
    ] {
        for (name, kind) in [
            ("bandpass", FilterType::Bandpass),
            ("bandstop", FilterType::Bandstop),
        ] {
            assert_eq!(
                text(cheby1(2, 1.0, edge, name)),
                text(cheby1_bandpass_bandstop(2, 1.0, low, high, kind)),
                "{edge}"
            );
            assert_eq!(
                text(bessel(2, edge, name)),
                text(bessel_bandpass_bandstop(2, low, high, kind)),
                "{edge}"
            );
            assert_eq!(
                text(cheby2(2, 40.0, edge, name)),
                text(cheby2_bandpass_bandstop(2, 40.0, low, high, kind)),
                "{edge}"
            );
        }
    }
}

/// The window is defined for even lengths in its symmetric form only, as in SciPy.
#[test]
fn derived_windows_are_refused_where_they_are_not_defined() {
    assert_eq!(text(kaiser_bessel_derived(0, 8.6, true)), Ok(vec![]));
    for (m, sym, message) in [
        (1, true, "even number of points, got 1"),
        (5, true, "even number of points, got 5"),
        (4, false, "symmetric"),
    ] {
        let refused = text(kaiser_bessel_derived(m, 8.6, sym)).expect_err("a refusal");
        assert!(refused.contains(message), "{refused}");
    }
    assert_eq!(
        text(get_window("kaiser_bessel_derived", 10, false)),
        text(kaiser_bessel_derived(10, KAISER_BETA, true))
    );
}

/// Bessel filters refuse what the release refuses.
#[test]
fn bessel_arguments_are_checked_as_by_the_release() {
    for (order, cutoff, kind) in [
        (0, 0.3, "lowpass"),
        (2, 0.0, "lowpass"),
        (2, 1.0, "highpass"),
        (2, 0.3, "other"),
    ] {
        let fix = text(bessel(order, cutoff, kind));
        assert!(fix.is_err(), "{order} {cutoff} {kind}");
        assert_eq!(fix, text(release_filter::bessel(order, cutoff, kind)));
    }
    for (order, low, high, kind) in [
        (0, 0.2, 0.4, FilterType::Bandpass),
        (2, 0.4, 0.2, FilterType::Bandpass),
        (2, 0.4, 0.4, FilterType::Bandstop),
        (2, 0.0, 0.4, FilterType::Bandstop),
        (2, 0.2, 1.0, FilterType::Bandpass),
        (2, 0.2, 0.4, FilterType::Lowpass),
    ] {
        let fix = text(bessel_bandpass_bandstop(order, low, high, kind));
        assert!(fix.is_err(), "{order} {low} {high}");
        let release = release_filter::iir::bessel_bandpass_bandstop(order, low, high, kind);
        assert_eq!(fix, text(release));
    }
}

/// The parallel filter is the sequential one, on both sides of its threshold of 4,096 samples and
/// down to a signal of one window. The release's output is that, half a window late, without
/// the fitted ends.
#[test]
fn the_parallel_smoother_is_the_sequential_one() {
    for (n, window, order) in [
        (1, 1, 0),
        (7, 7, 3),
        (8, 7, 6),
        (60, 31, 9),
        (4095, 5, 2),
        (5000, 11, 2),
    ] {
        let x: Vec<f64> = (0..n).map(|i| (small(i) * 0.7).sin()).collect();
        let signal = Array1::from(x.clone());
        let y = parallel_savgol_filter(&signal, window, order).expect("a signal");
        let expected = savgol_filter(&x, window, order, None, None, None, None).expect("a signal");
        assert!(distance(&y.to_vec(), &expected) <= 1e-14, "{n} {window}");
        let late = release_parallel_savgol_filter(&signal, window, order).expect("a signal");
        let inside = &expected[window / 2..n - window / 2];
        // Its weights lose digits with the order
        assert!(
            distance(&late.to_vec()[window - 1..], inside) <= 1e-5,
            "{n} {window}"
        );
    }
    let x = Array1::from(vec![1.0; 6]);
    for (window, order, message) in [
        (0, 0, "odd and positive"),
        (4, 2, "odd and positive"),
        (5, 5, "less than window size"),
        (7, 2, "larger than the signal"),
    ] {
        let refused = text(parallel_savgol_filter(&x, window, order)).expect_err("a refusal");
        assert!(refused.contains(message), "{refused}");
    }
}

/// The bins 0 to `nfft / 2` of the transform of `x` with `nfft - x.len()` zeros, by its sum.
pub(crate) fn transform(x: &[f64], nfft: usize) -> Vec<Complex64> {
    (0..=nfft / 2)
        .map(|k| {
            x.iter()
                .enumerate()
                .map(|(m, v)| {
                    let turn = small(k * m % nfft) / small(nfft);
                    Complex64::from_polar(*v, -2.0 * std::f64::consts::PI * turn)
                })
                .sum()
        })
        .collect()
}

/// What the dataset leaves out: a sampling frequency, zero-padding, linear trends, the power
/// spectrum and several segments, against the sums of the definition. The signal is y, not
/// rounded, so the tolerance is relative to the largest bin.
#[test]
fn spectral_estimates_follow_their_definition() {
    let x: Vec<f64> = (0..40)
        .map(|i| (small(i) * 1.3).sin() + 0.1 * small(i) - 1.0)
        .collect();
    let fs = 2.5;
    let close = |actual: &[f64], expected: &[f64], what: &str| {
        let largest = expected.iter().copied().fold(0.0, f64::max);
        assert_eq!(actual.len(), expected.len(), "{what}");
        for (a, e) in actual.iter().zip(expected) {
            assert!((a - e).abs() <= 1e-14 * largest, "{what}: {a} {e}");
        }
    };
    for (nperseg, noverlap, nfft) in [(8, 3, 8), (9, 4, 9), (7, 0, 10), (12, 11, 15), (40, 0, 40)] {
        for (window, trend, scaling) in [
            ("hann", "constant", "density"),
            ("hamming", "linear", "spectrum"),
            ("boxcar", "none", "density"),
            ("blackman", "none", "spectrum"),
        ] {
            let what = format!("{nperseg} {noverlap} {nfft} {window}");
            let w = get_window(window, nperseg, false).expect("a window");
            let segment_bins = |segment: &[f64]| {
                let segment = detrend(segment, Some(trend)).expect("a segment");
                let product: Vec<f64> = segment.iter().zip(&w).map(|(x, w)| x * w).collect();
                transform(&product, nfft)
            };
            let scale = if scaling == "density" {
                1.0 / (fs * w.iter().map(|w| w * w).sum::<f64>())
            } else {
                1.0 / w.iter().sum::<f64>().powi(2)
            };
            let power = |bins: &[Complex64]| -> Vec<f64> {
                let sides = |k: usize| if k == 0 || 2 * k == nfft { 1.0 } else { 2.0 };
                let power = |(k, c): (usize, &Complex64)| c.norm_sqr() * scale * sides(k);
                bins.iter().enumerate().map(power).collect()
            };
            let frequencies: Vec<f64> = (0..=nfft / 2)
                .map(|k| small(k) * fs / small(nfft))
                .collect();
            let (window, trend) = (Some(window), Some(trend));

            let segments: Vec<&[f64]> = x.windows(nperseg).step_by(nperseg - noverlap).collect();
            let bins: Vec<_> = segments.iter().map(|s| segment_bins(s)).collect();
            let mut mean = vec![0.0; nfft / 2 + 1];
            for bins in &bins {
                for (sum, p) in mean.iter_mut().zip(power(bins)) {
                    *sum += p / small(segments.len());
                }
            }
            let (f, psd) = welch(
                &x,
                Some(fs),
                window,
                Some(nperseg),
                Some(noverlap),
                Some(nfft),
                trend,
                Some(scaling),
            )
            .expect("an estimate");
            assert_eq!(f, frequencies, "{what}");
            close(&psd, &mean, &what);

            let (f, psd) = periodogram(
                &x[..nperseg],
                Some(fs),
                window,
                Some(nfft),
                trend,
                Some(scaling),
            )
            .expect("an estimate");
            assert_eq!(f, frequencies, "{what}");
            close(&psd, &power(&bins[0]), &what);

            for padding in [Some("none"), None, Some("extend")] {
                let half = if padding == Some("none") {
                    0
                } else {
                    nperseg / 2
                };
                let ends = if padding.is_some() {
                    (x[0], x[39])
                } else {
                    (0.0, 0.0)
                };
                let mut padded = vec![ends.0; half];
                padded.extend(&x);
                padded.extend(vec![ends.1; half]);
                let segments = padded.windows(nperseg).step_by(nperseg - noverlap);
                let bins: Vec<_> = segments.map(&segment_bins).collect();
                let (f, times, rows) = stft(
                    &x,
                    Some(fs),
                    window,
                    Some(nperseg),
                    Some(noverlap),
                    Some(nfft),
                    trend,
                    padding,
                    None,
                )
                .expect("a transform");
                assert_eq!(f, frequencies, "{what}");
                let centers: Vec<f64> = (0..bins.len())
                    .map(|i| small(nperseg / 2 - half + i * (nperseg - noverlap)) / fs)
                    .collect();
                assert_eq!(times, centers, "{what}");
                for (i, bins) in bins.iter().enumerate() {
                    let column: Vec<Complex64> = rows.iter().map(|row| row[i]).collect();
                    close(&parts(&column), &parts(bins), &what);
                }
                if padding.is_some() {
                    continue;
                }
                let modes = [None, Some("magnitude"), Some("phase"), Some("angle")];
                for (m, mode) in modes.into_iter().enumerate() {
                    let (f, times, rows) = spectrogram(
                        &x,
                        Some(fs),
                        window,
                        Some(nperseg),
                        Some(noverlap),
                        Some(nfft),
                        trend,
                        Some(scaling),
                        mode,
                    )
                    .expect("a spectrogram");
                    assert_eq!((f, times), (frequencies.clone(), centers.clone()), "{what}");
                    for (i, bins) in bins.iter().enumerate() {
                        let column: Vec<f64> = rows.iter().map(|row| row[i]).collect();
                        match m {
                            0 => close(&column, &power(bins), &what),
                            1 => close(
                                &column,
                                &bins.iter().map(|c| c.norm()).collect::<Vec<_>>(),
                                &what,
                            ),
                            _ => {
                                for (angle, c) in column.iter().zip(bins) {
                                    let turned = c * Complex64::from_polar(1.0, -angle);
                                    assert!((turned - c.norm()).norm() <= 1e-13, "{what}");
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// The defaults of the release: a boxcar for `periodogram` and a Hann window for the others,
/// segments of 256 samples or the whole signal, overlapping by half, without their mean, as
/// densities.
#[test]
fn spectral_defaults_are_those_of_the_release() {
    for n in [100, 600] {
        let x: Vec<f64> = (0..n).map(|i| (small(i) * 0.9).cos() + 0.3).collect();
        let (size, half) = (n.min(256), n.min(256) / 2);
        let (s, o, c) = (Some(size), Some(half), Some("constant"));
        let (one, hann, density) = (Some(1.0), Some("hann"), Some("density"));
        assert_eq!(
            text(periodogram(&x, None, None, None, None, None)),
            text(periodogram(&x, one, Some("boxcar"), Some(n), c, density))
        );
        assert_eq!(
            text(welch(&x, None, None, None, None, None, None, None)),
            text(welch(&x, one, hann, s, o, s, c, density))
        );
        let zeros = Some("zeros");
        assert_eq!(
            text(stft(&x, None, None, None, None, None, None, None, None)),
            text(stft(&x, one, hann, s, o, s, c, zeros, Some(true)))
        );
        // Without `padded` nothing is added, whatever the boundary.
        assert_eq!(
            text(stft(
                &x,
                None,
                None,
                None,
                None,
                None,
                None,
                zeros,
                Some(false)
            )),
            text(stft(
                &x,
                None,
                None,
                None,
                None,
                None,
                None,
                Some("none"),
                None
            ))
        );
        assert_eq!(
            text(spectrogram(
                &x, None, None, None, None, None, None, None, None
            )),
            text(spectrogram(&x, one, hann, s, o, s, c, density, Some("psd")))
        );
    }
    // In single precision too.
    let single = [1.0_f32, 0.5, -2.0, 0.25];
    assert_eq!(
        text(periodogram(&single, None, None, None, None, None)),
        text(periodogram(
            &single.map(f64::from),
            None,
            None,
            None,
            None,
            None
        ))
    );
}

/// The spectral functions refuse what the release refuses, and a signal that is shorter than
/// a segment: the release panics (or, without overflow checks, returns zeros) if it is also
/// shorter than the overlap.
#[test]
fn spectral_arguments_are_checked_as_by_the_release() {
    let x = [1.0, 2.0, 0.0, -1.0, 1.0, 3.0];
    let same = |fix: Result<(), String>, release: Result<(), String>| {
        assert!(fix.is_err());
        assert_eq!(fix, release);
    };
    // Signal, sampling frequency, window, segment, overlap, transform length
    type Case<'a> = (&'a [f64], f64, &'a str, usize, usize, usize);
    let cases: [Case; 7] = [
        (&[], 1.0, "hann", 4, 2, 4),
        (&x, 0.0, "hann", 4, 2, 4),
        (&x, -1.0, "hann", 4, 2, 4),
        (&x, 1.0, "hann", 4, 2, 3),
        (&x, 1.0, "hann", 4, 4, 4),
        (&x, 1.0, "hann", 4, 5, 4),
        (&x, 1.0, "hann", 8, 5, 8),
    ];
    for (x, fs, window, size, overlap, nfft) in cases {
        let (fs, window) = (Some(fs), Some(window));
        let (size, overlap, nfft) = (Some(size), Some(overlap), Some(nfft));
        same(
            text(welch(x, fs, window, size, overlap, nfft, None, None).map(drop)),
            text(release_spectral::welch(x, fs, window, size, overlap, nfft, None, None).map(drop)),
        );
        let none = Some("none");
        same(
            text(stft(x, fs, window, size, overlap, nfft, None, none, None).map(drop)),
            text(
                release_spectral::stft(x, fs, window, size, overlap, nfft, None, none, None)
                    .map(drop),
            ),
        );
    }
    for (x, fs, nfft) in [(&x[..0], 1.0, 4), (&x, 0.0, 6), (&x, 1.0, 5)] {
        same(
            text(periodogram(x, Some(fs), None, Some(nfft), None, None).map(drop)),
            text(
                release_spectral::periodogram(x, Some(fs), None, Some(nfft), None, None).map(drop),
            ),
        );
    }
    let four = Some(4);
    same(
        text(stft(&x, None, None, four, None, None, None, Some("other"), None).map(drop)),
        text(
            release_spectral::stft(&x, None, None, four, None, None, None, Some("other"), None)
                .map(drop),
        ),
    );
    for mode in ["complex", "other"] {
        let mode = Some(mode);
        same(
            text(spectrogram(&x, None, None, four, None, None, None, None, mode).map(drop)),
            text(
                release_spectral::spectrogram(&x, None, None, four, None, None, None, None, mode)
                    .map(drop),
            ),
        );
    }
    for (window, trend, message) in [
        ("other", "none", "Unknown window type: other"),
        ("hann", "other", "Unknown detrend"),
    ] {
        let refused = periodogram(&x, None, Some(window), None, Some(trend), None);
        let refused = text(refused).expect_err("a refusal");
        assert!(refused.contains(message), "{refused}");
    }
    // Shorter than the overlap
    let short = text(welch(&x, None, None, Some(9), Some(8), None, None, None));
    assert!(short.expect_err("a refusal").contains("Not enough data"));
    let short = stft(
        &x,
        None,
        None,
        Some(9),
        Some(8),
        None,
        None,
        Some("none"),
        None,
    );
    assert!(
        text(short)
            .expect_err("a refusal")
            .contains("Not enough data")
    );
}

/// Designs at the ends of what the datasets hold: narrow bands, a small ripple and a small
/// attenuation. True values from the reference's formula sequence in mpmath at 50 digits; there
/// is less than one unit in the last place between the double inputs' values and the ones below.
#[test]
fn extreme_designs_are_right() {
    let compare = |filter: SignalResult<FilterCoefficients>, b: &[f64], a: &[f64]| {
        let filter = filter.expect("a filter");
        for (actual, expected) in [(&filter.0, b), (&filter.1, a)] {
            assert_eq!(actual.len(), expected.len());
            for (x, y) in actual.iter().zip(expected) {
                assert!(
                    (x - y).abs() <= 1e-15 + 4e-15 * y.abs(),
                    "{actual:?} {expected:?}"
                );
            }
        }
    };
    compare(
        butter_bandpass_bandstop(1, 0.3, 0.3 + 1e-9, FilterType::Bandpass),
        &[1.5707963670990538e-09, 0.0, -1.5707963670990538e-09],
        &[1.0, -1.1755705001967625, 0.9999999968584072],
    );
    compare(
        butter_bandpass_bandstop(1, 0.3, 0.3 + 1e-9, FilterType::Bandstop),
        &[0.9999999984292036, -1.1755705001967625, 0.9999999984292036],
        &[1.0, -1.1755705001967625, 0.9999999968584072],
    );
    compare(
        cheby1(2, 1e-6, 0.3, FilterType::Lowpass),
        &[0.9177172856142276, 1.8354345712284552, 0.9177172856142276],
        &[1.0, 1.8286498581709973, 0.842219706910366],
    );
    compare(
        cheby2(3, 1e-6, 0.3, FilterType::Highpass),
        &[
            0.9998502957933445,
            -2.3477353332149065,
            2.3477353332149065,
            -0.9998502957933445,
        ],
        &[
            1.0,
            -2.3478318928443813,
            2.3476387513504564,
            -0.9997006138216645,
        ],
    );
    compare(
        cheby2(1, 200.0, 0.9, FilterType::Lowpass),
        &[6.313751510688699e-10, 6.313751510688699e-10],
        &[1.0, -0.9999999987372497],
    );
    // Almost all frequencies: each pole pair of the band is far apart, 1e5 and 1e-5, and the
    // smaller one is lost in a subtraction. SciPy is off by up to 2e-11.
    compare(
        butter_bandpass_bandstop(3, 1e-5, 1.0 - 1e-5, FilterType::Bandpass),
        &[
            0.9999371701207975,
            0.0,
            -2.9998115103623926,
            0.0,
            2.9998115103623926,
            0.0,
            -0.9999371701207975,
        ],
        &[
            1.0,
            0.0,
            -2.9998743362938773,
            0.0,
            2.9997486804833144,
            0.0,
            -0.9998743441891889,
        ],
    );
    compare(
        cheby2_bandpass_bandstop(2, 40.0, 1e-5, 1.0 - 1e-5, FilterType::Bandpass),
        &[
            0.9996874643323087,
            0.0,
            -1.9993749266913134,
            0.0,
            0.9996874643323087,
        ],
        &[1.0, 0.0, -1.9993748290127673, 0.0, 0.9993750263431633],
    );
    compare(
        cheby2_bandpass_bandstop(3, 40.0, 1e-5, 1.0 - 1e-5, FilterType::Bandstop),
        &[
            9.425049502308114e-07,
            0.0,
            -9.425049452696642e-07,
            0.0,
            -9.425049452696642e-07,
            0.0,
            9.425049502308114e-07,
        ],
        &[
            1.0,
            0.0,
            -2.9999576137893476,
            0.0,
            2.9999152284752104,
            0.0,
            -0.9999576146858525,
        ],
    );
}

/// Even-length lowpass filters are the release's, bit for bit, where it is right. A highpass
/// filter of even length is refused: the release returns taps that are not symmetric.
#[test]
fn even_window_filters_are_those_of_the_release_or_refused() {
    for window in [
        "hamming",
        "hann",
        "hanning",
        "blackman",
        "boxcar",
        "Rectangular",
    ] {
        for n in [4, 6, 16, 33 * 2] {
            for cutoff in [0.1, 0.3, 0.77] {
                let release = release_filter::firwin(n, cutoff, window, true);
                assert_eq!(
                    text(release),
                    text(firwin(n, cutoff, window, true)),
                    "{window} {n}"
                );
                let refused = text(firwin(n, cutoff, window, false)).expect_err("a refusal");
                assert!(refused.contains("odd"), "{refused}");
            }
        }
    }
    let release = release_filter::firwin(8, 0.3, "hamming", false).expect("taps");
    assert!((release[3] - release[4]).abs() > 0.1, "{release:?}");
    // A narrow lowpass filter is scaled to the gain 1 too: its taps are the window's.
    let narrow = firwin(5, 1e-12, "boxcar", true).expect("a filter");
    assert!(distance(&narrow, &[0.2; 5]) <= 1e-16, "{narrow:?}");
}

/// How far the polynomial with the computed roots is from the one given: the largest
/// difference of two coefficients, relative to the largest coefficient.
fn backward_error(coeffs: &[f64]) -> f64 {
    let roots = find_polynomial_roots(coeffs).expect("roots");
    assert_eq!(roots.len(), coeffs.len() - 1, "{coeffs:?}");
    // Complex roots come in pairs, side by side.
    let mut i = 0;
    while i < roots.len() {
        if roots[i].im == 0.0 {
            i += 1;
        } else {
            assert_eq!(roots[i + 1], roots[i].conj(), "{coeffs:?}");
            i += 2;
        }
    }
    let mut again = vec![Complex64::new(coeffs[0], 0.0)];
    for root in &roots {
        again.push(Complex64::new(0.0, 0.0));
        for i in (1..again.len()).rev() {
            let before = again[i - 1];
            again[i] -= before * root;
        }
    }
    let largest = coeffs.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    again
        .iter()
        .zip(coeffs)
        .map(|(x, y)| (x - y).norm() / largest)
        .fold(0.0, f64::max)
}

/// The product of two polynomials.
fn product(x: &[f64], y: &[f64]) -> Vec<f64> {
    let mut z = vec![0.0; x.len() + y.len() - 1];
    for (i, a) in x.iter().enumerate() {
        for (j, b) in y.iter().enumerate() {
            z[i + j] += a * b;
        }
    }
    z
}

/// All roots together give the polynomial back, also where they are multiple, on which
/// iterations from one root to the next fail: powers of (z + 1), as in every Butterworth
/// filter; multiple roots r and -r; and 600 polynomials with small
/// whole coefficients, many of them with multiple or symmetric roots.
#[test]
fn roots_give_the_polynomial_back() {
    let mut worst = 0.0f64;
    let mut polynomials: Vec<Vec<f64>> = Vec::new();
    for n in 1..=16 {
        polynomials.push((0..n).fold(vec![1.0], |p, _| product(&p, &[1.0, 1.0])));
        polynomials.push((0..n / 2).fold(vec![1.0], |p, _| product(&p, &[1.0, 0.0, -4.0])));
        polynomials.push((0..n / 2).fold(vec![1.0], |p, _| product(&p, &[1.0, 0.0, 1.0])));
    }
    polynomials.push(product(
        &[1.0, 0.0, -1.0],
        &[1.0, 0.0, -12.0, 0.0, 48.0, 0.0, -64.0],
    ));
    // Large multiple roots
    polynomials.push((0..5).fold(vec![1.0], |p, _| product(&p, &[1.0, -1000.0])));
    let mut state = 1u64;
    let mut digit = |size: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % size
    };
    for _ in 0..600 {
        let n = 1 + digit(12);
        let mut p = vec![1.0 + f64::from(u32::try_from(digit(3)).expect("a digit"))];
        for _ in 0..n {
            p.push(f64::from(u32::try_from(digit(7)).expect("a digit")) - 3.0);
        }
        polynomials.push(p);
    }
    for p in &polynomials {
        let error = backward_error(p);
        assert!(error <= 1e-13, "{p:?}: {error:e}");
        worst = worst.max(error);
    }
    assert!(worst > 0.0);
    // The release loses them: (z + 1)^4 has one root of four at most.
    let release = release_filter::tf_to_zpk(&[1.0, 4.0, 6.0, 4.0, 1.0], &[1.0]);
    assert!(release.expect("roots").0.len() < 4);
}

/// How far the polynomial with the given roots is from the one given, each coefficient relative
/// to the size of the terms it is the sum of. Every root counts here, however small.
fn error_of_every_root(coeffs: &[f64], roots: &[Complex64]) -> f64 {
    let expand = |first: f64, roots: Vec<Complex64>| {
        roots
            .iter()
            .fold(vec![Complex64::new(first, 0.0)], |p, root| {
                let mut next = p.clone();
                next.push(Complex64::new(0.0, 0.0));
                for (c, before) in next[1..].iter_mut().zip(&p) {
                    *c -= before * root;
                }
                next
            })
    };
    let again = expand(coeffs[0], roots.to_vec());
    let sizes = expand(
        coeffs[0].abs(),
        roots.iter().map(|z| (-z.norm()).into()).collect(),
    );
    assert_eq!(again.len(), coeffs.len(), "{coeffs:?}");
    again
        .iter()
        .zip(coeffs)
        .zip(&sizes)
        .map(|((x, y), size)| (x - y).norm() / size.re)
        .fold(0.0, f64::max)
}

/// Roots of sizes from 1e-8 to 1e7 in one polynomial, where the matrix's eigenvalues alone
/// have lost up to half the digits of the small ones, and the same with the roots 1/z. Zeros
/// in the middle raise the degree by 47, so that powers of the largest root overflow.
#[test]
fn every_root_of_an_uneven_polynomial_is_right() {
    for coeffs in [
        &[1.0, -8e6, -5000.0, 0.002, 4e6, -0.1][..],
        &[1.0, -7e6, 50.0, 2000.0, -9e6, -0.7],
        &[1.0, -8e6, 0.0, -0.007, -1.0, -0.003],
        &[1.0, 4e5, -4000.0, 9e5, -0.1],
        &[1.0, -2e6, -2000.0, -3e5, -3e6, -0.9],
        &[1.0, -3e6, -1e5, -10.0, 8e5, 2.0],
        &[1.0, 5e5, 0.1, 0.009, 2000.0, 0.05],
        &[1.0, 6e4, -0.6, 0.5, 2e5, 8.0],
    ] {
        let long = [&coeffs[..2], &[0.0; 47], &coeffs[2..]].concat();
        let reversed = |p: &[f64]| p.iter().rev().copied().collect::<Vec<f64>>();
        for p in [reversed(coeffs), reversed(&long), coeffs.to_vec(), long] {
            let roots = find_polynomial_roots(&p).expect("roots");
            let error = error_of_every_root(&p, &roots);
            assert!(error <= 2e-15 * small(p.len()), "{p:?}: {error:e}");
        }
    }
}

/// Multiple roots beside others of another size. The computed roots of a multiple one lie on
/// a small circle and are right only together, so that moving one of them alone, as Newton's method
/// would, makes the polynomial with these roots worse (up to 1e-7 instead of 9e-13).
#[test]
fn multiple_roots_are_not_moved_one_by_one() {
    for roots in [
        &[0.0068, 0.0042, 0.0042, 0.0042, -68.0, -68.0][..],
        &[-0.023, -0.023, -0.023, 0.18, -340.0, -340.0],
        &[0.0045, 0.0045, 0.0045, -820.0, -820.0, 250.0, 250.0],
        &[-43.0, -43.0, -100.0, -0.0012, -0.0012, -0.0012],
        &[-0.057, -0.057, -0.057, 0.064, 0.064, 0.064, -880.0],
        &[0.0042, 0.0042, 0.0042, 480.0, 480.0],
        &[-0.0024, -0.0024, -0.0024, 0.0032, 0.0032, 0.0032],
        &[-0.036, -0.036, -0.0022, -0.0022, -0.0022, -240.0, -240.0],
    ] {
        let p = roots
            .iter()
            .fold(vec![1.0], |p, root| product(&p, &[1.0, -root]));
        let error = error_of_every_root(&p, &find_polynomial_roots(&p).expect("roots"));
        assert!(error <= 2e-12, "{roots:?}: {error:e}");
    }
}

/// The roots of z^n - 1 and z^n + 1, where a step with the usual shifts changes nothing.
#[test]
fn roots_of_one_are_found() {
    for n in 1..=40 {
        for constant in [-1.0, 1.0] {
            let mut coeffs = vec![0.0; n + 1];
            coeffs[0] = 1.0;
            coeffs[n] = constant;
            let roots = find_polynomial_roots(&coeffs).expect("roots");
            assert_eq!(roots.len(), n);
            for (i, root) in roots.iter().enumerate() {
                let power = root.powi(i32::try_from(n).expect("a degree"));
                assert!((power + constant).norm() <= 1e-14 * small(n), "{n} {root}");
                assert!(roots[..i].iter().all(|other| (other - root).norm() > 0.1));
            }
        }
    }
}

/// Roots of very different sizes, each to full precision.
#[test]
fn small_roots_keep_their_digits() {
    let sorted = |coeffs: &[f64]| {
        let mut roots = find_polynomial_roots(coeffs).expect("roots");
        roots.sort_by(|x, y| x.re.total_cmp(&y.re).then(x.im.total_cmp(&y.im)));
        roots
    };
    let close = |roots: &[Complex64], expected: &[(f64, f64)]| {
        assert_eq!(roots.len(), expected.len(), "{roots:?}");
        for (root, &(re, im)) in roots.iter().zip(expected) {
            let expected = Complex64::new(re, im);
            let error = (root - expected).norm() / expected.norm();
            assert!(error <= 2e-14, "{roots:?} {expected}");
        }
    };
    close(&sorted(&[1.0, -1e8, 1.0]), &[(1e-8, 0.0), (1e8, 0.0)]);
    close(&sorted(&[1.0, 1e8, 1.0]), &[(-1e8, 0.0), (-1e-8, 0.0)]);
    close(
        &sorted(&[1.0, -1000001.000001, 1000001.000001, -1.0]),
        &[(1e-06, 0.0), (1.0, 0.0), (1000000.0, 0.0)],
    );
    close(
        &sorted(&[1e-05, 3.0, 20000.0, -7.0, 1e-06, 4e-09]),
        &[
            (-293178.21062442556, 0.0),
            (-6821.789725574403, 0.0),
            (-2.3086253716249242e-05, 0.0),
            (2.4879357675421623e-05, 0.0),
            (0.0003482068776733295, 0.0),
        ],
    );
    close(
        &sorted(&[2.0, -300000.0, 1000000000.0, 5000.0, 0.0001]),
        &[
            (-4.979919346057448e-06, 0.0),
            (-2.0080646472551607e-08, 0.0),
            (3410.8946887373477, 0.0),
            (146589.10531626266, 0.0),
        ],
    );
    close(
        &sorted(&[1e-12, 1.0, 0.001, 0.004]),
        &[
            (-999999999999.999, 0.0),
            (-0.0004999999999980005, -0.06324357674894744),
            (-0.0004999999999980005, 0.06324357674894744),
        ],
    );
    close(
        &sorted(&[1.0, -0.0002, 5e-06, 3e-13, 1e-19]),
        &[
            (-3.0000328215867196e-08, -1.3820250494158735e-07),
            (-3.0000328215867196e-08, 1.3820250494158735e-07),
            (0.00010003000032821588, -0.0022338321294953544),
            (0.00010003000032821588, 0.0022338321294953544),
        ],
    );
    // Their squares are beyond the largest double.
    let huge = sorted(&[1.0, 0.0, -7e200, 6e300]);
    close(&huge, &[(-3e100, 0.0), (1e100, 0.0), (2e100, 0.0)]);
    // Only the ratios of the coefficients count.
    close(
        &sorted(&[1e-200, -3e-200, 2e-200]),
        &[(1.0, 0.0), (2.0, 0.0)],
    );
    close(&sorted(&[-1e200, 3e200, -2e200]), &[(1.0, 0.0), (2.0, 0.0)]);
}

/// Leading zeros lower the degree, trailing ones are roots at 0, and what has no finite
/// companion matrix is refused.
#[test]
fn zeros_among_the_coefficients() {
    let zero = Complex64::new(0.0, 0.0);
    let real = |x| Complex64::new(x, 0.0);
    let roots = |c: &[f64]| find_polynomial_roots(c).expect("roots");
    assert_eq!(roots(&[]), []);
    assert_eq!(roots(&[0.0, 0.0]), []);
    assert_eq!(roots(&[5.0]), []);
    assert_eq!(
        roots(&[0.0, 0.0, 2.0, 1.0, 0.0, 0.0]),
        [real(-0.5), zero, zero]
    );
    assert_eq!(roots(&[3.0, 0.0, 0.0]), [zero, zero]);
    assert_eq!(roots(&[1.0, 2.0, 1.0]), [real(-1.0), real(-1.0)]);
    assert_eq!(
        roots(&[1.0, 0.0, 4.0]),
        [Complex64::new(0.0, 2.0), Complex64::new(0.0, -2.0)]
    );
    for refused in [&[1.0, f64::NAN][..], &[f64::INFINITY, 1.0]] {
        let message = text(find_polynomial_roots(refused)).expect_err("a refusal");
        assert!(message.contains("finite"), "{message}");
    }
    let message = text(find_polynomial_roots(&[1e-300, 1e300, 1.0])).expect_err("a refusal");
    assert!(message.contains("not found"), "{message}");
    // The gain is that of the first coefficient that is not 0.
    let (z, p, k) = tf_to_zpk(&[0.0, 3.0, 1.5], &[2.0, 1.0]).expect("roots");
    assert_eq!((z, p, k), (vec![real(-0.5)], vec![real(-0.5)], 1.5));
    let (z, p, k) = tf_to_zpk(&[0.0], &[2.0, 1.0]).expect("roots");
    assert_eq!((z, p, k), (vec![], vec![real(-0.5)], 0.0));
    // The numerator of a narrow filter, whose zeros the release drops
    let small = [1e-16, 2e-16, 1e-16];
    assert_eq!(
        tf_to_zpk(&small, &[1.0]).expect("roots").0,
        [real(-1.0), real(-1.0)]
    );
    let release = release_filter::tf_to_zpk(&small, &[1.0]).expect("roots");
    assert!(release.0.is_empty());
}

/// Finding 249: a pole at 1.5 that the release does not find, so that it calls the filter
/// stable.
#[test]
fn a_pole_outside_the_unit_circle_is_found() {
    // Poles 1.5, 0.75, 0.4 and 0.25
    let a = [1.0, -2.9, 2.6875, -0.95625, 0.1125];
    let release = release_filter::check_filter_stability(&a).expect("poles");
    assert!(release.is_stable, "{release:?}");
    let fix = check_filter_stability(&a).expect("poles");
    assert!(!fix.is_stable);
    assert_eq!(fix.poles.len(), 4);
    assert!((fix.max_pole_magnitude - 1.5).abs() <= 1e-14);
    assert!((fix.stability_margin + 0.5).abs() <= 1e-14);
    // On the circle, and inside it
    assert!(
        !check_filter_stability(&[1.0, -1.0])
            .expect("a pole")
            .is_stable
    );
    let inside = check_filter_stability(&[1.0, 0.0, -0.25]).expect("poles");
    assert!(inside.is_stable);
    assert_eq!(
        (inside.stability_margin, inside.max_pole_magnitude),
        (0.5, 0.5)
    );
}

/// Zeros outside the unit circle (or, for a continuous-time filter, in the right half plane)
/// are reflected, and the gain keeps the magnitude. The release loses zeros, and with them the length,
/// or keeps the leading coefficient, which changes the magnitude.
#[test]
fn minimum_phase_reflects_every_zero() {
    let minimum = |b: &[f64], discrete| minimum_phase(b, discrete).expect("a filter");
    // (z - 2)(z - 1/2): 2 (z - 1/2)^2
    assert_eq!(minimum(&[1.0, -2.5, 1.0], true), [2.0, -2.0, 0.5]);
    let release = release_filter::minimum_phase(&[1.0, -2.5, 1.0], true).expect("a filter");
    assert_eq!(release, [1.0, -1.0, 0.25]);
    // Zeros 2, 1/2, -3 and -1/10
    let b = [-2.0, -1.2, 12.9, -4.7, -0.6];
    let after = minimum(&b, true);
    assert_eq!(after.len(), 5);
    for f in 0..=10 {
        let w = f64::from(f) * std::f64::consts::PI / 10.0;
        let gain = |b: &[f64]| evaluate_transfer_function(b, &[1.0], w).norm();
        assert!((gain(&after) / gain(&b) - 1.0).abs() <= 1e-14, "{f}");
    }
    let zeros = find_polynomial_roots(&after).expect("roots");
    assert!(zeros.iter().all(|z| z.norm() < 1.0), "{zeros:?}");
    // In continuous time (s - 1)(s + 3) becomes (s + 1)(s + 3).
    assert_eq!(minimum(&[3.0, 6.0, -9.0], false), [3.0, 12.0, 9.0]);
    assert_eq!(minimum(&[3.0, 6.0], false), [3.0, 6.0]);
    assert_eq!(minimum(&[1.0, -2.0], false), [1.0, 2.0]);
    // A zero on the circle stays, a constant is its own, and a leading zero is a delay.
    assert_eq!(minimum(&[1.0, -1.0], true), [1.0, -1.0]);
    assert_eq!(minimum(&[-7.0], true), [-7.0]);
    assert_eq!(minimum(&[0.0, 1.0, -2.0], true), [2.0, -1.0]);
    assert_eq!(minimum(&[0.0, 0.0], true), [0.0]);
}
