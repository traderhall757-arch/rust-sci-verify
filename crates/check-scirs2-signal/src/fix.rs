//! The fix in `fixes/scirs2-signal/` (`scirs2_signal_fix`) on the same data as
//! the scirs2-signal originals it replaces, on what the datasets leave out
//! (long signals, other parameters), and against scirs2-signal itself where the
//! fix must not change anything.

use harness::{Check, Outcome, Point, finish};
use scirs2_core::ndarray::Array2;
use scirs2_signal::detrend::detrend as release_detrend;
use scirs2_signal::error::SignalResult;
use scirs2_signal::resampling::{
    ResamplingConfig, ResamplingQuality, WindowType, resample_poly as release_resample_poly,
};
use scirs2_signal::savgol_filter as release_savgol_filter;
use scirs2_signal::window as release;
use scirs2_signal_fix::detrend::{detrend, detrend_axis};
use scirs2_signal_fix::hilbert::hilbert;
use scirs2_signal_fix::resampling::resample_poly;
use scirs2_signal_fix::savgol::{savgol_coeffs, savgol_filter};
use scirs2_signal_fix::window::families::cosine::{barthann, cosine, nuttall};
use scirs2_signal_fix::window::families::exponential::{
    kaiser as family_kaiser, sinc_window, tukey,
};
use scirs2_signal_fix::window::families::triangular::{bartlett, parzen, triang};
use scirs2_signal_fix::window::{get_window, get_window_with_params, kaiser};

use crate::verify::{
    KAISER_BETA, WINDOWS, outcome, polyphase_resample, savitzky_golay, scipy_filter, window_inputs,
    window_points,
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

/// Every point passes, so no expected failures are listed. The bounds are the
/// verified accuracy documented in `scirs2_signal_fix`; the tolerance of all five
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
        .run(|p| polyphase_resample(p, resample_poly)),
    ];
    finish("scirs2-signal-fix", &results);
    for result in &results {
        // The transforms of `hilbert` take other paths on other processors.
        let bound = if result.check.dataset == "hilbert" {
            2e-15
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
fn text<T>(result: SignalResult<T>) -> Result<T, String> {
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
        "kaiser_bessel_derived",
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
    assert_eq!(compared, 18);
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

/// Largest |v - e| of two lists of one length.
fn distance(v: &[f64], e: &[f64]) -> f64 {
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
fn small(i: usize) -> f64 {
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
        let config = scipy_filter(1, down);
        let one = |y: SignalResult<Vec<f64>>| {
            let y = y.expect("a signal");
            assert_eq!(y.len(), 1);
            y[0] / true_value - 1.0
        };
        let fix = one(resample_poly(&[1.0], 1, down, Some(&config)));
        assert!(fix.abs() <= 3e-15, "{down}: fix {fix:e}");
        let release = one(release_resample_poly(&[1.0], 1, down, Some(&config)));
        assert_eq!(
            release.abs() > 0.01,
            down > 100,
            "{down}: release {release:e}"
        );
    }
    let y = resample_poly(&[1.0, 2.0], 160, 147, Some(&scipy_filter(160, 147)));
    let expected = [1.0006751149639155, 2.0652955029810247, 0.2873825670406204];
    assert!(distance(&y.expect("a signal"), &expected) <= 2e-15);
    let y = resample_poly(&[1.0], 200, 1, Some(&scipy_filter(200, 1))).expect("a signal");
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
    let expected = [0.9592814059057848, 3.9287424603351235, 0.5916168367119842];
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

/// Where the release is right (downsampling by a whole factor up to 90, equal factors)
/// the fix gives its bits, with every window; both refuse the same inputs.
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
                let release = release_resample_poly(&x[..n], up, down, Some(&config));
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
