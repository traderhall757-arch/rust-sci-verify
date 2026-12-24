//! The fix in `fixes/scirs2-signal/` (`scirs2_signal_fix`) on the same data as
//! the scirs2-signal originals it replaces, on what the datasets leave out
//! (long signals, other parameters), and against scirs2-signal itself where the
//! fix must not change anything.

use harness::{Check, Outcome, Point, finish};
use scirs2_core::ndarray::Array2;
use scirs2_signal::detrend::detrend as release_detrend;
use scirs2_signal::error::SignalResult;
use scirs2_signal::window as release;
use scirs2_signal_fix::detrend::{detrend, detrend_axis};
use scirs2_signal_fix::hilbert::hilbert;
use scirs2_signal_fix::window::families::cosine::{barthann, cosine, nuttall};
use scirs2_signal_fix::window::families::exponential::{
    kaiser as family_kaiser, sinc_window, tukey,
};
use scirs2_signal_fix::window::families::triangular::{bartlett, parzen, triang};
use scirs2_signal_fix::window::{get_window, get_window_with_params, kaiser};

use crate::verify::{KAISER_BETA, WINDOWS, outcome, window_inputs, window_points};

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

/// Every point passes, so no expected failures are listed. The bounds are the
/// verified accuracy documented in `scirs2_signal_fix`; the tolerance of all three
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
