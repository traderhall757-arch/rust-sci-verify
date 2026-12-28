use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_core::numeric::Complex64;
use scirs2_signal::denoise_enhanced::{
    WienerConfig as DenoiseConfig, WienerNoiseEstimation, denoise_wiener_1d,
};
use scirs2_signal::detrend::detrend;
use scirs2_signal::error::SignalResult;
use scirs2_signal::filter::iir::{
    bessel, bessel_bandpass_bandstop, cheby1_bandpass_bandstop, cheby2_bandpass_bandstop,
};
use scirs2_signal::filter::{
    FilterCoefficients, FilterType, butter_bandpass_bandstop, cheby1, cheby2, find_poles_zeros,
    firwin, frequency_response, lfilter, tf_to_zpk,
};
use scirs2_signal::higher_order::{bicoherence, bispectrum, skewness_spectrum};
use scirs2_signal::hilbert::hilbert;
use scirs2_signal::parallel_filtering_v2::parallel_savgol_filter;
use scirs2_signal::resampling::{ResamplingConfig, WindowType, resample_poly};
use scirs2_signal::savgol_filter;
use scirs2_signal::spectral::legacy::{PeriodogramResult, periodogram, welch};
use scirs2_signal::time_frequency::{
    ReassignedTfDistribution, instantaneous_amplitude, reassigned_spectrogram,
};
use scirs2_signal::wiener::{
    WienerConfig, iterative_wiener_filter, psd_wiener_filter, spectral_subtraction, wiener_filter,
    wiener_filter_freq,
};
use scirs2_signal::window::{get_window, kaiser, kaiser_bessel_derived};

use crate::expected;

/// The dataset's window codes, in the order of its header
/// (`reference/rsv_reference/functions.py`, `_WINDOWS`).
pub(crate) const WINDOWS: [&str; 18] = [
    "barthann",
    "bartlett",
    "blackman",
    "blackmanharris",
    "bohman",
    "boxcar",
    "cosine",
    "exponential",
    "flattop",
    "gaussian",
    "hamming",
    "hann",
    "kaiser",
    "lanczos",
    "nuttall",
    "parzen",
    "triang",
    "tukey",
];

/// The beta of the dataset's Kaiser windows.
pub(crate) const KAISER_BETA: f64 = 8.6;

/// A point of `get_window`: the window's name, its length and whether it is
/// periodic.
pub(crate) fn window_inputs(p: &Point) -> (&'static str, usize, bool) {
    // The inputs are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (code, m) = (p.scalar("window") as usize, p.scalar("m") as usize);
    (WINDOWS[code], m, p.scalar("periodic") > 0.5)
}

/// The points of `get_window` for the window `name`.
pub(crate) fn window_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "get_window").expect("get_window");
    data.points.retain(|p| window_inputs(p).0 == name);
    assert_eq!(data.points.len(), 27, "{name}");
    data
}

/// A result with one output, as the harness takes it.
pub(crate) fn outcome<E: ToString>(result: Result<Vec<f64>, E>) -> Outcome {
    match result {
        Ok(w) => Outcome::Value(vec![w]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.signal.get_window(name, M, fftbins=periodic)` on the crate's
/// `get_window(name, M, periodic)`. The dataset's parameters for kaiser,
/// gaussian, tukey and exponential are the ones the crate fixes.
fn window(p: &Point) -> Outcome {
    let (name, m, periodic) = window_inputs(p);
    outcome(get_window(name, m, periodic))
}

/// `scipy.signal.hilbert(x)` on the crate's `hilbert(x)`: the analytic
/// signal, returned as real and imaginary parts in turn (the dataset's
/// complex output).
fn analytic_signal(p: &Point) -> Outcome {
    match hilbert(&p.inputs["x"]) {
        Ok(z) => Outcome::Value(vec![z.iter().flat_map(|c| [c.re, c.im]).collect()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The inputs of `wiener_spectrum`: the signal and the noise's power in a bin.
fn noisy_signal(p: &Point) -> (Array1<f64>, f64) {
    (Array1::from(p.inputs["x"].clone()), p.scalar("noise"))
}

/// |X_k|^2 for k from 0 to n / 2, with X the discrete Fourier transform of `x`, summed term by term.
pub(crate) fn powers(x: &Array1<f64>) -> Array1<f64> {
    let n = x.len();
    let turn = |m: usize| {
        let part = f64::from(u32::try_from(m % n).expect("an index"));
        let whole = f64::from(u32::try_from(n).expect("a length"));
        Complex64::from_polar(1.0, -std::f64::consts::TAU * part / whole)
    };
    (0..=n / 2)
        .map(|k| {
            let bin: Complex64 = x.iter().enumerate().map(|(m, v)| turn(k * m) * v).sum();
            bin.norm_sqr()
        })
        .collect()
}

/// `wiener_spectrum` on `wiener_filter_freq`, which is documented to take the variance of the noise: the
/// noise's power in a bin is that times the length of the signal. Without the regularization.
pub(crate) fn wiener_by_noise_power(
    p: &Point,
    filter: impl Fn(&Array1<f64>, &WienerConfig) -> SignalResult<Array1<f64>>,
) -> Outcome {
    let (x, noise) = noisy_signal(p);
    let n = f64::from(u32::try_from(x.len()).expect("a length"));
    let config = WienerConfig {
        noise_power: Some(noise / n),
        regularization: 0.0,
        ..WienerConfig::default()
    };
    outcome(filter(&x, &config).map(|y| y.to_vec()))
}

/// Whether a point of `wiener_filter` has the noise as its variance and one iteration.
pub(crate) fn one_pass_with_variance(p: &Point) -> bool {
    p.scalar("is_snr") < 0.5 && p.scalar("iterations") < 1.5
}

/// The points of `wiener_filter` that `keep` keeps, `count` of them.
pub(crate) fn wiener_points(count: usize, keep: impl Fn(&Point) -> bool) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "wiener_filter").expect("wiener_filter");
    data.points.retain(keep);
    assert_eq!(data.points.len(), count);
    data
}

/// The points of `wiener_filter` for `denoise_wiener_1d`, which adds zeros up to a power of two.
pub(crate) fn unpadded_points() -> Dataset {
    wiener_points(19, |p| {
        one_pass_with_variance(p) && p.inputs["x"].len().is_power_of_two()
    })
}

/// `wiener_filter` on a filter that takes a configuration. Without the regularization.
pub(crate) fn wiener_by_config(
    p: &Point,
    filter: impl Fn(&Array1<f64>, &WienerConfig) -> SignalResult<Array1<f64>>,
) -> Outcome {
    let (x, noise) = noisy_signal(p);
    let (noise_power, prior_snr) = if p.scalar("is_snr") > 0.5 {
        (None, Some(noise))
    } else {
        (Some(noise), None)
    };
    // The iterations are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let max_iterations = p.scalar("iterations") as usize;
    let config = WienerConfig {
        noise_power,
        prior_snr,
        max_iterations,
        regularization: 0.0,
        ..WienerConfig::default()
    };
    outcome(filter(&x, &config).map(|y| y.to_vec()))
}

/// `wiener_filter` on a filter that takes the variance of the noise.
pub(crate) fn wiener_by_variance(
    p: &Point,
    filter: impl Fn(&Array1<f64>, Option<f64>, Option<usize>) -> SignalResult<Array1<f64>>,
) -> Outcome {
    let (x, noise) = noisy_signal(p);
    outcome(filter(&x, Some(noise), None).map(|y| y.to_vec()))
}

/// `wiener_filter` on `denoise_wiener_1d` with a constant noise power, at lengths that it does not pad.
pub(crate) fn wiener_by_estimation(
    p: &Point,
    filter: impl Fn(&Array1<f64>, &DenoiseConfig) -> SignalResult<Array1<f64>>,
) -> Outcome {
    let (x, noise) = noisy_signal(p);
    let config = DenoiseConfig {
        noise_estimation: WienerNoiseEstimation::Constant(noise),
    };
    outcome(filter(&x, &config).map(|y| y.to_vec()))
}

/// `spectral_subtraction` on the crate's function of that name with its own noise estimate.
pub(crate) fn subtraction_of_the_start(
    p: &Point,
    filter: impl Fn(
        &Array1<f64>,
        Option<&Array1<f64>>,
        Option<f64>,
        Option<f64>,
    ) -> SignalResult<Array1<f64>>,
) -> Outcome {
    let x = Array1::from(p.inputs["x"].clone());
    let (alpha, beta) = (p.scalar("alpha"), p.scalar("beta"));
    outcome(filter(&x, None, Some(alpha), Some(beta)).map(|y| y.to_vec()))
}

/// The signal, the transform's length, the window's name and the sampling frequency at a point of
/// `bispectrum`, `bicoherence` and `skewness_spectrum`.
pub(crate) fn higher_order_inputs(p: &Point) -> (Array1<f64>, usize, Option<&'static str>, f64) {
    // The length is a small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let nfft = p.scalar("nfft") as usize;
    let window = (p.scalar("hann") > 0.5).then_some("hann");
    let x = Array1::from(p.inputs["x"].clone());
    (x, nfft, window, p.scalar("fs"))
}

/// Frequencies and a matrix that has them on both axes, or an error.
pub(crate) fn matrix(result: SignalResult<(Array2<f64>, Array1<f64>, Array1<f64>)>) -> Outcome {
    match result {
        Ok((b, f1, f2)) => {
            assert_eq!(f1, f2);
            Outcome::Value(vec![f1.to_vec(), b.iter().copied().collect()])
        }
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// Frequencies and one value for each, or an error.
pub(crate) fn spectrum(result: SignalResult<(Array1<f64>, Array1<f64>)>) -> Outcome {
    match result {
        Ok((s, f)) => Outcome::Value(vec![f.to_vec(), s.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `reassigned_spectrogram` on the crate's function of that name in `time_frequency`.
pub(crate) fn reassignment(
    p: &Point,
    function: impl Fn(
        &[f64],
        &[f64],
        usize,
        Option<usize>,
        Option<f64>,
    ) -> SignalResult<ReassignedTfDistribution>,
) -> Outcome {
    // Small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (hop, nfft) = (p.scalar("hop") as usize, p.scalar("nfft") as usize);
    let (x, window) = (&p.inputs["x"], &p.inputs["window"]);
    match function(x, window, hop, Some(nfft), Some(p.scalar("fs"))) {
        Ok(r) => Outcome::Value(vec![
            r.original.time_axis,
            r.original.freq_axis,
            r.original.data,
            r.reassigned_times,
            r.reassigned_freqs,
            r.reassigned.data,
        ]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `wiener_spectrum` on `psd_wiener_filter`, whose gain is S / (S + N): S is the signal's own
/// spectrum and N is flat.
pub(crate) fn wiener_by_spectra(
    p: &Point,
    filter: impl Fn(
        &Array1<f64>,
        Option<&Array1<f64>>,
        Option<&Array1<f64>>,
    ) -> SignalResult<Array1<f64>>,
) -> Outcome {
    let (x, noise) = noisy_signal(p);
    let signal = powers(&x);
    let flat = Array1::from_elem(signal.len(), noise);
    outcome(filter(&x, Some(&signal), Some(&flat)).map(|y| y.to_vec()))
}

/// The points of `wiener_spectrum` with the noise 0.25, for `wiener_by_subtraction`: with 16 most of
/// the power is taken off, and the rounding of the difference would be judged, not the filter.
pub(crate) fn little_noise() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "wiener_spectrum").expect("wiener_spectrum");
    data.points.retain(|p| p.scalar("noise") < 1.0);
    assert_eq!(data.points.len(), 55);
    data
}

/// `wiener_spectrum` on `spectral_subtraction`, which takes N off each power P: with
/// N = P (1 - g^2) the size of the bin is multiplied by the gain g = P / (P + noise).
pub(crate) fn wiener_by_subtraction(
    p: &Point,
    filter: impl Fn(
        &Array1<f64>,
        Option<&Array1<f64>>,
        Option<f64>,
        Option<f64>,
    ) -> SignalResult<Array1<f64>>,
) -> Outcome {
    let (x, noise) = noisy_signal(p);
    let taken = powers(&x).mapv(|power| {
        let gain = power / (power + noise);
        power * (1.0 - gain) * (1.0 + gain)
    });
    outcome(filter(&x, Some(&taken), Some(1.0), Some(0.0)).map(|y| y.to_vec()))
}

/// `scipy.signal.detrend(x, type)` on the crate's `detrend(x, Some(type))`,
/// with the dataset's type codes 0 "constant" and 1 "linear".
fn detrended(p: &Point) -> Outcome {
    let kind = if p.scalar("type") > 0.5 {
        "linear"
    } else {
        "constant"
    };
    match detrend(&p.inputs["x"], Some(kind)) {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The band type codes of the filter design datasets (`_BTYPES`).
pub(crate) const BAND_TYPES: [FilterType; 4] = [
    FilterType::Lowpass,
    FilterType::Highpass,
    FilterType::Bandpass,
    FilterType::Bandstop,
];

/// A filter design's result, b and a, on a function of the order and the band type; the
/// other inputs differ between the datasets.
pub(crate) fn design(
    p: &Point,
    function: impl Fn(usize, FilterType) -> SignalResult<FilterCoefficients>,
) -> Outcome {
    // The order and the code are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (n, code) = (p.scalar("n") as usize, p.scalar("btype") as usize);
    match function(n, BAND_TYPES[code]) {
        Ok((b, a)) => Outcome::Value(vec![b, a]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The digital band filters of `butter`, the ones `butter_bandpass_bandstop` designs.
pub(crate) fn butter_bands() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "butter").expect("butter");
    data.points
        .retain(|p| p.scalar("btype") > 1.5 && p.scalar("analog") < 0.5);
    assert_eq!(data.points.len(), 32);
    data
}

/// The points of `cheby1` or `bessel` with one edge (lowpass and highpass) or with two.
pub(crate) fn points_with_edges(dataset: &str, edges: usize) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), dataset).expect(dataset);
    let all = data.points.len();
    data.points.retain(|p| p.inputs["wn"].len() == edges);
    assert_eq!(2 * data.points.len(), all);
    data
}

/// `scipy.signal.windows.kaiser_bessel_derived(M, beta)` on a function with the arguments of the
/// crate's `window::kaiser_bessel_derived`.
pub(crate) fn derived_window(
    p: &Point,
    window: fn(usize, f64, bool) -> SignalResult<Vec<f64>>,
) -> Outcome {
    // A small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let m = p.scalar("m") as usize;
    outcome(window(m, p.scalar("beta"), true))
}

/// The window codes of `periodogram` (`_PSD_WINDOWS`). The release's spectral functions know the
/// first four.
pub(crate) const PSD_WINDOWS: [&str; 6] =
    ["boxcar", "hann", "hamming", "blackman", "bartlett", "tukey"];

/// A point of `periodogram`: the signal, the window's name and the kind of detrending.
pub(crate) fn density_inputs(p: &Point) -> (&[f64], &'static str, &'static str) {
    // A small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let window = PSD_WINDOWS[p.scalar("window") as usize];
    let detrend = if p.scalar("detrend") > 0.5 {
        "constant"
    } else {
        "none"
    };
    (&p.inputs["x"], window, detrend)
}

/// Frequencies and densities, the outputs of `periodogram` and `welch`.
pub(crate) fn density(result: PeriodogramResult) -> Outcome {
    match result {
        Ok((f, psd)) => Outcome::Value(vec![f, psd]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The dataset `welch`, whose densities are two-sided and end before the Nyquist bin, on
/// a function with the arguments of the crate's `welch`: the bins from 1 of a one-sided density
/// are twice as large.
#[allow(clippy::type_complexity)]
pub(crate) fn two_sided_welch(
    p: &Point,
    welch: fn(
        &[f64],
        Option<f64>,
        Option<&str>,
        Option<usize>,
        Option<usize>,
        Option<usize>,
        Option<&str>,
        Option<&str>,
    ) -> PeriodogramResult,
) -> Outcome {
    // Small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let size = |name| Some(p.scalar(name) as usize);
    let (nperseg, noverlap, nfft) = (size("nperseg"), size("noverlap"), size("nfft"));
    let x = &p.inputs["x"];
    density(
        welch(x, None, None, nperseg, noverlap, nfft, Some("none"), None).map(
            |(mut f, mut psd)| {
                let bins = p.mpmath["f"].len();
                f.truncate(bins);
                psd.truncate(bins);
                psd[1..].iter_mut().for_each(|v| *v /= 2.0);
                (f, psd)
            },
        ),
    )
}

/// The points of `savgol_filter` that `parallel_savgol_filter` covers: smoothing in the mode
/// "interp".
pub(crate) fn smoothing_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "savgol_filter").expect("savgol_filter");
    data.points
        .retain(|p| p.scalar("mode") < 0.5 && p.scalar("deriv") < 0.5);
    assert_eq!(data.points.len(), 8);
    data
}

/// `scipy.signal.savgol_filter(x, window_length, polyorder)` on a function with the arguments of
/// the crate's `parallel_filtering_v2::parallel_savgol_filter`.
pub(crate) fn parallel_smoothing(
    p: &Point,
    filter: fn(&Array1<f64>, usize, usize) -> SignalResult<Array1<f64>>,
) -> Outcome {
    // Small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (window, order) = (p.scalar("window") as usize, p.scalar("polyorder") as usize);
    let x = Array1::from(p.inputs["x"].clone());
    outcome(filter(&x, window, order).map(|y| y.to_vec()))
}

/// The dataset's firwin window codes (`_FIR_WINDOWS`).
const FIR_WINDOWS: [&str; 4] = ["boxcar", "hamming", "hann", "blackman"];

/// `scipy.signal.firwin(numtaps, cutoff, window, pass_zero)` on a function with the arguments
/// of the crate's `filter::firwin`, which are the same.
pub(crate) fn fir_window_design(
    p: &Point,
    firwin: fn(usize, f64, &str, bool) -> SignalResult<Vec<f64>>,
) -> Outcome {
    // Small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (numtaps, window) = (p.scalar("numtaps") as usize, p.scalar("window") as usize);
    let pass_zero = p.scalar("pass_zero") > 0.5;
    match firwin(numtaps, p.scalar("cutoff"), FIR_WINDOWS[window], pass_zero) {
        Ok(h) => Outcome::Value(vec![h]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// Real and imaginary parts in turn, the datasets' complex outputs.
pub(crate) fn parts(z: &[Complex64]) -> Vec<f64> {
    z.iter().flat_map(|c| [c.re, c.im]).collect()
}

/// `scipy.signal.tf2zpk(b, a)` on a function with the arguments and results of the crate's
/// `filter::tf_to_zpk(b, a)`: zeros and poles (compared as sets), and the gain.
pub(crate) fn zeros_poles_gain(
    p: &Point,
    function: impl Fn(&[f64], &[f64]) -> SignalResult<(Vec<Complex64>, Vec<Complex64>, f64)>,
) -> Outcome {
    match function(&p.inputs["b"], &p.inputs["a"]) {
        Ok((z, poles, k)) => Outcome::Value(vec![parts(&z), parts(&poles), vec![k]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The gain of `tf2zpk`, for functions that return only zeros and poles.
pub(crate) fn with_gain(
    b: &[f64],
    a: &[f64],
    (zeros, poles): (Vec<Complex64>, Vec<Complex64>),
) -> (Vec<Complex64>, Vec<Complex64>, f64) {
    (zeros, poles, b[0] / a[0])
}

/// `scipy.signal.freqz(b, a, worN=f, fs=2)` on a function with the arguments of the crate's
/// `filter::frequency_response(b, a, f)`, whose frequencies are also in units
/// of the Nyquist frequency and which returns the magnitude and the phase:
/// the response is rebuilt as magnitude e^(j phase), real and imaginary parts
/// in turn.
#[allow(clippy::type_complexity)]
pub(crate) fn response(
    p: &Point,
    frequency_response: fn(&[f64], &[f64], &[f64]) -> SignalResult<(Vec<f64>, Vec<f64>)>,
) -> Outcome {
    match frequency_response(&p.inputs["b"], &p.inputs["a"], &p.inputs["f"]) {
        Ok((mag, phase)) => Outcome::Value(vec![
            mag.iter()
                .zip(&phase)
                .flat_map(|(m, ph)| [m * ph.cos(), m * ph.sin()])
                .collect(),
        ]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.signal.lfilter(b, a, x)` on the crate's `filter::lfilter(b, a, x)`.
fn linear_filter(p: &Point) -> Outcome {
    match lfilter(&p.inputs["b"], &p.inputs["a"], &p.inputs["x"]) {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The dataset's mode codes, in the order of
/// `reference/rsv_reference/functions.py` (`_SG_MODES`).
const SG_MODES: [&str; 5] = ["interp", "mirror", "constant", "nearest", "wrap"];

/// `scipy.signal.savgol_filter(x, window_length, polyorder, deriv, delta,
/// mode, cval)` on a function with the crate's `savgol_filter`'s arguments, every
/// option given.
#[allow(clippy::type_complexity)]
pub(crate) fn savitzky_golay(
    p: &Point,
    filter: fn(
        &[f64],
        usize,
        usize,
        Option<usize>,
        Option<f64>,
        Option<&str>,
        Option<f64>,
    ) -> SignalResult<Vec<f64>>,
) -> Outcome {
    // The window, order, derivative and mode code are small whole numbers
    // (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (window, order, deriv, mode) = (
        p.scalar("window") as usize,
        p.scalar("polyorder") as usize,
        p.scalar("deriv") as usize,
        p.scalar("mode") as usize,
    );
    outcome(filter(
        &p.inputs["x"],
        window,
        order,
        Some(deriv),
        Some(p.scalar("delta")),
        Some(SG_MODES[mode]),
        Some(p.scalar("cval")),
    ))
}

/// Greatest common divisor, to reduce up/down as both libraries do.
fn gcd(a: usize, b: usize) -> usize {
    if b == 0 { a } else { gcd(b, a % b) }
}

/// SciPy's default filter for `resample_poly`, as the crate's configuration: cutoff
/// 1/max(up, down) of Nyquist (`cutoff` 1.0, which the crate divides by the larger
/// factor), a Kaiser window with beta 5.0, and 2·10·max + 1 taps, that is `half` 10.
pub(crate) fn scipy_filter() -> ResamplingConfig {
    ResamplingConfig {
        cutoff: 1.0,
        window: WindowType::Kaiser { beta: 5.0 },
        filter_half_length: Some(10),
        ..ResamplingConfig::default()
    }
}

/// The same for the release, which makes 2·half·up + 1 taps (finding 256): `half` is 10·max/up
/// after reducing up/down, a whole number at every dataset pair.
pub(crate) fn scipy_filter_for_the_release(up: usize, down: usize) -> ResamplingConfig {
    let g = gcd(up, down);
    let (pu, qd) = (up / g, down / g);
    ResamplingConfig {
        filter_half_length: Some(10 * pu.max(qd) / pu),
        ..scipy_filter()
    }
}

/// `scipy.signal.resample_poly(x, up, down)` on a function with the arguments of the
/// crate's `resampling::resample_poly(x, up, down, config)`.
#[allow(clippy::type_complexity)]
pub(crate) fn polyphase_resample(
    p: &Point,
    config: impl Fn(usize, usize) -> ResamplingConfig,
    resample: fn(&[f64], usize, usize, Option<&ResamplingConfig>) -> SignalResult<Vec<f64>>,
) -> Outcome {
    // The factors are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (up, down) = (p.scalar("up") as usize, p.scalar("down") as usize);
    let config = config(up, down);
    outcome(resample(&p.inputs["x"], up, down, Some(&config)))
}

/// The points of `periodogram` with a window that the release's spectral functions know.
fn known_windows() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "periodogram").expect("periodogram");
    data.points.retain(|p| p.scalar("window") < 3.5);
    assert_eq!(data.points.len(), 221);
    data
}

#[test]
fn scirs2_signal_matches_reference() {
    let results = [
        Check {
            function: "scirs2_signal::window::get_window",
            dataset: "get_window",
            expected: &[Expected {
                finding: "092-scirs2-signal-get-window",
                points: expected::GET_WINDOW,
            }],
        }
        .run(window),
        Check {
            function: "scirs2_signal::window::kaiser",
            dataset: "get_window",
            expected: &[Expected {
                finding: "247-scirs2-signal-window-kaiser",
                points: expected::KAISER,
            }],
        }
        .run_on(window_points("kaiser"), |p| {
            let (_, m, periodic) = window_inputs(p);
            outcome(kaiser(m, KAISER_BETA, !periodic))
        }),
        Check {
            function: "scirs2_signal::hilbert::hilbert",
            dataset: "hilbert",
            expected: &[Expected {
                finding: "091-scirs2-signal-hilbert",
                points: expected::HILBERT,
            }],
        }
        .run(analytic_signal),
        Check {
            function: "scirs2_signal::time_frequency::instantaneous_amplitude",
            dataset: "envelope",
            expected: &[Expected {
                finding: "091-scirs2-signal-hilbert",
                points: expected::ENVELOPE,
            }],
        }
        .run(|p| outcome(instantaneous_amplitude(&p.inputs["x"]))),
        Check {
            function: "scirs2_signal::wiener::wiener_filter_freq",
            dataset: "wiener_spectrum",
            expected: &[
                Expected {
                    finding: "091-scirs2-signal-hilbert",
                    points: expected::WIENER_FREQ,
                },
                Expected {
                    finding: "258-scirs2-signal-wiener-noise-power",
                    points: expected::WIENER_FREQ_SCALE,
                },
            ],
        }
        .run(|p| wiener_by_noise_power(p, wiener_filter_freq)),
        Check {
            function: "scirs2_signal::wiener::wiener_filter",
            dataset: "wiener_filter",
            expected: &[Expected {
                finding: "258-scirs2-signal-wiener-noise-power",
                points: expected::WIENER_VARIANCE,
            }],
        }
        .run_on(wiener_points(39, one_pass_with_variance), |p| {
            wiener_by_variance(p, wiener_filter)
        }),
        Check {
            function: "scirs2_signal::wiener::wiener_filter_freq",
            dataset: "wiener_filter",
            expected: &[Expected {
                finding: "258-scirs2-signal-wiener-noise-power",
                points: expected::WIENER_CONFIG,
            }],
        }
        .run_on(wiener_points(78, |p| p.scalar("iterations") < 1.5), |p| {
            wiener_by_config(p, wiener_filter_freq)
        }),
        Check {
            function: "scirs2_signal::wiener::iterative_wiener_filter",
            dataset: "wiener_filter",
            expected: &[Expected {
                finding: "258-scirs2-signal-wiener-noise-power",
                points: expected::WIENER_ITERATIVE,
            }],
        }
        .run(|p| wiener_by_config(p, iterative_wiener_filter)),
        Check {
            function: "scirs2_signal::denoise_enhanced::denoise_wiener_1d",
            dataset: "wiener_filter",
            expected: &[Expected {
                finding: "258-scirs2-signal-wiener-noise-power",
                points: expected::WIENER_DENOISE,
            }],
        }
        .run_on(unpadded_points(), |p| {
            wiener_by_estimation(p, denoise_wiener_1d)
        }),
        Check {
            function: "scirs2_signal::wiener::spectral_subtraction",
            dataset: "spectral_subtraction",
            expected: &[Expected {
                finding: "258-scirs2-signal-wiener-noise-power",
                points: expected::SUBTRACTION_OF_THE_START,
            }],
        }
        .run(|p| subtraction_of_the_start(p, spectral_subtraction)),
        Check {
            function: "scirs2_signal::higher_order::bispectrum",
            dataset: "bispectrum",
            expected: &[Expected {
                finding: "321-scirs2-signal-bispectrum-window",
                points: expected::BISPECTRUM,
            }],
        }
        .run(|p| {
            let (x, nfft, window, fs) = higher_order_inputs(p);
            matrix(bispectrum(&x, nfft, window, None, fs))
        }),
        Check {
            function: "scirs2_signal::higher_order::bicoherence",
            dataset: "bicoherence",
            expected: &[Expected {
                finding: "260-scirs2-signal-bicoherence",
                points: expected::BICOHERENCE,
            }],
        }
        .run(|p| {
            let (x, nfft, window, fs) = higher_order_inputs(p);
            matrix(bicoherence(&x, nfft, window, None, fs).map(|(b, (f1, f2))| (b, f1, f2)))
        }),
        Check {
            function: "scirs2_signal::higher_order::skewness_spectrum",
            dataset: "skewness_spectrum",
            expected: &[Expected {
                finding: "260-scirs2-signal-bicoherence",
                points: expected::SKEWNESS_SPECTRUM,
            }],
        }
        .run(|p| {
            let (x, nfft, window, fs) = higher_order_inputs(p);
            spectrum(skewness_spectrum(&x, nfft, window, fs))
        }),
        Check {
            function: "scirs2_signal::time_frequency::reassigned_spectrogram",
            dataset: "reassigned_spectrogram",
            expected: &[Expected {
                finding: "259-scirs2-signal-reassigned-spectrogram",
                points: expected::REASSIGNED_SPECTROGRAM,
            }],
        }
        .run(|p| reassignment(p, reassigned_spectrogram)),
        Check {
            function: "scirs2_signal::wiener::psd_wiener_filter",
            dataset: "wiener_spectrum",
            expected: &[Expected {
                finding: "091-scirs2-signal-hilbert",
                points: expected::WIENER_PSD,
            }],
        }
        .run(|p| wiener_by_spectra(p, psd_wiener_filter)),
        Check {
            function: "scirs2_signal::wiener::spectral_subtraction",
            dataset: "wiener_spectrum",
            expected: &[Expected {
                finding: "091-scirs2-signal-hilbert",
                points: expected::SPECTRAL_SUBTRACTION,
            }],
        }
        .run_on(little_noise(), |p| {
            wiener_by_subtraction(p, spectral_subtraction)
        }),
        Check {
            function: "scirs2_signal::detrend::detrend",
            dataset: "detrend",
            expected: &[],
        }
        .run(detrended),
        Check {
            function: "scirs2_signal::filter::cheby2",
            dataset: "cheby2",
            expected: &[Expected {
                finding: "123-scirs2-signal-cheby2",
                points: expected::CHEBY2,
            }],
        }
        .run(|p| design(p, |n, t| cheby2(n, p.scalar("rs"), p.scalar("wn"), t))),
        Check {
            function: "scirs2_signal::filter::iir::cheby2_bandpass_bandstop",
            dataset: "cheby2_band",
            expected: &[Expected {
                finding: "123-scirs2-signal-cheby2",
                points: expected::CHEBY2_BAND,
            }],
        }
        .run(|p| {
            let (rs, wn) = (p.scalar("rs"), &p.inputs["wn"]);
            design(p, |n, t| cheby2_bandpass_bandstop(n, rs, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal::filter::cheby1",
            dataset: "cheby1",
            expected: &[Expected {
                finding: "250-scirs2-signal-cheby1",
                points: expected::CHEBY1,
            }],
        }
        .run_on(points_with_edges("cheby1", 1), |p| {
            design(p, |n, t| cheby1(n, p.scalar("rp"), p.inputs["wn"][0], t))
        }),
        Check {
            function: "scirs2_signal::filter::iir::cheby1_bandpass_bandstop",
            dataset: "cheby1",
            expected: &[Expected {
                finding: "250-scirs2-signal-cheby1",
                points: expected::CHEBY1_BAND,
            }],
        }
        .run_on(points_with_edges("cheby1", 2), |p| {
            let (rp, wn) = (p.scalar("rp"), &p.inputs["wn"]);
            design(p, |n, t| cheby1_bandpass_bandstop(n, rp, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal::filter::butter_bandpass_bandstop",
            dataset: "butter",
            expected: &[Expected {
                finding: "251-scirs2-signal-butter-bands",
                points: expected::BUTTER_BAND,
            }],
        }
        .run_on(butter_bands(), |p| {
            let wn = &p.inputs["wn"];
            design(p, |n, t| butter_bandpass_bandstop(n, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal::filter::firwin",
            dataset: "firwin",
            expected: &[Expected {
                finding: "124-scirs2-signal-firwin",
                points: expected::FIRWIN,
            }],
        }
        .run(|p| fir_window_design(p, firwin)),
        Check {
            function: "scirs2_signal::filter::tf_to_zpk",
            dataset: "tf2zpk",
            expected: &[Expected {
                finding: "125-scirs2-signal-tf-to-zpk",
                points: expected::TF2ZPK,
            }],
        }
        .run(|p| zeros_poles_gain(p, tf_to_zpk)),
        Check {
            function: "scirs2_signal::filter::find_poles_zeros",
            dataset: "tf2zpk",
            expected: &[Expected {
                finding: "249-scirs2-signal-find-polynomial-roots",
                points: expected::TF2ZPK,
            }],
        }
        .run(|p| zeros_poles_gain(p, |b, a| Ok(with_gain(b, a, find_poles_zeros(b, a)?)))),
        Check {
            function: "scirs2_signal::filter::frequency_response",
            dataset: "freqz",
            expected: &[Expected {
                finding: "114-scirs2-signal-frequency-response",
                points: expected::FREQZ,
            }],
        }
        .run(|p| response(p, frequency_response)),
        Check {
            function: "scirs2_signal::filter::lfilter",
            dataset: "lfilter",
            expected: &[],
        }
        .run(linear_filter),
        Check {
            function: "scirs2_signal::savgol_filter",
            dataset: "savgol_filter",
            expected: &[Expected {
                finding: "099-scirs2-signal-savgol-filter",
                points: expected::SAVGOL_FILTER,
            }],
        }
        .run(|p| savitzky_golay(p, savgol_filter)),
        Check {
            function: "scirs2_signal::savgol_filter",
            dataset: "savgol_filter_high",
            expected: &[Expected {
                finding: "099-scirs2-signal-savgol-filter",
                points: expected::SAVGOL_FILTER_HIGH,
            }],
        }
        .run(|p| savitzky_golay(p, savgol_filter)),
        Check {
            function: "scirs2_signal::resampling::resample_poly",
            dataset: "resample_poly",
            expected: &[Expected {
                finding: "146-scirs2-signal-resample-poly-phase",
                points: expected::RESAMPLE_POLY,
            }],
        }
        .run(|p| polyphase_resample(p, scipy_filter_for_the_release, resample_poly)),
        Check {
            function: "scirs2_signal::filter::iir::bessel",
            dataset: "bessel",
            expected: &[Expected {
                finding: "252-scirs2-signal-bessel",
                points: expected::BESSEL,
            }],
        }
        .run_on(points_with_edges("bessel", 1), |p| {
            design(p, |n, t| bessel(n, p.inputs["wn"][0], t))
        }),
        Check {
            function: "scirs2_signal::filter::iir::bessel_bandpass_bandstop",
            dataset: "bessel",
            expected: &[Expected {
                finding: "252-scirs2-signal-bessel",
                points: expected::BESSEL_BAND,
            }],
        }
        .run_on(points_with_edges("bessel", 2), |p| {
            let wn = &p.inputs["wn"];
            design(p, |n, t| bessel_bandpass_bandstop(n, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal::window::kaiser_bessel_derived",
            dataset: "kaiser_bessel_derived",
            expected: &[Expected {
                finding: "253-scirs2-signal-kaiser-bessel-derived",
                points: expected::KAISER_BESSEL_DERIVED,
            }],
        }
        .run(|p| derived_window(p, kaiser_bessel_derived)),
        Check {
            function: "scirs2_signal::spectral::legacy::periodogram",
            dataset: "periodogram",
            expected: &[Expected {
                finding: "254-scirs2-signal-spectral-estimates",
                points: expected::PERIODOGRAM,
            }],
        }
        .run_on(known_windows(), |p| {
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
            function: "scirs2_signal::spectral::legacy::welch",
            dataset: "welch",
            expected: &[Expected {
                finding: "254-scirs2-signal-spectral-estimates",
                points: expected::WELCH,
            }],
        }
        .run(|p| two_sided_welch(p, welch)),
        Check {
            function: "scirs2_signal::parallel_filtering_v2::parallel_savgol_filter",
            dataset: "savgol_filter",
            expected: &[Expected {
                finding: "255-scirs2-signal-parallel-savgol",
                points: expected::PARALLEL_SAVGOL,
            }],
        }
        .run_on(smoothing_points(), |p| {
            parallel_smoothing(p, parallel_savgol_filter)
        }),
    ];
    let results: Vec<_> = results
        .into_iter()
        .chain(crate::roots::of_the_release())
        .chain(crate::distributions::of_the_release())
        .collect();
    finish("scirs2-signal", &results);
}
