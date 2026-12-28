//! More checks of `scirs2_signal_fix`: the noise filters, the spectra of the third order and the
//! reassigned spectrogram (findings 258 to 260 and 321), against their definitions, on what the
//! datasets leave out: noise that is estimated, defaults, arguments that are refused, signals of
//! other sizes, and what the filters are for.

use std::f64::consts::{LN_2, TAU};

use scirs2_core::ndarray::{Array1, Array2};
use scirs2_core::numeric::Complex64;
use scirs2_signal::denoise_enhanced::{WienerConfig as DenoiseConfig, WienerNoiseEstimation};
use scirs2_signal::error::SignalResult;
use scirs2_signal::time_frequency::{ReassignedTfDistribution, gaussian_window, hann_window};
use scirs2_signal::wiener::{WienerConfig, wiener_filter_time};
use scirs2_signal_fix::denoise_enhanced::algorithms::denoise_wiener_1d;
use scirs2_signal_fix::higher_order::{bicoherence, bispectrum, skewness_spectrum};
use scirs2_signal_fix::time_frequency::reassigned_spectrogram;
use scirs2_signal_fix::wiener::{
    iterative_wiener_filter, psd_wiener_filter, spectral_subtraction, wiener_filter,
    wiener_filter_freq,
};

use crate::fix::{distance, text, whole_numbers};
use crate::verify::powers;

fn float(n: usize) -> f64 {
    f64::from(u32::try_from(n).expect("a small number"))
}

/// Uniform random numbers between -1 and 1 (splitmix64), whose variance is 1 / 3.
fn random(n: usize, seed: u64) -> Array1<f64> {
    let mut state = seed;
    (0..n)
        .map(|_| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            let top = u32::try_from((z ^ (z >> 31)) >> 32).expect("32 bits");
            f64::from(top) / 2f64.powi(31) - 1.0
        })
        .collect()
}

/// The signal after every bin of its transform is multiplied by `gain(bin, power)`, by the definition.
fn filtered(x: &Array1<f64>, gain: impl Fn(usize, f64) -> f64) -> Vec<f64> {
    let n = x.len();
    let turn = |m: usize| Complex64::from_polar(1.0, TAU * float(m % n) / float(n));
    let mut y = vec![0.0; n];
    for (k, power) in powers(x).into_iter().enumerate() {
        let bin: Complex64 = (0..n).map(|j| turn(j * k).conj() * x[j]).sum();
        let twice = if k == 0 || 2 * k == n { 1.0 } else { 2.0 };
        let factor = twice * gain(k, power) / float(n);
        for (j, y) in y.iter_mut().enumerate() {
            *y += (turn(j * k) * bin).re * factor;
        }
    }
    y
}

/// The noise's power in a bin as the filters estimate it: the median of the bins between 0 and the Nyquist
/// frequency over ln 2, and 0 without such bins.
fn estimate(x: &Array1<f64>) -> f64 {
    let n = x.len();
    let mut between: Vec<f64> = (1..n).filter(|k| 2 * k < n).map(|k| powers(x)[k]).collect();
    between.sort_by(f64::total_cmp);
    match between.len() {
        0 => 0.0,
        m if m % 2 == 1 => between[m / 2] / LN_2,
        m => f64::midpoint(between[m / 2 - 1], between[m / 2]) / LN_2,
    }
}

fn assert_close(got: SignalResult<Array1<f64>>, want: &[f64], x: &Array1<f64>) {
    let got = got.expect("a signal").to_vec();
    let size: f64 = x.iter().map(|v| v.abs()).sum();
    assert!(distance(&got, want) <= 1e-13 * size, "{got:?} {want:?}");
}

#[test]
fn noise_is_estimated_from_the_median_of_the_spectrum() {
    let gain = |power: f64, noise: f64| {
        if power > 0.0 {
            power / (power + noise)
        } else {
            0.0
        }
    };
    for n in 1..=40 {
        for x in [random(n, 1), whole_numbers(n)] {
            let c = estimate(&x);
            assert_close(
                wiener_filter(&x, None, None),
                &filtered(&x, |_, p| gain(p, c)),
                &x,
            );
            // The regularization is added to the noise's power.
            let config = WienerConfig {
                regularization: 7.0,
                max_iterations: 1,
                ..WienerConfig::default()
            };
            let want = filtered(&x, |_, p| gain(p, c + 7.0));
            assert_close(wiener_filter_freq(&x, &config), &want, &x);
            assert_close(iterative_wiener_filter(&x, &config), &want, &x);
            // The densities: the powers over n, averaged over their neighbours, and the same noise.
            let density = (powers(&x) / float(n)).to_vec();
            let mean = |k: usize| {
                let near = &density[k.saturating_sub(1)..(k + 2).min(density.len())];
                near.iter().sum::<f64>() / float(near.len())
            };
            let want = filtered(&x, |k, _| gain(mean(k), c / float(n)));
            assert_close(psd_wiener_filter(&x, None, None), &want, &x);
        }
    }
}

/// A longer signal's density is averaged over up to 15 bins.
#[test]
fn the_density_of_a_long_signal_is_smoothed() {
    for (n, half) in [(398, 2), (500, 2), (1800, 7)] {
        let x = random(n, 2);
        let density = (powers(&x) / float(n)).to_vec();
        let noise = Array1::from_elem(density.len(), 0.5);
        let want = filtered(&x, |k, _| {
            let near = &density[k.saturating_sub(half)..(k + half + 1).min(density.len())];
            let mean = near.iter().sum::<f64>() / float(near.len());
            mean / (mean + 0.5)
        });
        assert_close(psd_wiener_filter(&x, None, Some(&noise)), &want, &x);
    }
}

/// What the filters are for: of noise alone they leave less than half, whatever its size, and a strong
/// tone comes out nearer to itself than it went in. The release leaves 99% (finding 258).
#[test]
fn noise_is_removed_and_a_tone_is_kept() {
    let n = 1000;
    let power = |x: &Array1<f64>| x.mapv(|v| v * v).sum() / float(n);
    for size in [1e-9, 1.0, 1e9] {
        let noise = random(n, 3) * size;
        let v = size * size / 3.0;
        for (y, most) in [
            (wiener_filter(&noise, Some(v), None), 0.45),
            (wiener_filter(&noise, None, None), 0.45),
            (psd_wiener_filter(&noise, None, None), 0.35),
            (spectral_subtraction(&noise, None, None, None), 0.6),
        ] {
            let left = power(&y.expect("a signal")) / power(&noise);
            assert!(left > 0.1 && left < most, "{size}: {left}");
        }
        let tone: Array1<f64> = (0..n)
            .map(|k| 10.0 * size * (TAU * 0.0203 * float(k)).sin())
            .collect();
        let x = &tone + &noise;
        for y in [
            wiener_filter(&x, Some(v), None),
            wiener_filter(&x, None, None),
            psd_wiener_filter(&x, None, None),
        ] {
            let off = power(&(y.expect("a signal") - &tone));
            assert!(off < 0.6 * v, "{size}: {off}");
        }
    }
    // One truth, told in two ways: the variance of the noise, or the ratio of the powers.
    let x = &random(n, 4) + &(random(n, 5) * 0.5);
    let ratio = WienerConfig {
        prior_snr: Some(3.0),
        ..WienerConfig::default()
    };
    let variance = WienerConfig {
        noise_power: Some(power(&x) / 4.0),
        ..WienerConfig::default()
    };
    let by_ratio = wiener_filter_freq(&x, &ratio).expect("a signal");
    let by_variance = wiener_filter_freq(&x, &variance).expect("a signal");
    assert!(distance(&by_ratio.to_vec(), &by_variance.to_vec()) < 1e-13);
}

#[test]
fn wiener_filters_take_and_refuse_their_arguments() {
    let x = whole_numbers(40);
    let with = |noise_power, prior_snr| WienerConfig {
        noise_power,
        prior_snr,
        ..WienerConfig::default()
    };
    for (noise, ratio) in [
        (Some(-1.0), None),
        (None, Some(-0.5)),
        (Some(1.0), Some(-0.5)),
        (Some(f64::NAN), None),
        (None, Some(f64::NAN)),
    ] {
        let config = with(noise, ratio);
        for refused in [
            wiener_filter_freq(&x, &config),
            iterative_wiener_filter(&x, &config),
        ] {
            assert!(text(refused).expect_err("a refusal").contains("negative"));
        }
    }
    // The noise power counts before the ratio.
    assert_eq!(
        text(wiener_filter_freq(&x, &with(Some(2.0), Some(9.0)))),
        text(wiener_filter_freq(&x, &with(Some(2.0), None)))
    );
    // Noise 0 changes nothing, also where bins are empty, and silence stays silence.
    let ones = Array1::ones(4);
    assert_close(wiener_filter(&ones, Some(0.0), None), &[1.0; 4], &ones);
    let silence = Array1::zeros(4);
    for y in [
        wiener_filter(&silence, None, Some(3)),
        psd_wiener_filter(&silence, None, None),
    ] {
        assert_eq!(y.expect("a signal"), silence);
    }
    assert!(wiener_filter(&Array1::zeros(0), None, None).is_err());
}

/// In the time domain the release's local filter is applied again and again, until the power of the
/// signal about its mean is below the regularization.
#[test]
fn the_iterations_in_the_time_domain() {
    let x = whole_numbers(40) + 100.0;
    let mut config = WienerConfig {
        noise_power: Some(20.0),
        frequency_domain: false,
        max_iterations: 2,
        ..WienerConfig::default()
    };
    let once = wiener_filter_time(&x, &config).expect("a signal");
    let twice = wiener_filter_time(&once, &config).expect("a signal");
    assert_eq!(
        iterative_wiener_filter(&x, &config).expect("a signal"),
        twice
    );
    let variance = |x: &Array1<f64>| {
        let mean = x.sum() / 40.0;
        x.mapv(|v| (v - mean) * (v - mean)).sum() / 40.0
    };
    let power = variance(&x);
    assert!(variance(&once) < 0.5 * power);
    config.regularization = 0.99 * power;
    let filtered = wiener_filter_time(&x, &config).expect("a signal");
    assert_eq!(
        iterative_wiener_filter(&x, &config).expect("a signal"),
        filtered
    );
    config.regularization = 1.01 * power;
    assert_eq!(iterative_wiener_filter(&x, &config).expect("a signal"), x);
    // A power that is exactly the regularization is filtered.
    config.regularization = 1.0;
    config.max_iterations = 1;
    config.window_size = 3;
    let y = Array1::from(vec![0.0, 2.0, 0.0, 2.0]);
    let got = iterative_wiener_filter(&y, &config).expect("a signal");
    assert_eq!(got, wiener_filter_time(&y, &config).expect("a signal"));
    assert_ne!(got, y);
}

#[test]
fn denoising_estimates_the_noise() {
    let with = |noise_estimation| DenoiseConfig { noise_estimation };
    // Zeros behind an impulse are no noise: 9 / (9 + 3) for 3 samples, padded to 4.
    let x = Array1::from(vec![3.0, 0.0, 0.0]);
    let y = denoise_wiener_1d(&x, &with(WienerNoiseEstimation::Constant(1.0)));
    assert_close(y, &[2.25, 0.0, 0.0], &x);

    // The upper quarter of the frequencies, 3/8 to 5/8 of the bins, and the quietest eighth.
    for n in [1, 2, 4, 8, 16, 32, 64] {
        // More power at low frequencies than at high ones.
        let steps = random(n, 6);
        let x: Array1<f64> = steps
            .iter()
            .scan(0.0, |sum, v| {
                *sum += v;
                Some(*sum)
            })
            .collect();
        let half = powers(&x);
        let bin = |k: usize| half[k.min(n - k)];
        let high: Vec<f64> = (0..n)
            .filter(|k| 8 * k >= 3 * n && 8 * k <= 5 * n)
            .map(bin)
            .collect();
        let mean = high.iter().sum::<f64>() / float(high.len().max(1));
        let config = with(WienerNoiseEstimation::HighFrequency);
        let want = filtered(&x, |_, p| p / (p + mean));
        assert_close(denoise_wiener_1d(&x, &config), &want, &x);

        let width = (n / 8).max(1);
        let least = (0..=n - width)
            .map(|i| (i..i + width).map(bin).sum::<f64>() / float(width))
            .fold(f64::INFINITY, f64::min);
        let config = with(WienerNoiseEstimation::MinimumStatistics);
        let want = filtered(&x, |_, p| p / (p + least));
        assert_close(denoise_wiener_1d(&x, &config), &want, &x);

        // Silence stays silence.
        for estimation in [
            WienerNoiseEstimation::HighFrequency,
            WienerNoiseEstimation::MinimumStatistics,
        ] {
            let silence = Array1::zeros(n);
            let y = denoise_wiener_1d(&silence, &with(estimation)).expect("a signal");
            assert_eq!(y, silence);
        }
    }
}

type Matrix = SignalResult<(Array2<f64>, Array1<f64>, Array1<f64>)>;

fn values(result: Matrix) -> Array2<f64> {
    result.expect("a spectrum").0
}

#[test]
fn third_order_spectra_count_their_segments() {
    let x = whole_numbers(40);
    // Three segments of 8 with a distance of 4 are the first 16 samples.
    let start = whole_numbers(16);
    let three = values(bispectrum(&x, 8, None, Some(3), 1.0));
    assert_eq!(three, values(bispectrum(&start, 8, None, None, 1.0)));
    let (three, _) = bicoherence(&x, 8, Some("hann"), Some(3), 1.0).expect("a spectrum");
    let (start, _) = bicoherence(&start, 8, Some("hann"), None, 1.0).expect("a spectrum");
    assert_eq!(three, start);
    // More than fit are as many as fit; the release panics.
    let all = values(bispectrum(&x, 8, None, None, 1.0));
    assert_eq!(all, values(bispectrum(&x, 8, None, Some(1000), 1.0)));

    let refused = |result: Matrix| text(result).expect_err("a refusal");
    assert!(refused(bispectrum(&x, 8, None, Some(0), 1.0)).contains("at least 1"));
    assert!(refused(bispectrum(&x, 0, None, None, 1.0)).contains("step size"));
    assert!(refused(bispectrum(&whole_numbers(3), 8, None, None, 1.0)).contains("at least 4"));
    assert!(bispectrum(&whole_numbers(4), 4, None, None, 1.0).is_ok());
    assert!(refused(bispectrum(&x, 8, Some("no such window"), None, 1.0)).contains("window"));
    assert!(bicoherence(&whole_numbers(3), 8, None, None, 1.0).is_err());
    assert!(skewness_spectrum(&whole_numbers(3), 8, None, 1.0).is_err());
}

/// The bispectrum grows with the cube of the signal; the other two don't depend on its size.
#[test]
fn third_order_spectra_at_other_sizes() {
    let x = whole_numbers(40);
    for size in [2f64.powi(-300), 2f64.powi(300)] {
        let y = &x * size;
        let of = |x| values(bispectrum(x, 8, Some("hann"), None, 1.0));
        assert_eq!(of(&y), of(&x) * size.powi(3));
        let of = |x| {
            bicoherence(x, 8, Some("hann"), None, 1.0)
                .expect("a spectrum")
                .0
        };
        assert_eq!(of(&y), of(&x));
        let of = |x| {
            skewness_spectrum(x, 8, Some("hann"), 1.0)
                .expect("a spectrum")
                .0
        };
        assert_eq!(of(&y), of(&x));
    }
}

/// A bin that is 0 but for rounding has no phase, and nothing is made of it.
#[test]
fn third_order_spectra_without_power() {
    let none = Array2::<f64>::zeros((5, 5));
    for size in [1e-9, 1.0, 1e9] {
        // The period 4 has power in the bins 2 and 6 of 8 only, after rounding also elsewhere.
        let x: Array1<f64> = (0..64)
            .map(|k| size * (TAU * float(k % 4) / 4.0 + 0.3).cos())
            .collect();
        let (b, _) = bicoherence(&x, 8, None, None, 1.0).expect("a spectrum");
        assert_eq!(b, none, "{size}");
        assert_eq!(values(bispectrum(&x, 8, None, None, 1.0)), none, "{size}");
        let (s, _) = skewness_spectrum(&x, 8, None, 1.0).expect("a spectrum");
        assert_eq!(s, Array1::<f64>::zeros(5), "{size}");
        // A constant has the bin 0 only, whose phase is the same in every segment.
        let (b, _) =
            bicoherence(&Array1::from_elem(64, size), 8, None, None, 1.0).expect("a spectrum");
        assert!((b[[0, 0]] - 1.0).abs() < 1e-15);
        assert_eq!(b.iter().filter(|v| **v > 0.0).count(), 1);
    }
    let (b, _) = bicoherence(&Array1::zeros(64), 8, None, None, 1.0).expect("a spectrum");
    assert_eq!(b, none);
}

/// The bicoherence is at most 1 (up to 2.5e8 in the release, finding 260), 1 for one segment, and tells tones
/// whose phases go together from others; the skewness spectrum of independent values is their skewness.
#[test]
fn third_order_spectra_mean_what_they_say() {
    for seed in 0..100 {
        let n = usize::try_from(8 + seed % 60).expect("a length");
        let x = random(n, seed) + 0.3;
        let (b, _) = bicoherence(&x, 16, Some("hann"), None, 1.0).expect("a spectrum");
        assert!(b.iter().all(|v| (0.0..=1.0).contains(v)));
        assert!(b[[3, 4]] > 0.0);
        if n < 24 {
            for i in 0..=8 {
                for j in 0..=8 {
                    let want = if i + j <= 8 { 1.0 } else { 0.0 };
                    assert!((b[[i, j]] - want).abs() < 1e-14, "{n} {i} {j}");
                }
            }
        }
    }

    let (nfft, blocks) = (32, 200);
    let phases = random(3 * blocks, 7) * (TAU / 2.0);
    let noise = random(blocks * nfft, 8) * 0.05;
    for (coupled, least, most) in [(true, 0.8, 1.0), (false, 0.0, 0.4)] {
        let x: Array1<f64> = (0..blocks * nfft)
            .map(|k| {
                let p = 3 * (k / nfft);
                let (a, b) = (phases[p], phases[p + 1]);
                let c = if coupled { a + b } else { phases[p + 2] };
                let turn = TAU * float(k % nfft) / float(nfft);
                (4.0 * turn + a).cos() + (6.0 * turn + b).cos() + (10.0 * turn + c).cos() + noise[k]
            })
            .collect();
        let (b, _) = bicoherence(&x, nfft, Some("hann"), None, 1.0).expect("a spectrum");
        assert!(
            b[[4, 6]] >= least && b[[4, 6]] <= most,
            "{coupled}: {}",
            b[[4, 6]]
        );
        assert_eq!(b, b.t());
    }

    // Squares of uniform numbers between 0 and 1 have the skewness 2 sqrt(5) / 7.
    let x = random(400_000, 9).mapv(|v| f64::midpoint(v, 1.0).powi(2) - 1.0 / 3.0);
    for window in [None, Some("hann")] {
        let (s, _) = skewness_spectrum(&x, 8, window, 1.0).expect("a spectrum");
        for v in &s {
            assert!((v - 2.0 * 5f64.sqrt() / 7.0).abs() < 0.12, "{v}");
        }
    }
}

fn reassigned(
    x: &[f64],
    window: &[f64],
    hop: usize,
    nf: Option<usize>,
    fs: f64,
) -> ReassignedTfDistribution {
    reassigned_spectrogram(x, window, hop, nf, Some(fs)).expect("a spectrogram")
}

/// Every bin next to a tone moves to the tone's frequency and stays at the middle of its frame, for windows
/// that end at 0 and one that doesn't, of odd and even length and signals of every size. The release moves
/// the bin at 20 Hz to -47 Hz (finding 259).
#[test]
fn a_tone_is_moved_to_its_frequency() {
    let (n, fs, f) = (512, 256.0, 60.3);
    for size in [1e-9, 1.0, 1e9] {
        for (window, off, late) in [
            (hann_window(65), 0.02, 1e-3),
            (hann_window(64), 0.02, 1e-3),
            (gaussian_window(65, 12.0), 0.1, 3e-3),
        ] {
            let x: Vec<f64> = (0..n)
                .map(|k| size * (TAU * f * float(k) / fs).cos())
                .collect();
            let r = reassigned(&x, &window, 32, Some(128), fs);
            assert_eq!(r.original.n_freq, 65);
            assert_eq!(r.original.n_time, (n - window.len()) / 32 + 1);
            let (mut near, mut all) = (0.0, 0.0);
            for t in 0..r.original.n_time {
                let middle = (float(32 * t) + (float(window.len()) - 1.0) / 2.0) / fs;
                for k in 29..=31 {
                    let i = t * 65 + k;
                    assert!((r.reassigned_freqs[i] - f).abs() < off, "{t} {k}");
                    assert!((r.reassigned_times[i] - middle).abs() < late, "{t} {k}");
                }
                near += r.reassigned.data[t * 65 + 30];
                all += r.original.data[t * 65..][..65].iter().sum::<f64>();
            }
            assert!(near > 0.99 * all, "{near} {all}");
        }
    }
}

/// An impulse is moved to its own time in every frame that holds it, and its frequencies stay; the empty frames
/// keep their place.
#[test]
fn an_impulse_is_moved_to_its_time() {
    let mut x = vec![0.0; 64];
    x[20] = 3.0;
    let window = gaussian_window(17, 4.0);
    let r = reassigned(&x, &window, 4, Some(32), 2.0);
    let bins = r.original.n_freq;
    for (i, (time, freq)) in r
        .reassigned_times
        .iter()
        .zip(&r.reassigned_freqs)
        .enumerate()
    {
        let (t, k) = (i / bins, i % bins);
        let inside = (4 * t..4 * t + 17).contains(&20);
        let want = if inside { 10.0 } else { float(2 * t + 4) };
        assert!((time - want).abs() < 1e-13, "{t} {k}");
        assert!((freq - float(k) / 16.0).abs() < 1e-12, "{t} {k}");
        assert_eq!(r.reassigned.data[i] > 0.0, t == 3);
    }
}

/// A window of one sample has the derivative 1/2 before and -1/2 after it, so the bin at angle a of a frame around
/// x moves by -(x_before + x_after) sin(a) / (2 x), in radians per sample.
#[test]
fn a_window_of_one_sample_is_reassigned() {
    let x = [3.0, 1.0, 4.0, 1.0, 5.0, 9.0, 2.0, 6.0];
    let r = reassigned(&x, &[1.0], 2, Some(8), 1.0);
    assert_eq!((r.original.n_time, r.original.n_freq), (4, 5));
    for t in 1..4 {
        let around = (x[2 * t - 1] + x[2 * t + 1]) / (2.0 * x[2 * t]);
        for k in 0..5 {
            let angle = std::f64::consts::PI * float(k) / 4.0;
            let want = float(k) / 8.0 - around * angle.sin() / std::f64::consts::TAU;
            let got = r.reassigned_freqs[5 * t + k];
            assert!((got - want).abs() < 1e-15, "{t} {k}: {got} {want}");
        }
    }
}

/// A signal 2^70 times smaller has 2^140 times less power, at the same places.
#[test]
fn tiny_signals_are_reassigned_like_others() {
    let x: Vec<f64> = whole_numbers(60).to_vec();
    let tiny: Vec<f64> = x.iter().map(|v| v * 2f64.powi(-70)).collect();
    let [r, small] = [x, tiny].map(|x| reassigned(&x, &hann_window(16), 5, None, 8.0));
    assert_eq!(r.reassigned_times, small.reassigned_times);
    assert_eq!(r.reassigned_freqs, small.reassigned_freqs);
    let scaled: Vec<f64> = r
        .reassigned
        .data
        .iter()
        .map(|v| v * 2f64.powi(-140))
        .collect();
    assert_eq!(scaled, small.reassigned.data);
}

#[test]
fn the_reassigned_spectrogram_takes_and_refuses_its_arguments() {
    let x = whole_numbers(30).to_vec();
    let window = hann_window(9);
    let bins = |nf| {
        let r = reassigned_spectrogram(&x, &window, 5, nf, None).expect("a spectrogram");
        r.original.n_freq
    };
    // The next power of two, also in place of a length that is shorter than the window; odd lengths plus 1.
    for (nf, want) in [
        (None, 9),
        (Some(8), 9),
        (Some(9), 6),
        (Some(10), 6),
        (Some(32), 17),
    ] {
        assert_eq!(bins(nf), want, "{nf:?}");
    }
    let r = reassigned_spectrogram(&x, &hann_window(8), 5, None, None).expect("a spectrogram");
    assert_eq!(r.original.n_freq, 5);
    // One sample a second.
    assert_eq!(
        r.original.time_axis,
        reassigned(&x, &hann_window(8), 5, None, 1.0)
            .original
            .time_axis
    );

    let refused = |x: &[f64], window: &[f64], hop| {
        text(reassigned_spectrogram(x, window, hop, None, None).map(|_| ())).expect_err("a refusal")
    };
    assert!(refused(&x, &[], 5).contains("empty"));
    assert!(refused(&x, &window, 0).contains("hop_size"));
    assert!(refused(&x[..8], &window, 5).contains("as long as"));
    assert!(reassigned_spectrogram(&x[..9], &window, 5, None, None).is_ok());

    // Without a scale of time or of frequency, every power stays where it is.
    let sum = |r: &ReassignedTfDistribution, by: usize| -> Vec<f64> {
        let count = if by == 0 {
            r.original.n_time
        } else {
            r.original.n_freq
        };
        let mut out = vec![0.0; count];
        for (i, v) in r.reassigned.data.iter().enumerate() {
            let at = [i / r.original.n_freq, i % r.original.n_freq];
            out[at[by]] += v;
        }
        out
    };
    for (fs, by) in [(f64::INFINITY, 0), (0.0, 1)] {
        let r = reassigned(&x, &window, 5, Some(16), fs);
        let mut plain = r.clone();
        plain.reassigned.data.clone_from(&plain.original.data);
        assert!(distance(&sum(&r, by), &sum(&plain, by)) < 1e-9, "{fs}");
    }
}

/// Bins that are 0 but for rounding keep their time and frequency.
#[test]
fn empty_bins_are_not_moved() {
    for size in [1e-9, 1.0, 1e9] {
        let x: Vec<f64> = (0..64)
            .map(|k| size * (TAU * float(k % 4) / 4.0 + 0.3).cos())
            .collect();
        let r = reassigned(&x, &[1.0; 8], 8, Some(8), 1.0);
        for (i, (time, freq)) in r
            .reassigned_times
            .iter()
            .zip(&r.reassigned_freqs)
            .enumerate()
        {
            let (t, k) = (i / 5, i % 5);
            if k != 2 {
                assert_eq!(
                    (*time, *freq),
                    (float(8 * t) + 3.5, float(k) / 8.0),
                    "{size}"
                );
            }
        }
    }
}
