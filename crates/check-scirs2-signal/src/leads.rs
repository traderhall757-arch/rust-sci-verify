//! What the datasets of `roots.rs` leave out of the same functions of `scirs2_signal_fix`: refused
//! arguments, other lengths, limits and special cases, by hand, by their definitions, or against
//! scirs2-signal where the fix must not change anything.

use scirs2_core::ndarray::{Array1, Array2, array};
use scirs2_core::numeric::Complex64;
use scirs2_signal::beamforming::music as release_music;
use scirs2_signal::filter_banks::{self as release_banks, StabilizationMethod};
use scirs2_signal::lti::systems::TransferFunction;
use scirs2_signal::spectral::reassignment as release_reassignment;
use scirs2_signal::synchrosqueezing::stft_synchrosqueeze as release_stft_synchrosqueeze;
use scirs2_signal::tf_analysis::pole_zero_analysis as release_pole_zero_analysis;
use scirs2_signal_fix::beamforming::music::RootMUSIC;
use scirs2_signal_fix::filter::application::minimum_phase;
use scirs2_signal_fix::filter_banks::IirStabilizer;
use scirs2_signal_fix::spectral::reassignment::{reassigned_spectrogram, synchrosqueezed_stft};
use scirs2_signal_fix::synchrosqueezing::stft_synchrosqueeze;
use scirs2_signal_fix::tf_analysis::pole_zero_analysis;
use std::f64::consts::PI;

use crate::fix::{distance, small, text, transform};

const ZERO: Complex64 = Complex64::new(0.0, 0.0);

/// Numbers between -1 and 1 without a pattern (a 64-bit linear congruential generator).
fn uneven(seed: u64, n: usize) -> Vec<f64> {
    let mut s = seed;
    (0..n)
        .map(|_| {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            small(usize::try_from(s >> 44).expect("20 bits")) / 524_288.0 - 1.0
        })
        .collect()
}

/// A diagonal matrix with one more element `t` at (0, m - 1) and (m - 1, 0).
fn nearly_diagonal(diagonal: &[f64], t: f64) -> Vec<Vec<Complex64>> {
    let m = diagonal.len();
    let mut rows = vec![vec![ZERO; m]; m];
    for (k, &d) in diagonal.iter().enumerate() {
        rows[k][k] = Complex64::new(d, 0.0);
    }
    rows[0][m - 1] = Complex64::new(t, 0.0);
    rows[m - 1][0] = Complex64::new(t, 0.0);
    rows
}

#[test]
fn root_music_checks_its_arguments_as_the_release_does() {
    for (m, k, d) in [
        (1, 1, 0.5),
        (0, 0, 0.5),
        (2, 0, 0.5),
        (2, 1, 0.5),
        (2, 2, 0.5),
        (2, 3, 0.5),
        (4, 3, 0.0),
        (4, 3, -0.5),
        (4, 3, 1e-3),
    ] {
        assert_eq!(
            text(RootMUSIC::new(m, k, d).map(|_| ())),
            text(release_music::RootMUSIC::new(m, k, d).map(|_| ())),
            "{m} {k} {d}"
        );
    }
    let fix = RootMUSIC::new(3, 1, 0.5).expect("valid");
    let release = release_music::RootMUSIC::new(3, 1, 0.5).expect("valid");
    for m in [2, 4] {
        let r = nearly_diagonal(&vec![1.0; m], 0.0);
        let error = text(fix.estimate_from_covariance(&r).map(|_| ()));
        assert!(error.is_err());
        assert_eq!(
            error,
            text(release.estimate_from_covariance(&r).map(|_| ()))
        );
    }
    // Not a number: Jacobi's method gives up.
    let error = text(
        fix.estimate_from_covariance(&nearly_diagonal(&[1.0; 3], f64::NAN))
            .map(|_| ()),
    );
    assert!(error.expect_err("no eigenvalues").contains("eigenvalues"));
}

#[test]
fn root_music_without_a_direction() {
    // Of the zero matrix every vector is an eigenvector. The unit vectors make the polynomial z^3, whose
    // three roots 0 are two pairs, the second of one root only.
    let zero = RootMUSIC::new(4, 3, 0.5)
        .and_then(|m| m.estimate_from_covariance(&nearly_diagonal(&[0.0; 4], 0.0)))
        .expect("a result");
    assert_eq!(zero.eigenvalues, [0.0; 4]);
    assert_eq!(zero.roots.len(), 2);
    assert_eq!(zero.roots, [ZERO; 2]);
    assert!(zero.doa_estimates.is_empty(), "0 has no angle");
    // An element of the projector below 1e-15 of the largest one is a rounding error: -1e-15 against 2, as
    // the first and the last coefficient. Without them the degree is 7 instead of 14.
    let nearly = RootMUSIC::new(8, 6, 0.5)
        .and_then(|m| {
            m.estimate_from_covariance(&nearly_diagonal(
                &[9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 1.0, 1.0],
                8e-15,
            ))
        })
        .expect("a result");
    assert_eq!(nearly.roots.len(), 4, "{nearly:?}");
}

#[test]
fn root_music_drops_phases_that_no_direction_has() {
    let (m, turn) = (4usize, 1.25f64);
    let r: Vec<Vec<Complex64>> = (0..m)
        .map(|p| {
            (0..m)
                .map(|q| {
                    let noise = if p == q { 0.01 * small(p + 1) } else { 0.0 };
                    Complex64::from_polar(1.0, -turn * (small(p) - small(q))) + noise
                })
                .collect()
        })
        .collect();
    let at = |spacing: f64| {
        let found = RootMUSIC::new(m, 1, spacing)
            .and_then(|e| e.estimate_from_covariance(&r))
            .expect("a result");
        (found.roots[0], found.doa_estimates)
    };
    let (z, _) = at(0.5);
    assert!((z.arg() - turn).abs() < 0.01, "{z}");
    // The spacing at which the phase is that of 90 degrees, and spacings just below and above.
    let limit = z.arg() / (2.0 * PI);
    assert!((z.arg() / (2.0 * PI * limit)).to_bits() == 1f64.to_bits());
    assert_eq!(at(limit).1, [PI / 2.0]);
    assert!(at(0.99 * limit).1.is_empty());
    assert!(distance(&at(1.01 * limit).1, &[(1.0f64 / 1.01).asin()]) < 1e-14);
}

/// Of every pair z, 1 / conj(z), which have the same angle, the root inside the unit circle is returned.
#[test]
fn root_music_returns_the_roots_inside_the_circle() {
    let m = 5;
    for seed in 1..=30 {
        // The sum of x x^H over 8 snapshots of a wave and noise.
        let numbers = uneven(seed, 2 * 8 * m);
        let mut r = vec![vec![ZERO; m]; m];
        for snapshot in numbers.chunks(2 * m) {
            let x: Vec<Complex64> = (0..m)
                .map(|p| {
                    let noise = Complex64::new(snapshot[2 * p], snapshot[2 * p + 1]);
                    Complex64::from_polar(1.0, -0.8 * small(p)) + noise * 0.5
                })
                .collect();
            for (row, a) in r.iter_mut().zip(&x) {
                for (value, b) in row.iter_mut().zip(&x) {
                    *value += a * b.conj();
                }
            }
        }
        let found = RootMUSIC::new(m, 2, 0.5)
            .and_then(|e| e.estimate_from_covariance(&r))
            .expect("a result");
        assert_eq!(found.roots.len(), 2);
        assert!(found.roots.iter().all(|z| z.norm() < 1.0), "{found:?}");
    }
}

#[test]
fn filters_that_are_stable_are_not_changed() {
    let b = array![1.0, 2.0];
    let radial = |a: &[f64]| {
        let a = Array1::from(a.to_vec());
        let results = [
            StabilizationMethod::RadialProjection,
            StabilizationMethod::BalancedTruncation,
        ]
        .map(|m| IirStabilizer::stabilize_filter(&b, &a, m).expect("a filter"));
        assert_eq!(results[0], results[1]);
        assert_eq!(results[0].0, b);
        results[0].1.to_vec()
    };
    for a in [
        &[3.0, -1.7, 0.31, 0.047][..],
        &[0.0, 2.0, -1.0],
        &[5.0],
        &[0.0, 0.0],
    ] {
        assert_eq!(radial(a), a);
    }
    // A pole on the unit circle moves too, and the leading coefficient is the first that is not 0.
    assert_eq!(radial(&[1.0, -1.0]), [1.0, -0.99]);
    assert_eq!(radial(&[0.0, 2.0, 4.0]), [2.0, 1.98]);
    let bad = IirStabilizer::stabilize_filter(
        &b,
        &array![1.0, f64::NAN, 1.0],
        StabilizationMethod::RadialProjection,
    );
    assert!(bad.is_err());
}

#[test]
fn the_other_stabilization_is_that_of_the_release() {
    for a in [
        array![2.0, -4.0, 1.9, -1.9, 1.0],
        array![0.0, 3.0, -0.95, 0.5],
        array![-1.0, 0.95, 0.96],
        array![1.0],
    ] {
        let b = array![3.0, 1.0];
        let method = || StabilizationMethod::ZeroPlacement;
        assert_eq!(
            text(IirStabilizer::stabilize_filter(&b, &a, method())),
            text(release_banks::IirStabilizer::stabilize_filter(
                &b,
                &a,
                method()
            )),
            "{a}"
        );
    }
}

fn system(num: &[f64], den: &[f64], dt: bool) -> TransferFunction {
    TransferFunction::new(num.to_vec(), den.to_vec(), Some(dt)).expect("a system")
}

#[test]
fn a_pole_on_the_border_is_not_stable() {
    // (coefficients of one pole or zero, in discrete time, is it inside?)
    for (c, dt, inside) in [
        ([1.0, -1.0], true, false),
        ([1.0, 1.0], true, false),
        ([1.0, -0.999_999_999_9], true, true),
        ([1.0, -1.000_000_1], true, false),
        ([1.0, 0.0], true, true),
        ([1.0, 0.0], false, false),
        ([1.0, 1e-12], false, true),
        ([1.0, -1e-12], false, false),
    ] {
        let poles = pole_zero_analysis(&system(&[1.0], &c, dt)).expect("an analysis");
        assert_eq!(poles.is_stable, inside, "{c:?} {dt}");
        assert!(poles.is_minimum_phase);
        let zeros = pole_zero_analysis(&system(&c, &[1.0], dt)).expect("an analysis");
        assert_eq!(zeros.is_minimum_phase, inside, "{c:?} {dt}");
        assert!(zeros.is_stable);
    }
}

#[test]
fn the_rest_of_the_analysis_is_that_of_the_release() {
    for dt in [true, false] {
        for (num, den) in [
            (&[1.0, 2.0][..], &[1.0, -0.5][..]),
            (&[2.0], &[1.0, 2.0, 5.0]),
            (&[2.0], &[1.0, 0.6, 0.25]),
            (&[2.0], &[1.0, 1e-15]),
            (&[2.0], &[1.0, 1e-14]),
            (&[1e30], &[1.0, 1.0]),
            (&[1e30], &[1.0]),
            (&[-9e29], &[1.0]),
        ] {
            let tf = system(num, den, dt);
            let fix = pole_zero_analysis(&tf).expect("an analysis");
            let release = release_pole_zero_analysis(&tf).expect("an analysis");
            assert_eq!(fix.dc_gain.to_bits(), release.dc_gain.to_bits(), "{tf:?}");
            for (f, r) in [
                (&fix.natural_frequencies, &release.natural_frequencies),
                (&fix.damping_ratios, &release.damping_ratios),
            ] {
                assert!(distance(f, r) <= 1e-14, "{tf:?}: {f:?} {r:?}");
            }
        }
    }
    // By hand: a pole at 0 in discrete and in continuous time, -1 +- 2i, and 0.5 exp(+-i pi / 2).
    let z = pole_zero_analysis(&system(&[1.0], &[1.0, 0.0], true)).expect("an analysis");
    assert_eq!((&z.damping_ratios, z.dc_gain), (&vec![1.0], 1.0));
    let s = pole_zero_analysis(&system(&[1.0], &[1.0, 0.0], false)).expect("an analysis");
    assert_eq!(
        (&s.damping_ratios, &s.natural_frequencies),
        (&vec![0.0], &vec![0.0])
    );
    assert!(s.dc_gain.is_infinite());
    let s = pole_zero_analysis(&system(&[1.0], &[1.0, 2.0, 5.0], false)).expect("an analysis");
    let root = 5f64.sqrt();
    assert!(distance(&s.natural_frequencies, &[root; 2]) < 1e-15);
    assert!(distance(&s.damping_ratios, &[1.0 / root; 2]) < 1e-15);
    let z = pole_zero_analysis(&system(&[1.0], &[1.0, 0.0, 0.25], true)).expect("an analysis");
    assert!(distance(&z.natural_frequencies, &[PI / 2.0; 2]) < 1e-15);
    let damping = 2f64.ln() / (PI * PI / 4.0 + 2f64.ln().powi(2)).sqrt();
    assert!(distance(&z.damping_ratios, &[damping; 2]) < 1e-15);
}

/// The magnitude of a filter at 65 frequencies.
fn magnitudes(b: &[f64]) -> Vec<f64> {
    transform(b, 128).iter().map(|z| z.norm()).collect()
}

/// Long filters, which lost all their digits when the zeros were multiplied as they came.
#[test]
fn long_filters_keep_their_magnitude() {
    for n in [33, 64, 100, 128] {
        let b = uneven(7, n);
        let y = minimum_phase(&b, true).expect("a filter");
        let size: f64 = b.iter().map(|v| v.abs()).sum();
        let error = distance(&magnitudes(&y), &magnitudes(&b));
        assert!(error <= 1e-13 * size, "{n}: {error:e}");
    }
}

fn hann(size: usize) -> Vec<f64> {
    (0..size)
        .map(|k| 0.5 * (1.0 - (2.0 * PI * small(k) / small(size - 1)).cos()))
        .collect()
}

/// A bin of a frame by the definition: its value with the phase of the frame's first sample, and how many
/// bins higher and samples later its energy belongs (0 for the bins that hold nothing).
struct Bin {
    value: Complex64,
    higher: f64,
    later: f64,
}

/// The bins of the frame whose first sample is `start`; the signal is 0 beyond its ends, but for the sample
/// before and after the window, which repeat the ends.
fn frame(x: &[f64], start: usize, window: &[f64], nfft: usize) -> Vec<Bin> {
    let size = window.len();
    let sample = |k: usize| x.get(start + k).copied().unwrap_or(0.0);
    let part = |weight: &dyn Fn(usize) -> f64| {
        let terms: Vec<f64> = (0..size).map(|k| sample(k) * weight(k)).collect();
        transform(&terms, nfft)
    };
    let h = |k: Option<usize>| k.and_then(|k| window.get(k)).copied().unwrap_or(0.0);
    let plain = part(&|k| window[k]);
    let ramp = part(&|k| window[k] * (small(k) - small(size / 2)));
    let slope = part(&|k| (h(Some(k + 1)) - h(k.checked_sub(1))) / 2.0);
    let (first, last) = (window[0], window[size - 1]);
    let before = x[start.saturating_sub(1)] * first / 2.0;
    let after = x.get(start + size).or(x.last()).expect("a signal") * last / -2.0;
    let turn = |m: f64| Complex64::from_polar(1.0, -2.0 * PI * m / small(nfft));
    let least = 1e-13 * x.iter().map(|v| v.abs()).sum::<f64>();
    (0..=nfft / 2)
        .map(|k| {
            // The two terms outside the window, at its samples -1 and `size` (or at the end that repeats).
            let left = if start == 0 { 0.0 } else { -small(k) };
            let right = if start + size < x.len() {
                size
            } else {
                size - 1
            };
            let slope = slope[k] + turn(left) * before + turn(small(k * right % nfft)) * after;
            if plain[k].norm() <= least {
                return Bin {
                    value: ZERO,
                    higher: 0.0,
                    later: 0.0,
                };
            }
            // The ends of the half spectrum of a real signal have the phase 0.
            let ends = k == 0 || 2 * k == nfft;
            Bin {
                value: plain[k],
                higher: if ends {
                    0.0
                } else {
                    -(slope / plain[k]).im * small(nfft) / (2.0 * PI)
                },
                later: (ramp[k] / plain[k]).re,
            }
        })
        .collect()
}

/// The nearest whole number from 0 to `last`.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn nearest(v: f64, last: usize) -> usize {
    v.round().clamp(0.0, small(last)) as usize
}

fn far(a: &Array2<f64>, b: &Array2<f64>) -> f64 {
    assert_eq!(a.dim(), b.dim());
    a.iter()
        .zip(b)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max)
}

/// Every window length up to 20, hops, sampling frequencies and signals shorter than the window.
#[test]
fn reassignment_follows_its_definition() {
    for size in 2..=20usize {
        for (n, hop, fs) in [
            (47, 5, 1.0),
            (60, 2, 250.0),
            (size, 3, 8.0),
            (size / 2 + 1, 2, 2.0),
        ] {
            let x = uneven(small_seed(size, n), n);
            let nfft = size.next_power_of_two();
            let (window, last) = (hann(size), nfft / 2);
            let half = size / 2;
            // The frames' centres: every `hop` samples while half a window fits, but at least one.
            let mut centres: Vec<usize> = (half..)
                .step_by(hop)
                .take_while(|c| c + half <= n)
                .collect();
            if centres.is_empty() {
                centres = vec![half];
            }
            let mut moved = Array2::<f64>::zeros((last + 1, centres.len()));
            let mut squeezed = Array2::<Complex64>::zeros((last + 1, centres.len()));
            for (row, c) in centres.iter().enumerate() {
                for (k, bin) in frame(&x, c - half, &window, nfft).iter().enumerate() {
                    let to = nearest(small(k) + bin.higher, last);
                    let when = nearest(small(row) + bin.later / small(hop), centres.len() - 1);
                    moved[[to, when]] += bin.value.norm_sqr();
                    let turn = small(k * half % nfft) / small(nfft);
                    squeezed[[to, row]] +=
                        bin.value * Complex64::from_polar(1.0 / fs, 2.0 * PI * turn);
                }
            }
            let name = format!("{size} {n} {hop}");
            let (power, times, freqs) =
                reassigned_spectrogram(&x, size, hop, fs).expect("a result");
            let total: f64 = moved.sum() + 1e-300;
            assert!(
                far(&power, &moved) <= 1e-13 * total,
                "{name}: {power} {moved}"
            );
            let (sst, times_too, freqs_too) =
                synchrosqueezed_stft(&x, size, hop, fs).expect("a result");
            for part in [|z: &Complex64| z.re, |z: &Complex64| z.im] {
                let error = far(&sst.map(part), &squeezed.map(part));
                assert!(error <= 1e-13 * small(size) / fs, "{name}: {error:e}");
            }
            // The axes are the release's.
            let release =
                release_reassignment::synchrosqueezed_stft(&x, size, hop, fs).expect("a result");
            assert_eq!((&times, &freqs), (&release.1, &release.2));
            assert_eq!((times, freqs), (times_too, freqs_too));
            // Twice the signal has four times the power, and so for a factor of 2^-70.
            let tiny: Vec<f64> = x.iter().map(|v| v * 2f64.powi(-70)).collect();
            let small_power = reassigned_spectrogram(&tiny, size, hop, fs)
                .expect("a result")
                .0;
            assert_eq!(small_power, power * 2f64.powi(-140), "{name}");
            let small_sst = synchrosqueezed_stft(&tiny, size, hop, fs)
                .expect("a result")
                .0;
            assert_eq!(small_sst, sst.map(|z| z * 2f64.powi(-70)), "{name}");
        }
    }
}

fn small_seed(size: usize, n: usize) -> u64 {
    u64::try_from(100 * size + n).expect("a small number")
}

/// Any window, with a transform of any length.
#[test]
fn squeezing_follows_its_definition_for_any_window() {
    for (case, (size, n, hop, length)) in [
        (5, 40, 3, None),
        (8, 40, 4, Some(8)),
        (8, 41, 4, Some(9)),
        (7, 30, 2, Some(24)),
        (1, 9, 2, None),
        (1, 9, 2, Some(8)),
        (16, 16, 5, Some(33)),
        (12, 50, 9, None),
    ]
    .into_iter()
    .enumerate()
    {
        for (kind, fs) in [(0, 1.0), (1, 100.0), (2, 8.0)] {
            let seed = u64::try_from(1 + 10 * case + kind).expect("a small number");
            let x = uneven(seed, n);
            let window: Vec<f64> = match kind {
                0 => vec![1.0; size],
                1 => (0..size)
                    .map(|k| (-(small(k) - 3.0).powi(2) / 9.0).exp())
                    .collect(),
                _ => uneven(seed + 100, size),
            };
            let nfft = length
                .unwrap_or(size.next_power_of_two())
                .next_multiple_of(2);
            let frames = (n - size) / hop + 1;
            for gamma in [None, Some(0.3)] {
                let mut want = Array2::<f64>::zeros((nfft / 2 + 1, frames));
                for row in 0..frames {
                    for (k, bin) in frame(&x, row * hop, &window, nfft).iter().enumerate() {
                        let to = small(k) + bin.higher;
                        // What belongs outside the half spectrum is left out.
                        if bin.value.norm() >= gamma.unwrap_or(1e-8)
                            && (0.0..=small(nfft / 2)).contains(&to)
                        {
                            want[[nearest(to, nfft / 2), row]] += bin.value.norm();
                        }
                    }
                }
                let got =
                    stft_synchrosqueeze(&x, &window, hop, length, fs, gamma).expect("a result");
                assert!(
                    far(&got, &want) <= 1e-13 * small(size),
                    "{case} {kind}: {got} {want}"
                );
            }
        }
    }
    // The ends of the spectrum: a constant is at 0 and an alternating signal at half the sampling frequency,
    // both with the whole energy there. A bin as large as gamma counts.
    for (x, k) in [
        ([1.0; 12], 0),
        ([1.0, -1.0].repeat(6).try_into().expect("12"), 4),
    ] {
        let y = stft_synchrosqueeze(&x, &[1.0; 8], 2, None, 10.0, Some(8.0)).expect("a result");
        assert_eq!(y.dim(), (5, 3));
        assert_eq!(y.row(k).to_vec(), [8.0; 3], "{y}");
        assert_eq!(y.iter().filter(|v| **v != 0.0).count(), 3);
    }
}

/// Bins that hold nothing but rounding errors have no phase, and move nothing: every frequency holds nothing at
/// all, or more than rounding errors. What the signal does outside a frame does not count.
#[test]
fn rounding_errors_are_not_moved() {
    let window = hann(9);
    for (a, b, c) in [
        (5, 6, 7),
        (1, 3, 5),
        (2, 4, 7),
        (3, 4, 6),
        (1, 2, 3),
        (4, 5, 7),
        (2, 6, 7),
        (1, 6, 7),
    ] {
        // The seven inner samples times the window are a polynomial with roots at three bins of 16.
        let mut y = vec![1.0];
        for bin in [a, b, c] {
            let factor = [1.0, -2.0 * (PI * small(bin) / 8.0).cos(), 1.0];
            y = (0..y.len() + 2)
                .map(|k| {
                    (0..3)
                        .filter_map(|j| Some(y.get(k.checked_sub(j)?)? * factor[j]))
                        .sum()
                })
                .collect();
        }
        // Around the frame, which starts at sample 32, there are only large samples.
        let mut x = vec![1e100; 73];
        x[32] = 0.0;
        x[40] = 0.0;
        for k in 0..7 {
            x[33 + k] = y[k] / window[k + 1];
        }
        let (sst, ..) = synchrosqueezed_stft(&x, 9, 16, 1.0).expect("a result");
        let frame: Vec<f64> = sst.column(2).iter().map(|z| z.norm()).collect();
        let largest = frame.iter().copied().fold(0.0, f64::max);
        assert!(largest > 0.1 && largest < 100.0, "{frame:?}");
        for v in &frame {
            assert!(*v == 0.0 || *v > 1e-12 * largest, "{a} {b} {c}: {frame:?}");
        }
        let (power, ..) = reassigned_spectrogram(&x[32..41], 9, 16, 1.0).expect("a result");
        let largest = power.iter().copied().fold(0.0, f64::max);
        for v in &power {
            assert!(*v == 0.0 || *v > 1e-24 * largest, "{a} {b} {c}: {power}");
        }
    }
    let silence = reassigned_spectrogram(&[0.0; 30], 8, 4, 1.0).expect("a result");
    assert_eq!(silence.0.sum().to_bits(), 0);
}

#[test]
fn reassignment_refuses_what_the_release_refuses() {
    let x = [1.0; 20];
    for (x, size, hop, fs) in [
        (&x[..0], 8, 4, 1.0),
        (&x[..], 0, 4, 1.0),
        (&x[..], 1, 4, 1.0),
        (&x[..], 2, 4, 1.0),
        (&x[..], 8, 0, 1.0),
        (&x[..], 8, 4, 0.0),
        (&x[..], 8, 4, -1.0),
        (&x[..1], 8, 4, 0.5),
    ] {
        let shape = |r: Result<(usize, usize), String>| r;
        assert_eq!(
            shape(text(
                reassigned_spectrogram(x, size, hop, fs).map(|r| r.0.dim())
            )),
            text(release_reassignment::reassigned_spectrogram(x, size, hop, fs).map(|r| r.0.dim()))
        );
        assert_eq!(
            text(synchrosqueezed_stft(x, size, hop, fs).map(|r| r.0.dim())),
            text(release_reassignment::synchrosqueezed_stft(x, size, hop, fs).map(|r| r.0.dim()))
        );
    }
    for (n, size, hop, length, fs) in [
        (4, 5, 1, None, 1.0),
        (5, 5, 1, None, 1.0),
        (9, 5, 0, None, 1.0),
        (9, 5, 1, None, 0.0),
        (9, 5, 1, None, -2.0),
        (9, 5, 1, Some(4), 1.0),
        (9, 5, 1, Some(5), 1.0),
        (9, 5, 1, Some(6), 1.0),
        (9, 0, 1, None, 1.0),
    ] {
        let (x, window) = (&x[..n], vec![1.0; size]);
        assert_eq!(
            text(stft_synchrosqueeze(x, &window, hop, length, fs, None).map(|r| r.dim())),
            text(release_stft_synchrosqueeze(x, &window, hop, length, fs, None).map(|r| r.dim()))
        );
    }
}
