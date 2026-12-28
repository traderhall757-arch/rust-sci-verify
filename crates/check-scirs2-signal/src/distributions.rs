//! The checks of the Choi-Williams distribution and of Cohen's class (finding 332).

use harness::{Check, Expected, FunctionResult, Outcome, Point};
use scirs2_core::numeric::Complex64;
use scirs2_signal::error::SignalResult;
use scirs2_signal::time_frequency::{
    CohenKernelFn, TfDistribution, kernel_born_jordan as release_kernel_born_jordan,
    kernel_choi_williams_factory, kernel_wigner_ville,
};
use scirs2_signal_fix::time_frequency as fix;

use std::f64::consts::PI;

use crate::expected;

type ChoiWilliams = fn(&[f64], f64, Option<usize>, Option<f64>) -> SignalResult<TfDistribution>;
type CohensClass =
    fn(&[f64], CohenKernelFn, Option<usize>, Option<f64>) -> SignalResult<TfDistribution>;

/// The number of bins of a point, a small whole number (checked by the generator).
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn bins(p: &Point) -> Option<usize> {
    Some(p.scalar("nfreq") as usize)
}

fn values(result: SignalResult<TfDistribution>) -> Outcome {
    match result {
        Ok(tf) => Outcome::Value(vec![tf.data]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn choi_williams(p: &Point, function: ChoiWilliams) -> Outcome {
    values(function(&p.inputs["x"], p.scalar("sigma"), bins(p), None))
}

/// The kernels by the numbers that the dataset gives them.
fn cohens_class(p: &Point, function: CohensClass, born_jordan: CohenKernelFn) -> Outcome {
    let kernels: [CohenKernelFn; 3] = [kernel_wigner_ville, born_jordan, |xi, tau| {
        kernel_choi_williams_factory(1.0)(xi, tau)
    }];
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0, 1 or 2
    let kernel = kernels[p.scalar("kernel") as usize];
    values(function(&p.inputs["x"], kernel, bins(p), None))
}

/// The checks of scirs2-signal 0.6.6.
pub(crate) fn of_the_release() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_signal::time_frequency::choi_williams",
            dataset: "choi_williams",
            expected: &[Expected {
                finding: "332-scirs2-signal-cohens-class",
                points: expected::CHOI_WILLIAMS,
            }],
        }
        .run(|p| choi_williams(p, scirs2_signal::time_frequency::choi_williams)),
        Check {
            function: "scirs2_signal::time_frequency::cohens_class",
            dataset: "cohens_class",
            expected: &[Expected {
                finding: "332-scirs2-signal-cohens-class",
                points: expected::COHENS_CLASS,
            }],
        }
        .run(|p| {
            let function = scirs2_signal::time_frequency::cohens_class;
            cohens_class(p, function, release_kernel_born_jordan)
        }),
    ]
}

/// The checks of the fix.
pub(crate) fn of_the_fix() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_signal_fix::time_frequency::choi_williams",
            dataset: "choi_williams",
            expected: &[],
        }
        .run(|p| choi_williams(p, fix::choi_williams)),
        Check {
            function: "scirs2_signal_fix::time_frequency::cohens_class",
            dataset: "cohens_class",
            expected: &[],
        }
        .run(|p| cohens_class(p, fix::cohens_class, fix::kernel_born_jordan)),
        Check {
            function: "scirs2_signal_fix::time_frequency::kernel_born_jordan",
            dataset: "cohens_class",
            expected: &[],
        }
        // The points of the two other kernels don't call it.
        .run(|p| cohens_class(p, fix::cohens_class, fix::kernel_born_jordan)),
    ]
}

/// Products z(u + m) conj(z(u - m)) of the analytic signal by `hilbert`, 0 where a sample is missing.
fn product(z: &[Complex64], u: usize, m: usize) -> Complex64 {
    match (z.get(u + m), u.checked_sub(m)) {
        (Some(a), Some(b)) => a * z[b].conj(),
        _ => Complex64::new(0.0, 0.0),
    }
}

fn small(k: usize) -> f64 {
    f64::from(u32::try_from(k).expect("a small number"))
}

fn uneven(n: usize) -> Vec<f64> {
    (0..n)
        .map(|k| small((7919 * k * k + 41 * k) % 997) / 1000.0 - 0.5)
        .collect()
}

#[test]
fn cohens_class_hands_the_kernel_radians_and_the_lag() {
    // One kernel that is odd in xi, one that is not symmetric, and one that only sees the two ends of the grid
    let kernels: [CohenKernelFn; 3] = [
        |xi, tau| xi * (1.0 + tau),
        |xi, tau| (0.3 * xi).exp() + 0.1 * tau,
        |xi, _| {
            if xi >= PI {
                3.0
            } else if xi <= -PI {
                1.0
            } else {
                0.0
            }
        },
    ];
    for (n, half) in [(2, 8), (5, 32), (8, 32), (9, 64)] {
        let x = uneven(n);
        let z = scirs2_signal_fix::hilbert::hilbert(&x).expect("a signal");
        for (i, kernel) in kernels.iter().enumerate() {
            let tf = fix::cohens_class(&x, *kernel, Some(16), None).expect("a result");
            for t in 0..n {
                // The products at the time t, smoothed by the transform of the kernel
                let smoothed = |m: usize| -> Complex64 {
                    let lag = small(2 * m);
                    let mut sum = Complex64::new(0.0, 0.0);
                    for u in 0..n {
                        let distance = small(t) - small(u);
                        let mut weight = Complex64::new(kernel(0.0, lag), 0.0);
                        for k in 1..=half {
                            let xi = PI * small(k) / small(half);
                            let share = if k == half { 0.5 } else { 1.0 };
                            let turn = Complex64::from_polar(share, xi * distance);
                            weight += turn * kernel(xi, lag) + turn.conj() * kernel(-xi, lag);
                        }
                        sum += product(&z, u, m) * weight / small(2 * half);
                    }
                    sum
                };
                for f in 0..16 {
                    let mut want = smoothed(0).re;
                    for m in 1..=(n - 1) / 2 {
                        let turn = Complex64::from_polar(2.0, -2.0 * PI * small(m * f) / 16.0);
                        want += (smoothed(m) * turn).re;
                    }
                    let got = tf.at(t, f).expect("a value");
                    assert!(
                        (got - want).abs() <= 1e-13,
                        "kernel {i}, length {n}, time {t}, bin {f}: {got} {want}"
                    );
                }
            }
        }
    }
}

#[test]
fn born_jordan_is_the_sinc_of_half_the_product() {
    for (xi, tau, want) in [
        (0.0, 4.0, 1.0),
        (3.0, 0.0, 1.0),
        (PI / 4.0, 4.0, 2.0 / PI),
        (-PI / 4.0, 4.0, 2.0 / PI),
        (PI / 2.0, 6.0, -2.0 / (3.0 * PI)),
        (1e-200, 2.0, 1.0),
    ] {
        let got = fix::kernel_born_jordan(xi, tau);
        assert!((got - want).abs() <= 1e-15, "{xi} {tau}: {got}");
    }
}

#[test]
fn distributions_have_the_axes_and_the_sizes_of_the_release() {
    // An odd number of bins gets one more, and without a number it is the next power of two. The release's
    // frequencies are twice as high (finding 257)
    for n in [2, 3, 8, 9] {
        let x = uneven(n);
        for (nfreq, fs) in [
            (None, None),
            (Some(5), Some(32.0)),
            (Some(6), Some(0.5)),
            (Some(64), None),
        ] {
            let release = scirs2_signal::time_frequency::choi_williams(&x, 1.0, nfreq, fs);
            let release = release.expect("a result");
            for tf in [
                fix::choi_williams(&x, 1.0, nfreq, fs),
                fix::cohens_class(&x, kernel_wigner_ville, nfreq, fs),
            ] {
                let tf = tf.expect("a result");
                assert_eq!((tf.n_time, tf.n_freq), (n, release.n_freq));
                assert_eq!(tf.data.len(), n * tf.n_freq);
                assert_eq!(tf.time_axis, release.time_axis);
                let halves: Vec<f64> = release.freq_axis.iter().map(|f| f / 2.0).collect();
                assert_eq!(tf.freq_axis, halves);
            }
        }
    }
}

#[test]
fn choi_williams_has_the_limits_of_its_weights() {
    let x = uneven(20);
    let largest = |a: &TfDistribution, b: &TfDistribution| -> f64 {
        assert_eq!(a.data.len(), b.data.len());
        let gaps = a.data.iter().zip(&b.data).map(|(a, b)| (a - b).abs());
        gaps.fold(0.0, f64::max)
    };
    let run = |sigma| fix::choi_williams(&x, sigma, None, None).expect("a result");
    let plain = scirs2_signal::time_frequency::wigner_ville(&x, None, None).expect("a result");
    // The release's own analytic signal is wrong for 20 samples, so the limit is Cohen's class with the kernel 1
    let wigner = fix::cohens_class(&x, kernel_wigner_ville, None, None).expect("a result");
    assert!(largest(&plain, &wigner) > 1e-3);
    for sigma in [1e9, f64::MAX, f64::INFINITY] {
        assert!(largest(&run(sigma), &wigner) <= 1e-14, "{sigma}");
    }
    // Without a limit on the smoothing every lag has one value at all its times
    let flat = run(f64::MIN_POSITIVE);
    assert!(largest(&flat, &wigner) > 0.1);
    assert!(largest(&flat, &run(1e-20)) <= 1e-14);
    let z = scirs2_signal_fix::hilbert::hilbert(&x).expect("a signal");
    let mean = (3..17).map(|u| product(&z, u, 3)).sum::<Complex64>() / 14.0;
    // At the time 3 the lags up to 3 have room: the bins' part that turns three times is that mean
    let row = &flat.data[3 * 32..4 * 32];
    let part: Complex64 = row
        .iter()
        .enumerate()
        .map(|(f, v)| Complex64::from_polar(*v / 32.0, 2.0 * PI * small(3 * f) / 32.0))
        .sum();
    assert!((part - mean).norm() <= 1e-15, "{part} {mean}");
}

#[test]
fn distributions_refuse_what_the_release_refuses() {
    let text =
        |r: SignalResult<TfDistribution>| r.map(|tf| tf.data.len()).map_err(|e| e.to_string());
    let release_choi_williams = scirs2_signal::time_frequency::choi_williams;
    let release_cohens_class = scirs2_signal::time_frequency::cohens_class;
    let x = [1.0, -2.0, 0.5];
    for n in 0..=3 {
        for sigma in [-1.0, 0.0, 1.0] {
            assert_eq!(
                text(fix::choi_williams(&x[..n], sigma, None, None)),
                text(release_choi_williams(&x[..n], sigma, None, None)),
                "{n} {sigma}"
            );
        }
        assert_eq!(
            text(fix::cohens_class(&x[..n], kernel_wigner_ville, None, None)),
            text(release_cohens_class(
                &x[..n],
                kernel_wigner_ville,
                None,
                None
            )),
            "{n}"
        );
    }
}
