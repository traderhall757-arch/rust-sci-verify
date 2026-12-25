//! The fix in `fixes/welch-sde/` (`welch_sde_fix`) on the same data as welch-sde, and
//! against welch-sde itself where the fix must not change anything.

use std::f64::consts::PI;

use harness::{Check, Dataset, Outcome, Point, finish, workspace_root};
use welch_sde::{Build, Hann, One};
use welch_sde_fix::{
    Builder, Periodogram, PowerSpectrum, PowerSpectrumPeriodogram, SpectralDensity,
    SpectralDensityPeriodogram, Welch,
};

use crate::verify::CASES;

/// The requested number of segments and overlap of a point (`verify.rs`).
fn arguments(p: &Point) -> (usize, f64) {
    let n = p.inputs["x"].len();
    let case = CASES.iter().find(|(m, _, _)| *m == n);
    let (_, k, a) = case.expect("the signal length is one of the grid's");
    (*k, *a)
}

/// The frequencies and densities of an estimate at the sampling frequency `fs`, in the
/// dataset's units (fs = 1). `fs` is a power of 2, so this is exact.
fn at_unit_rate(psd: &Periodogram<f64>, fs: f64) -> Outcome {
    let frequency = psd.frequency().iter().map(|f| f / fs).collect();
    Outcome::Value(vec![frequency, psd.iter().map(|v| v * fs).collect()])
}

/// The points whose segments have the size of their transform, so that a limit of the
/// transform's size gives the same segments as the builder's rule.
fn whole_transforms() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "welch").expect("welch");
    data.points
        .retain(|p| (p.scalar("nperseg") - p.scalar("nfft")).abs() < 0.5);
    assert_eq!(data.points.len(), 2);
    data
}

/// Every point passes: through each way to set up an estimate, in both orders of the
/// settings. The bound is the verified accuracy documented in `welch_sde_fix` (worst
/// error 7.0e-17, rounded up); the tolerance is 1e-13.
#[test]
fn welch_sde_fix_matches_reference() {
    fn hann<'a>(builder: &Builder<'a, f64>) -> Periodogram<f64> {
        let welch: Welch<'a, f64, Hann<f64>> = builder.build();
        SpectralDensityPeriodogram::periodogram(&welch)
    }
    let results = [
        Check {
            function: "welch_sde_fix::SpectralDensity::periodogram",
            dataset: "welch",
            expected: &[],
        }
        .run(|p| {
            let (k, a) = arguments(p);
            let builder = SpectralDensity::builder(&p.inputs["x"], 1.0);
            let w: SpectralDensity<f64> = builder.n_segment(k).overlap(a).build();
            at_unit_rate(&w.periodogram(), 1.0)
        }),
        Check {
            function: "welch_sde_fix::Welch::builder",
            dataset: "welch",
            expected: &[],
        }
        .run(|p| {
            let (k, a) = arguments(p);
            let builder = Welch::<f64, Hann<f64>>::builder(&p.inputs["x"]);
            at_unit_rate(&hann(&builder.overlap(a).n_segment(k)), 1.0)
        }),
        Check {
            function: "welch_sde_fix::Periodogram::frequency",
            dataset: "welch",
            expected: &[],
        }
        .run(|p| {
            let (k, a) = arguments(p);
            let builder = SpectralDensity::builder(&p.inputs["x"], 1024.0);
            at_unit_rate(&hann(&builder.overlap(a).n_segment(k)), 1024.0)
        }),
        Check {
            function: "welch_sde_fix::Builder::sampling_frequency",
            dataset: "welch",
            expected: &[],
        }
        .run(|p| {
            let (k, a) = arguments(p);
            let builder = Builder::new(&p.inputs["x"]).n_segment(k).overlap(a);
            at_unit_rate(&hann(&builder.sampling_frequency(0.25)), 0.25)
        }),
        Check {
            function: "welch_sde_fix::Builder::new",
            dataset: "welch",
            expected: &[],
        }
        .run_on(whole_transforms(), |p| {
            // The default, 4 segments with an overlap of a half, is these points' setting.
            assert_eq!(arguments(p), (4, 0.5));
            at_unit_rate(&hann(&Builder::new(&p.inputs["x"])), 1.0)
        }),
        Check {
            function: "welch_sde_fix::Builder::dft_log2_max_size",
            dataset: "welch",
            expected: &[],
        }
        .run_on(whole_transforms(), |p| {
            // One segment of all samples, cut to a transform of 16.
            let builder = Builder::new(&p.inputs["x"]).n_segment(1);
            at_unit_rate(&hann(&builder.dft_log2_max_size(4)), 1.0)
        }),
        Check {
            function: "welch_sde_fix::Builder::n_segment",
            dataset: "welch",
            expected: &[],
        }
        .run_on(whole_transforms(), |p| {
            let builder = Builder::new(&p.inputs["x"]).n_segment(9).n_segment(4);
            at_unit_rate(&hann(&builder), 1.0)
        }),
        Check {
            function: "welch_sde_fix::Builder::overlap",
            dataset: "welch",
            expected: &[],
        }
        .run_on(whole_transforms(), |p| {
            let builder = Builder::new(&p.inputs["x"]).overlap(0.0).overlap(0.5);
            at_unit_rate(&hann(&builder), 1.0)
        }),
    ];
    finish("welch-sde-fix", &results);
    for result in &results {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= 2e-16,
            "{}: worst error {worst:e}",
            result.check.function
        );
    }
}

/// A signal of `n` whole numbers from -8 to 8.
fn signal(n: u32) -> Vec<f64> {
    (0..n).map(|i| f64::from(i * i * 5 % 17) - 8.0).collect()
}

/// The power spectrum by its definition: |X|^2 / l^2, the mean over the segments of `l`
/// samples that begin `step` samples apart, for the first half of a transform of size `m`.
fn power_by_definition(x: &[f64], l: usize, step: usize, m: usize) -> Vec<f64> {
    let segments: Vec<&[f64]> = x.windows(l).step_by(step).collect();
    #[allow(clippy::cast_precision_loss)]
    let power = |k: usize| {
        let of_segment = |s: &&[f64]| {
            let (mut re, mut im) = (0.0, 0.0);
            for (i, v) in s.iter().enumerate() {
                let (sin, cos) = (2.0 * PI * (i * k % m) as f64 / m as f64).sin_cos();
                re += v * cos;
                im += v * sin;
            }
            (re * re + im * im) / (l * l) as f64
        };
        segments.iter().map(of_segment).sum::<f64>() / segments.len() as f64
    };
    (0..m / 2).map(power).collect()
}

/// Every setting: the segments that are formed are the ones that the estimate counts, and
/// `Display` shows them; the power spectrum is the definition's; and where the release counts
/// right, the values are its own, bit for bit. Its frequencies are never right.
#[test]
fn segments_are_counted_as_they_are_formed() {
    let bits = |v: &[f64]| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    let (mut same, mut other) = (0, 0);
    for n in [16, 33, 50, 100] {
        let x = signal(n);
        for k in 1..=6 {
            for a in [0.0, 0.1, 0.5, 0.7] {
                for log2 in [3, 5, 12] {
                    let settings = PowerSpectrum::builder(&x).n_segment(k).overlap(a);
                    let settings = settings.dft_log2_max_size(log2);
                    let w: PowerSpectrum<f64> = settings.build();
                    let d: SpectralDensity<f64> = settings.build();
                    let release = welch_sde::PowerSpectrum::builder(&x)
                        .n_segment(k)
                        .overlap(a);
                    let release = release.dft_log2_max_size(log2);
                    let old: welch_sde::PowerSpectrum<f64> = release.build();
                    let old_density: welch_sde::SpectralDensity<f64> = release.build();
                    let (l, m) = (w.segment_size, w.dft_size);
                    assert_eq!((l, m), (old.segment_size, old.dft_size));
                    let text = w.to_string();
                    assert_eq!(text, d.to_string());
                    assert!(text.contains(&format!("number of segment: {:>6}\n", w.n_segment)));
                    let (_, overlap) = text.split_once("overlap size     :").expect("the overlap");
                    let overlap = overlap.lines().next().expect("a line").trim();
                    let step = l - overlap.parse::<usize>().expect("a whole number");
                    assert_eq!(w.n_segment, x.windows(l).step_by(step).count());
                    let power = w.periodogram();
                    for (v, r) in power.iter().zip(power_by_definition(&x, l, step, m)) {
                        assert!((v - r).abs() < 1e-13 * 64.0, "{v} {r}");
                    }
                    let old_power = old.periodogram();
                    assert_ne!(bits(&old_power.frequency()), bits(&power.frequency()));
                    if old.n_segment == w.n_segment {
                        same += 1;
                        assert_eq!(text, old.to_string());
                        assert_eq!(bits(&old_power), bits(&power));
                        assert_eq!(bits(&old_density.periodogram()), bits(&d.periodogram()));
                    } else {
                        other += 1;
                    }
                }
            }
        }
    }
    assert_eq!((same, other), (231, 57));
}

/// An overlap that rounds to a whole segment moves by one sample, where the release panics.
#[test]
fn segments_move_by_at_least_one_sample() {
    let x = signal(12);
    let w: Welch<f64, One<f64>> = Builder::new(&x).overlap(0.95).build();
    assert_eq!((w.segment_size, w.n_segment), (10, 3));
    let power = PowerSpectrumPeriodogram::periodogram(&w);
    for (v, r) in power.iter().zip(power_by_definition(&x, 10, 1, 16)) {
        assert!((v - r).abs() < 1e-13 * 64.0, "{v} {r}");
    }
    let old: welch_sde::PowerSpectrum<f64> =
        welch_sde::PowerSpectrum::builder(&x).overlap(0.95).build();
    assert!(std::panic::catch_unwind(|| old.periodogram().len()).is_err());
}
