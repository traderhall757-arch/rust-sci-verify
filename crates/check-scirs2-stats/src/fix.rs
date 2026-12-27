//! The fix in `fixes/scirs2-stats/` (`scirs2_stats_fix`) on the same data as
//! scirs2-stats, and against scirs2-stats itself where the fix must not change anything.

use harness::{Check, Dataset, FunctionResult, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::ArrayView1;
use scirs2_stats::error::StatsResult;
use scirs2_stats::spectral_density::{self as release, SpectralDensityResult, Window};
use scirs2_stats_fix::correlation::{
    kendall_tau, kendalltau, partial_corr, partial_corrr, pearson_r, pearsonr, point_biserial,
    point_biserialr, spearman_r, spearmanr,
};
use scirs2_stats_fix::distributions::student_t::StudentT;
use scirs2_stats_fix::regression::linear::linregress;
use scirs2_stats_fix::spectral_density::{bartlett, cross_spectral_density, periodogram, welch};

use crate::verify::{
    WINDOWS, control, correlation, correlation_pvalue, kendall_repeated, regression,
    regression_test, samples as pairs, scalar, variant, without_intercept_stderr,
};

/// The point's window.
fn window(p: &Point) -> Window {
    // The window code is a small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    WINDOWS[p.scalar("window") as usize]
}

fn samples(p: &Point) -> ArrayView1<'_, f64> {
    ArrayView1::from(p.inputs["x"].as_slice())
}

/// Frequencies and density, or the error.
fn density(r: StatsResult<SpectralDensityResult>) -> Outcome {
    match r {
        Ok(r) => Outcome::Value(vec![r.frequencies.to_vec(), r.psd.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The points of `periodogram` that Welch's method can take as one segment: without their mean,
/// at least 8 samples, and any window or only the rectangular one.
fn one_segment(any_window: bool, count: usize) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "periodogram").expect("periodogram");
    data.points.retain(|p| {
        let long = p.inputs["x"].len() >= 8 && p.scalar("detrend") > 0.5;
        long && (any_window || window(p) == Window::Rectangular)
    });
    assert_eq!(data.points.len(), count);
    data
}

/// The spectral densities, with their worst error 1.9e-15 rounded up as the bound; the tolerance
/// is 1e-13.
fn spectral_densities() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::spectral_density::periodogram",
            dataset: "periodogram",
            expected: &[],
        }
        .run(|p| {
            let detrend = p.scalar("detrend") > 0.5;
            density(periodogram(&samples(p), window(p), detrend))
        }),
        Check {
            function: "scirs2_stats_fix::spectral_density::welch",
            dataset: "periodogram",
            expected: &[],
        }
        .run_on(one_segment(true, 143), |p| {
            let x = samples(p);
            density(welch(&x, Some(x.len()), None, window(p)))
        }),
        Check {
            function: "scirs2_stats_fix::spectral_density::bartlett",
            dataset: "periodogram",
            expected: &[],
        }
        .run_on(one_segment(false, 52), |p| {
            density(bartlett(&samples(p), 1))
        }),
        Check {
            function: "scirs2_stats_fix::spectral_density::cross_spectral_density",
            dataset: "periodogram",
            expected: &[],
        }
        .run_on(one_segment(true, 143), |p| {
            // Of a signal with itself, all three densities are the signal's.
            let x = samples(p);
            match cross_spectral_density(&x, &x, Some(x.len()), None, window(p)) {
                Ok(r) => {
                    assert_eq!((&r.csd_real, &r.csd_real), (&r.psd_x, &r.psd_y));
                    Outcome::Value(vec![r.frequencies.to_vec(), r.csd_real.to_vec()])
                }
                Err(e) => Outcome::Error(e.to_string()),
            }
        }),
    ];
    (3e-15, results)
}

/// The dataset without its p-values and without the points that differ from others only in the
/// alternative.
fn coefficients(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("a dataset");
    data.points
        .retain(|p| !p.inputs.contains_key("alternative") || p.scalar("alternative") == 0.0);
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "pvalue");
    data.header.grid = format!(
        "the {} points with alternative 0, without the p-value. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// Student's t, with its worst error 7.1e-14 rounded up as the bound; the tolerance is 2e-13.
fn student_t() -> (f64, Vec<FunctionResult>) {
    let at = |p: &Point, value: fn(&StudentT<f64>, f64) -> f64| {
        let d = StudentT::new(p.scalar("df"), 0.0, 1.0);
        scalar(d.map(|d| value(&d, p.scalar("x"))))
    };
    let results = vec![
        Check {
            function: "scirs2_stats_fix::distributions::student_t::StudentT::cdf",
            dataset: "t_cdf",
            expected: &[],
        }
        .run(|p| at(p, StudentT::cdf)),
        Check {
            function: "scirs2_stats_fix::distributions::student_t::StudentT::sf",
            dataset: "t_sf",
            expected: &[],
        }
        .run(|p| at(p, StudentT::sf)),
        // The distribution is symmetric.
        Check {
            function: "scirs2_stats_fix::distributions::student_t::StudentT::new",
            dataset: "t_cdf",
            expected: &[],
        }
        .run(|p| at(p, |d, x| d.sf(-x))),
    ];
    (8e-14, results)
}

/// The correlations and the regression line, with their worst error 4.2e-14 (`partial_corrr`)
/// rounded up as the bound; the tolerances are 5e-13 to 2e-12, and 5e-7 for `pearsonr_near`.
fn correlations() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::correlation::pearsonr",
            dataset: "pearsonr",
            expected: &[],
        }
        .run(|p| correlation(p, pearsonr)),
        Check {
            function: "scirs2_stats_fix::correlation::pearsonr",
            dataset: "pearsonr_near",
            expected: &[],
        }
        .run(|p| correlation_pvalue(p, pearsonr)),
        Check {
            function: "scirs2_stats_fix::correlation::pearsonr",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run(|p| correlation(p, pearsonr)),
        Check {
            function: "scirs2_stats_fix::correlation::pearson_r",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            let [x, y] = pairs(p);
            scalar(pearson_r(&x, &y))
        }),
        Check {
            function: "scirs2_stats_fix::correlation::pearson_r",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            let [x, y] = pairs(p);
            scalar(pearson_r(&x, &y))
        }),
        Check {
            function: "scirs2_stats_fix::correlation::spearmanr",
            dataset: "spearmanr",
            expected: &[],
        }
        .run(|p| correlation(p, spearmanr)),
        Check {
            function: "scirs2_stats_fix::correlation::spearman_r",
            dataset: "spearmanr",
            expected: &[],
        }
        .run_on(coefficients("spearmanr"), |p| {
            let [x, y] = pairs(p);
            scalar(spearman_r(&x, &y))
        }),
        Check {
            function: "scirs2_stats_fix::correlation::kendalltau",
            dataset: "kendalltau",
            expected: &[],
        }
        .run(|p| correlation(p, |x, y, side| kendalltau(x, y, variant(p), side))),
        Check {
            function: "scirs2_stats_fix::correlation::kendalltau",
            dataset: "kendalltau_long",
            expected: &[],
        }
        .run(|p| kendall_repeated(p, kendalltau)),
        Check {
            function: "scirs2_stats_fix::correlation::kendall_tau",
            dataset: "kendalltau",
            expected: &[],
        }
        .run_on(coefficients("kendalltau"), |p| {
            let [x, y] = pairs(p);
            scalar(kendall_tau(&x, &y, variant(p)))
        }),
        Check {
            function: "scirs2_stats_fix::correlation::point_biserialr",
            dataset: "pointbiserialr",
            expected: &[],
        }
        .run(|p| correlation(p, point_biserialr)),
        Check {
            function: "scirs2_stats_fix::correlation::point_biserial",
            dataset: "pointbiserialr",
            expected: &[],
        }
        .run_on(coefficients("pointbiserialr"), |p| {
            let [x, y] = pairs(p);
            scalar(point_biserial(&x, &y))
        }),
        Check {
            function: "scirs2_stats_fix::correlation::partial_corrr",
            dataset: "partial_corr",
            expected: &[],
        }
        .run(|p| {
            let control = control(p);
            correlation(p, |x, y, side| partial_corrr(x, y, &control, side))
        }),
        Check {
            function: "scirs2_stats_fix::correlation::partial_corr",
            dataset: "partial_corr",
            expected: &[],
        }
        .run_on(coefficients("partial_corr"), |p| {
            let [x, y] = pairs(p);
            scalar(partial_corr(&x, &y, &control(p)))
        }),
        Check {
            function: "scirs2_stats_fix::regression::linear::linregress",
            dataset: "linregress",
            expected: &[],
        }
        .run_on(without_intercept_stderr(), |p| regression(p, linregress)),
        Check {
            function: "scirs2_stats_fix::regression::linear::linregress",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run(|p| regression_test(p, linregress)),
    ];
    (5e-14, results)
}

/// Every point of every dataset passes, and no error is above the bound of its group: the
/// verified accuracy documented in `scirs2_stats_fix`.
#[test]
fn scirs2_stats_fix_matches_reference() {
    let groups = [spectral_densities(), student_t(), correlations()];
    let bounds: Vec<f64> = groups
        .iter()
        .flat_map(|(bound, results)| vec![*bound; results.len()])
        .collect();
    let results: Vec<FunctionResult> = groups.into_iter().flat_map(|(_, r)| r).collect();
    finish("scirs2-stats-fix", &results);
    for (result, bound) in results.iter().zip(bounds) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{} on {}: worst error {worst:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// `n` whole numbers from -8 to 8, by one of two rules.
fn signal(n: usize, factor: usize) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    (0..n).map(|i| (i * i * factor % 17) as f64 - 8.0).collect()
}

/// What the release gives, with the last bin doubled if the segments have an odd length.
fn corrected(mut release: Vec<f64>, length: usize) -> Vec<u64> {
    if length % 2 == 1 {
        *release.last_mut().expect("a bin") *= 2.0;
    }
    release.into_iter().map(f64::to_bits).collect()
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|v| v.to_bits()).collect()
}

/// An estimate of the fix is the release's, bit for bit, but for the last bin of an odd
/// length, which is exactly twice as large; or the same error.
fn assert_corrected(
    release: StatsResult<SpectralDensityResult>,
    fix: StatsResult<SpectralDensityResult>,
) -> bool {
    match (release, fix) {
        (Ok(r), Ok(f)) => {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let length = r.bandwidth.recip().round() as usize;
            assert_eq!(corrected(r.psd.to_vec(), length), bits(&f.psd.to_vec()));
            assert_eq!(r.frequencies, f.frequencies);
            assert_eq!(r.n_segments, f.n_segments);
            assert_eq!(r.bandwidth.to_bits(), f.bandwidth.to_bits());
            true
        }
        (Err(r), Err(f)) => {
            assert_eq!(r.to_string(), f.to_string());
            false
        }
        (r, f) => panic!("{r:?} {f:?}"),
    }
}

/// `periodogram`, `welch` and `bartlett` for every window and all short lengths, segments and
/// overlaps, valid or not.
#[test]
fn only_the_last_bin_of_odd_lengths_changes() {
    let (mut good, mut bad) = (0, 0);
    let mut count = |ok| if ok { good += 1 } else { bad += 1 };
    for n in 0..=20 {
        let x = signal(n, 5);
        let x = ArrayView1::from(x.as_slice());
        for w in WINDOWS {
            for detrend in [false, true] {
                let fix = periodogram(&x, w, detrend);
                count(assert_corrected(release::periodogram(&x, w, detrend), fix));
            }
            for length in (0..=n + 1).map(Some).chain([None]) {
                for overlap in [None, Some(-1.0), Some(0.0), Some(0.3), Some(0.8), Some(7.0)] {
                    let fix = welch(&x, length, overlap, w);
                    count(assert_corrected(
                        release::welch(&x, length, overlap, w),
                        fix,
                    ));
                }
            }
        }
        for segments in 0..=n + 1 {
            let fix = bartlett(&x, segments);
            count(assert_corrected(release::bartlett(&x, segments), fix));
        }
    }
    // The default segment is an eighth of the samples from 64 of them up.
    let x = signal(100, 5);
    let x = ArrayView1::from(x.as_slice());
    let fix = welch(&x, None, None, Window::Hann);
    count(assert_corrected(
        release::welch(&x, None, None, Window::Hann),
        fix,
    ));
    assert_eq!((good, bad), (5862, 4471));
}

/// The same for `cross_spectral_density`, whose magnitude follows its parts and whose phase
/// stays.
#[test]
fn only_the_last_bin_of_odd_cross_spectra_changes() {
    let (mut good, mut bad) = (0, 0);
    for (n, m) in (0..=16).map(|n| (n, n)).chain([(12, 11), (100, 100)]) {
        let (x, y) = (signal(n, 5), signal(m, 3));
        let [x, y] = [&x, &y].map(|v| ArrayView1::from(v.as_slice()));
        for w in [Window::Rectangular, Window::Hann] {
            for length in (0..=n + 1).map(Some).chain([None]) {
                for overlap in [None, Some(-1.0), Some(0.0), Some(0.3), Some(0.8), Some(7.0)] {
                    let r = release::cross_spectral_density(&x, &y, length, overlap, w);
                    let f = cross_spectral_density(&x, &y, length, overlap, w);
                    match (r, f) {
                        (Ok(r), Ok(f)) => {
                            good += 1;
                            let length = length.unwrap_or((n / 8).max(8));
                            for (r, f) in [
                                (r.csd_real, &f.csd_real),
                                (r.csd_imag, &f.csd_imag),
                                (r.csd_magnitude, &f.csd_magnitude),
                                (r.psd_x, &f.psd_x),
                                (r.psd_y, &f.psd_y),
                            ] {
                                assert_eq!(corrected(r.to_vec(), length), bits(&f.to_vec()));
                            }
                            assert_eq!(r.csd_phase, f.csd_phase);
                            assert_eq!(r.frequencies, f.frequencies);
                        }
                        (Err(r), Err(f)) => {
                            bad += 1;
                            assert_eq!(r.to_string(), f.to_string());
                        }
                        (r, f) => panic!("{r:?} {f:?}"),
                    }
                }
            }
        }
    }
    assert_eq!((good, bad), (2256, 1404));
}

/// The cross-spectral density of two signals by its definition, conj(X) Y, through the
/// densities of their sum and difference, and its sign: y one sample behind x has a negative
/// phase.
#[test]
fn cross_spectra_are_those_of_the_definition() {
    for n in [15, 16] {
        let (x, y) = (signal(n, 5), signal(n, 3));
        let view = |v: &[f64]| ArrayView1::from(v).to_owned();
        let (x, y) = (view(&x), view(&y));
        let psd = |v: scirs2_core::ndarray::Array1<f64>| {
            let r = periodogram(&v.view(), Window::Hann, true);
            r.expect("a density").psd
        };
        let r = cross_spectral_density(&x.view(), &y.view(), Some(n), None, Window::Hann)
            .expect("a cross-spectral density");
        let real = (psd(&x + &y) - psd(&x - &y)) / 4.0;
        for (v, r) in r.csd_real.iter().zip(&real) {
            assert!((v - r).abs() < 1e-10, "{v} {r}");
        }
        for k in 0..real.len() {
            let square = r.csd_magnitude[k] * r.csd_magnitude[k];
            assert!((square - r.psd_x[k] * r.psd_y[k]).abs() < 1e-9 * (1.0 + square));
        }
    }
    let wave = |shift: f64| -> Vec<f64> {
        let turn = 2.0 * std::f64::consts::PI * 2.0 / 15.0;
        (0..15)
            .map(|i| (turn * (f64::from(i) - shift)).cos())
            .collect()
    };
    let (x, y) = (wave(0.0), wave(1.0));
    let [x, y] = [&x, &y].map(|v| ArrayView1::from(v.as_slice()));
    let r = cross_spectral_density(&x, &y, Some(15), None, Window::Rectangular);
    let phase = r.expect("a cross-spectral density").csd_phase[2];
    assert!((phase + 2.0 * std::f64::consts::PI * 2.0 / 15.0).abs() < 1e-12);
}
