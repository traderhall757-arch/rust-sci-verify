//! The fix in `fixes/ndarray-stats/` (`ndarray_stats_fix`): on the same data as ndarray-stats, and against exact whole
//! numbers, which say what the central moments are for a sample of any size, unit and distance from zero.

use harness::{Check, Dataset, FunctionResult, Outcome, Point, finish, workspace_root};
use ndarray::{Array1, Array2, ArrayView1};
use ndarray_stats::errors::EmptyInput;
use ndarray_stats_fix::SummaryStatisticsExt;

use crate::verify::{repeated, scalar};

fn skewness(p: &Point) -> Outcome {
    scalar(ArrayView1::from(&p.inputs["x"]).skewness())
}

/// Pearson's kurtosis, without the 3 that scipy subtracts by default.
fn kurtosis(p: &Point) -> Outcome {
    scalar(ArrayView1::from(&p.inputs["x"]).kurtosis())
}

fn geometric_mean(p: &Point) -> Outcome {
    scalar(Array1::from(repeated(p)).geometric_mean())
}

/// The ratio of moments that `central_moments` gives, for the samples whose moments are ordinary numbers: the ratio
/// does not show a wrong unit, and where a moment overflows it is none.
fn from_moments(
    function: &'static str,
    dataset: &'static str,
    ratio: fn(&[f64]) -> f64,
) -> FunctionResult {
    let mut data = Dataset::load(&workspace_root(), dataset).expect("dataset");
    data.header.grid = format!(
        "the samples with values between 1e-50 and 1e50. {}",
        data.header.grid
    );
    let ordinary = |v: &f64| *v == 0.0 || (1e-50..1e50).contains(&v.abs());
    data.points.retain(|p| p.inputs["x"].iter().all(ordinary));
    let check = Check {
        function,
        dataset,
        expected: &[],
    };
    check.run_on(data, |p| {
        let moments = ArrayView1::from(&p.inputs["x"])
            .central_moments(4)
            .expect("not empty");
        Outcome::scalar(ratio(&moments))
    })
}

/// Every point passes, with the errors documented in `ndarray_stats_fix`, rounded up; the tolerance is 1e-13.
#[test]
fn ndarray_stats_fix_matches_reference() {
    let check = |function, dataset| Check {
        function,
        dataset,
        expected: &[],
    };
    let third = |m: &[f64]| m[3] / m[2].powf(1.5);
    let fourth = |m: &[f64]| m[4] / (m[2] * m[2]);
    let results = [
        check("ndarray_stats_fix::SummaryStatisticsExt::skewness", "skew").run(skewness),
        check(
            "ndarray_stats_fix::SummaryStatisticsExt::skewness",
            "skew_offset",
        )
        .run(skewness),
        check(
            "ndarray_stats_fix::SummaryStatisticsExt::kurtosis",
            "kurtosis",
        )
        .run(kurtosis),
        check(
            "ndarray_stats_fix::SummaryStatisticsExt::kurtosis",
            "kurtosis_offset",
        )
        .run(kurtosis),
        check(
            "ndarray_stats_fix::SummaryStatisticsExt::geometric_mean",
            "gmean",
        )
        .run(geometric_mean),
        check(
            "ndarray_stats_fix::SummaryStatisticsExt::geometric_mean",
            "gmean_wide",
        )
        .run(geometric_mean),
        from_moments(
            "ndarray_stats_fix::SummaryStatisticsExt::central_moments (3rd over 2nd)",
            "skew",
            third,
        ),
        from_moments(
            "ndarray_stats_fix::SummaryStatisticsExt::central_moments (4th over 2nd)",
            "kurtosis",
            fourth,
        ),
    ];
    finish("ndarray-stats-fix", &results);
    for (result, bound) in results
        .iter()
        .zip([1.2e-15, 1.2e-15, 7e-16, 7e-16, 2e-14, 2e-13, 1.2e-15, 7e-16])
    {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{} {}: {worst:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// The central moments of the orders 0 to `order` of whole numbers, each rounded once:
/// `sum_i (n x_i - sum x)^k / n^(k + 1)`.
#[expect(clippy::cast_precision_loss)]
fn exact_moments(x: &[i32], order: u32) -> Vec<f64> {
    let n = i128::try_from(x.len()).expect("a length");
    let sum: i128 = x.iter().map(|&v| i128::from(v)).sum();
    (0..=order)
        .map(|k| {
            let powers: i128 = x.iter().map(|&v| (n * i128::from(v) - sum).pow(k)).sum();
            powers as f64 / (n as f64).powi(i32::try_from(k).expect("small") + 1)
        })
        .collect()
}

/// Whole numbers from 0 to 996 that follow no simple pattern.
fn sample(n: i32, seed: i32) -> Vec<i32> {
    (0..n)
        .map(|i| (i * i % 997 * (i % 31 + seed) + 7 * i) % 997)
        .collect()
}

fn close(a: f64, b: f64, bound: f64) -> bool {
    (a - b).abs() <= bound * b.abs()
}

/// The same sample in units of any size and at any distance from zero. A moment that is 0 or too large for a double in
/// that unit is that.
#[test]
fn moments_of_any_unit_and_offset() {
    for (n, seed) in [(2, 1), (3, 5), (7, 2), (20, 1), (41, 3)] {
        let x = sample(n, seed);
        let expected = exact_moments(&x, 6);
        for (exponent, offset) in [
            (0, 0.0),
            (0, 1e6),
            (0, -1e13),
            (0, 1e15),
            (10, 1e7),
            (-170, 0.0),
            (165, 0.0),
            (1010, 0.0),
            (-1070, 0.0),
        ] {
            let unit = 2f64.powi(exponent / 2) * 2f64.powi(exponent - exponent / 2);
            let values: Array1<f64> = x.iter().map(|&v| (f64::from(v) + offset) * unit).collect();
            let moments = values.central_moments(6).expect("not empty");
            assert_eq!(moments.len(), 7);
            for (k, (&got, &m)) in (0..).zip(moments.iter().zip(&expected)) {
                let wanted = (0..k).fold(m, |product, _| product * unit);
                assert!(
                    got.to_bits() == wanted.to_bits()
                        || close(got, wanted, 2e-15)
                        || wanted.abs() < 1e-300,
                    "{n} {exponent} {offset} {k}: {got:e} {wanted:e}"
                );
                assert_eq!(
                    values.central_moment(k).expect("not empty").to_bits(),
                    got.to_bits()
                );
            }
            let skewness = expected[3] / expected[2].powf(1.5);
            let kurtosis = expected[4] / expected[2].powi(2);
            assert!(
                (values.skewness().expect("not empty") - skewness).abs() <= 2e-15,
                "{n} {exponent} {offset}"
            );
            assert!(
                close(values.kurtosis().expect("not empty"), kurtosis, 2e-15),
                "{n} {exponent} {offset}"
            );
        }
    }
}

/// The error does not grow with the length of the sample.
#[test]
fn moments_of_long_samples() {
    let x = sample(40_000, 11);
    let expected = exact_moments(&x, 4);
    for offset in [0.0, 0.1, 1e10] {
        // 0.1 is not exact, but moves every value by the same to 1e-13.
        let values: Array1<f64> = x.iter().map(|&v| f64::from(v) + offset).collect();
        for (k, bound) in [(2, 5e-16), (3, 5e-15), (4, 5e-16)] {
            let got = values.central_moment(k).expect("not empty");
            assert!(
                close(got, expected[usize::from(k)], bound),
                "{offset} {k}: {got:e}"
            );
        }
    }
    // Powers of two whose mean exponent is a whole number.
    let values: Array1<f64> = (0..300_000).map(|i| 2f64.powi((i * 7) % 61 - 30)).collect();
    let exponents: i32 = (0..300_000).map(|i| (i * 7) % 61 - 30).sum();
    let expected = 2f64.powf(f64::from(exponents) / 300_000.0);
    let got = values.geometric_mean().expect("not empty");
    assert!(close(got, expected, 1e-15), "{got:e} {expected:e}");
}

/// As `f32`, and in two dimensions.
#[test]
fn other_arrays() {
    let x = sample(24, 1);
    let expected = exact_moments(&x, 4);
    let values: Array2<f32> = Array2::from_shape_fn((4, 6), |(i, j)| {
        f32::from(i16::try_from(x[6 * i + j]).expect("small")) * 1e-12
    });
    let kurtosis = f64::from(values.kurtosis().expect("not empty"));
    assert!(
        close(kurtosis, expected[4] / expected[2].powi(2), 5e-7),
        "{kurtosis}"
    );
    let skewness = f64::from(values.skewness().expect("not empty"));
    assert!(
        close(skewness, expected[3] / expected[2].powf(1.5), 1e-6),
        "{skewness}"
    );
}

/// Without spread the ratios are 0 / 0. The release has the rounding error of the mean there.
#[test]
fn samples_without_an_answer() {
    for values in [
        vec![0.1_f64; 10],
        vec![0.1; 41],
        vec![0.835_765_103_919_869_7; 3],
        vec![1e300; 3],
        vec![-7.0],
        vec![0.0; 4],
    ] {
        let values = Array1::from(values);
        assert!(values.skewness().expect("not empty").is_nan());
        assert!(values.kurtosis().expect("not empty").is_nan());
        assert_eq!(
            values.central_moments(5).expect("not empty"),
            [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        );
    }
    let some = Array1::from(vec![1.0, 2.0, 4.0]);
    assert_eq!(some.central_moment(0), Ok(1.0));
    assert_eq!(some.central_moment(1), Ok(0.0));
    assert_eq!(some.central_moments(0), Ok(vec![1.0]));
    let none = Array1::<f64>::from(vec![]);
    assert_eq!(none.skewness(), Err(EmptyInput));
    assert_eq!(none.kurtosis(), Err(EmptyInput));
    assert_eq!(none.geometric_mean(), Err(EmptyInput));
    assert_eq!(none.central_moment(3), Err(EmptyInput));
    assert_eq!(none.central_moments(0), Err(EmptyInput));
    // Infinity and NaN, and the zero whose logarithm is infinite.
    for bad in [f64::INFINITY, f64::NAN] {
        let values = Array1::from(vec![1.0, bad, 3.0, 5.0]);
        assert!(values.skewness().expect("not empty").is_nan());
        assert!(values.central_moment(2).expect("not empty").is_nan());
    }
    let mean = |values: Vec<f64>| Array1::from(values).geometric_mean().expect("not empty");
    assert!(mean(vec![1.0, f64::INFINITY, 3.0]).is_infinite());
    assert_eq!(mean(vec![1.0, 0.0, 3.0]).to_bits(), 0);
    assert!(mean(vec![1.0, -1.0, 3.0]).is_nan());
}
