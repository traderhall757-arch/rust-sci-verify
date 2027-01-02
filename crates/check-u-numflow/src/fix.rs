//! The fix in `fixes/u-numflow/` (`u_numflow_fix`): on the same data as u-numflow, against exact whole numbers, which
//! say what skewness and kurtosis are for a sample of any unit and distance from zero, and on the transforms' limits.

use harness::{Check, Outcome, Point, finish};
use u_numflow::transforms::TransformError;
use u_numflow_fix::stats::{kurtosis, kurtosis_moment, skewness, skewness_moment};
use u_numflow_fix::transforms::{box_cox, inverse_box_cox};

use crate::verify::{kurtosis_from_adjusted, moments, pearson, skewness_from_adjusted};

fn transform(p: &Point) -> Outcome {
    match box_cox(&p.inputs["y"], p.scalar("lmbda")) {
        Ok(t) => Outcome::Value(vec![t]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn inverse(p: &Point) -> Outcome {
    match inverse_box_cox(&[p.scalar("y")], p.scalar("lmbda")) {
        Ok(y) => Outcome::scalar(y[0]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// Every point passes, with the errors documented in `u_numflow_fix`, rounded up; the tolerance is 1e-13.
#[test]
fn u_numflow_fix_matches_reference() {
    // Both kurtosis functions subtract 3, and the plain ones adjust for the size of the sample: the checks take back both.
    let g1 = |p: &Point| moments(p, skewness_moment);
    let g2 = |p: &Point| moments(p, |x| pearson(kurtosis_moment(x)));
    let adjusted_g1 = |p: &Point| moments(p, |x| skewness_from_adjusted(x, skewness));
    let adjusted_g2 = |p: &Point| moments(p, |x| kurtosis_from_adjusted(x, kurtosis));
    let results = [
        Check {
            function: "u_numflow_fix::transforms::box_cox",
            dataset: "boxcox",
            expected: &[],
        }
        .run(transform),
        Check {
            function: "u_numflow_fix::transforms::inverse_box_cox",
            dataset: "inv_boxcox",
            expected: &[],
        }
        .run(inverse),
        Check {
            function: "u_numflow_fix::stats::skewness_moment",
            dataset: "skew",
            expected: &[],
        }
        .run(g1),
        Check {
            function: "u_numflow_fix::stats::skewness_moment",
            dataset: "skew_offset",
            expected: &[],
        }
        .run(g1),
        Check {
            function: "u_numflow_fix::stats::kurtosis_moment",
            dataset: "kurtosis",
            expected: &[],
        }
        .run(g2),
        Check {
            function: "u_numflow_fix::stats::kurtosis_moment",
            dataset: "kurtosis_offset",
            expected: &[],
        }
        .run(g2),
        Check {
            function: "u_numflow_fix::stats::skewness",
            dataset: "skew",
            expected: &[],
        }
        .run(adjusted_g1),
        Check {
            function: "u_numflow_fix::stats::skewness",
            dataset: "skew_offset",
            expected: &[],
        }
        .run(adjusted_g1),
        Check {
            function: "u_numflow_fix::stats::kurtosis",
            dataset: "kurtosis",
            expected: &[],
        }
        .run(adjusted_g2),
        Check {
            function: "u_numflow_fix::stats::kurtosis",
            dataset: "kurtosis_offset",
            expected: &[],
        }
        .run(adjusted_g2),
    ];
    finish("u-numflow-fix", &results);
    for (result, bound) in results.iter().zip([
        4e-14, 2e-14, 2e-15, 5e-15, 7e-16, 7e-16, 2e-15, 5e-15, 7e-16, 7e-16,
    ]) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{} {}: {worst:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// `n^(k + 1)` times the central moments of the orders 2 to 4 of whole numbers.
fn whole_moments(x: &[i32]) -> [i128; 3] {
    let n = i128::try_from(x.len()).expect("a length");
    let sum: i128 = x.iter().map(|&v| i128::from(v)).sum();
    [2, 3, 4].map(|k| x.iter().map(|&v| (n * i128::from(v) - sum).pow(k)).sum())
}

/// Skewness and kurtosis with and without the adjustment for the size of the sample, for the same sample in units of
/// any size and at any distance from zero.
#[test]
#[expect(clippy::cast_precision_loss)]
fn moments_of_any_unit_and_offset() {
    for (n, seed) in [(4, 5), (5, 1), (20, 1), (41, 3), (3000, 2)] {
        // Whole numbers from 0 to 996 that follow no simple pattern.
        let x: Vec<i32> = (0..n)
            .map(|i| (i * i % 997 * (i % 31 + seed) + 7 * i) % 997)
            .collect();
        let [m2, m3, m4] = whole_moments(&x).map(|m| m as f64);
        let n = f64::from(n);
        let (g1, g2) = (m3 / m2.powf(1.5) * n.sqrt(), m4 / (m2 * m2) * n - 3.0);
        let big_g1 = g1 * (n * (n - 1.0)).sqrt() / (n - 2.0);
        let big_g2 = (n - 1.0) / ((n - 2.0) * (n - 3.0)) * ((n + 1.0) * g2 + 6.0);
        for (unit, offset) in [
            (1.0, 0.0),
            (1.0, 1e6),
            (1.0, -1e13),
            (1.0, 1e15),
            (1024.0, 1e7),
            (2f64.powi(-400), 0.0),
            (2f64.powi(1014), 0.0),
            (1e-320, 0.0),
        ] {
            let values: Vec<f64> = x.iter().map(|&v| (f64::from(v) + offset) * unit).collect();
            let got = [skewness_moment, kurtosis_moment, skewness, kurtosis]
                .map(|f| f(&values).expect("a spread"));
            for (got, expected) in got.into_iter().zip([g1, g2, big_g1, big_g2]) {
                // 1e-320 has three digits, but is the same for every value.
                assert!(
                    (got - expected).abs() <= 4e-15 * expected.abs().max(1.0),
                    "{n} {unit:e} {offset}: {got:e} {expected:e}"
                );
            }
        }
    }
}

/// The release gives these samples the skewness of the rounding error of their mean, or 0.
#[test]
fn samples_without_an_answer() {
    for f in [skewness_moment, kurtosis_moment, skewness, kurtosis] {
        for values in [
            [0.1; 10].as_slice(),
            &[1e300; 5],
            &[0.0; 4],
            &[1.0, 2.0],
            &[],
            &[1.0, 2.0, f64::NAN, 4.0],
            &[1.0, 2.0, 3.0, f64::INFINITY],
        ] {
            assert_eq!(f(values), None);
        }
    }
    let three = [1.0, 2.0, 4.0];
    assert!(skewness_moment(&three).is_some() && skewness(&three).is_some());
    assert!(kurtosis_moment(&three).is_none() && kurtosis(&three).is_none());
}

/// Both transforms around the lambda where they take the logarithm, and the exponential, against the first terms of
/// their series in lambda.
#[test]
fn transforms_of_a_tiny_lambda() {
    let y: [f64; 5] = [1e-300, 0.1, 1.5, 20.0, 1e300];
    for lambda in [0.0, 1e-300, 1e-26, 1e-25, 2e-25, 1e-20, 1e-17, 1e-15] {
        for lambda in [lambda, -lambda] {
            let transformed = box_cox(&y, lambda).expect("finite");
            for (&t, x) in transformed.iter().zip(y.map(f64::ln)) {
                assert!(
                    (t / (x + lambda * x * x / 2.0) - 1.0).abs() <= 4.5e-16,
                    "{lambda:e} {x}: {t:e}"
                );
            }
            let x: [f64; 5] = [-700.0, -0.5, 1e-9, 2.0, 700.0];
            let back = inverse_box_cox(&x, lambda).expect("finite");
            for (b, x) in back.into_iter().zip(x) {
                // ln(1 + lambda x) / lambda, and the exponential magnifies its rounding error by x.
                let error = (b / (x - lambda * x * x / 2.0).exp() - 1.0).abs();
                assert!(
                    error <= 2.3e-16 * (1.0 + 2.0 * x.abs()),
                    "{lambda:e} {x}: {b:e}"
                );
            }
        }
    }
}

/// The errors are those of the release.
#[test]
fn errors_of_the_transforms() {
    use TransformError::{
        InsufficientData, InvalidInverse, InvalidTransform, NonFiniteData, NonPositiveData,
    };
    assert!(matches!(
        box_cox(&[1.0], 1.0),
        Err(InsufficientData { min: 2, got: 1 })
    ));
    assert!(box_cox(&[1.0, 2.0], 1.0).is_ok());
    assert!(matches!(
        box_cox(&[1.0, f64::NAN], 1.0),
        Err(NonFiniteData { index: 1 })
    ));
    for bad in [0.0, -2.0] {
        let Err(NonPositiveData { index: 1, value }) = box_cox(&[1.0, bad], 1.0) else {
            panic!("{bad}")
        };
        assert_eq!(value.to_bits(), bad.to_bits());
    }
    for (values, lambda) in [([1.0, 1e300], 2.0), ([1.0, 2.0], f64::NAN)] {
        assert!(matches!(box_cox(&values, lambda), Err(InvalidTransform)));
    }
    for (value, lambda) in [(-3.0, 0.5), (-1.0, -1.0), (1000.0, 0.0), (1.0, f64::NAN)] {
        let result = inverse_box_cox(&[1.0, value], lambda);
        assert!(
            matches!(result, Err(InvalidInverse)),
            "{value} {lambda}: {result:?}"
        );
    }
    assert!(inverse_box_cox(&[], 1.0).expect("nothing to do").is_empty());
}
