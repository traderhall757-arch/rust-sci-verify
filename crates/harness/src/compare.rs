//! Error metric and per-point classification (rules: `docs/conventions.md`).

use crate::check::Outcome;
use crate::data::{Header, Point, Tag};

/// Relative error of `value` against the correctly rounded `reference`.
///
/// `|value - reference| / max(|reference|, f64::MIN_POSITIVE)`: plain
/// relative error, except that below the smallest normal double the error
/// is measured relative to `f64::MIN_POSITIVE`, because subnormal results
/// carry fewer than 53 significant bits. Identical values (including equal
/// infinities and two NaNs) have error 0; any other non-finite pair has
/// infinite error.
#[must_use]
#[expect(
    clippy::float_cmp,
    reason = "exact equality (0.0 == -0.0, inf == inf) is intended"
)]
pub fn rel_error(value: f64, reference: f64) -> f64 {
    if value == reference || (value.is_nan() && reference.is_nan()) {
        return 0.0;
    }
    if !value.is_finite() || !reference.is_finite() {
        return f64::INFINITY;
    }
    (value - reference).abs() / reference.abs().max(f64::MIN_POSITIVE)
}

/// Rule C's error of one array element: `|value - reference| / max(|reference|,
/// scale, f64::MIN_POSITIVE)`, so that the element passes when the error is at
/// most the tolerance T, i.e. `|v - r| <= T max(|r|, s)`. With `scale` 0 this
/// is [`rel_error`]; identical values have error 0 and any other non-finite
/// pair infinite error, as there.
#[must_use]
pub fn scaled_error(value: f64, reference: f64, scale: f64) -> f64 {
    let plain = rel_error(value, reference);
    if plain == 0.0 || plain.is_infinite() {
        return plain;
    }
    (value - reference).abs() / reference.abs().max(scale).max(f64::MIN_POSITIVE)
}

/// Per-element errors of one output, or `None` when the lengths differ (a
/// shape mismatch is wrong whatever the overlap holds). Exact outputs give 0
/// for an identical element and infinity otherwise; scaled outputs use
/// [`scaled_error`]; scalar outputs [`rel_error`].
fn element_errors(got: &[f64], point: &Point, header: &Header, name: &str) -> Option<Vec<f64>> {
    let want = &point.mpmath[name];
    if got.len() != want.len() {
        return None;
    }
    let exact = header.exact.iter().any(|n| n == name);
    let scale = point.scale.get(name);
    Some(
        got.iter()
            .zip(want)
            .enumerate()
            .map(|(i, (g, w))| match (exact, scale) {
                (true, _) => {
                    if g.to_bits() == w.to_bits() {
                        0.0
                    } else {
                        f64::INFINITY
                    }
                }
                (false, Some(s)) => scaled_error(*g, *w, s[i]),
                (false, None) => rel_error(*g, *w),
            })
            .collect(),
    )
}

/// Largest element error over all outputs; infinite if shapes differ.
fn max_error(values: &[Vec<f64>], point: &Point, header: &Header) -> f64 {
    if values.len() != header.outputs.len() {
        return f64::INFINITY;
    }
    values
        .iter()
        .zip(&header.outputs)
        .map(|(got, name)| {
            element_errors(got, point, header, name)
                .map_or(f64::INFINITY, |e| e.into_iter().fold(0.0, f64::max))
        })
        .fold(0.0, f64::max)
}

/// For the report: where the crate's values at an array point fail, per
/// failing output its length mismatch or its worst element and how many
/// elements fail (shared array rule 6 in `docs/conventions.md`). Empty when
/// nothing fails or the outcome has no values.
pub(crate) fn failing_elements(outcome: &Outcome, point: &Point, header: &Header) -> String {
    let Outcome::Value(values) = outcome else {
        return String::new();
    };
    let tolerance = header.tolerance.rel;
    let mut parts = Vec::new();
    for (got, name) in values.iter().zip(&header.outputs) {
        let want = &point.mpmath[name];
        match element_errors(got, point, header, name) {
            None => parts.push(format!(
                "{name}: {} values, expected {}",
                got.len(),
                want.len()
            )),
            Some(errors) => {
                let failing = errors.iter().filter(|e| **e > tolerance).count();
                // The first element with the largest error.
                let worst = errors
                    .iter()
                    .enumerate()
                    .rev()
                    .max_by(|a, b| a.1.total_cmp(b.1))
                    .map(|(i, _)| i);
                if let (true, Some(i)) = (failing > 0, worst) {
                    parts.push(format!(
                        "{name}[{i}] = {:e}, mpmath {:e} ({failing} of {} fail)",
                        got[i],
                        want[i],
                        want.len()
                    ));
                }
            }
        }
    }
    parts.join("; ")
}

/// How one point is judged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Verdict {
    /// Crate and SciPy both agree with mpmath within tolerance.
    Pass,
    /// Crate agrees with mpmath; SciPy does not (SciPy's problem, not a failure).
    ScipyWrong,
    /// At a pole or overflow point the crate returned an accepted value
    /// (NaN, an infinity, or an error). Documented convention, not a bug.
    Convention,
    /// mpmath was not stable across precisions; the point is not judged.
    Skipped,
    /// Crate disagrees with mpmath; SciPy agrees.
    CrateWrong,
    /// Crate and SciPy both disagree with mpmath (reviewed by hand).
    BothWrong,
}

impl Verdict {
    /// True for verdicts that count against the crate.
    #[must_use]
    pub fn is_crate_failure(self) -> bool {
        matches!(self, Self::CrateWrong | Self::BothWrong)
    }
}

/// Accepted crate values at a tagged point: an error, NaN, or an infinity
/// (for overflow, the infinity must have the true value's sign).
fn accepted_at_tag(outcome: &Outcome, point: &Point, tag: Tag) -> bool {
    let values = match outcome {
        Outcome::Error(_) => return true,
        Outcome::Panic(_) | Outcome::Timeout(_) | Outcome::Crash(_) => return false,
        Outcome::Value(v) => v,
    };
    let expected = point.mpmath.values().flatten();
    let got: Vec<f64> = values.iter().flatten().copied().collect();
    !got.is_empty()
        && got.len() == expected.clone().count()
        && got.iter().zip(expected).all(|(g, e)| {
            g.is_nan() || (g.is_infinite() && (tag == Tag::Pole || g.signum() == e.signum()))
        })
}

/// Classifies one point of a dataset with header `header`. Returns the
/// verdict and the crate's error (infinite for errors, panics and shape
/// mismatches; NaN when not judged numerically, i.e. at tagged points).
#[must_use]
pub fn classify(outcome: &Outcome, point: &Point, header: &Header) -> (Verdict, f64) {
    let tolerance = header.tolerance.rel;
    if point.tags.contains(&Tag::UnstableReference) || point.tags.contains(&Tag::NearThreshold) {
        return (Verdict::Skipped, f64::NAN);
    }
    let tag = point
        .tags
        .iter()
        .copied()
        .find(|t| matches!(t, Tag::Pole | Tag::Overflow));
    if let Some(tag) = tag {
        let ok = accepted_at_tag(outcome, point, tag);
        return (
            if ok {
                Verdict::Convention
            } else {
                Verdict::CrateWrong
            },
            f64::NAN,
        );
    }
    let crate_err = match outcome {
        Outcome::Value(v) => max_error(v, point, header),
        Outcome::Error(_) | Outcome::Panic(_) | Outcome::Timeout(_) | Outcome::Crash(_) => {
            f64::INFINITY
        }
    };
    let scipy: Vec<Vec<f64>> = header
        .outputs
        .iter()
        .map(|n| point.scipy[n].clone())
        .collect();
    let scipy_ok = max_error(&scipy, point, header) <= tolerance;
    let verdict = match (crate_err <= tolerance, scipy_ok) {
        (true, true) => Verdict::Pass,
        (true, false) => Verdict::ScipyWrong,
        (false, true) => Verdict::CrateWrong,
        (false, false) => Verdict::BothWrong,
    };
    (verdict, crate_err)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::Dataset;
    use crate::data::tests::sample;

    fn hdr() -> Header {
        Dataset::parse(&sample()).unwrap().header
    }

    #[test]
    fn rel_error_cases() {
        assert_eq!(rel_error(1.0, 1.0).to_bits(), 0);
        assert_eq!(rel_error(f64::INFINITY, f64::INFINITY).to_bits(), 0);
        assert_eq!(rel_error(f64::NAN, f64::NAN).to_bits(), 0);
        assert_eq!(rel_error(0.0, -0.0).to_bits(), 0);
        assert!(rel_error(f64::NAN, 1.0).is_infinite());
        assert!(rel_error(1.0, f64::INFINITY).is_infinite());
        assert!((rel_error(1.1, 1.0) - 0.1).abs() < 1e-15);
        assert!((rel_error(-2.0, -1.0) - 1.0).abs() < 1e-15);
        // Subnormal reference: measured against the smallest normal double.
        let r = rel_error(0.0, 1e-310);
        assert!((r - 1e-310 / f64::MIN_POSITIVE).abs() < 1e-12);
    }

    fn point(i: usize) -> Point {
        Dataset::parse(&sample()).unwrap().points[i].clone()
    }

    #[test]
    fn untagged_points() {
        let p = point(0); // mpmath 0.1, scipy 0.1
        let n = hdr();
        assert_eq!(
            classify(&Outcome::scalar(0.1), &p, &n),
            (Verdict::Pass, 0.0)
        );
        let (v, e) = classify(&Outcome::scalar(0.2), &p, &n);
        assert_eq!(v, Verdict::CrateWrong);
        assert!((e - 1.0).abs() < 1e-12);
        assert_eq!(
            classify(&Outcome::Error("e".into()), &p, &n).0,
            Verdict::CrateWrong
        );
        assert_eq!(
            classify(&Outcome::Panic("p".into()), &p, &n).0,
            Verdict::CrateWrong
        );
        let mut bad_scipy = p.clone();
        bad_scipy.scipy.insert("y".into(), vec![f64::INFINITY]);
        assert_eq!(
            classify(&Outcome::scalar(0.1), &bad_scipy, &n).0,
            Verdict::ScipyWrong
        );
        assert_eq!(
            classify(&Outcome::scalar(5.0), &bad_scipy, &n).0,
            Verdict::BothWrong
        );
        // Shape mismatches count as infinitely wrong.
        assert!(classify(&Outcome::Value(vec![]), &p, &n).1.is_infinite());
        assert!(
            classify(&Outcome::Value(vec![vec![0.1, 0.1]]), &p, &n)
                .1
                .is_infinite()
        );
    }

    #[test]
    fn overflow_accepts_only_correctly_signed_infinity_nan_or_error() {
        let p = point(1); // overflow, mpmath +inf
        let n = hdr();
        let c = |o: Outcome| classify(&o, &p, &n).0;
        assert_eq!(c(Outcome::scalar(f64::INFINITY)), Verdict::Convention);
        assert_eq!(c(Outcome::scalar(f64::NAN)), Verdict::Convention);
        assert_eq!(c(Outcome::Error("overflow".into())), Verdict::Convention);
        assert_eq!(c(Outcome::scalar(f64::NEG_INFINITY)), Verdict::CrateWrong);
        assert_eq!(c(Outcome::scalar(f64::MAX)), Verdict::CrateWrong);
        assert_eq!(c(Outcome::Panic("boom".into())), Verdict::CrateWrong);
        assert_eq!(
            c(Outcome::Timeout(std::time::Duration::from_secs(1))),
            Verdict::CrateWrong
        );
        assert_eq!(c(Outcome::Crash("c".into())), Verdict::CrateWrong);
        assert_eq!(c(Outcome::Value(vec![])), Verdict::CrateWrong);
    }

    #[test]
    fn pole_accepts_either_infinity_but_never_a_finite_value() {
        let mut p = point(1);
        p.tags = vec![Tag::Pole];
        p.mpmath.insert("y".into(), vec![f64::NAN]);
        let n = hdr();
        let c = |o: Outcome| classify(&o, &p, &n).0;
        assert_eq!(c(Outcome::scalar(f64::NEG_INFINITY)), Verdict::Convention);
        assert_eq!(c(Outcome::scalar(f64::INFINITY)), Verdict::Convention);
        // statrs gamma(-6.0) = 5.94e12 must stay a finding.
        assert_eq!(c(Outcome::scalar(5.94e12)), Verdict::CrateWrong);
    }

    #[test]
    fn unstable_reference_is_skipped() {
        let mut p = point(0);
        p.tags = vec![Tag::UnstableReference];
        let (v, e) = classify(&Outcome::scalar(9.0), &p, &hdr());
        assert_eq!(v, Verdict::Skipped);
        assert!(e.is_nan());
        assert!(!v.is_crate_failure());
        assert!(Verdict::BothWrong.is_crate_failure());
    }

    #[test]
    fn near_threshold_is_skipped() {
        let mut p = point(0);
        p.tags = vec![Tag::NearThreshold];
        let (v, e) = classify(&Outcome::scalar(9.0), &p, &hdr());
        assert_eq!(v, Verdict::Skipped);
        assert!(e.is_nan());
    }

    #[test]
    fn scaled_error_cases() {
        assert_eq!(scaled_error(1.0, 1.0, 5.0).to_bits(), 0);
        assert!(scaled_error(f64::NAN, 1.0, 5.0).is_infinite());
        assert!(scaled_error(1.0, f64::INFINITY, 5.0).is_infinite());
        // A scale larger than the reference widens the allowance.
        assert!((scaled_error(1e-10, 0.0, 1.0) - 1e-10).abs() < 1e-24);
        assert!((scaled_error(1.5, 1.0, 0.5) - 0.5).abs() < 1e-15);
        assert!((scaled_error(3.0, 1.0, 4.0) - 0.5).abs() < 1e-15);
        // Zero scale and zero reference: the smallest normal double.
        let r = scaled_error(1e-310, 0.0, 0.0);
        assert!((r - 1e-310 / f64::MIN_POSITIVE).abs() < 1e-12);
    }

    /// A dataset with an exact output `i` and a scaled output `p`.
    fn array_data() -> Dataset {
        let head = crate::data::tests::HEADER
            .replace(
                r#""outputs":["y"]"#,
                r#""outputs":["i","p"],"exact":["i"],"scale":{"p":"s"}"#,
            )
            .replace(r#""points":2"#, r#""points":1"#);
        let line = r#"{"in":{"x":[0.5]},"mpmath":{"i":[1,4],"p":[0.0,2.0]},"scipy":{"i":[1,4],"p":[0.0,2.0]},"scale":{"p":[1.0,2.0]}}"#;
        Dataset::parse(&format!("{head}\n{line}\n")).unwrap()
    }

    #[test]
    fn array_outputs_follow_rule_c() {
        let d = array_data();
        let (h, p) = (&d.header, &d.points[0]);
        let c = |i: Vec<f64>, q: Vec<f64>| classify(&Outcome::Value(vec![i, q]), p, h);
        assert_eq!(c(vec![1.0, 4.0], vec![0.0, 2.0]), (Verdict::Pass, 0.0));
        // Within T max(|r|, s): 1e-14 against scale 1 at a zero reference.
        let (v, e) = c(vec![1.0, 4.0], vec![1e-14, 2.0]);
        assert_eq!(v, Verdict::Pass);
        assert!((e - 1e-14).abs() < 1e-28);
        let (v, e) = c(vec![1.0, 4.0], vec![1e-12, 2.0]);
        assert_eq!(v, Verdict::CrateWrong);
        assert!((e - 1e-12).abs() < 1e-26);
        // Exact outputs: any difference is infinitely wrong.
        let (v, e) = c(vec![1.0, 5.0], vec![0.0, 2.0]);
        assert_eq!(v, Verdict::CrateWrong);
        assert!(e.is_infinite());
        // Shape first: a missing element or a missing output.
        assert!(c(vec![1.0], vec![0.0]).1.is_infinite());
        assert!(c(vec![1.0, 4.0, 7.0], vec![0.0, 2.0]).1.is_infinite());
        assert!(
            classify(&Outcome::Value(vec![vec![1.0, 4.0]]), p, h)
                .1
                .is_infinite()
        );
    }

    #[test]
    fn failing_elements_names_the_worst_element_and_the_count() {
        let d = array_data();
        let (h, p) = (&d.header, &d.points[0]);
        let f = |o: Outcome| failing_elements(&o, p, h);
        assert_eq!(f(Outcome::Value(vec![vec![1.0, 4.0], vec![0.0, 2.0]])), "");
        assert_eq!(
            f(Outcome::Value(vec![vec![1.0], vec![0.5, 2.0]])),
            "i: 1 values, expected 2; p[0] = 5e-1, mpmath 0e0 (1 of 2 fail)"
        );
        assert_eq!(
            f(Outcome::Value(vec![vec![2.0, 3.0], vec![0.0, 2.0]])),
            "i[0] = 2e0, mpmath 1e0 (2 of 2 fail)"
        );
        // An error equal to the tolerance passes, so nothing fails.
        assert_eq!(
            f(Outcome::Value(vec![vec![1.0, 4.0], vec![1e-13, 2.0]])),
            ""
        );
        // Within tolerance but not identical: nothing fails.
        assert_eq!(
            f(Outcome::Value(vec![vec![1.0, 4.0], vec![1e-14, 2.0]])),
            ""
        );
        assert_eq!(f(Outcome::Error("e".into())), "");
    }
}
