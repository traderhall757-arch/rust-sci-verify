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
    // Identical values and non-finite pairs as in rel_error. Not by rel_error's
    // own result: for a finite value against a reference of 0 it divides by
    // f64::MIN_POSITIVE, which overflows to infinity once |value| > 4e-16,
    // whatever the scale.
    if !value.is_finite() || !reference.is_finite() {
        return rel_error(value, reference);
    }
    #[expect(clippy::float_cmp, reason = "identical values, as in rel_error")]
    if value == reference {
        return 0.0;
    }
    (value - reference).abs() / reference.abs().max(scale).max(f64::MIN_POSITIVE)
}

/// Rule C's error of one complex element (shared rule 2: by the modulus):
/// `|v - r| / max(|r|, scale, f64::MIN_POSITIVE)` with `|.|` the complex
/// modulus, for `value` = (re, im) and `reference` = (re, im). Identical
/// parts (equal infinities and two NaNs included) give 0; any other
/// non-finite part gives infinity.
#[must_use]
pub fn complex_error(value: (f64, f64), reference: (f64, f64), scale: f64) -> f64 {
    #[expect(clippy::float_cmp, reason = "identical parts, as in rel_error")]
    let same = |a: f64, b: f64| a == b || (a.is_nan() && b.is_nan());
    if same(value.0, reference.0) && same(value.1, reference.1) {
        return 0.0;
    }
    let finite = [value.0, value.1, reference.0, reference.1];
    if !finite.iter().all(|v| v.is_finite()) {
        return f64::INFINITY;
    }
    let size = reference.0.hypot(reference.1);
    (value.0 - reference.0).hypot(value.1 - reference.1) / size.max(scale).max(f64::MIN_POSITIVE)
}

/// Per-element errors of one output, or `None` when the lengths differ (a
/// shape mismatch is wrong whatever the overlap holds). Exact outputs give 0
/// for an identical element and infinity otherwise; complex outputs one
/// [`complex_error`] per element (two stored parts); other scaled outputs
/// use [`scaled_error`]; scalar outputs [`rel_error`].
fn element_errors(got: &[f64], point: &Point, header: &Header, name: &str) -> Option<Vec<f64>> {
    let want = &point.mpmath[name];
    if got.len() != want.len() {
        return None;
    }
    if header.is_unordered(name) {
        let got = matched(got, point, name);
        return element_errors_in_order(&got, point, header, name);
    }
    element_errors_in_order(got, point, header, name)
}

/// [`element_errors`] with `got` already in the reference's order.
fn element_errors_in_order(
    got: &[f64],
    point: &Point,
    header: &Header,
    name: &str,
) -> Option<Vec<f64>> {
    let want = &point.mpmath[name];
    if header.is_complex(name) {
        let scale = &point.scale[name];
        return Some(
            got.chunks_exact(2)
                .zip(want.chunks_exact(2))
                .zip(scale)
                .map(|((g, w), s)| complex_error((g[0], g[1]), (w[0], w[1]), *s))
                .collect(),
        );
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

/// The crate's elements of the unordered complex output `name` (equal in
/// length to mpmath's), reordered to pair element i with mpmath's element i
/// by the bottleneck matching: of all one-to-one pairings, one whose largest
/// [`complex_error`] is smallest (shared array rule 8 in
/// `docs/conventions.md`). Found by trying the distinct pair errors in
/// increasing order (binary search) with Kuhn's augmenting paths; outputs are
/// root sets of a few dozen elements at most.
fn matched(got: &[f64], point: &Point, name: &str) -> Vec<f64> {
    let want = &point.mpmath[name];
    let scale = &point.scale[name];
    let n = want.len() / 2;
    let cost: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    complex_error(
                        (got[2 * j], got[2 * j + 1]),
                        (want[2 * i], want[2 * i + 1]),
                        scale[i],
                    )
                })
                .collect()
        })
        .collect();
    let mut levels: Vec<f64> = cost.iter().flatten().copied().collect();
    levels.sort_by(f64::total_cmp);
    levels.dedup();
    // The smallest level with a perfect matching (binary search: a matching
    // at one level is one at every larger level, and the largest has one).
    let lo = levels.partition_point(|t| pairing(&cost, *t).is_none());
    let Some(owner) = levels.get(lo).and_then(|t| pairing(&cost, *t)) else {
        return got.to_vec();
    };
    // owner[j] is the reference element paired with crate element j.
    let mut out = vec![0.0; got.len()];
    for (j, i) in owner.into_iter().enumerate() {
        out[2 * i] = got[2 * j];
        out[2 * i + 1] = got[2 * j + 1];
    }
    out
}

/// A perfect matching using only pairs with `cost[i][j] <= limit`, as
/// `owner[j] = i`, or `None` if there is none.
fn pairing(cost: &[Vec<f64>], limit: f64) -> Option<Vec<usize>> {
    fn augment(
        i: usize,
        cost: &[Vec<f64>],
        limit: f64,
        seen: &mut [bool],
        owner: &mut [Option<usize>],
    ) -> bool {
        for j in 0..seen.len() {
            if cost[i][j] <= limit && !seen[j] {
                seen[j] = true;
                if owner[j].is_none_or(|k| augment(k, cost, limit, seen, owner)) {
                    owner[j] = Some(i);
                    return true;
                }
            }
        }
        false
    }
    let n = cost.len();
    let mut owner = vec![None; n];
    for i in 0..n {
        if !augment(i, cost, limit, &mut vec![false; n], &mut owner) {
            return None;
        }
    }
    owner.into_iter().collect()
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
        // Unordered outputs are shown in their matched order.
        let errors = if header.is_unordered(name) && got.len() == want.len() {
            let got = matched(got, point, name);
            let errors = element_errors_in_order(&got, point, header, name);
            (got, errors)
        } else {
            (got.clone(), element_errors(got, point, header, name))
        };
        let (got, errors) = (&errors.0, errors.1);
        match errors {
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
                    let (g, w) = if header.is_complex(name) {
                        (
                            complex_text(got[2 * i], got[2 * i + 1]),
                            complex_text(want[2 * i], want[2 * i + 1]),
                        )
                    } else {
                        (format!("{:e}", got[i]), format!("{:e}", want[i]))
                    };
                    parts.push(format!(
                        "{name}[{i}] = {g}, mpmath {w} ({failing} of {} fail)",
                        errors.len()
                    ));
                }
            }
        }
    }
    parts.join("; ")
}

/// A complex element for the report, e.g. `1e0-5e-1i`.
fn complex_text(re: f64, im: f64) -> String {
    let sign = if im.is_sign_negative() { '-' } else { '+' };
    format!("{re:e}{sign}{:e}i", im.abs())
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
    fn an_undefined_array_point_accepts_only_an_error() {
        // A whole-point pole on an array dataset: every output is empty
        // (docs/conventions.md, array rule 3).
        let line = r#"{"in":{"x":[0.5]},"mpmath":{"i":[],"p":[]},"scipy":{"i":[],"p":[]},"scale":{"p":[]},"tags":["pole"]}"#;
        let d = Dataset::parse(&crate::data::tests::array_text(line)).unwrap();
        let c = |o: Outcome| classify(&o, &d.points[0], &d.header).0;
        assert_eq!(c(Outcome::Error("too short".into())), Verdict::Convention);
        assert_eq!(c(Outcome::Value(vec![vec![], vec![]])), Verdict::CrateWrong);
        assert_eq!(
            c(Outcome::Value(vec![vec![1.0], vec![0.5]])),
            Verdict::CrateWrong
        );
        assert_eq!(c(Outcome::Panic("index".into())), Verdict::CrateWrong);
    }

    #[test]
    fn undefined_elements_accept_nan_or_an_error_but_no_finite_value() {
        // A whole-point pole whose result has a known length: one NaN per
        // element (docs/conventions.md, array rule 3).
        let line = r#"{"in":{"x":[0.5]},"mpmath":{"i":["nan","nan"],"p":["nan","nan"]},"scipy":{"i":["nan","nan"],"p":["nan","nan"]},"scale":{"p":[0.0,0.0]},"tags":["pole"]}"#;
        let d = Dataset::parse(&crate::data::tests::array_text(line)).unwrap();
        let c = |o: Outcome| classify(&o, &d.points[0], &d.header).0;
        let nan = vec![f64::NAN; 2];
        assert_eq!(
            c(Outcome::Value(vec![nan.clone(), nan.clone()])),
            Verdict::Convention
        );
        assert_eq!(c(Outcome::Error("constant".into())), Verdict::Convention);
        // One finite element, a missing element and a panic are wrong.
        assert_eq!(
            c(Outcome::Value(vec![nan.clone(), vec![f64::NAN, 1.0]])),
            Verdict::CrateWrong
        );
        assert_eq!(
            c(Outcome::Value(vec![nan, vec![f64::NAN]])),
            Verdict::CrateWrong
        );
        assert_eq!(c(Outcome::Panic("NaN".into())), Verdict::CrateWrong);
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
        // A large value against an exact 0 is judged by the scale, not by an
        // overflowing division by the smallest normal double.
        assert!((scaled_error(7e283, 0.0, 7e299) - 1e-16).abs() < 1e-30);
        assert!(scaled_error(f64::INFINITY, 0.0, 1e300).is_infinite());
        assert_eq!(scaled_error(f64::NAN, f64::NAN, 1.0).to_bits(), 0);
        assert_eq!(scaled_error(-0.0, 0.0, 1.0).to_bits(), 0);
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
    fn complex_error_cases() {
        assert_eq!(complex_error((1.0, -2.0), (1.0, -2.0), 0.0).to_bits(), 0);
        assert_eq!(
            complex_error((f64::NAN, 0.0), (f64::NAN, 0.0), 0.0).to_bits(),
            0
        );
        assert!(complex_error((f64::NAN, 0.0), (1.0, 0.0), 1.0).is_infinite());
        assert!(complex_error((1.0, 0.0), (1.0, f64::INFINITY), 1.0).is_infinite());
        // By the modulus: (3, 4) off (0, 0) is 5 against |r| = 5 or the scale.
        assert!((complex_error((3.0, 4.0), (0.0, 0.0), 10.0) - 0.5).abs() < 1e-15);
        assert!((complex_error((6.0, 8.0), (3.0, 4.0), 1.0) - 1.0).abs() < 1e-15);
        // Only the imaginary part off: still judged against |r|, not im alone.
        assert!((complex_error((1e6, 1.0), (1e6, 0.0), 0.0) - 1e-6).abs() < 1e-20);
        // Zero reference and scale: the smallest normal double.
        let r = complex_error((0.0, 1e-310), (0.0, 0.0), 0.0);
        assert!((r - 1e-310 / f64::MIN_POSITIVE).abs() < 1e-12);
    }

    #[test]
    fn complex_outputs_follow_rule_c_by_modulus() {
        // z = [3+4i, 0+1i] with scales [1, 2].
        let d = Dataset::parse(&crate::data::tests::complex_text(
            crate::data::tests::COMPLEX_POINT,
        ))
        .unwrap();
        let (h, p) = (&d.header, &d.points[0]);
        let c = |z: Vec<f64>| classify(&Outcome::Value(vec![z]), p, h);
        assert_eq!(c(vec![3.0, 4.0, 0.0, 1.0]), (Verdict::Pass, 0.0));
        // 3e-13 and 4e-13 apart: modulus 5e-13 against |r| = 5, error 1e-13.
        let (v, e) = c(vec![3.0 + 3e-13, 4.0 + 4e-13, 0.0, 1.0]);
        assert_eq!(v, Verdict::Pass);
        assert!((e - 1e-13).abs() < 1e-15);
        // Second element: 1e-13 off in each part against the scale 2.
        let (v, e) = c(vec![3.0, 4.0, 1e-13, 1.0 + 1e-13]);
        assert_eq!(v, Verdict::Pass);
        assert!((e - 2f64.sqrt() * 0.5e-13).abs() < 1e-15);
        let (v, e) = c(vec![3.0, 4.0, 1e-12, 1.0]);
        assert_eq!(v, Verdict::CrateWrong);
        assert!((e - 0.5e-12).abs() < 1e-15);
        // Shape: an element missing, or a dangling part.
        assert!(c(vec![3.0, 4.0]).1.is_infinite());
        assert!(c(vec![3.0, 4.0, 0.0]).1.is_infinite());
        let f = |z: Vec<f64>| failing_elements(&Outcome::Value(vec![z]), p, h);
        assert_eq!(
            f(vec![3.0, 4.0, 0.5, -1.0]),
            "z[1] = 5e-1-1e0i, mpmath 0e0+1e0i (1 of 2 fail)"
        );
        assert_eq!(f(vec![3.0, 4.0, 0.0]), "z: 3 values, expected 4");
        assert_eq!(f(vec![3.0, 4.0, 0.0, 1.0]), "");
    }

    #[test]
    fn unordered_outputs_are_matched_as_sets() {
        // z = {1, i, -i} with scales 1, listed by mpmath in that order.
        let point = r#"{"in":{"x":[0.5]},"mpmath":{"z":[1,0,0,1,0,-1]},"scipy":{"z":[0,-1,1,0,0,1]},"scale":{"z":[1,1,1]}}"#;
        let text = crate::data::tests::complex_text(point)
            .replace(r#""complex":["z"]"#, r#""complex":["z"],"unordered":["z"]"#);
        let d = Dataset::parse(&text).unwrap();
        let (h, p) = (&d.header, &d.points[0]);
        let c = |z: Vec<f64>| classify(&Outcome::Value(vec![z]), p, h);
        // Any order of the same set passes (SciPy's own order differs too).
        assert_eq!(c(vec![0.0, -1.0, 0.0, 1.0, 1.0, 0.0]), (Verdict::Pass, 0.0));
        let (v, e) = c(vec![0.0, 1.0 + 1e-13, 1.0, 0.0, 0.0, -1.0]);
        assert_eq!(v, Verdict::Pass);
        assert!((e - 1e-13).abs() < 1e-15);
        // One root wrong: the others pair exactly, so the error is that root's.
        let (v, e) = c(vec![0.0, 1.0, 1.0, 0.0, 0.0, -0.5]);
        assert_eq!(v, Verdict::CrateWrong);
        assert!((e - 0.5).abs() < 1e-15);
        // A root listed twice and one missing: -i must pair with something.
        let (v, e) = c(vec![1.0, 0.0, 1.0, 0.0, 0.0, 1.0]);
        assert_eq!(v, Verdict::CrateWrong);
        assert!((e - 2f64.sqrt()).abs() < 1e-15);
        assert!(c(vec![1.0, 0.0, 0.0, 1.0]).1.is_infinite());
        let f = |z: Vec<f64>| failing_elements(&Outcome::Value(vec![z]), p, h);
        assert_eq!(
            f(vec![0.0, -0.5, 1.0, 0.0, 0.0, 1.0]),
            "z[2] = 0e0-5e-1i, mpmath 0e0-1e0i (1 of 3 fail)"
        );
        assert_eq!(f(vec![0.0, -1.0, 0.0, 1.0, 1.0, 0.0]), "");
        assert_eq!(f(vec![1.0, 0.0]), "z: 2 values, expected 6");
        // A NaN element pairs with infinite error.
        assert!(c(vec![f64::NAN, 0.0, 0.0, 1.0, 0.0, -1.0]).1.is_infinite());
        // The empty set.
        let empty = r#"{"in":{"x":[0.5]},"mpmath":{"z":[]},"scipy":{"z":[]},"scale":{"z":[]}}"#;
        let text = crate::data::tests::complex_text(empty)
            .replace(r#""complex":["z"]"#, r#""complex":["z"],"unordered":["z"]"#);
        let d = Dataset::parse(&text).unwrap();
        let out = classify(&Outcome::Value(vec![vec![]]), &d.points[0], &d.header);
        assert_eq!(out, (Verdict::Pass, 0.0));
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
