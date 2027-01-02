//! Studentized range distribution: the distribution function and the quantiles that R calls
//! `ptukey` and `qtukey`, which Tukey's test uses.
//!
//! The double integral of the distribution is taken by the trapezoidal rule, which converges
//! faster than any power of the step for integrands that are analytic and fall off on both sides
//! (Trefethen and Weideman, SIAM Review 56 (2014) 385-458). Each tail has an integral of its own, so
//! that a small one keeps its digits. R's algorithm (AS 190, Copenhaver and Holland 1988) is off by
//! up to 1e-3 for few degrees of freedom and forms the upper tail as 1 minus the lower one.

use crate::utils::dist::normal_tail;
use crate::utils::students_t;
use std::f64::consts::{FRAC_1_PI, FRAC_1_SQRT_2, FRAC_2_SQRT_PI, PI};

/// The positive nodes and the weights of the Gauss-Legendre rule with 12 points on [-1, 1].
const LEGENDRE: [(f64, f64); 6] = [
    (0.125_233_408_511_468_9, 0.249_147_045_813_402_8),
    (0.367_831_498_998_180_2, 0.233_492_536_538_354_8),
    (0.587_317_954_286_617_4, 0.203_167_426_723_065_9),
    (0.769_902_674_194_304_7, 0.160_078_328_543_346_2),
    (0.904_117_256_370_474_9, 0.106_939_325_995_318_43),
    (0.981_560_634_246_719_3, 0.047_175_336_386_511_83),
];

/// The standard normal density.
fn normal_density(z: f64) -> f64 {
    0.5 * FRAC_1_SQRT_2 * FRAC_2_SQRT_PI * (-0.5 * z * z).exp()
}

/// `P(z - w < Z < z)` for a standard normal `Z`.
fn normal_between(z: f64, w: f64) -> f64 {
    if w >= 1.0 {
        return normal_tail(z - w) - normal_tail(z);
    }
    let half = 0.5 * w;
    let m = z - half;
    let pairs = LEGENDRE.iter().map(|(node, weight)| {
        weight * (normal_density(m - half * node) + normal_density(m + half * node))
    });
    half * pairs.sum::<f64>()
}

/// The step of the trapezoidal rule over the largest of `k` standard normal values, and the number of
/// steps on each side of the middle, beyond which nothing matters. The rule has an error of about
/// `exp(-2 pi^2 / (k h^2))` for the two integrals below, which is less than 1e-17 for this step `h`.
fn range_steps(k: f64) -> (f64, i32) {
    let step = 0.7 / k.sqrt();
    (step, (9.0 / step) as i32)
}

/// `P(W <= w)` for the range `W` of `k` standard normal values: their largest is `z`, with the density
/// `k phi(z)`, and the others lie between `z - w` and `z`.
fn range_below(w: f64, k: f64) -> f64 {
    let (step, last) = range_steps(k);
    let terms = (-last..=last).map(|i| {
        let z = step * f64::from(i);
        normal_density(z) * normal_between(z, w).powf(k - 1.0)
    });
    k * step * terms.sum::<f64>()
}

/// `P(W > w)`: the largest value is `z`, and not all of the others lie above `z - w`, for which
/// `Phi(z)^(k - 1)` turns into the difference to `(Phi(z) - Phi(z - w))^(k - 1)`, formed without
/// cancellation. Where it matters, `z` is not far from `w / 2`.
fn range_above(w: f64, k: f64) -> f64 {
    let (step, last) = range_steps(k);
    let terms = (-last..=last).map(|i| {
        let d = step * f64::from(i);
        let z = 0.5 * w + d;
        let (below, beyond) = (normal_tail(-z), normal_tail(0.5 * w - d));
        let others = -((k - 1.0) * (-beyond / below).ln_1p()).exp_m1();
        normal_density(z) * below.powf(k - 1.0) * others
    });
    k * step * terms.sum::<f64>()
}

/// `exp(v) - 1 - v`.
fn exp_deficit(v: f64) -> f64 {
    if v.abs() > 0.5 {
        return v.exp_m1() - v;
    }
    let (mut term, mut sum) = (v, 0.0);
    for n in 2..18 {
        term *= v / f64::from(n);
        sum += term;
    }
    sum
}

/// Studentized ranges: the largest of `ranges` independent ranges of `k` standard normal values, over
/// a common `S = sqrt(chi^2 / df)`.
struct StudentizedRange {
    k: f64,
    df: f64,
    ranges: f64,
    /// The density of `ln S` at 0, where it is largest, times `step`.
    peak: f64,
    /// The step of the trapezoidal rule over `ln S`.
    step: f64,
}

impl StudentizedRange {
    /// For `k >= 2`, `df > 0` and `ranges >= 1`.
    fn new(k: f64, df: f64, ranges: f64) -> Self {
        // So many degrees of freedom are infinitely many, to far more digits than a double has.
        let df = df.min(1e30);
        let step = (0.4 / (df + k * ranges).sqrt()).min(0.1);
        // The density is 2 a^a exp(-a) / Gamma(a) with a = df / 2, and the quotient is
        // sqrt(a / (2 pi)) exp(-d(a)), with Stirling's series for d(a) from a = 15 on (DLMF 5.11.1).
        let start = 0.5 * df;
        let steps = (16.0 - start).max(0.0).floor();
        let ln = (0..steps as i32).map(|i| {
            let a = start + f64::from(i);
            1.0 - (a + 0.5) * (1.0 / a).ln_1p()
        });
        let (a, ln) = (start + steps, ln.sum::<f64>());
        let s = 1.0 / (a * a);
        let series = 1.0 / 12.0
            - s * (1.0 / 360.0 - s * (1.0 / 1260.0 - s * (1.0 / 1680.0 - s * (1.0 / 1188.0))));
        let peak = (df * FRAC_1_PI).sqrt() * (ln - series / a).exp() * step;
        StudentizedRange {
            k,
            df,
            ranges,
            peak,
            step,
        }
    }

    /// The density of `ln S` at `u`, times the step.
    fn weight(&self, u: f64) -> f64 {
        self.peak * (-0.5 * self.df * exp_deficit(2.0 * u)).exp()
    }

    /// The sum of `term(u)` over steps from `start` outwards until the terms are negligible, for
    /// terms with one peak. Below `simple` they fall as `exp(df u)`, and their sum is that of a
    /// geometric series, which would take long for few degrees of freedom.
    fn sum_outwards(&self, start: f64, simple: f64, term: impl Fn(f64) -> f64) -> f64 {
        let mut sum = term(start);
        for direction in [1.0, -1.0] {
            for i in 1..10_000 {
                let u = start + direction * self.step * f64::from(i);
                let t = term(u);
                if u < simple {
                    sum -= t / (-self.df * self.step).exp_m1();
                    break;
                }
                sum += t;
                // On the way up from the start the first terms can be too small for a double.
                if t <= 1e-18 * sum && (sum > 0.0 || self.weight(u) == 0.0) {
                    break;
                }
            }
        }
        sum
    }

    /// `P(Q <= q)` for `q > 0`.
    fn lower(&self, q: f64) -> f64 {
        let sum = self.sum_outwards(0.0, f64::NEG_INFINITY, |u| {
            self.weight(u) * range_below(q * u.exp(), self.k).powf(self.ranges)
        });
        sum.min(1.0)
    }

    /// `P(Q > q)` for `q > 0`.
    fn upper(&self, q: f64) -> f64 {
        if q > 1e100 {
            // Here the tail is a power of q, to far more digits than a double has.
            return self.upper(1e100) * (1e100 / q).powf(self.df);
        }
        // The peak of the density times exp(-(q s)^2 / 4).
        let start = -0.5 * (0.5 * q * q / self.df).ln_1p();
        // All ranges are longer than q s, and df s^2 is negligible.
        let simple = (1e-17 / q.max(self.df.sqrt()).max(1.0)).ln();
        let sum = self.sum_outwards(start, simple, |u| {
            // For a short range the sum can be 1 and a rounding error.
            let above = range_above(q * u.exp(), self.k).min(1.0);
            -self.weight(u) * (self.ranges * (-above).ln_1p()).exp_m1()
        });
        sum.min(1.0)
    }

    /// The root `q = exp(x)` of `ln(tail(q) / p)` by the secant method, from a start `x` with a tail
    /// below `p` and a `slope` at least as steep as the function's from there to the root. The
    /// function is concave, so the iterates approach the root from one side.
    fn root(&self, tail: impl Fn(&Self, f64) -> f64, p: f64, start: f64, slope: f64) -> f64 {
        // A tail below the smallest double is taken for that.
        let value = |x: f64| (tail(self, x.exp()).max(f64::from_bits(1)) / p).ln();
        let mut x = start;
        while tail(self, x.exp()) == 0.0 {
            x += 0.1_f64.copysign(slope);
        }
        let mut f = value(x);
        let mut step = -f / slope;
        for _ in 0..100 {
            x += step;
            // The next step would be of the order of the product of the last two.
            if step.abs() <= 1e-9 {
                break;
            }
            let last = f;
            f = value(x);
            if f == last {
                // The tail is so small that it has no more digits.
                break;
            }
            step *= -f / (f - last);
        }
        x.exp()
    }

    /// For [`Self::root`]: a start, `ln q`, where `P(Q <= q)` is at most `p`, and a slope.
    fn lower_start(&self, p: f64) -> (f64, f64) {
        // The density of each value is at most 1 / sqrt(2 pi), so with m = (k - 1) ranges
        // P(Q <= q) <= k^ranges (q / sqrt(2 pi))^m E(S^m), E(S^m) <= (1 + m / df)^(m / 2).
        let m = (self.k - 1.0) * self.ranges;
        let start = (p.ln() - self.ranges * self.k.ln()) / m + 0.5 * (2.0 * PI).ln()
            - 0.5 * (m / self.df).ln_1p();
        (start, m)
    }

    /// For [`Self::root`]: a start, `ln q`, where `P(Q > q)` is at most `p`, and a slope.
    fn upper_start(&self, p: f64) -> (f64, f64) {
        // One of the ranges k (k - 1) / 2 differences is beyond q: P(Q > q) is at most
        // ranges k (k - 1) P(T > q / sqrt(2)). The middle is only needed if it is below 1/2.
        let bound = p / (self.ranges * self.k * (self.k - 1.0));
        let w = students_t::quantile_above(bound, 1.0, self.df).min(f64::MAX);
        let start = (w.ln() + 0.5 * (2.0 * self.df).ln()).min(f64::MAX.ln());
        (start, -students_t::log_slope(w, self.df))
    }

    /// The `q` with `P(Q <= q) = lower` and `P(Q > q) = upper`, both above 0.
    fn quantile(&self, lower: f64, upper: f64) -> f64 {
        // A tail of less has few digits, or none at the start.
        let least = 1e-300;
        if lower < 0.5 {
            let (start, slope) = self.lower_start(lower.max(least));
            return self.root(Self::lower, lower, start, slope);
        }
        if self.upper(f64::MAX) >= upper {
            // The quantile is above every double.
            return f64::INFINITY;
        }
        let (start, slope) = self.upper_start(upper.max(least));
        self.root(Self::upper, upper, start, slope)
    }
}

/// Whether the parameters are those of a distribution; false for a NaN.
fn valid(nmeans: f64, df: f64, nranges: f64) -> bool {
    df > 0.0 && nranges >= 1.0 && nmeans >= 2.0
}

/// Distribution function of the studentized range statistic for `nmeans` means, `df` error degrees
/// of freedom and `nranges` ranges (1 for Tukey's test), as R's
/// `ptukey(q, nmeans, df, nranges = 1, lower.tail)`.
///
/// Returns NaN for NaN arguments or invalid parameters (`df <= 0`, `nranges < 1`, `nmeans < 2`; R
/// gives NaN for `df < 2`). Each tail has 12 digits or more, however small it is. R's values differ: by
/// up to 1e-10 for most arguments, and by up to 1e-3 for few degrees of freedom or more than 25,000.
pub fn ptukey(q: f64, nmeans: f64, df: f64, nranges: f64, lower_tail: bool) -> f64 {
    if q.is_nan() || !valid(nmeans, df, nranges) {
        return f64::NAN;
    }
    if q <= 0.0 {
        return if lower_tail { 0.0 } else { 1.0 };
    }
    if q == f64::INFINITY {
        return if lower_tail { 1.0 } else { 0.0 };
    }
    let distribution = StudentizedRange::new(nmeans, df, nranges);
    if lower_tail {
        distribution.lower(q)
    } else {
        distribution.upper(q)
    }
}

/// Quantile function of the studentized range statistic, as R's
/// `qtukey(p, nmeans, df, nranges = 1, lower.tail)`.
///
/// Returns NaN for `p` outside [0, 1] and where [`ptukey`] does. The quantile has 12 digits or more.
/// R's search stops once two iterates differ by less than 1e-4, so its values differ by up to about
/// that, and by more in the tails.
pub fn qtukey(p: f64, nmeans: f64, df: f64, nranges: f64, lower_tail: bool) -> f64 {
    if !(0.0..=1.0).contains(&p) || !valid(nmeans, df, nranges) {
        return f64::NAN;
    }
    let (lower, upper) = if lower_tail {
        (p, 1.0 - p)
    } else {
        (1.0 - p, p)
    };
    if lower == 0.0 {
        return 0.0;
    }
    if upper == 0.0 {
        return f64::INFINITY;
    }
    StudentizedRange::new(nmeans, df, nranges).quantile(lower, upper)
}

#[cfg(test)]
mod tests {
    use super::*;
    use statrs::function::gamma::ln_gamma;
    use std::f64::consts::SQRT_2;

    fn assert_close(got: f64, want: f64, limit: f64) {
        assert!((got / want - 1.0).abs() < limit, "{got} vs {want}");
    }

    #[test]
    fn boundaries() {
        assert_eq!(ptukey(0.0, 3.0, 10.0, 1.0, true), 0.0);
        assert_eq!(ptukey(-1.0, 3.0, 10.0, 1.0, false), 1.0);
        assert_eq!(ptukey(f64::INFINITY, 3.0, 10.0, 1.0, true), 1.0);
        assert_eq!(ptukey(f64::INFINITY, 3.0, 10.0, 1.0, false), 0.0);
        assert!(ptukey(1.0, 1.0, 10.0, 1.0, true).is_nan());
        assert!(ptukey(1.0, 3.0, 0.0, 1.0, true).is_nan());
        assert!(ptukey(1.0, 3.0, 10.0, 0.5, true).is_nan());
        assert!(ptukey(f64::NAN, 3.0, 10.0, 1.0, true).is_nan());
        assert_eq!(qtukey(0.0, 3.0, 10.0, 1.0, true), 0.0);
        assert_eq!(qtukey(1.0, 3.0, 10.0, 1.0, true), f64::INFINITY);
        assert_eq!(qtukey(0.0, 3.0, 10.0, 1.0, false), f64::INFINITY);
        assert!(qtukey(1.5, 3.0, 10.0, 1.0, true).is_nan());
        assert!(qtukey(0.5, 3.0, -1.0, 1.0, true).is_nan());
    }

    /// The upper tail, by mpmath's double integral.
    #[test]
    fn upper_tail_matches_mpmath() {
        for (q, k, df, want) in [
            (0.5, 3.0, 1.0, 0.937_516_856_735_190_3),
            (1e4, 3.0, 1.0, 1.350_474_461_856_31e-4),
            (3.5, 3.0, 2.0, 0.229_471_520_693_982_9),
            (3.5, 3.0, 10.0, 0.077_103_310_838_411_82),
            (1e4, 3.0, 10.0, 2.169_093_713_201_257_4e-34),
            (4.0, 10.0, 10.0, 0.242_639_305_735_425_44),
        ] {
            assert_close(ptukey(q, k, df, 1.0, false), want, 1e-12);
            assert!((ptukey(q, k, df, 1.0, true) + want - 1.0).abs() < 1e-13);
        }
    }

    /// The range of two values is the absolute difference, so Q / sqrt(2) is |T|.
    #[test]
    fn two_means_are_a_t_test() {
        for (q, df) in [
            (3.0, 1e-3),
            (3.0, 0.5),
            (30.0, 25.0),
            (3.0, 1e6),
            (0.1, 7.0),
        ] {
            let want = 2.0 * students_t::tail(q / SQRT_2, df);
            assert_close(ptukey(q, 2.0, df, 1.0, false), want, 1e-12);
        }
    }

    #[test]
    fn ranges_of_known_scale_are_independent() {
        let one = ptukey(3.0, 4.0, f64::INFINITY, 1.0, true);
        let three = ptukey(3.0, 4.0, f64::INFINITY, 3.0, true);
        assert_close(three, one.powi(3), 1e-12);
    }

    /// The quantiles of mpmath's double integral.
    #[test]
    fn quantiles_match_mpmath() {
        for (p, k, df, want) in [
            (1e-10, 3.0, 1.0, 1.904_625_613_871_856_6e-5),
            (0.1, 3.0, 2.0, 0.635_117_253_947_623_4),
            (0.95, 3.0, 2.0, 8.330_782_645_637_049),
            (0.95, 3.0, 10.0, 3.876_776_750_013_181),
            (0.999, 10.0, 10.0, 9.769_132_929_828_716),
        ] {
            assert_close(qtukey(p, k, df, 1.0, true), want, 1e-12);
        }
        // Where the integrand is too small for a double at s = 1.
        let p = ptukey(0.9, 1000.0, 5.0, 1.0, true);
        assert_close(p, 4.779_792_445_451e-34, 1e-12);
        let q = qtukey(1e-200, 5.0, 20.0, 2.0, false);
        assert_close(ptukey(q, 5.0, 20.0, 2.0, false), 1e-200, 1e-11);
        // Next to the largest double, and beyond it: q = 2 sqrt(2) / (pi p).
        for p in [1e-200, 1e-300, 1e-308, 5.1e-309] {
            let want = 2.0 * SQRT_2 * FRAC_1_PI / p;
            assert_close(qtukey(p, 2.0, 1.0, 1.0, false), want, 1e-12);
        }
        assert_eq!(qtukey(5e-309, 2.0, 1.0, 1.0, false), f64::INFINITY);
    }
    /// For a small q, P(Q <= q) is (sqrt(k) (q / sqrt(2 pi))^(k - 1))^ranges E(S^m), m = (k - 1) ranges, so the
    /// start is a known factor below the quantile.
    #[test]
    fn start_of_a_low_quantile() {
        for (k, ranges) in [(2.0, 1.0), (5.0, 1.0), (4.0, 3.0)] {
            for df in [2.0, 20.0, 1e6] {
                let d = StudentizedRange::new(k, df, ranges);
                let m = (k - 1.0) * ranges;
                // E(S^m) = (2 / df)^(m / 2) Gamma((df + m) / 2) / Gamma(df / 2)
                let moment =
                    0.5 * m * (2.0 / df).ln() + ln_gamma(0.5 * (df + m)) - ln_gamma(0.5 * df);
                let want = (0.5 * ranges * k.ln() - moment) / m + 0.5 * (m / df).ln_1p();
                let (start, slope) = d.lower_start(1e-120);
                let got = d.quantile(1e-120, 1.0).ln() - start;
                assert!(
                    (got - want).abs() < 1e-9,
                    "{k} {ranges} {df}: {got} vs {want}"
                );
                assert_eq!(slope, m);
            }
        }
    }

    /// For one range of two values the start of a high quantile is the quantile, and for more it is above.
    #[test]
    fn start_of_a_high_quantile() {
        for df in [0.5, 20.0, 1e6] {
            for p in [1e-100, 1e-10, 1e-3, 0.4] {
                let d = StudentizedRange::new(2.0, df, 1.0);
                let start = d.upper_start(p).0;
                assert!((start - d.quantile(1.0 - p, p).ln()).abs() < 1e-11);
                if p < 1e-3 {
                    continue;
                }
                let d = StudentizedRange::new(5.0, df, 3.0);
                let (start, slope) = d.upper_start(p);
                let (root, tail) = (d.quantile(1.0 - p, p).ln(), d.upper(start.exp()));
                assert!(start > root && tail < p);
                // As steep as from there to the root.
                assert!((p / tail).ln() / (root - start) >= slope * (1.0 + 1e-9));
            }
        }
    }
}
