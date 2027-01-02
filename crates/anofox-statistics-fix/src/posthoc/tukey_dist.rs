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
        // The tails on the side where both are small differ by a factor of 2 or more.
        return if z < 0.5 * w {
            normal_tail(-z) - normal_tail(w - z)
        } else {
            normal_tail(z - w) - normal_tail(z)
        };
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
                let over = sum > 0.0 || direction < 0.0 || self.weight(u) == 0.0;
                if over && t <= 1e-18 * sum {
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
        let simple = (1e-17 / (1.0 + q + self.df.sqrt())).ln();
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
            x += 0.1 * slope.signum();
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

    /// The `q` with `P(Q <= q) = lower` and `P(Q > q) = upper`, both above 0.
    fn quantile(&self, lower: f64, upper: f64) -> f64 {
        let (k, df, ranges) = (self.k, self.df, self.ranges);
        // A tail of less has few digits, or none at the start.
        let least = |p: f64| p.max(1e-300);
        if lower < 0.5 {
            // The density of each value is at most 1 / sqrt(2 pi), so with m = (k - 1) ranges
            // P(Q <= q) <= k^ranges (q / sqrt(2 pi))^m E(S^m), E(S^m) <= (1 + m / df)^(m / 2).
            let m = (k - 1.0) * ranges;
            let start = (least(lower).ln() - ranges * k.ln()) / m + 0.5 * (2.0 * PI).ln()
                - 0.5 * (m / df).ln_1p();
            self.root(Self::lower, lower, start, m)
        } else {
            // One of the ranges k (k - 1) / 2 differences is beyond q: P(Q > q) is at most
            // ranges k (k - 1) P(T > q / sqrt(2)).
            let bound = least(upper) / (ranges * k * (k - 1.0));
            let w = students_t::quantile_above(bound, 1.0 - 2.0 * bound, df);
            if w > 1e200 && self.upper(f64::MAX) >= upper {
                // The quantile is above every double.
                return f64::INFINITY;
            }
            let w = w.min(f64::MAX);
            let slope = -students_t::log_slope(w, df);
            let start = (w.ln() + 0.5 * (2.0 * df).ln()).min(f64::MAX.ln());
            self.root(Self::upper, upper, start, slope)
        }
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
