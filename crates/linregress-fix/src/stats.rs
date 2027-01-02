//! The tails of Student's t distribution.

use std::f64::consts::{FRAC_1_PI, FRAC_2_SQRT_PI, PI};

/// The coefficients `p_n`, `n = 1, 2, ...`, of the expansion in [`students_t_two_tails`]:
/// `p_n = -1 / (2 (2n + 1)!) + (1 / n) sum_(m=1)^(n-1) (m / 2 - n) p_(n-m) / (2m + 1)!`, `p_0 = 1`.
const TAIL_COEFFICIENTS: [f64; 8] = [
    -8.333_333_333_333_333e-2,
    6.25e-3,
    -5.042_989_417_989_418e-4,
    4.343_722_442_680_776e-5,
    -3.896_385_732_323_232e-6,
    3.583_335_463_450_790_8e-7,
    -3.349_747_072_060_578e-8,
    3.167_585_434_316_114_8e-9,
];

/// `exp(-t^2)` at `t = 1/4, 3/4, 5/4, ...`
const GAUSSIAN: [f64; 13] = [
    0.9394130628134758,
    0.569782824730923,
    0.2096113871510978,
    0.04677062238395898,
    0.006329715427485747,
    0.0005195746821548384,
    2.586810022265412e-05,
    7.811489408304491e-07,
    1.4307241918567688e-08,
    1.5893910094516368e-10,
    1.0709232382508077e-12,
    4.37661850287085e-15,
    1.0848552640429378e-17,
];

/// `erfc(sqrt(u))` for `u >= 0`, as
/// `erfc(x) = (x / pi) exp(-x^2) * integral over the line of exp(-t^2) / (t^2 + x^2) dt`
/// by the midpoint rule with step `h = 1/2`, whose only error of a size that matters is the residue
/// at `t = i x`, `2 / (1 + exp(2 pi x / h))`, as long as `x < pi / h` (Chiarella and Reichel, Math.
/// Comp. 22 (1968) 137-143; Hunter and Regan, Math. Comp. 26 (1972) 539-541).
fn erfc_of_root(u: f64) -> f64 {
    let x = u.sqrt();
    let sum: f64 = GAUSSIAN
        .iter()
        .zip(0..)
        .map(|(g, i)| {
            let t = 0.5 * f64::from(i) + 0.25;
            g / (t * t + u)
        })
        .sum();
    let residue = if x < 2.0 * PI {
        2.0 / (1.0 + (4.0 * PI * x).exp())
    } else {
        0.0
    };
    x * FRAC_1_PI * (-u).exp() * sum + residue
}

/// `Gamma(a + 1/2) / (Gamma(a) sqrt(a - 1/4))` for `a >= 15`, by its expansion in
/// `1 / (a - 1/4)^2` (DLMF 5.11.14).
fn gamma_ratio(a: f64) -> f64 {
    let s = 1.0 / ((a - 0.25) * (a - 0.25));
    1.0 + s
        * (1.0 / 64.0
            + s * (-19.0 / 8192.0
                + s * (631.0 / 524_288.0
                    + s * (-174_317.0 / 134_217_728.0 + s * (20_491_783.0 / 8_589_934_592.0)))))
}

/// `ln(1 + w^2)` for `w >= 0`, also where the square is no double.
fn log_square(w: f64) -> f64 {
    if w > 1e9 {
        2.0 * w.ln()
    } else {
        (w * w).ln_1p()
    }
}

/// `P(|T| > w sqrt(df))` for a `T` with Student's t distribution with `df` degrees of freedom and
/// `w >= 0`, the regularized incomplete beta function `I_x(a, 1/2)`, `a = df / 2`, `x = 1 / (1 + w^2)`.
///
/// `I_x(a, 1/2) = I_x(a + n, 1/2) + sum_(k=0)^(n-1) T_k` with positive terms
/// `T_0 = x^a sqrt(1 - x) / (a B(a, 1/2))`, `T_(k+1) = T_k x (a + k + 1/2) / (a + k + 1)`
/// (DLMF 8.17.20) raises the first parameter to 15 or more. There the expansion for large `a` of
/// DiDonato and Morris (ACM Trans. Math. Softw. 18 (1992) 360-373, section 9), with
/// `b = 1/2`, `s = a - 1/4` and `u = -s ln x`, is
///
/// `I_x(a, 1/2) = Gamma(a + 1/2) / (Gamma(a) sqrt(s)) sum_(n>=0) p_n J_n`, `p_0 = 1`,
///
/// `J_0 = erfc(sqrt(u))` and
/// `J_n = ((2n - 3/2) (2n - 1/2) J_(n-1) + (u + 2n - 1/2) sqrt(u / pi) exp(-u) (ln(x) / 2)^(2n - 2)) / (4 s^2)`.
/// Nothing cancels in any of these, so small tails keep their digits, and the cost does not grow
/// with `df`. For `x < 1/2` the sum runs on until its terms are negligible, and is all of the tail.
pub(crate) fn students_t_two_tails(w: f64, df: f64) -> f64 {
    if w == 0.0 {
        return 1.0;
    }
    // -ln x, and sqrt(1 - x).
    let log = log_square(w);
    let root = if w > 1e9 {
        1.0
    } else {
        w / (1.0 + w * w).sqrt()
    };
    let x = (-log).exp();
    let start = df / 2.0;
    let mut a = start;
    // Terms relative to T_0, and Gamma(a + 1/2) / Gamma(a) relative to its value at the end.
    let (mut term, mut sum, mut gamma) = (1.0, 0.0, 1.0);
    // At most 15 terms bring a to 15, and 57 halvings a term below 1e-17.
    for _ in 0..100 {
        if a >= 15.0 && (x >= 0.5 || term <= 1e-17 * sum) {
            break;
        }
        sum += term;
        term *= x * (a + 0.5) / (a + 1.0);
        gamma *= a / (a + 0.5);
        a += 1.0;
    }
    let s = a - 0.25;
    let ratio = gamma_ratio(a);
    let first = gamma * ratio * s.sqrt() * (0.5 * FRAC_2_SQRT_PI) * root / start;
    let near = first * sum * (-start * log).exp();
    if x < 0.5 {
        return near;
    }

    let u = s * log;
    let h = (u * FRAC_1_PI).sqrt() * (-u).exp();
    let erfc = erfc_of_root(u);
    let (mut j, mut power, mut series) = (erfc, h, 0.0);
    for (n, p) in TAIL_COEFFICIENTS.iter().enumerate() {
        let m = 2.0 * n as f64 + 0.5;
        j = (m * (m + 1.0) * j + (u + m + 1.0) * power) / (4.0 * s * s);
        power *= 0.25 * log * log;
        series += p * j;
    }
    near + ratio * (erfc + series)
}
