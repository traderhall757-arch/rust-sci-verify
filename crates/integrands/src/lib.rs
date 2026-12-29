//! Functions that are inputs of a dataset: the integrands of `quad`, `quad_inf`,
//! `quad_line`, `quad_log`, `dblquad`, `trapezoid_function` and `simpson_function`, the samples of
//! `trapezoid` and `simpson` as a function, and the distributions of
//! `rv_continuous_ppf`.
//!
//! An integration function takes a function as its input. The datasets record
//! that input as a code (`kind`) and two parameters, and every check crate
//! passes the functions below to the crate it verifies. They are the same
//! formulas as `_integrand_1d` and `_integrand_2d` in
//! `reference/rsv_reference/functions.py`, which SciPy integrates.

/// The integrand f(x) of a `quad`, `quad_inf`, `trapezoid_function` or
/// `simpson_function` point with the inputs `kind`, `p` and `q`.
///
/// # Panics
///
/// If `kind` is not one of the datasets' codes 0 to 8.
#[must_use]
pub fn one_variable(kind: f64, p: f64, q: f64, x: f64) -> f64 {
    match code(kind) {
        0 => x.powf(p),
        1 => x.ln(),
        2 => (p * x).exp(),
        3 => 1.0 + (p * x).cos(),
        4 => p / (p * p + (x - q) * (x - q)),
        5 => (-((x - q) / p).powi(2)).exp() / p,
        6 => (x - q).abs(),
        7 => f64::from(u8::from(x >= q)),
        8 => (1.0 - x * x).sqrt(),
        _ => panic!("no integrand of one variable has the code {kind}"),
    }
}

/// The logarithm of the integrand of [`one_variable`], of a `quad_log` point: `_ln_integrand_1d` in
/// `functions.py`.
///
/// # Panics
///
/// If `kind` is not one of the dataset's codes 0, 2, 4 and 5.
#[must_use]
pub fn ln_one_variable(kind: f64, p: f64, q: f64, x: f64) -> f64 {
    match code(kind) {
        0 => p * x.ln(),
        2 => p * x,
        4 => p.ln() - (p * p + (x - q) * (x - q)).ln(),
        5 => -((x - q) / p).powi(2) - p.ln(),
        _ => panic!("no logarithm of an integrand has the code {kind}"),
    }
}

/// The integrand e^(-x^2) (1 + p sin^2(q x)) of a `quad_line` point.
#[must_use]
pub fn bell_curve_with_ripple(p: f64, q: f64, x: f64) -> f64 {
    (-x * x).exp() * (1.0 + p * (q * x).sin().powi(2))
}

/// The integrand f(x, y) of a `dblquad` point with the inputs `kind`, `p` and
/// `q`.
///
/// # Panics
///
/// If `kind` is not one of the dataset's codes 0 to 6.
#[must_use]
pub fn two_variables(kind: f64, p: f64, q: f64, x: f64, y: f64) -> f64 {
    match code(kind) {
        0 => x.powf(p) * y.powf(q),
        1 => (p * x * y).exp(),
        2 => 1.0 + (p * x + q * y).cos(),
        3 => (-((x - q) * (x - q) + (y - q) * (y - q)) / (p * p)).exp() / (p * p),
        4 => p / (p * p + x * x + y * y).powf(1.5),
        5 => (x - y).abs(),
        6 => 1.0 / (p + x + y),
        _ => panic!("no integrand of two variables has the code {kind}"),
    }
}

/// Equally spaced samples as a function, for crates that integrate a function on
/// equal steps and take no sampled values: the pattern `y` repeated `repeats`
/// times, `dx` apart from 0 on (the inputs of a `trapezoid` or `simpson` point).
/// A rule with [`Samples::steps`] steps from 0 to [`Samples::end`] then uses
/// every sample once.
#[derive(Debug, Clone, Copy)]
pub struct Samples<'a> {
    y: &'a [f64],
    dx: f64,
    steps: u32,
}

impl<'a> Samples<'a> {
    /// The samples of one point.
    #[must_use]
    // The datasets hold whole numbers of repeats and at most about a million samples.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    pub fn new(y: &'a [f64], repeats: f64, dx: f64) -> Self {
        let steps = (y.len() as f64 * repeats) as u32 - 1;
        Self { y, dx, steps }
    }

    /// The number of steps, one less than the number of samples.
    #[must_use]
    pub fn steps(&self) -> u32 {
        self.steps
    }

    /// The place of the last sample; the first is at 0.
    #[must_use]
    pub fn end(&self) -> f64 {
        f64::from(self.steps) * self.dx
    }

    /// The sample nearest to `x`, which a rule computes as a multiple of `dx` with
    /// rounding errors.
    #[must_use]
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    pub fn at(&self, x: f64) -> f64 {
        self.y[(x / self.dx).round() as usize % self.y.len()]
    }
}

/// A distribution of the user's own: the input `kind` and `scale` of a
/// `rv_continuous_ppf` point. The formulas are those of `_USER_DISTRIBUTIONS` in
/// `functions.py`, from which SciPy finds its quantiles.
#[derive(Debug, Clone, Copy)]
pub struct UserDistribution {
    kind: usize,
    scale: f64,
}

impl UserDistribution {
    /// The distribution of one point.
    ///
    /// # Panics
    ///
    /// If `kind` is not one of the dataset's codes 0 to 3.
    #[must_use]
    pub fn new(kind: f64, scale: f64) -> Self {
        let kind = code(kind);
        assert!(kind < 4, "no distribution has the code {kind}");
        Self { kind, scale }
    }

    /// The ends of its support.
    #[must_use]
    pub fn support(&self) -> (f64, f64) {
        let (low, high) = [
            (0.0, f64::INFINITY),
            (0.0, 1.0),
            (f64::NEG_INFINITY, f64::INFINITY),
            (1.0, f64::INFINITY),
        ][self.kind];
        (low * self.scale, high * self.scale)
    }

    /// F(x): 0 below the support and 1 above it.
    #[must_use]
    pub fn cdf(&self, x: f64) -> f64 {
        let (low, high) = self.support();
        if x <= low {
            return 0.0;
        }
        if x >= high {
            return 1.0;
        }
        let x = x / self.scale;
        match self.kind {
            0 => -(-2.0 * x).exp_m1(),
            1 => -(5.0 * (-x * x).ln_1p()).exp_m1(),
            2 => 1.0 / (1.0 + (-x).exp()),
            _ => -(-2.0 * x.ln()).exp_m1(),
        }
    }

    /// 1 - F(x), computed by itself.
    #[must_use]
    pub fn sf(&self, x: f64) -> f64 {
        let (low, high) = self.support();
        if x <= low {
            return 1.0;
        }
        if x >= high {
            return 0.0;
        }
        let x = x / self.scale;
        match self.kind {
            0 => (-2.0 * x).exp(),
            1 => (5.0 * (-x * x).ln_1p()).exp(),
            2 => 1.0 / (1.0 + x.exp()),
            _ => x.powi(-2),
        }
    }
}

/// The code as a whole number (the generator writes small ones only).
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn code(kind: f64) -> usize {
    kind as usize
}

#[cfg(test)]
mod tests {
    use super::{
        Samples, UserDistribution, bell_curve_with_ripple, ln_one_variable, one_variable,
        two_variables,
    };

    #[track_caller]
    fn close(got: f64, want: f64) {
        assert!((got - want).abs() <= 1e-15 * want.abs(), "{got} {want}");
    }

    /// Worked by hand at arguments where every operation of a formula matters.
    #[test]
    fn one_variable_values() {
        close(one_variable(0.0, 1.5, 9.0, 4.0), 8.0);
        close(one_variable(0.0, -0.5, 9.0, 0.25), 2.0);
        close(one_variable(1.0, 9.0, 9.0, 2.0), std::f64::consts::LN_2);
        close(
            one_variable(2.0, 0.5, 9.0, 2.0),
            std::f64::consts::E, // e^(0.5 x 2)
        );
        close(one_variable(3.0, std::f64::consts::PI, 9.0, 2.0), 2.0);
        close(one_variable(3.0, std::f64::consts::PI, 9.0, 1.0 / 3.0), 1.5);
        close(one_variable(4.0, 3.0, 1.0, 4.0), 3.0 / 18.0);
        close(
            one_variable(5.0, 2.0, 1.0, 3.0),
            0.5 / std::f64::consts::E, // ((3 - 1) / 2)^2 = 1
        );
        close(one_variable(5.0, 2.0, 1.0, 5.0), 0.5 * (-4f64).exp());
        close(one_variable(6.0, 9.0, 3.0, 1.0), 2.0);
        close(one_variable(6.0, 9.0, 1.0, 3.0), 2.0);
        close(one_variable(7.0, 9.0, 0.3, 0.3), 1.0);
        close(one_variable(7.0, 9.0, 0.3, 0.299), 0.0);
        close(one_variable(8.0, 9.0, 9.0, 0.6), 0.8);
    }

    #[test]
    fn logarithms_and_ripples() {
        for (kind, p, q, x) in [
            (0.0, 1.5, 9.0, 4.0),
            (2.0, 0.5, 9.0, 2.5),
            (4.0, 3.0, 1.0, 4.5),
            (5.0, 2.0, 1.0, 4.0),
        ] {
            let want = one_variable(kind, p, q, x).ln();
            assert!((ln_one_variable(kind, p, q, x) - want).abs() <= 4e-15 * want.abs());
        }
        // sin^2(0.5 x 3) next to the bell curve at 0.5.
        let ripple = 1.0 + 2.0 * 1.5f64.sin().powi(2);
        close(
            bell_curve_with_ripple(2.0, 3.0, 0.5),
            (-0.25f64).exp() * ripple,
        );
    }

    #[test]
    #[should_panic(expected = "no logarithm of an integrand has the code 3")]
    fn an_unknown_code_of_a_logarithm_panics() {
        let _ = ln_one_variable(3.0, 1.0, 1.0, 1.0);
    }

    #[test]
    fn two_variables_values() {
        close(two_variables(0.0, 2.0, 0.5, 3.0, 4.0), 18.0);
        close(two_variables(1.0, 0.5, 9.0, 2.0, 3.0), 3f64.exp());
        close(
            two_variables(2.0, 2.0, 3.0, 0.25, 0.5),
            1.0 + 2f64.cos(), // 2 / 4 + 3 / 2
        );
        close(
            two_variables(3.0, 3.0, 1.0, 4.0, 7.0),
            (-5f64).exp() / 9.0, // (9 + 36) / 9
        );
        close(two_variables(4.0, 3.0, 9.0, 6.0, 6.0), 3.0 / 729.0);
        close(two_variables(5.0, 9.0, 9.0, 1.0, 3.0), 2.0);
        close(two_variables(6.0, 0.5, 9.0, 1.0, 2.5), 0.25);
    }

    #[test]
    fn samples_as_a_function() {
        let s = Samples::new(&[3.0, 5.0, 8.0], 2.0, 0.25);
        assert_eq!(s.steps(), 5);
        close(s.end(), 1.25);
        for (x, want) in [
            (0.0, 3.0),
            (0.25, 5.0),
            (0.499_999, 8.0),
            (0.500_001, 8.0),
            (0.75, 3.0),
            (1.0, 5.0),
            (1.25, 8.0),
        ] {
            close(s.at(x), want);
        }
    }

    #[test]
    #[should_panic(expected = "no integrand of one variable has the code 9")]
    fn an_unknown_code_of_one_variable_panics() {
        let _ = one_variable(9.0, 1.0, 1.0, 1.0);
    }

    #[test]
    #[should_panic(expected = "no integrand of two variables has the code 7")]
    fn an_unknown_code_of_two_variables_panics() {
        let _ = two_variables(7.0, 1.0, 1.0, 1.0, 1.0);
    }

    /// Worked by hand; twice the scale at twice the place gives the same.
    #[test]
    fn user_distributions() {
        for (kind, x, f) in [
            (0.0, 0.5, 1.0 - (-1f64).exp()),
            (1.0, 0.5, 1.0 - 0.75f64.powi(5)),
            (2.0, 3f64.ln(), 0.75),
            (2.0, -(3f64.ln()), 0.25),
            (3.0, 4.0, 15.0 / 16.0),
        ] {
            for scale in [1.0, 2.0] {
                let d = UserDistribution::new(kind, scale);
                assert!((d.cdf(x * scale) - f).abs() < 4e-16, "{kind} {x}");
                assert!((d.sf(x * scale) - (1.0 - f)).abs() < 4e-16, "{kind} {x}");
            }
        }
        let bits = |v: (f64, f64)| (v.0.to_bits(), v.1.to_bits());
        for (kind, support, inside) in [
            (0.0, (0.0, f64::INFINITY), 1.0),
            (1.0, (0.0, 3.0), 2.0),
            (2.0, (f64::NEG_INFINITY, f64::INFINITY), 1.0),
            (3.0, (3.0, f64::INFINITY), 6.0),
        ] {
            let d = UserDistribution::new(kind, 3.0);
            assert_eq!(bits(d.support()), bits(support));
            for (x, f) in [(support.0, 0.0), (support.1, 1.0)] {
                assert_eq!(bits((d.cdf(x), d.sf(x))), bits((f, 1.0 - f)));
            }
            assert!(d.cdf(inside) > 0.0 && d.sf(inside) > 0.0);
        }
        let d = UserDistribution::new(1.0, 1.0);
        assert_eq!(
            bits((d.cdf(-1.0), d.cdf(2.0))),
            bits((0.0, 1.0)),
            "outside the support"
        );
        assert_eq!(bits((d.sf(2.0), d.sf(-1.0))), bits((0.0, 1.0)));
    }
}
