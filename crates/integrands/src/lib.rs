//! The integrands of the `quad`, `quad_inf` and `dblquad` datasets.
//!
//! An integration function takes a function as its input. The datasets record
//! that input as a code (`kind`) and two parameters, and every check crate
//! passes the functions below to the crate it verifies. They are the same
//! formulas as `_integrand_1d` and `_integrand_2d` in
//! `reference/rsv_reference/functions.py`, which SciPy integrates.

/// The integrand f(x) of a `quad` or `quad_inf` point with the inputs `kind`,
/// `p` and `q`.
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

/// The code as a whole number (the generator writes small ones only).
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn code(kind: f64) -> usize {
    kind as usize
}

#[cfg(test)]
mod tests {
    use super::{one_variable, two_variables};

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
    #[should_panic(expected = "no integrand of one variable has the code 9")]
    fn an_unknown_code_of_one_variable_panics() {
        let _ = one_variable(9.0, 1.0, 1.0, 1.0);
    }

    #[test]
    #[should_panic(expected = "no integrand of two variables has the code 7")]
    fn an_unknown_code_of_two_variables_panics() {
        let _ = two_variables(7.0, 1.0, 1.0, 1.0, 1.0);
    }
}
