//! The coefficient tables of the second patch in `fixes/puruspe/` against the formulas that define them. The last terms
//! change a result by less than a rounding error, so no check of a function can tell a wrong sign there.
//!
//! The tables are private to the fix crate, so they are read from its source text.

use std::f64::consts::{E, FRAC_2_SQRT_PI};

const LIB: &str = include_str!("../../puruspe-fix/src/lib.rs");
const BESSEL: &str = include_str!("../../puruspe-fix/src/bessel.rs");
const DAWSON: &str = include_str!("../../puruspe-fix/src/dawson.rs");
const LAMBERT: &str = include_str!("../../puruspe-fix/src/lambert.rs");

/// The numbers of `const <name>: [f64; <length>]` in `source`, from the lowest power of the argument up if `reverse`.
fn table(source: &str, name: &str, reverse: bool) -> Vec<f64> {
    let (_, rest) = source
        .split_once(&format!("const {name}: [f64; "))
        .unwrap_or_else(|| panic!("{name} not found"));
    let (length, rest) = rest.split_once("] = [").unwrap();
    let (body, _) = rest.split_once("];").unwrap();
    let mut numbers: Vec<f64> = body
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| match s {
            "FRAC_2_SQRT_PI" => FRAC_2_SQRT_PI,
            _ => s.replace('_', "").parse().unwrap(),
        })
        .collect();
    assert_eq!(numbers.len(), length.parse::<usize>().unwrap());
    if reverse {
        numbers.reverse();
    }
    numbers
}

#[track_caller]
fn close(got: f64, want: f64, tolerance: f64) {
    assert!(
        (got - want).abs() <= tolerance * want.abs(),
        "{got:e}, not {want:e}"
    );
}

/// 1 * 2 * ... * n
fn factorial(n: i32) -> f64 {
    (1..=n).map(f64::from).product()
}

/// 1 * 3 * ... * (2k + 1)
fn odd_factorial(k: i32) -> f64 {
    (0..=k).map(|i| f64::from(2 * i + 1)).product()
}

#[test]
fn erf_series_is_dlmf_7_6_1() {
    for (k, c) in (0..).zip(table(LIB, "ERF_MACLAURIN", true)) {
        let want = FRAC_2_SQRT_PI * (-1.0f64).powi(k) / (factorial(k) * f64::from(2 * k + 1));
        close(c, want, 4e-16);
    }
}

#[test]
fn dawson_tables_are_their_formulas() {
    for (k, c) in (0..).zip(table(DAWSON, "MACLAURIN", true)) {
        close(c, (-2.0f64).powi(k) / odd_factorial(k), 4e-16);
    }
    for (k, c) in (0..).zip(table(DAWSON, "DOUBLE_FACTORIALS", true)) {
        close(c, odd_factorial(k), 4e-16);
    }
    for (i, c) in (0..).zip(table(DAWSON, "WEIGHTS", false)) {
        let t = f64::from(2 * i + 1) / 4.0;
        close(c, (-t * t).exp(), 4e-16);
    }
}

#[test]
fn lambert_w_series_are_dlmf_4_13_5_and_4_13_6() {
    for (n, c) in (1..).zip(table(LAMBERT, "MACLAURIN", true)) {
        close(c, f64::from(-n).powi(n - 1) / factorial(n), 1e-15);
    }
    // w = sum of mu_k p^k with the recurrence of Corless and others (1996), (4.23) and (4.24)
    let got = table(LAMBERT, "BRANCH_POINT", true);
    let (mut mu, mut alpha) = (vec![-1.0, 1.0], vec![2.0, -1.0]);
    for k in 2..got.len() {
        let order = k as f64;
        let a: f64 = (2..k).map(|j| mu[j] * mu[k + 1 - j]).sum();
        alpha.push(a);
        mu.push(
            (order - 1.0) / (order + 1.0) * (mu[k - 2] / 2.0 + alpha[k - 2] / 4.0)
                - a / 2.0
                - mu[k - 1] / (order + 1.0),
        );
    }
    for (c, want) in got.into_iter().zip(mu) {
        close(c, want, 1e-12);
    }
}

/// 1/e and e as the sums of two doubles: the second parts from exact products.
#[test]
fn e_and_its_inverse_in_two_parts() {
    let value = |name: &str| -> f64 {
        let (_, rest) = LAMBERT
            .split_once(&format!("const {name}: f64 = "))
            .unwrap();
        rest.split_once(';').unwrap().0.parse().unwrap()
    };
    let (high, low, e_low) = (value("NEG_INV_E"), value("NEG_INV_E_REST"), value("E_REST"));
    close(high, -(-1.0f64).exp(), 2e-16);
    // e = 2.71828182845904523536028747135266250
    close(e_low, 1.445_646_891_729_250_2e-16, 1e-15);
    // (high + low) (E + e_low) = -1
    let rest = high.mul_add(E, 1.0) + high * e_low;
    close(low, -rest / E, 1e-14);
}

/// The Chebyshev coefficients of Temme's Gamma_1 and Gamma_2 (J. Comput. Phys. 19 (1975) 324-337), in 8 mu^2 - 1 for
/// |mu| <= 1/2, computed by mpmath at 50 digits. The release has fewer digits of the smaller ones.
#[test]
fn bessel_gamma_functions_are_temme_s() {
    let want = [
        -1.142_022_680_371_167_8,
        0.006_516_511_267_073_688,
        0.000_308_709_017_308_536_8,
        -3.470_626_964_904_318e-6,
        6.943_766_448_667_45e-9,
        3.677_953_988_574_41e-11,
        -1.356_395_102_366_425e-13,
        1.843_740_587_300_905_3,
        -0.076_852_840_844_786_67,
        0.001_271_927_136_654_562_3,
        -4.971_736_704_195_74e-6,
        -3.312_611_976_818_085e-8,
        2.423_095_790_048_27e-10,
        -1.702_377_664_251_273e-13,
        -1.494_366_706_516_9e-15,
    ];
    let got = [table(BESSEL, "C1", false), table(BESSEL, "C2", false)].concat();
    assert_eq!(got.len(), want.len());
    for (c, want) in got.into_iter().zip(want) {
        assert!((c - want).abs() <= 5e-16, "{c:e}, not {want:e}");
        close(c, want, 4e-3);
    }
}
