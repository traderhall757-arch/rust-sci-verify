//! The functions of the second patch in `fixes/puruspe/`, on the datasets of their puruspe originals.

use harness::{Check, FunctionResult, Outcome, Point};
use puruspe_fix as fix;

/// The result of a check, with the bound on its worst relative error.
fn check(check: Check, bound: f64, f: impl Fn(&Point) -> Outcome) -> (FunctionResult, f64) {
    (check.run(f), bound)
}

fn parts(w: (f64, f64)) -> Outcome {
    Outcome::Value(vec![vec![w.0], vec![w.1]])
}

/// One scalar input named `name`.
fn at(name: &'static str, f: fn(f64) -> f64) -> impl Fn(&Point) -> Outcome {
    move |p| Outcome::scalar(f(p.scalar(name)))
}

/// An order n and an argument.
fn whole(f: fn(u32, f64) -> f64) -> impl Fn(&Point) -> Outcome {
    move |p| Outcome::scalar(f(p.scalar("nu") as u32, p.scalar("x")))
}

/// An order nu and an argument; `f` takes one of the two or four results.
fn real(f: fn(f64, f64) -> f64) -> impl Fn(&Point) -> Outcome {
    move |p| Outcome::scalar(f(p.scalar("nu"), p.scalar("x")))
}

/// One complex number.
fn complex(w: (f64, f64)) -> Outcome {
    Outcome::Value(vec![vec![w.0, w.1]])
}

fn lambert_w(p: &Point) -> (f64, f64) {
    fix::lambert_w(p.scalar("k") as i32, p.scalar("x"), p.scalar("y"))
}

/// Every function of the second patch on every dataset, with the bound on its worst relative error: the
/// verified accuracy documented in `puruspe_fix`, rounded up.
pub(crate) fn second_patch() -> Vec<(FunctionResult, f64)> {
    vec![
        check(
            Check {
                function: "puruspe_fix::beta",
                dataset: "beta",
                expected: &[],
            },
            3e-15,
            |p| Outcome::scalar(fix::beta(p.scalar("a"), p.scalar("b"))),
        ),
        check(
            Check {
                function: "puruspe_fix::erf",
                dataset: "erf",
                expected: &[],
            },
            3e-16,
            at("x", fix::erf),
        ),
        check(
            Check {
                function: "puruspe_fix::inverf",
                dataset: "erfinv",
                expected: &[],
            },
            5e-16,
            at("p", fix::inverf),
        ),
        check(
            Check {
                function: "puruspe_fix::inverfc",
                dataset: "norm_ppf",
                expected: &[],
            },
            1e-15,
            at("p", |p| -std::f64::consts::SQRT_2 * fix::inverfc(2.0 * p)),
        ),
        check(
            Check {
                function: "puruspe_fix::dawson",
                dataset: "dawson",
                expected: &[],
            },
            1e-15,
            at("x", fix::dawson),
        ),
        check(
            Check {
                function: "puruspe_fix::faddeeva",
                dataset: "faddeeva",
                expected: &[],
            },
            6e-14,
            |p| parts(fix::faddeeva(p.scalar("x"), p.scalar("y"))),
        ),
        check(
            Check {
                function: "puruspe_fix::faddeeva",
                dataset: "faddeeva_lower",
                expected: &[],
            },
            2e-14,
            |p| complex(fix::faddeeva(p.scalar("x"), p.scalar("y"))),
        ),
        check(
            Check {
                function: "puruspe_fix::faddeeva",
                dataset: "faddeeva_huge",
                expected: &[],
            },
            1e-15,
            |p| parts(fix::faddeeva(p.scalar("x"), p.scalar("y"))),
        ),
        check(
            Check {
                function: "puruspe_fix::lambert_w0",
                dataset: "lambertw0",
                expected: &[],
            },
            1e-15,
            at("x", fix::lambert_w0),
        ),
        check(
            Check {
                function: "puruspe_fix::sp_lambert_w0",
                dataset: "lambertw0",
                expected: &[],
            },
            1e-15,
            at("x", fix::sp_lambert_w0),
        ),
        check(
            Check {
                function: "puruspe_fix::lambert_wm1",
                dataset: "lambertwm1",
                expected: &[],
            },
            1e-15,
            at("x", fix::lambert_wm1),
        ),
        check(
            Check {
                function: "puruspe_fix::sp_lambert_wm1",
                dataset: "lambertwm1",
                expected: &[],
            },
            1e-15,
            at("x", fix::sp_lambert_wm1),
        ),
        check(
            Check {
                function: "puruspe_fix::lambert_w",
                dataset: "lambertw",
                expected: &[],
            },
            1e-15,
            |p| parts(lambert_w(p)),
        ),
        check(
            Check {
                function: "puruspe_fix::lambert_w",
                dataset: "lambertw_near",
                expected: &[],
            },
            2e-15,
            |p| complex(lambert_w(p)),
        ),
        check(
            Check {
                function: "puruspe_fix::Jn",
                dataset: "jv",
                expected: &[],
            },
            2e-14,
            whole(fix::Jn),
        ),
        check(
            Check {
                function: "puruspe_fix::Jn",
                dataset: "jv_large",
                expected: &[],
            },
            1e-10,
            whole(fix::Jn),
        ),
        check(
            Check {
                function: "puruspe_fix::In",
                dataset: "iv",
                expected: &[],
            },
            2e-14,
            whole(fix::In),
        ),
        check(
            Check {
                function: "puruspe_fix::In",
                dataset: "iv_large",
                expected: &[],
            },
            2e-14,
            whole(fix::In),
        ),
        check(
            Check {
                function: "puruspe_fix::In",
                dataset: "iv_negative",
                expected: &[],
            },
            5e-15,
            whole(fix::In),
        ),
        check(
            Check {
                function: "puruspe_fix::Kn",
                dataset: "kv",
                expected: &[],
            },
            1e-14,
            whole(fix::Kn),
        ),
        check(
            Check {
                function: "puruspe_fix::Kn",
                dataset: "kv_large",
                expected: &[],
            },
            4e-14,
            whole(fix::Kn),
        ),
        check(
            Check {
                function: "puruspe_fix::Jnu_Ynu",
                dataset: "jv",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::Jnu_Ynu(nu, x).0),
        ),
        check(
            Check {
                function: "puruspe_fix::Jnu_Ynu",
                dataset: "jv_large",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::Jnu_Ynu(nu, x).0),
        ),
        check(
            Check {
                function: "puruspe_fix::Jnu_Ynu",
                dataset: "yv",
                expected: &[],
            },
            6e-14,
            real(|nu, x| fix::Jnu_Ynu(nu, x).1),
        ),
        check(
            Check {
                function: "puruspe_fix::Jnu_Ynu",
                dataset: "yv_large",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::Jnu_Ynu(nu, x).1),
        ),
        check(
            Check {
                function: "puruspe_fix::Inu_Knu",
                dataset: "iv",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::Inu_Knu(nu, x).0),
        ),
        check(
            Check {
                function: "puruspe_fix::Inu_Knu",
                dataset: "iv_large",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::Inu_Knu(nu, x).0),
        ),
        check(
            Check {
                function: "puruspe_fix::Inu_Knu",
                dataset: "iv_nonint",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::Inu_Knu(nu, x).0),
        ),
        check(
            Check {
                function: "puruspe_fix::Inu_Knu",
                dataset: "kv",
                expected: &[],
            },
            1e-14,
            real(|nu, x| fix::Inu_Knu(nu, x).1),
        ),
        check(
            Check {
                function: "puruspe_fix::Inu_Knu",
                dataset: "kv_large",
                expected: &[],
            },
            4e-14,
            real(|nu, x| fix::Inu_Knu(nu, x).1),
        ),
        check(
            Check {
                function: "puruspe_fix::besseljy",
                dataset: "jv",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::besseljy(nu, x).0),
        ),
        check(
            Check {
                function: "puruspe_fix::besselik",
                dataset: "iv_nonint",
                expected: &[],
            },
            2e-14,
            real(|nu, x| fix::besselik(nu, x).0),
        ),
        check(
            Check {
                function: "puruspe_fix::ldexp",
                dataset: "ldexp",
                expected: &[],
            },
            0.0,
            |p| Outcome::scalar(fix::ldexp(p.scalar("x"), p.scalar("e") as i32)),
        ),
        check(
            Check {
                function: "puruspe_fix::frexp",
                dataset: "frexp",
                expected: &[],
            },
            0.0,
            |p| {
                let (mantissa, exponent) = fix::frexp(p.scalar("x"));
                parts((mantissa, f64::from(exponent)))
            },
        ),
    ]
}
