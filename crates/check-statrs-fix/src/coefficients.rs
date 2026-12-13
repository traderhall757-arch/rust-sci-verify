//! The Taylor table of `statrs_fix::function::gamma::digamma` around its
//! positive root against the formula that defines it (DLMF 5.15.1:
//! psi^(k)(x) = (-1)^(k+1) k! zeta(k + 1, x), so the coefficient of t^k in
//! psi(x0 + t) / t is (-1)^k zeta(k + 2, x0)). Its last terms change digamma
//! by less than an ulp, so the reference checks cannot tell a wrong sign
//! there; this test can.
//!
//! The table is private to the fix crate (a verbatim copy of the upstream
//! patch), so it is read from its source text.

const SOURCE: &str = include_str!("../../statrs-fix/src/function/gamma.rs");

/// The numbers between `const <name>: ... = ` and the following `;`.
fn table(name: &str) -> Vec<f64> {
    let start = SOURCE
        .find(&format!("const {name}:"))
        .unwrap_or_else(|| panic!("{name} not found in statrs-fix"));
    let rest = &SOURCE[start..];
    let rest = &rest[rest.find('=').unwrap() + 1..];
    let body = &rest[..rest.find(';').unwrap()];
    body.split(|c: char| c == ',' || c == '[' || c == ']' || c.is_whitespace())
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.parse()
                .unwrap_or_else(|_| panic!("{name}: cannot parse {s:?}"))
        })
        .collect()
}

/// The Hurwitz zeta function zeta(s, a) for s >= 2 and a > 0: the first 30
/// terms of its series and the Euler-Maclaurin formula for the rest
/// (DLMF 2.10.1 with the Bernoulli numbers B2 to B12), which leaves an error
/// below 1e-20 of the result here.
fn hurwitz_zeta(s: f64, a: f64) -> f64 {
    const N: f64 = 30.0;
    const B2J: [f64; 6] = [
        1.0 / 6.0,
        -1.0 / 30.0,
        1.0 / 42.0,
        -1.0 / 30.0,
        5.0 / 66.0,
        -691.0 / 2730.0,
    ];
    let mut sum: f64 = (0..30).map(|n| (f64::from(n) + a).powf(-s)).sum();
    let b = N + a;
    sum += b.powf(1.0 - s) / (s - 1.0) + 0.5 * b.powf(-s);
    // (s)(s + 1)...(s + 2j - 2) / (2j)! * b^(-s - 2j + 1)
    let mut factor = s / b.powf(s + 1.0);
    let mut fact = 2.0;
    for (j, b2j) in B2J.iter().enumerate() {
        sum += b2j / fact * factor;
        let k = 2.0 * j as f64;
        factor *= (s + k + 1.0) * (s + k + 2.0) / (b * b);
        fact *= (k + 3.0) * (k + 4.0);
    }
    sum
}

#[test]
fn digamma_root_taylor_table() {
    let hi = table("DIGAMMA_ROOT_HI");
    let lo = table("DIGAMMA_ROOT_LO");
    let c = table("DIGAMMA_ROOT_TAYLOR");
    assert_eq!(c.len(), 25);
    // hi + lo rounds to hi; the coefficients change by about 1e-15 over
    // that ulp.
    let x0 = hi[0] + lo[0];
    for (k, ck) in c.iter().enumerate() {
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        let want = sign * hurwitz_zeta(k as f64 + 2.0, x0);
        let rel = ((ck - want) / want).abs();
        assert!(
            rel < 1e-14,
            "coefficient {k}: {ck:e}, want {want:e} ({rel:e} off)"
        );
    }
}
