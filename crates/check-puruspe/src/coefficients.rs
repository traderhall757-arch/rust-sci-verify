//! The coefficient tables of `puruspe_fix::ln_gamma` against the formulas
//! that define them (DLMF 5.7.3 and 5.11.1). Their last terms change
//! `ln_gamma` by less than an ulp, so the reference checks cannot tell a
//! wrong sign there; these tests can.
//!
//! The tables are private to the fix crate (a verbatim copy of the upstream
//! patch), so they are read from its source text. The tests live here, not
//! in the fix crate, because the workspace runs check crates first: a
//! mutated coefficient is then caught before the slow statrs checks.

const SOURCE: &str = include_str!("../../puruspe-fix/src/lib.rs");

/// The numbers between `const <name>: ... = ` and the following `;`.
fn table(name: &str) -> Vec<f64> {
    let start = SOURCE
        .find(&format!("const {name}:"))
        .unwrap_or_else(|| panic!("{name} not found in puruspe-fix"));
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

fn close(got: f64, want: f64, rel: f64) -> bool {
    (got - want).abs() <= rel * want.abs()
}

/// zeta(k) - 1 by direct summation to N - 1 plus the Euler-Maclaurin tail
/// from N (DLMF 2.10.1), summed from the smallest term up.
fn zeta_minus_one(k: i32) -> f64 {
    const N: i32 = 100;
    let (kf, nf) = (f64::from(k), f64::from(N));
    let mut s = nf.powi(1 - k) / (kf - 1f64) + 0.5 * nf.powi(-k) + kf * nf.powi(-k - 1) / 12f64
        - kf * (kf + 1f64) * (kf + 2f64) * nf.powi(-k - 3) / 720f64;
    for n in (2..N).rev() {
        s += f64::from(n).powi(-k);
    }
    s
}

#[test]
fn near_two_series_matches_dlmf_5_7_3() {
    // ln Gamma(2 + t) = (1 - gamma) t + sum_{k >= 2} (-1)^k (zeta(k) - 1) t^k / k
    // (DLMF 5.7.3 with ln Gamma(2 + t) = ln(1 + t) + ln Gamma(1 + t)).
    // Euler's constant gamma from DLMF 5.2.3.
    let c = table("LN_GAMMA_NEAR_TWO");
    assert_eq!(c.len(), 28);
    let euler = 0.577_215_664_901_532_9_f64;
    assert!(close(c[0], 1f64 - euler, 1e-15));
    for (i, &ci) in c.iter().enumerate().skip(1) {
        let k = i32::try_from(i).unwrap() + 1;
        let sign = if k % 2 == 0 { 1f64 } else { -1f64 };
        let want = sign * zeta_minus_one(k) / f64::from(k);
        assert!(close(ci, want, 1e-14), "t^{k}: {ci} vs {want}");
    }
}

#[test]
fn stirling_series_matches_dlmf_5_11_1() {
    // B_2k / (2k (2k - 1)) with the Bernoulli numbers B_2 .. B_16 (DLMF 24.2).
    let bernoulli: [(f64, f64); 8] = [
        (1f64, 6f64),
        (-1f64, 30f64),
        (1f64, 42f64),
        (-1f64, 30f64),
        (5f64, 66f64),
        (-691f64, 2730f64),
        (7f64, 6f64),
        (-3617f64, 510f64),
    ];
    let c = table("LN_GAMMA_STIRLING");
    assert_eq!(c.len(), bernoulli.len());
    for (i, (&ci, &(num, den))) in c.iter().zip(&bernoulli).enumerate() {
        let k = f64::from(u8::try_from(i).unwrap()) + 1f64;
        let want = num / (den * 2f64 * k * (2f64 * k - 1f64));
        assert!(close(ci, want, f64::EPSILON), "term {k}: {ci} vs {want}");
    }
    // ln(2 pi) / 2 - 1/2 (DLMF 5.11.1, constant term).
    let want = 0.5 * (2f64 * core::f64::consts::PI).ln() - 0.5;
    assert!(close(
        table("LN_GAMMA_STIRLING_CONST")[0],
        want,
        f64::EPSILON
    ));
}
