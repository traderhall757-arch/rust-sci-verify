//! The coefficient tables of `puruspe_fix::ln_gamma` and of Temme's
//! expansion in `gammp` and `gammq` against the formulas that define them
//! (DLMF 5.7.3, 5.11.1 and 8.12.8-8.12.10), and `erfc`'s Chebyshev table
//! against Numerical Recipes. Their last terms change the functions by
//! less than an ulp, so the reference checks cannot tell a wrong sign
//! there; these tests can.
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
            s.replace('_', "")
                .parse()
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

/// gamma_k of Gamma(z) ~ sqrt(2 pi / z) (z / e)^z sum_k gamma_k z^-k
/// (DLMF 5.11.3, 5.11.4), from exp(sum_n B_2n / (2n (2n - 1) z^(2n - 1)))
/// (DLMF 5.11.1) with the Bernoulli numbers B_2 .. B_12 (DLMF 24.2):
/// k gamma_k = sum_j j l_j gamma_(k - j), l_j the series' coefficients.
fn stirling_gamma(kmax: usize) -> Vec<f64> {
    let bernoulli = [
        1f64 / 6f64,
        -1f64 / 30f64,
        1f64 / 42f64,
        -1f64 / 30f64,
        5f64 / 66f64,
        -691f64 / 2730f64,
    ];
    let mut l = vec![0f64; kmax + 1];
    for (i, b) in bernoulli.iter().enumerate() {
        let n = i + 1;
        if 2 * n - 1 <= kmax {
            let nf = f64::from(u8::try_from(n).unwrap());
            l[2 * n - 1] = b / (2f64 * nf * (2f64 * nf - 1f64));
        }
    }
    let mut g = vec![0f64; kmax + 1];
    g[0] = 1f64;
    for k in 1..=kmax {
        let s: f64 = (1..=k)
            .map(|j| f64::from(u8::try_from(j).unwrap()) * l[j] * g[k - j])
            .sum();
        g[k] = s / f64::from(u8::try_from(k).unwrap());
    }
    g
}

#[test]
fn stirling_gamma_matches_dlmf_5_11_4() {
    let g = stirling_gamma(5);
    let want = [
        1f64,
        1f64 / 12f64,
        1f64 / 288f64,
        -139f64 / 51840f64,
        -571f64 / 2_488_320f64,
        163_879f64 / 209_018_880f64,
    ];
    for (k, (&gk, &wk)) in g.iter().zip(&want).enumerate() {
        assert!(close(gk, wk, 1e-15), "gamma_{k}: {gk} vs {wk}");
    }
}

#[test]
fn temme_coefficients_match_dlmf_8_12() {
    // c_k(eta) = sum_n TEMME[k][n] eta^n in Temme's expansion (DLMF 8.12.8),
    // with c_0 = 1 / mu - 1 / eta and c_k = (1 / eta) c_(k-1)' + (-1)^k
    // gamma_k / mu (DLMF 8.12.9, 8.12.10), where eta^2 / 2 = mu - ln(1 + mu)
    // (DLMF 8.12.1 with mu = lambda - 1). Differentiating gives
    // eta (1 + mu) = mu mu', so mu = sum_(m >= 1) m_m eta^m has m_1 = 1 and
    // (m + 1) m_m = m_(m - 1) - sum_(i = 2)^(m - 1) m_i (m + 1 - i) m_(m + 1 - i).
    // Each step of the recurrence for c_k uses two more terms of c_(k-1),
    // so c_0 needs 19 + 2 * 11 terms. In double precision the recurrence
    // keeps the table's 228 values to 1e-7 relative (9.2e-8 at k = 7 and 8,
    // against the exact rationals the table was rounded from); 1e-6 still
    // tells every sign.
    let t = table("TEMME");
    assert_eq!(t.len(), 12 * 19);
    const N: usize = 42;
    let mut m = vec![0f64; N + 1];
    m[1] = 1f64;
    for j in 2..=N {
        let s: f64 = (2..j)
            .map(|i| m[i] * f64::from(u8::try_from(j + 1 - i).unwrap()) * m[j + 1 - i])
            .sum();
        m[j] = (m[j - 1] - s) / f64::from(u8::try_from(j + 1).unwrap());
    }
    // 1 / mu = (1 / eta) sum_n r_n eta^n, r = 1 / (mu / eta).
    let w = &m[1..];
    let mut r = vec![0f64; N];
    r[0] = 1f64;
    for n in 1..N {
        r[n] = -(1..=n).map(|k| w[k] * r[n - k]).sum::<f64>();
    }
    let g = stirling_gamma(11);
    let mut c: Vec<f64> = r[1..].to_vec();
    for (k, &gk) in g.iter().enumerate() {
        if k > 0 {
            let sign = if k % 2 == 0 { 1f64 } else { -1f64 };
            // The eta^-1 terms cancel: c_(k-1)[1] + (-1)^k gamma_k = 0.
            assert!((c[1] + sign * gk).abs() <= 1e-12 * gk.abs(), "c_{k}: pole");
            c = (0..c.len() - 2)
                .map(|n| f64::from(u8::try_from(n + 2).unwrap()) * c[n + 2] + sign * gk * r[n + 1])
                .collect();
        }
        for n in 0..19 {
            let (got, want) = (t[19 * k + n], c[n]);
            assert!(close(got, want, 1e-6), "c_{k} eta^{n}: {got} vs {want}");
        }
    }
}

#[test]
fn erfc_chebyshev_table_is_numerical_recipes() {
    // `erfccheb`'s coefficients, as printed in Numerical Recipes, 3rd ed.,
    // section 6.2.2 (struct Erf), which puruspe copies (as the nearest
    // doubles). Their last terms
    // (below 1e-16; the last is never used) change `erfc` by less than an
    // ulp, so the reference check on `erfc` cannot tell a sign there.
    let want: [f64; 28] = [
        -1.3026537197817094,
        6.419697923564902e-1,
        1.9476473204185836e-2,
        -9.56151478680863e-3,
        -9.46595344482036e-4,
        3.66839497852761e-4,
        4.2523324806907e-5,
        -2.0278578112534e-5,
        -1.624290004647e-6,
        1.303655835580e-6,
        1.5626441722e-8,
        -8.5238095915e-8,
        6.529054439e-9,
        5.059343495e-9,
        -9.91364156e-10,
        -2.27365122e-10,
        9.6467911e-11,
        2.394038e-12,
        -6.886027e-12,
        8.94487e-13,
        3.13092e-13,
        -1.12708e-13,
        3.81e-16,
        7.106e-15,
        -1.523e-15,
        -9.4e-17,
        1.21e-16,
        -2.8e-17,
    ];
    let got: Vec<u64> = table("COF").iter().map(|c| c.to_bits()).collect();
    let want: Vec<u64> = want.iter().map(|c: &f64| c.to_bits()).collect();
    assert_eq!(got, want);
}
