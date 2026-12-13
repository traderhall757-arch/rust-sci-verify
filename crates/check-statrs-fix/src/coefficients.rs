//! The Taylor table of `statrs_fix::function::gamma::digamma` around its
//! positive root against the formula that defines it (DLMF 5.15.1:
//! psi^(k)(x) = (-1)^(k+1) k! zeta(k + 1, x), so the coefficient of t^k in
//! psi(x0 + t) / t is (-1)^k zeta(k + 2, x0)), and the ln Gamma and Temme
//! tables of `gamma_lr` and `gamma_ur` against DLMF 5.7.3, 5.11.1 and
//! 8.12.8-8.12.10 (the same tests as for the puruspe fix, whose tables these
//! are). Their last terms change the functions by less than an ulp, so the
//! reference checks cannot tell a wrong sign there; these tests can.
//!
//! The tables are private to the fix crate (a verbatim copy of the upstream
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
            s.replace('_', "")
                .parse()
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
