//! The coefficient tables of the fix in `fixes/special/` against the formulas that define them. The last terms change a
//! result by less than a rounding error, so no check of a function can tell a wrong sign there.
//!
//! The tables are private to the fix crate, so they are read from its source text.

const GAMMA: &str = include_str!("../../special-fix/src/internal/gamma.rs");
const LAMBERT_W: &str = include_str!("../../special-fix/src/internal/lambert_w.rs");

/// The Bernoulli numbers B_2 to B_16 (DLMF 24.2).
const BERNOULLI: [(f64, f64); 8] = [
    (1.0, 6.0),
    (-1.0, 30.0),
    (1.0, 42.0),
    (-1.0, 30.0),
    (5.0, 66.0),
    (-691.0, 2730.0),
    (7.0, 6.0),
    (-3617.0, 510.0),
];

/// The numbers between `const <name>: ... = ` and the following `;`.
fn table(source: &str, name: &str) -> Vec<f64> {
    let (_, rest) = source
        .split_once(&format!("const {name}:"))
        .unwrap_or_else(|| panic!("{name} not found"));
    let (_, rest) = rest.split_once('=').unwrap();
    let (body, _) = rest.split_once(';').unwrap();
    body.split([',', '[', ']'])
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| {
            // A number, or a quotient of two.
            s.split('/')
                .map(|number| number.trim().replace('_', "").parse::<f64>().unwrap())
                .reduce(|numerator, denominator| numerator / denominator)
                .unwrap()
        })
        .collect()
}

#[track_caller]
fn close(got: f64, want: f64, tolerance: f64) {
    assert!(
        (got - want).abs() <= tolerance * want.abs(),
        "{got:e}, not {want:e}"
    );
}

/// The sum of (n + q)^-s for n from 0 up (DLMF 25.11.1): 100 terms, and the Euler-Maclaurin formula for the rest
/// (DLMF 2.10.1).
fn hurwitz_zeta(s: i32, q: f64) -> f64 {
    let (order, end) = (f64::from(s), q + 100.0);
    let rest =
        end.powi(1 - s) / (order - 1.0) + 0.5 * end.powi(-s) + order * end.powi(-s - 1) / 12.0
            - order * (order + 1.0) * (order + 2.0) * end.powi(-s - 3) / 720.0;
    (0..100)
        .rev()
        .fold(rest, |sum, n| sum + (f64::from(n) + q).powi(-s))
}

#[test]
fn bernoulli_series_of_ln_gamma_digamma_and_trigamma() {
    let stirling = table(GAMMA, "STIRLING");
    let digamma = table(GAMMA, "DIGAMMA_ASYMPTOTIC");
    let trigamma = table(GAMMA, "TRIGAMMA_ASYMPTOTIC");
    for series in [&stirling, &digamma, &trigamma] {
        assert_eq!(series.len(), BERNOULLI.len());
    }
    for (i, (numerator, denominator)) in (0..).zip(BERNOULLI) {
        let (number, order) = (numerator / denominator, 2.0 * (f64::from(i) + 1.0));
        let i = usize::try_from(i).unwrap();
        // DLMF 5.11.1, 5.11.2 and 5.15.8
        close(stirling[i], number / (order * (order - 1.0)), 4e-16);
        close(digamma[i], number / order, 4e-16);
        close(trigamma[i], number, 4e-16);
    }
}

/// ln Gamma(2 + t) = (1 - gamma) t + the sum of (-1)^k (zeta(k) - 1) t^k / k (DLMF 5.7.3).
#[test]
fn ln_gamma_near_two_is_dlmf_5_7_3() {
    let got = table(GAMMA, "LN_GAMMA_NEAR_TWO");
    assert_eq!(got.len(), 28);
    close(got[0], 1.0 - 0.577_215_664_901_532_9, 1e-15);
    for (k, &c) in (2..).zip(&got[1..]) {
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        close(c, sign * hurwitz_zeta(k, 2.0) / f64::from(k), 1e-14);
    }
}

/// digamma(x0 + t) is the sum of (-1)^(k + 1) zeta(k + 1, x0) t^k for k from 1 up (DLMF 5.15.1 and 25.11.12).
#[test]
fn digamma_series_at_its_root() {
    let root = table(GAMMA, "DIGAMMA_ROOT_HI")[0];
    let got = table(GAMMA, "DIGAMMA_ROOT_TAYLOR");
    assert_eq!(got.len(), 25);
    for (k, c) in (1..).zip(got) {
        let sign = if k % 2 == 1 { 1.0 } else { -1.0 };
        close(c, sign * hurwitz_zeta(k + 1, root), 1e-14);
    }
}

#[test]
fn lambert_w_series_are_dlmf_4_13_5_and_4_13_6() {
    let mut factorial = 1.0;
    for (n, c) in (1..).zip(table(LAMBERT_W, "MACLAURIN").into_iter().rev()) {
        factorial *= f64::from(n);
        close(c, f64::from(-n).powi(n - 1) / factorial, 1e-15);
    }
    // w = sum of mu_k p^k with the recurrence of Corless and others (1996), (4.23) and (4.24)
    let mut got = table(LAMBERT_W, "BRANCH_POINT");
    got.reverse();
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

/// gamma_k of Gamma(z) ~ sqrt(2 pi / z) (z / e)^z sum_k gamma_k z^-k
/// (DLMF 5.11.3, 5.11.4), from exp(sum_n B_2n / (2n (2n - 1) z^(2n - 1)))
/// (DLMF 5.11.1) with the Bernoulli numbers:
/// k gamma_k = sum_j j l_j gamma_(k - j), l_j the series' coefficients.
fn stirling_gamma(kmax: usize) -> Vec<f64> {
    let mut l = vec![0.0; kmax + 1];
    for (i, (numerator, denominator)) in BERNOULLI.into_iter().enumerate() {
        let n = i + 1;
        if 2 * n - 1 <= kmax {
            let nf = f64::from(u8::try_from(n).unwrap());
            l[2 * n - 1] = numerator / denominator / (2.0 * nf * (2.0 * nf - 1.0));
        }
    }
    let mut g = vec![0.0; kmax + 1];
    g[0] = 1.0;
    for k in 1..=kmax {
        let s: f64 = (1..=k)
            .map(|j| f64::from(u8::try_from(j).unwrap()) * l[j] * g[k - j])
            .sum();
        g[k] = s / f64::from(u8::try_from(k).unwrap());
    }
    g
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
    let t = table(GAMMA, "TEMME");
    assert_eq!(t.len(), 12 * 19);
    const N: usize = 42;
    let mut m = vec![0.0; N + 1];
    m[1] = 1.0;
    for j in 2..=N {
        let s: f64 = (2..j)
            .map(|i| m[i] * f64::from(u8::try_from(j + 1 - i).unwrap()) * m[j + 1 - i])
            .sum();
        m[j] = (m[j - 1] - s) / f64::from(u8::try_from(j + 1).unwrap());
    }
    // 1 / mu = (1 / eta) sum_n r_n eta^n, r = 1 / (mu / eta).
    let w = &m[1..];
    let mut r = vec![0.0; N];
    r[0] = 1.0;
    for n in 1..N {
        r[n] = -(1..=n).map(|k| w[k] * r[n - k]).sum::<f64>();
    }
    let g = stirling_gamma(11);
    let mut c: Vec<f64> = r[1..].to_vec();
    for (k, &gk) in g.iter().enumerate() {
        if k > 0 {
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            // The eta^-1 terms cancel: c_(k-1)[1] + (-1)^k gamma_k = 0.
            assert!((c[1] + sign * gk).abs() <= 1e-12 * gk.abs(), "c_{k}: pole");
            c = (0..c.len() - 2)
                .map(|n| f64::from(u8::try_from(n + 2).unwrap()) * c[n + 2] + sign * gk * r[n + 1])
                .collect();
        }
        for n in 0..19 {
            let (got, want) = (t[19 * k + n], c[n]);
            close(got, want, 1e-6);
        }
    }
}
