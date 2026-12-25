//! The binomial coefficient, exact below 2^53 and from the beta function
//! above (finding 153).

use crate::function::beta;
// Unchanged by the patch; `Hypergeometric` calls it.
pub(crate) use statrs::function::factorial::ln_binomial;

/// Computes the binomial coefficient `n choose k`
/// where `k` and `n` are non-negative values.
///
/// The result is the exact coefficient, rounded to an `f64`, wherever it is
/// below 2^53, and has a relative error of at most 4e-15 elsewhere (verified
/// against exact integers).
///
/// # Remarks
///
/// Returns `0.0` if `k > n`, and `f64::INFINITY` where the coefficient
/// overflows an `f64`
#[rustfmt::skip]
pub fn binomial(n: u64, k: u64) -> f64 {
    if k > n {
        return 0.0;
    }
    let k = k.min(n - k);
    // C(n - k + i, i) = C(n - k + i - 1, i - 1) (n - k + i) / i, exact in
    // integers. The product is i C(n - k + i, i), so it fits in 64 bits for
    // every result below 2^53.
    let mut c = 1_u64;
    for i in 1..=k {
        let Some(product) = c.checked_mul(n - k + i) else {
            // C(n, k) = n / (k (n - k) B(k, n - k)) (DLMF 1.2.1, 5.12.1). The
            // factors are divided out one by one, since B can underflow.
            let (a, b) = (k as f64, (n - k) as f64);
            let (p, q) = beta::beta_factors(a, b);
            return n as f64 / a / b / p / q;
        };
        c = product / i;
    }
    c as f64
}
