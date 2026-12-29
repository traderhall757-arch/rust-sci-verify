//! `scirs2_special`'s complete elliptic integral of the first kind.

use scirs2_core::numeric::{Float, FromPrimitive};
use std::fmt::Debug;

/// Complete elliptic integral of the first kind
///
/// The complete elliptic integral of the first kind is defined as:
///
/// K(m) = ∫₀^(π/2) dt / √(1 - m sin²(t))
///
/// where m = k² and k is the modulus of the elliptic integral.
///
/// # Arguments
///
/// * `m` - The parameter (m = k²)
///
/// # References
///
/// Abramowitz and Stegun, Handbook of Mathematical Functions
#[rustfmt::skip]
pub fn elliptic_k<F>(m: F) -> F
where
    F: Float + FromPrimitive + Debug,
{
    // Special cases
    if m == F::one() {
        return F::infinity();
    }

    if m > F::one() {
        return F::nan(); // Parameter m must be <= 1.0
    }

    let m_f64 = m.to_f64().unwrap_or(0.0);
    let result = complete_elliptic_k_approx(m_f64);
    F::from(result).expect("Failed to convert to float")
}

#[rustfmt::skip]
fn complete_elliptic_k_approx(m: f64) -> f64 {
    let pi = std::f64::consts::PI;

    // Special case
    if m == 1.0 {
        return f64::INFINITY;
    }

    // Use AGM method for the numerical computation
    let mut a = 1.0;
    let mut b = (1.0 - m).sqrt();

    // Arithmetic-geometric mean iteration
    for _ in 0..20 {
        let a_next = 0.5 * (a + b);
        let b_next = (a * b).sqrt();

        if (a - b).abs() < 1e-15 {
            break;
        }

        a = a_next;
        b = b_next;
    }

    pi / (2.0 * a)
}

/// Complete elliptic integral of the first kind (alternative interface)
///
/// This provides the SciPy-compatible interface for the complete elliptic integral
/// of the first kind.
///
/// # Arguments
///
/// * `m` - Parameter (0 ≤ m ≤ 1)
///
/// # Returns
///
/// The value of K(m)
#[rustfmt::skip]
pub fn ellipk<F>(m: F) -> F
where
    F: Float + FromPrimitive + Debug,
{
    elliptic_k(m)
}
