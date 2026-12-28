//! `scirs2_signal::tf_analysis`'s poles and zeros with the fix. `root_locus`, which takes its roots from
//! the same function, has no copy here; a unit test in the patch checks it.

use scirs2_core::numeric::Complex64;
use scirs2_signal::error::SignalResult;
use scirs2_signal::lti::systems::TransferFunction;
use scirs2_signal::tf_analysis::PoleZeroResult;

use crate::filter::application::find_polynomial_roots;

/// Poles, zeros, stability, minimum phase, natural frequencies and damping ratios of a transfer function.
///
/// Poles and zeros are within 1e-15 of the reference on `tf2zpk`, relative to max(|root|, scale).
///
/// # Errors
///
/// If a coefficient is not finite.
#[rustfmt::skip]
pub fn pole_zero_analysis(tf: &TransferFunction) -> SignalResult<PoleZeroResult> {
    let poles = find_polynomial_roots(&tf.den)?;
    let zeros = find_polynomial_roots(&tf.num)?;

    // Stability check
    let is_stable = if tf.dt {
        poles.iter().all(|p| p.norm() < 1.0)
    } else {
        poles.iter().all(|p| p.re < 0.0)
    };

    // Minimum phase check
    let is_minimum_phase = if tf.dt {
        zeros.iter().all(|z| z.norm() < 1.0)
    } else {
        zeros.iter().all(|z| z.re < 0.0)
    };

    // DC gain
    let dc_gain = if tf.dt {
        // H(z=1)
        let z1 = Complex64::new(1.0, 0.0);
        tf.evaluate(z1).re
    } else {
        // H(s=0)
        let s0 = Complex64::new(0.0, 0.0);
        let val = tf.evaluate(s0);
        if val.norm() < 1e30 {
            val.re
        } else {
            f64::INFINITY
        }
    };

    // Natural frequencies and damping ratios for continuous-time
    let mut natural_frequencies = Vec::with_capacity(poles.len());
    let mut damping_ratios = Vec::with_capacity(poles.len());

    for p in &poles {
        if tf.dt {
            // For discrete time: convert pole to continuous equivalent
            // p = exp(s*T), approximate omega_n and zeta
            let mag = p.norm();
            let angle = p.arg();
            natural_frequencies.push(angle.abs()); // normalized frequency
            damping_ratios.push(if mag > 1e-15 {
                -mag.ln() / (angle.powi(2) + mag.ln().powi(2)).sqrt()
            } else {
                1.0
            });
        } else {
            // omega_n = |p|, zeta = -Re(p)/|p|
            let omega_n = p.norm();
            natural_frequencies.push(omega_n);
            if omega_n > 1e-15 {
                damping_ratios.push(-p.re / omega_n);
            } else {
                damping_ratios.push(0.0);
            }
        }
    }

    Ok(PoleZeroResult {
        poles,
        zeros,
        dc_gain,
        is_stable,
        is_minimum_phase,
        natural_frequencies,
        damping_ratios,
    })
}
