//! Items of scirs2-special 0.6.6 with the fixes in `fixes/scirs2-special/` applied, so
//! the harness can verify them before they are offered upstream:
//!
//! - [`hyp2f1`] computes 2F1 for z ≤ 1 in double-double arithmetic (the private module `hyp2f1_kernel`): Pfaff's
//!   transformation below 0, the power series up to 3/4, the two series in 1 - z above. (Finding 154)
//! - [`faddeeva_complex`] is the trapezoidal rule with the residue of the pole (the private module `faddeeva`),
//!   and [`fresnel`], [`fresnels`] and [`fresnelc`] call it above |x| = 1.5. (266 and 148)
//! - [`lambert_w`] and [`lambert_w_real`] start closer, use a series next to the branch point -1/e, and stay on
//!   their branch. (265)
//! - [`k0`] is a power series up to 2 and an integral above. (158)
//! - [`loggamma_complex`] has a Taylor series next to its zeros at 1 and 2, and splits a logarithm next to the
//!   poles. (267)
//! - [`beta`] and [`betaln`] take logarithms where a + b overflows. (161)
//! - [`expit`], [`logit`], [`boxcox`], [`inv_boxcox`] and [`logsumexp`] use `exp_m1` and `ln_1p`, or
//!   another order of the operations. (155, 156, 238, 157 and 159)
//! - [`ellipk`] has no constants of its own next to m = 0 and 1/2. (160)
//!
//! Each file here has the path of the upstream file its items come from. The error type, and the gamma, digamma and
//! beta functions where the patch does not change them, are scirs2-special's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from scirs2-special 0.6.6
//! (<https://github.com/cool-japan/scirs>, the crates.io source, by COOLJAPAN OU
//! (Team KitaSan)) after applying the patch. scirs2-special is licensed Apache-2.0; its
//! package holds no license text, so the text is in `LICENSE-APACHE-scirs2-special`. The
//! patch itself is written here and copies no code. Its sources: the DLMF (15.2.1, 15.4.20, 15.8.1 and 15.8.4 for 2F1; 7.4.3,
//! 7.5.3, 7.5.4, 7.5.10, 7.6.4, 7.6.6 and 7.7.2 for w and Fresnel; 4.13.6 for W; 10.31.2 and 10.32.9 for K0; 5.7.3 and 5.11.1
//! for the gamma function); Chiarella and Reichel, Math. Comp. 22 (1968) 137-143, Hunter and Regan, Math. Comp.
//! 26 (1972) 539-541, and Al Azah and Chandler-Wilde, SIAM J. Numer. Anal. 59 (2021) 2346-2367 (the trapezoidal rule
//! with a pole); Corless and others, Adv. Comput. Math. 5 (1996) 329-359, and Winitzki, Lect. Notes Comput. Sci. 2667 (2003)
//! 780-789 (Lambert W).
//!
//! **Verified accuracy** (`reports/scirs2-special-fix-0.1.0.md`, every point of every dataset right). The
//! largest relative errors are
//! - 0 for `hyp2f1` (every value is the nearest double), 3.8e-16 for `fresnel`, 2.3e-16 for `expit`, 2.7e-16 for
//!   `logit`, 3.9e-16 for `boxcox`, 5.3e-16 for `k0` and 8.2e-16 for `ellipk`;
//! - 1.2e-15 for `beta`, 1.4e-15 for `lambert_w` and `lambert_w_real`, 3.5e-15 for `logsumexp`, 7.0e-15 for
//!   `inv_boxcox` and 1.1e-14 for `betaln`;
//! - 4.5e-15 for each part of `faddeeva_complex` in the upper half plane, 7.7e-15 for its modulus below, and
//!   3.8e-14 for `loggamma_complex`.
//!
//! `hyp2f1` returns an error where the terms cancel so far that less than a double's digits would be left, which
//! happens with parameters of about 30 or more in size.

// The copied code stays as it is upstream.
#![allow(clippy::excessive_precision, clippy::float_cmp)]

mod bessel {
    pub(crate) mod modified;
}
mod boxcox;
mod elliptic;
mod faddeeva;
mod fresnel;
mod gamma {
    pub(crate) mod complex;
    pub(crate) mod real_kernels;
}
mod hyp2f1_kernel;
mod hypergeometric;
mod lambert;
mod statistical;
mod utility;

use scirs2_core::numeric::Complex64;

pub use bessel::modified::k0;
pub use boxcox::{boxcox, inv_boxcox};
pub use elliptic::{ellipk, elliptic_k};
pub use fresnel::{fresnel, fresnelc, fresnels};
pub use gamma::complex::loggamma_complex;
pub use hypergeometric::hyp2f1;
pub use lambert::{lambert_w, lambert_w_real};
pub use statistical::logsumexp;
pub use utility::{expit, logit};

/// The Faddeeva function w(z) = e^(-z²) erfc(-iz), as `scirs2_special::faddeeva_complex` with the patch.
pub fn faddeeva_complex(z: Complex64) -> Complex64 {
    faddeeva::faddeeva(z)
}

/// Whether a + b overflows, for finite a and b.
fn is_beyond_range(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && a + b == f64::INFINITY
}

/// The beta function. The patch changes it only where a + b overflows, and there it is 0.
pub fn beta(a: f64, b: f64) -> f64 {
    if is_beyond_range(a, b) {
        0.0
    } else {
        scirs2_special::beta(a, b)
    }
}

/// The logarithm of |B(a, b)|. The patch changes it only where a + b overflows.
pub fn betaln(a: f64, b: f64) -> f64 {
    if is_beyond_range(a, b) {
        gamma::real_kernels::betaln_beyond_range(a, b)
    } else {
        scirs2_special::betaln(a, b)
    }
}
