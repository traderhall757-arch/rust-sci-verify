//! The Faddeeva function. Away from the axes it is the release's: the patch does not change it there.

use crate::{
    INV_SQRT_PI,
    dawson::{asymptotic, dawson},
};
use puruspe::erfcx;

fn away_from_axes(re: f64, im: f64) -> (f64, f64) {
    puruspe::faddeeva(re, im)
}

/// The complex Faddeeva function, or w(z). This is Abramowitz
/// & Stegun function (7.1.3), also known as the plasma dispersion
/// function or Kramp function.
///
/// ### Definition:
/// w(z) = exp(-z^2) erfc(-iz)
///
/// ## Inputs:
/// - re: ℜ(z)
/// - im: ℑ(z)
///
/// ## Outputs:
/// A tuple of ([`f64`], [`f64`]) where the first
/// is ℜ(w(z)) and the second is ℑ(w(z)).
///
/// ### Notes on Implementation:
/// This is effectively a Rust port of `libcerf` and the
/// [Faddeeva package](http://ab-initio.mit.edu/faddeeva/)
/// written by Steven G. Johnson at MIT. (MIT License)
///
/// For sufficiently large |z|, it uses a continued-fraction expansion,
/// which is an independent reimplementation of W. Gautschi's algorithm
/// in [this paper](http://dx.doi.org/10.1137/0707012). It is roughly
/// similar to [Algorithm 680](http://dx.doi.org/10.1145/77626.77629).
///
/// For ℑ(z) near the real axis or small |z|, it uses an independent reimplementation
/// of M. Zaghloul's [Algorithm 916](http://dx.doi.org/10.1145/2049673.2049679).
#[rustfmt::skip]
pub fn faddeeva(re: f64, im: f64) -> (f64, f64) {
    let x = re;
    let xabs = re.abs();
    let y = im;
    let yabs = im.abs();

    /* **************************************************************** */
    /*     Case when |ℜ(z)| >> |ℑ(z)|: In this scenario we may have    */
    /* precision issues because the complex norm can be very accurate,  */
    /* but either of the components may be off by orders of magnitude.  */
    /* **************************************************************** */

    if yabs < 1e-8 * xabs {
        let wi = im_w_of_x(x);
        let e2 = if xabs > 27. {
            0.
        } else {
            f64::exp(-xabs * xabs)
        };
        if yabs == 0. {
            return (e2, wi);
        }
        // 2y (x wi - 1 / sqrt(pi)), whose bracket cancels for large x
        let small = if xabs < 7. {
            y * 2. * (x * wi - INV_SQRT_PI)
        } else {
            INV_SQRT_PI * (y / x) / x * asymptotic(0.5 / x / x)
        };
        return (e2 + small, wi - x * (2. * y * e2));
    }

    /* **************************************************************** */
    /*     Case when |ℑ(z)| >> |ℜ(z)|: In this scenario we may have    */
    /* precision issues because the complex norm can be very accurate,  */
    /* but either of the components may be off by orders of magnitude.  */
    /* **************************************************************** */

    if xabs < 1e-8 * yabs {
        let wr = erfcx(y);
        if xabs == 0. {
            return (wr, 0.);
        }
        // The bracket cancels for large y
        let wi = if y < 7. {
            x * (2. * (INV_SQRT_PI - y * wr))
        } else {
            INV_SQRT_PI * (x / y) / y * asymptotic(-0.5 / y / y)
        };
        return (wr, wi);
    }

    let largest = xabs.max(yabs);
    if largest > f64::MAX / 4. && largest < f64::INFINITY {
        // w(z) is i / (sqrt(pi) z) above the real axis, and the sum of x^2 / y and y could
        // overflow. Below the axis w(z) and w(z / 4) overflow together.
        let (wr, wi) = away_from_axes(x / 4., y / 4.);
        return (wr / 4., wi / 4.);
    }
    away_from_axes(x, y)
}

/// Computes the scaled Dawson integral of x,
/// which is 2 * Dawson(x) / sqrt(pi).
/// This equals the imaginary part of the Faddeeva
/// function of x, for real x.
#[rustfmt::skip]
fn im_w_of_x(x: f64) -> f64 {
    2. * dawson(x) * INV_SQRT_PI
}
