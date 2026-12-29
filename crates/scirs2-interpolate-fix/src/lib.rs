//! Items of scirs2-interpolate 0.6.6 with the fixes in `fixes/scirs2-interpolate/` applied, so
//! the harness can verify them before they are offered upstream:
//!
//! - [`interp1d::pchip`]: outside the data the end piece in its power form, which starts from the difference of
//!   the ordinates. (Finding 111)
//! - [`bspline`], and [`spline::interp1d_scipy_with`] with it: outside the data de Boor's algorithm runs on the
//!   differences from the smallest coefficient, to which the part is added that rounding left out; it comes from
//!   solving for the residuals. Least-squares fits with uneven weights have twice the working precision. (231 and 232)
//! - [`interpnd`]: the same for splines on grids, and PCHIP on the differences from one node. (111 and 231)
//! - [`triangulation_interp`]: coordinates from the triangle's first corner, and distances in units of their size.
//!   (130 and 235)
//! - [`bivariate`]: the spline is fitted to the differences from one value where they are exact, in units of their size
//!   above 1e150, and these coefficients give the derivatives. (243 and 244)
//! - [`scattered_nd`] and [`griddata`]: distances whose squares leave the range in units of their size. (245)
//!
//! The module paths follow scirs2-interpolate's, and each file here with copied items has the path of the
//! upstream file they come from. What the patch leaves as it is comes from the release, or is written
//! here in its shortest form, in files and modules of their own that say so; the copied functions of B-splines and
//! grids are joined to them by code written here. `docs/status.md` (part 131) tells how the patch itself was run on
//! the same data.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from scirs2-interpolate 0.6.6
//! (<https://github.com/cool-japan/scirs>, the crates.io source, by COOLJAPAN OU
//! (Team KitaSan)) after applying the patch. scirs2-interpolate is licensed Apache-2.0; its
//! package holds no license text, so the text is in `LICENSE-APACHE-scirs2-interpolate`. The Clough-Tocher element is
//! under SciPy's BSD license as well, whose text is in `src/triangulation_interp/clough_tocher.rs`. The
//! patch itself is written here and copies no code. Its sources: N. J. Higham, Accuracy and Stability of Numerical
//! Algorithms, SIAM 2002, chapter 12 (solving for the residuals); T. J. Dekker, Numer. Math. 18 (1971) 224-242 (twice the
//! working precision); A. J. Cox and N. J. Higham, Stability of Householder QR factorization for weighted least
//! squares problems, 1998 (why uneven weights need it).
//!
//! **Verified accuracy** (`reports/scirs2-interpolate-fix-0.1.0.md`, every point of every dataset
//! right). The largest errors relative to the scale of the dataset's header are 1.7e-16 for PCHIP curves, 6.1e-16 for
//! `interp1d`, 5.6e-16 for interpolating B-splines, 9.5e-16 for least-squares ones, 7.4e-16 for grids and
//! for Clough-Tocher surfaces and 3.1e-16 for `RectBivariateSpline`; the nearest points are exact.
//!
//! Limits: `tol` of the Clough-Tocher gradients is an absolute number, as in SciPy, so values much smaller than 1
//! need a smaller one. Derivatives and integrals of B-splines are not part of the patch.
//!
//! Speed: see `fixes/README.md`, "Notes for submission (scirs2-interpolate)".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

// The copied code stays as it is upstream.
#![allow(clippy::excessive_precision, clippy::float_cmp)]

pub mod bivariate;
mod bspline_modules;
pub mod griddata;
pub mod interp1d;
pub mod interpnd;
pub mod scattered_nd;
pub mod spline;
pub mod triangulation_interp;

pub mod bspline {
    //! `scirs2_interpolate`'s B-splines and the ways to make them.
    pub use crate::bspline_modules::{
        BSpline, ExtrapolateMode, make_interp_bspline, make_lsq_bspline,
    };
}

// The path by which a copy names what the patch leaves as it is.
use scirs2_interpolate::traits;

/// The largest power of two that is not above the positive normal number `x`: its exponent alone
fn power_of_two_at_most(x: f64) -> f64 {
    f64::from_bits(x.to_bits() & f64::INFINITY.to_bits())
}
