//! Items of scirs2-integrate 0.6.6 with the fixes in `fixes/scirs2-integrate/` applied, so
//! the harness can verify them before they are offered upstream:
//!
//! - [`quad()`], [`quad_vec::quad_vec`] and [`cubature`] share the private module `panels`: the 21 or 15
//!   nodes of Gauss and Kronrod (7 of Gauss for many dimensions) on the panels of the range, of which the
//!   one with the largest error is split next. The error is the difference of the two sums, and
//!   what one sample next to each end shows; next to a point where the splits pile up, the
//!   panels shrink faster than by halves. (Findings 109, 225 and 226.)
//! - [`cubature::cubature`] and [`cubature::nquad`] nest these integrals, carry the errors of
//!   the inner ones along, take infinite ranges by `x = a + (1 - t) / t`, and keep to `max_evals`. (109)
//! - [`tanhsinh::tanhsinh`] has nodes up to 1e-304 of the length from the ends, a change of variable of its
//!   own for each infinite range, and splits a range with a peak, a kink or a jump. Limits may come in
//!   either order, and `log` holds for every range. (227 and 333)
//! - [`trapezoid`] and [`simpson`] add up with the rounding errors carried along, and in smaller units
//!   where the sum could overflow. (229)
//!
//! The module paths follow scirs2-integrate's, and each file here has the path of the
//! upstream file its items come from. The options, results and errors are scirs2-integrate's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from scirs2-integrate 0.6.6
//! (<https://github.com/cool-japan/scirs>, the crates.io source, by COOLJAPAN OU
//! (Team KitaSan)) after applying the patch. scirs2-integrate is licensed Apache-2.0; its
//! package holds no license text, so the text is in `LICENSE-APACHE-scirs2-integrate`. The
//! patch itself is written here and copies no code. Its sources: Piessens, de Doncker-Kapenga, Überhuber and
//! Kahaner, QUADPACK, Springer 1983 (splitting the panel with the largest error); Kronrod, Nodes and
//! Weights of Quadrature Formulas, 1965 (the rules, computed anew to 60 digits); the documentation of
//! Boost.Math's `gauss_kronrod` (the difference of the two sums as the error); Takahasi and Mori, Publ.
//! RIMS 9 (1974) 721-741 (the double-exponential changes of variable); Ogita, Rump and Oishi, SIAM J. Sci. Comput.
//! 26 (2005) 1955-1988 (the sums).
//!
//! **Verified accuracy** (`reports/scirs2-integrate-fix-0.1.0.md`, every point of every dataset
//! right). Asked for 1e-10, the largest errors relative to max(|value|, scale), with the scale of the
//! dataset's header, are
//! - 4.5e-11 for `quad`, 3.3e-11 for `quad_vec` and 7.2e-11 for `tanhsinh` on `quad`;
//! - 2.9e-16 for `tanhsinh` on `quad_inf`, 2.0e-16 on `quad_line` and 2.5e-15 on `quad_log`;
//! - 1.7e-15 for `cubature` on `quad_inf` and 3.9e-12 for `nquad` on `dblquad`;
//!
//! and 3.1e-16 for `trapezoid` and `simpson` on `trapezoid`, `simpson`, `trapezoid_function` and
//! `simpson_function`.
//!
//! Limits: next to a pole at a point c other than 0 the numbers are too far apart for more than about 8
//! digits, and `quad` then returns an error. A bell curve narrower than about 0.12 on the whole line
//! can fall between the first nodes of `tanhsinh`, which then gives 0. Above 3 dimensions the default
//! `max_evals` of `cubature` is too small for its default accuracy, and `converged` says so.
//!
//! Speed: see finding 225 for `quad`, 226 for `quad_vec`, 227 for `tanhsinh`, 109 for `nquad` and 229 for the
//! rules; for a smooth function `quad` takes half the time of the release and `nquad` 19 times as long (13
//! microseconds in two dimensions).
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(clippy::excessive_precision, clippy::float_cmp)]

pub mod cubature;
mod panels;
pub mod quad;
pub mod quad_vec;
pub mod tanhsinh;

pub use quad::{quad, simpson, trapezoid};

// The paths by which the copies name what the patch leaves as it is.
use scirs2_integrate::{IntegrateFloat, error};
