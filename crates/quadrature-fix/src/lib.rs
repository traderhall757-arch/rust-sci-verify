//! quadrature 0.1.2 `integrate` with the fix in `fixes/quadrature/` applied, so the harness can verify it before it is
//! offered upstream. Root causes and evidence: `findings/090-quadrature-singular-peak.md`.
//!
//! The patch changes:
//! - the part of the range with the largest error is split, up to 200 parts, where one rule for the whole range was all
//!   the release had, so that jumps, kinks, peaks and waves are integrated to the accuracy asked for;
//! - the nodes come as close to the ends as a double can hold, so that a singularity there is not cut off;
//! - the error estimate does not trust a single small change between two levels.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from quadrature 0.1.2 (<https://github.com/Eh2406/quadrature>, the crates.io source) after applying the patch.
//! quadrature is licensed BSD-2-Clause (its `Cargo.toml`, by Jacob Finkelman; the release has no license file) and is a port
//! of John D. Cook's "Fast Numerical Integration" (BSD). The patch itself is written here: the rule is that of H. Takahasi and M. Mori (Publ. RIMS 9
//! (1974) 721-741), its nodes are computed with mpmath.
//!
//! **Verified accuracy** (`reports/quadrature-fix-0.1.0.md`): at a requested 1e-10 every point, worst error 7.2e-11.
//! Off the grid: finding 090, "Fix".
//!
//! The copies keep upstream formatting and idioms (old Rust), hence the `rustfmt::skip` and the allowed lints.

pub mod double_exponential;
