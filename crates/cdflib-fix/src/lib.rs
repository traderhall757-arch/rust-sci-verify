//! Items of cdflib 0.4.4 with the fixes in `fixes/cdflib/` applied, so the harness can verify them before they are
//! offered upstream:
//!
//! - [`Beta`], [`FisherSnedecor`], [`ChiSquared`], [`StudentsT`], [`Binomial`]: quantiles by Newton's method on the
//!   logarithm of a tail (the binomial's by bisection) instead of CDFLIB's root search. (Findings 086, 196, 197, 198,
//!   216 and, for the lower quantiles, 336)
//! - [`Gamma`]: a quantile for probabilities of every size. (199 and 336)
//! - [`Gamma`], [`ChiSquared`], [`Beta`], [`Binomial`]: densities and counts' probabilities without cancellation.
//!   (213, 214 and 215)
//! - all of these and [`Normal`]: tails that keep their digits for large parameters and far out. (217 and 218)
//!
//! The module paths follow cdflib's, and each file here with copied items has the path of the upstream file they come
//! from. What the patch leaves as it is comes from the release: the special functions, the traits and errors, and the
//! checks of the parameters, for which each `new` here calls the release's. The patch also changes how the root search
//! of CDFLIB compares signs (`src/search/dzror.rs`), for the functions that still use it; the tests in the patch cover
//! that. The unit tests in `tails` are the patch's.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied
//! verbatim from cdflib 0.4.4 (the crates.io source) after applying the patch. cdflib is licensed MIT; the text is in
//! `LICENSE-MIT-cdflib`. The patch itself is written here and copies no code of others. Its sources: C. Loader, Fast
//! and accurate computation of binomial probabilities (2000) (the terms of the densities); D. E. Knuth, The Art of
//! Computer Programming, vol. 2, 4.2.2 (two-sum); DLMF 4.6.4 and 5.11.1; H. Takahasi and M. Mori, Publ. RIMS 9 (1974)
//! 721-741 (the integrals); B. Laurent and P. Massart, Ann. Statist. 28 (2000) 1302-1338 (bounds of the gamma
//! quantile); M. Dowell and P. Jarratt, BIT 11 (1971) 168-174 (the false position).
//!
//! **Verified accuracy** (`reports/cdflib-fix-0.1.0.md`, every point of every dataset right). The largest relative
//! errors: 1.4e-13 for the quantiles, 3.7e-13 for the tails of F and 1.1e-13 for the other tails, 1.2e-13 for the
//! densities.
//!
//! Limits: the lower tail of [`Gamma`] is 0 where rate times x underflows, and a quantile can be NaN for a shape that
//! is a subnormal number (below 2.2e-308). The inverse of `Binomial`'s lower tail is the release's.

// The copied code stays as it is upstream: it compares with exact values.
#![allow(clippy::float_cmp, clippy::manual_range_contains)]

// The time limit of the checks, for the patch's unit tests.
#[cfg(test)]
#[path = "../../check-cdflib/src/clock.rs"]
mod clock;
mod dist;
mod special;
mod tails;

// What the copied items use of the release.
mod error {
    pub(crate) use cdflib::error::SearchError;
}
mod traits {
    pub(crate) use cdflib::traits::{Continuous, ContinuousCdf, Discrete, DiscreteCdf};
}

pub use dist::{Beta, Binomial, ChiSquared, FisherSnedecor, Gamma, Normal, StudentsT};
