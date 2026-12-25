//! Items of scirs2-stats 0.6.6 with the fix in `fixes/scirs2-stats/` applied, so
//! the harness can verify them before they are offered upstream. Root cause and
//! evidence: `findings/128-scirs2-stats-periodogram-odd-length.md`.
//!
//! The patch changes [`spectral_density::periodogram`],
//! [`spectral_density::welch`], [`spectral_density::bartlett`] and
//! [`spectral_density::cross_spectral_density`]: for an odd length the last bin is doubled as
//! the others, because only an even length has a Nyquist frequency.
//!
//! The module paths follow scirs2-stats's, and each file here has the path of the
//! upstream file its items come from, so that parts 129 and 130 (`docs/roadmap.md`) can add
//! theirs. The error and result types and `Window` are scirs2-stats's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from scirs2-stats 0.6.6
//! (<https://github.com/cool-japan/scirs>, the crates.io source, by COOLJAPAN OU
//! (Team KitaSan)) after applying the patch. scirs2-stats is licensed Apache-2.0; its
//! package holds no license text, so the text is in `LICENSE-APACHE-scirs2-stats`. The
//! patch itself is written here from the definition of the one-sided density, and copies no code.
//!
//! **Verified accuracy** (`reports/scirs2-stats-fix-0.1.0.md`, every point of the dataset
//! `periodogram` right): the error relative to max(|value|, scale), with the scale of its
//! header, is at most 3e-15. Off the grid: finding 128, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::manual_clamp,
    clippy::manual_range_contains,
    clippy::needless_range_loop
)]

pub mod spectral_density;
