//! Items of scirs2-signal 0.6.6 with the fix in `fixes/scirs2-signal/` applied,
//! so the harness can verify them before they are offered upstream. Root causes
//! and evidence: `findings/091-scirs2-signal-hilbert.md`,
//! `findings/092-scirs2-signal-get-window.md`,
//! `findings/127-scirs2-signal-detrend-constant.md` and
//! `findings/247-scirs2-signal-window-kaiser.md`.
//!
//! The patch changes:
//! - [`hilbert::hilbert`]: gives `scirs2_fft`'s `fft` and `ifft` the signal's
//!   length, which they otherwise raise to a power of two.
//! - [`window::get_window`] and [`window::get_window_with_params`], through the
//!   window functions for bartlett, triang, parzen, nuttall, cosine, barthann,
//!   tukey, kaiser and lanczos in [`window::families`].
//! - [`window::kaiser`](fn@window::kaiser), the release's second Kaiser window: calls the
//!   first.
//! - [`detrend::detrend`]: sums by halves (pairwise summation) instead of from left to
//!   right. [`detrend::detrend_axis`] calls it for every row or column.
//!
//! The module paths follow scirs2-signal's. Its error type, and the windows that
//! the patch does not change, are scirs2-signal's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix]` are copied verbatim from scirs2-signal 0.6.6
//! (<https://github.com/cool-japan/scirs>, the crates.io source, by COOLJAPAN OU
//! (Team KitaSan)) after applying the patch. scirs2-signal is licensed
//! Apache-2.0; its package holds no license text, so the text is in
//! `LICENSE-APACHE-scirs2-signal`. The patch itself is written here from
//! definitions and papers, and copies no code: the discrete Fourier transform;
//! the windows' formulas (Parzen 1961, Nuttall 1981, and those stated by SciPy's
//! documentation); I0 from DLMF 10.25.2 and 10.40.1; pairwise summation (Higham
//! 1993).
//!
//! **Verified accuracy** (`reports/scirs2-signal-fix-0.1.0.md`, every point of
//! the datasets right): the error relative to max(|value|, scale), with the
//! scale of each dataset's header, is at most 1e-15, for `hilbert` 2e-15. CI
//! keeps each below its bound in `crates/check-scirs2-signal/src/fix.rs`. Off the
//! grid: findings 091, 092 and 127, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(clippy::needless_range_loop)]

pub mod detrend;
pub mod hilbert;
pub mod window;
