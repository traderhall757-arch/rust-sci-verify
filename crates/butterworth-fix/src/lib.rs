//! Items of butterworth 0.1.0 with the fix in `fixes/butterworth/` applied, so the
//! harness can verify them before they are offered upstream. Root causes and
//! evidence: `findings/097-butterworth-filter.md`.
//!
//! The patch changes:
//! - the gain of the highpass and bandstop designs behind [`filter::Filter::new`],
//!   1 / prod(-p) over the prototype's poles p, which had the wrong sign for every even order;
//! - the check of the data's length in [`filter::Filter::bidirectional_with_padding`]
//!   and [`filter::Filter::bidirectional`]: an error for data as long as the padding, where
//!   the release panics;
//! - [`filter::Filter::forward`]: no output for no data, where the release panics.
//!
//! The module paths follow butterworth's. `Filter`'s three getters (`sample_rate`, `order`
//! and `cutoff`), which the patch does not change, are left out.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from butterworth 0.1.0
//! (<https://github.com/biomechanics-foundation/butterworth>, the crates.io source, by
//! Spencer T. Williams) after applying the patch. butterworth is licensed MIT OR
//! Apache-2.0, as this workspace; its MIT text is in `LICENSE-MIT-butterworth`. The patch
//! itself is written here from the definition of the lowpass to highpass and bandstop
//! transforms as stated by SciPy's documentation, and copies no code.
//!
//! **Verified accuracy** (`reports/butterworth-fix-0.1.0.md`, every point right): the error
//! relative to max(|value|, scale), with the scale of each dataset's header, is at most
//! 1e-15 for the coefficients and 2e-16 for the filtered signals. Off the grid: finding 097, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::assign_op_pattern,
    clippy::len_zero,
    clippy::manual_memcpy,
    clippy::map_clone,
    clippy::needless_range_loop,
    clippy::ptr_arg
)]

mod butter;
pub mod error;
pub mod filter;
