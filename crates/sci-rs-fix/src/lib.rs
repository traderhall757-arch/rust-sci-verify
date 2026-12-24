//! Items of sci-rs 0.4.1 with the fix in `fixes/sci-rs/` applied, so the
//! harness can verify them before they are offered upstream. Root causes and
//! evidence: `findings/095-sci-rs-butter-ba-length.md`,
//! `findings/126-sci-rs-lfilter-zi-length-one.md` and
//! `findings/145-sci-rs-resample-bins.md`.
//!
//! The patch changes four functions:
//! - [`signal::filter::design::iirfilter_dyn`]: the b, a output has one
//!   coefficient more than the filter has zeros and poles, without the
//!   zeros the release appends. [`signal::filter::design::butter_dyn`],
//!   unchanged, is copied because it calls it.
//! - [`linalg::companion_dyn`]: refuses fewer than 2 coefficients and writes
//!   with bounds checks (the release writes outside the matrix).
//! - [`signal::filter::lfilter_zi_dyn`]: an empty state for a filter of
//!   length 1; its `unsafe` loop is written with iterators, with the same
//!   arithmetic.
//! - [`signal::resample::resample`]: keeps the middle frequency bin for an
//!   odd number of bins and adds the two bins that become one when it
//!   reduces to an even number of samples.
//!
//! Not in the patch: `sosfiltfilt_dyn`, which panics on a signal not longer
//! than its padding (finding 144). It returns a plain `Vec`, so reporting an
//! error takes a change of the public API (`docs/status.md`, question 16).
//!
//! The module paths follow sci-rs's. The filter types and the functions
//! that the copies call without change (the band transforms, `zpk2tf_dyn`,
//! `zpk2sos_dyn`) are sci-rs's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix]` are copied verbatim from sci-rs 0.4.1
//! (<https://github.com/qsib-cbie/sci-rs>, the crates.io source, by Jacob
//! Trueb) after applying the patch. sci-rs is licensed MIT OR Apache-2.0; its
//! package holds no license text, so the copies are used under Apache-2.0,
//! whose text is in `LICENSE-APACHE-sci-rs`. The patch itself is written here
//! from definitions, and copies no code: the number of coefficients of a
//! polynomial with given roots; the state of a filter in the steady state of
//! its step response (one value fewer than its length); and the discrete
//! Fourier transform, where the frequencies n/2 and -n/2 have the same
//! values at n equally spaced samples (Oppenheim and Schafer, Discrete-Time
//! Signal Processing, the sampling of a periodic signal).
//!
//! **Verified accuracy** (`reports/sci-rs-fix-0.1.0.md`, every point of the
//! datasets right): the error relative to max(|value|, scale), with the
//! scale of each dataset's header, is
//! at most 1e-15 for `butter_dyn`, 1e-14 for `iirfilter_dyn` (its gain; the
//! zeros and poles less), 5e-15 for `lfilter_zi_dyn` and 5e-16 for
//! `resample`. CI keeps each below its bound in
//! `crates/check-sci-rs/src/fix.rs`. Off the grid (findings 095, 126 and
//! 145, "Fix"): 11,000 random inputs, none wrong.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::collapsible_if,
    clippy::into_iter_on_ref,
    clippy::let_and_return,
    clippy::manual_is_multiple_of
)]

pub mod linalg;
pub mod signal;
