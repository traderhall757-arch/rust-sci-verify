//! Items of sci-rs 0.4.1 with the fix in `fixes/sci-rs/` applied, so the
//! harness can verify them before they are offered upstream. Root causes and
//! evidence: `findings/095-sci-rs-butter-ba-length.md`,
//! `findings/106-sci-rs-zscore.md`,
//! `findings/126-sci-rs-lfilter-zi-length-one.md`,
//! `findings/144-sci-rs-sosfiltfilt-short-signal.md` and
//! `findings/145-sci-rs-resample-bins.md`.
//!
//! The patch changes twelve functions and adds one:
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
//! - [`stats::zscore`], [`stats::stdev`], [`stats::variance`] and
//!   [`stats::mean`]: the sums are compensated, the values are scaled by a
//!   power of 2 so that no square overflows or underflows, and what a rounded
//!   mean lacks is taken off the deviations; constant data have the
//!   variance 0 and the scores NaN. `autocorr`, which the patch changes in the same way,
//!   is not copied, because no dataset covers it (finding 106, "Fix"), and for the same reason neither
//!   are `rmssd`, `median` (finding 106) and `autocorr_fast32` (finding 261), which it changes too.
//! - [`signal::filter::try_sosfiltfilt_dyn`], new: an error for a signal not
//!   longer than the padding. [`signal::filter::sosfiltfilt_dyn`] returns a
//!   plain `Vec` and still panics there: it keeps its signature so that no
//!   caller breaks (owner, 2026-12-24; `docs/status.md`, answer 16).
//!
//! The module paths follow sci-rs's. The filter types and the functions
//! that the copies call without change (the band transforms, `zpk2tf_dyn`,
//! `zpk2sos_dyn`, `pad`, `sosfilt_dyn`, `sosfilt_zi_dyn`) are sci-rs's own.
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
//! Signal Processing, the sampling of a periodic signal). The sums and the
//! corrected mean are written from the papers named in [`stats`] (Kahan 1965;
//! Chan, Golub and LeVeque 1983).
//!
//! **Verified accuracy** (`reports/sci-rs-fix-0.1.0.md`, every point of the
//! datasets right but the 2 short signals for `sosfiltfilt_dyn`): the error relative to max(|value|, scale), with the
//! scale of each dataset's header, is
//! at most 1e-15 for `butter_dyn`, 1e-14 for `iirfilter_dyn` (its gain; the
//! zeros and poles less), 5e-15 for `lfilter_zi_dyn`, 5e-16 for
//! `resample`, 1e-16 for the two `sosfiltfilt` functions, 3e-16 for `zscore`,
//! and 1e-15 for the scores that follow from `stdev`, `variance` and `mean`.
//! CI keeps each below its bound in `crates/check-sci-rs/src/fix.rs`. Off the
//! grid (findings 095, 106, 126, 144 and 145, "Fix"): 36,836 random inputs,
//! none wrong but one sample so large that `mean`'s sum overflows.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::collapsible_if,
    clippy::eq_op,
    clippy::into_iter_on_ref,
    clippy::let_and_return,
    clippy::manual_is_multiple_of
)]

pub mod linalg;
pub mod signal;
pub mod stats;
