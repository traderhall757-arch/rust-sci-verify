//! Items of welch-sde 0.1.0 with the fix in `fixes/welch-sde/` applied, so the
//! harness can verify them before they are offered upstream. Root causes and
//! evidence: `findings/094-welch-sde.md`.
//!
//! The patch changes:
//! - the number of segments of a [`Welch`], which the density and the power spectrum
//!   divide by: the number that is formed, where the release takes the number that the builder was
//!   asked for; and an overlap that rounds to the whole segment no longer panics;
//! - [`Periodogram::frequency`]: i fs / m for a transform of size m, where the release has
//!   i fs / (m - 2).
//!
//! The other items are copied because they hold or build the changed ones. The traits
//! `Signal`, `Window` and `Build` and the windows `Hann` and `One` are welch-sde's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from welch-sde 0.1.0
//! (<https://github.com/rconan/welch-sde>, the crates.io source, by Rod Conan) after
//! applying the patch. welch-sde is licensed MIT; its text is in `LICENSE-MIT-welch-sde`. The
//! patch itself is written here from the definitions of the discrete Fourier transform and of Welch's
//! average (Welch 1967), and copies no code.
//!
//! **Verified accuracy** (`reports/welch-sde-fix-0.1.0.md`, every point of the dataset `welch`
//! right): the error relative to max(|value|, scale), with the scale of its header, is at most
//! 2e-16. Off the grid: finding 094, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`.

mod builder;
mod periodogram;
mod power_spectrum;
mod spectral_density;
mod welch;

pub use builder::Builder;
pub use periodogram::{Periodogram, PowerSpectrumPeriodogram, SpectralDensityPeriodogram};
pub use power_spectrum::PowerSpectrum;
pub use spectral_density::SpectralDensity;
pub use welch::Welch;
