//! Items of scirs2-signal 0.6.6 with the fix in `fixes/scirs2-signal/` applied,
//! so the harness can verify them before they are offered upstream. Root causes
//! and evidence: `findings/091-scirs2-signal-hilbert.md`,
//! `findings/092-scirs2-signal-get-window.md`,
//! `findings/099-scirs2-signal-savgol-filter.md`,
//! `findings/114-scirs2-signal-frequency-response.md`,
//! `findings/123-scirs2-signal-cheby2.md`,
//! `findings/124-scirs2-signal-firwin.md`,
//! `findings/125-scirs2-signal-tf-to-zpk.md`,
//! `findings/127-scirs2-signal-detrend-constant.md`,
//! `findings/146-scirs2-signal-resample-poly-phase.md`,
//! `findings/247-scirs2-signal-window-kaiser.md`,
//! `findings/248-scirs2-signal-resample-poly-cutoff.md`,
//! `findings/249-scirs2-signal-find-polynomial-roots.md`,
//! `findings/250-scirs2-signal-cheby1.md`,
//! `findings/251-scirs2-signal-butter-bands.md`,
//! `findings/252-scirs2-signal-bessel.md`,
//! `findings/253-scirs2-signal-kaiser-bessel-derived.md`,
//! `findings/254-scirs2-signal-spectral-estimates.md`,
//! `findings/255-scirs2-signal-parallel-savgol.md`,
//! `findings/256-scirs2-signal-resample-poly-length.md`,
//! `findings/257-scirs2-signal-wigner-ville-frequencies.md`,
//! `findings/258-scirs2-signal-wiener-noise-power.md`,
//! `findings/259-scirs2-signal-reassigned-spectrogram.md`,
//! `findings/260-scirs2-signal-bicoherence.md`,
//! `findings/321-scirs2-signal-bispectrum-window.md`,
//! `findings/322-scirs2-signal-wiener-small-signals.md`,
//! `findings/323-scirs2-signal-denoise-wiener-frequencies.md`,
//! `findings/324-scirs2-signal-to-zpk.md`,
//! `findings/325-scirs2-signal-pole-zero-analysis.md`,
//! `findings/326-scirs2-signal-stabilize-filter.md`,
//! `findings/327-scirs2-signal-parallel-minimum-phase.md`,
//! `findings/328-scirs2-signal-arma-poles.md`,
//! `findings/329-scirs2-signal-root-music.md`,
//! `findings/330-scirs2-signal-kaiser-copies.md` and
//! `findings/331-scirs2-signal-synchrosqueezing.md`.
//!
//! The patch changes:
//! - [`hilbert::hilbert`]: gives `scirs2_fft`'s `fft` and `ifft` the signal's
//!   length, which they otherwise raise to a power of two. The same for
//!   [`wiener::wiener_filter_freq`], [`wiener::spectral_subtraction`], [`wiener::psd_wiener_filter`]
//!   and the analytic signal behind [`time_frequency::instantaneous_amplitude`], which also no longer
//!   squares its parts.
//! - [`wiener::wiener_filter_freq`], and with it [`wiener::wiener_filter`] and [`wiener::iterative_wiener_filter`],
//!   [`wiener::spectral_subtraction`] and [`denoise_enhanced::algorithms::denoise_wiener_1d`]: noise of the
//!   variance v has the power n v in a bin; where the noise is not given, it is estimated from the
//!   median of the spectrum (also in [`wiener::psd_wiener_filter`]) or from the right bins.
//! - [`time_frequency::reassigned_spectrogram`]: the window's derivative, and the times.
//! - [`higher_order::bispectrum`]: the window once; [`higher_order::bicoherence`] and
//!   [`higher_order::skewness_spectrum`]: powers from the same segments.
//! - [`window::get_window`] and [`window::get_window_with_params`], through the
//!   window functions for bartlett, triang, parzen, nuttall, cosine, barthann,
//!   tukey, kaiser and lanczos in [`window::families`].
//! - [`window::kaiser`](fn@window::kaiser), the release's second Kaiser window: calls the
//!   first.
//! - [`window::kaiser_bessel_derived`]: the running sums of the definition.
//! - [`detrend::detrend`]: sums by halves (pairwise summation) instead of from left to
//!   right. [`detrend::detrend_axis`] calls it for every row or column.
//! - [`savgol::savgol_coeffs`] and [`savgol::savgol_filter`]: the weights come from
//!   orthonormal polynomials for every window, order, derivative and position, instead of from
//!   rounded tables and a singular system; the signal is extended as its mode says.
//! - [`parallel_filtering_v2::parallel_savgol_filter`]: centered on each sample, with fitted ends.
//! - [`resampling::resample_poly`]: every output uses its own taps, the cutoff is no longer
//!   raised to 0.01, and the filter has the documented length when downsampling too.
//! - [`spectral::legacy::periodogram`], [`spectral::legacy::welch`], [`spectral::legacy::stft`] and
//!   [`spectral::legacy::spectrogram`]: the scale and every bin of a one-sided density, transforms of
//!   the length that was asked for, the detrending above, and the times of the segments.
//! - [`filter::application::evaluate_transfer_function`], and with it
//!   [`filter::analysis::frequency_response`]: sums powers of e^(-jw) from the first
//!   coefficient, and is infinite only where the denominator is 0.
//! - [`filter::application::find_polynomial_roots`]: the eigenvalues of the balanced companion
//!   matrix, refined by Newton's method where that is safe. [`filter::transform::tf_to_zpk`],
//!   [`filter::analysis::check_filter_stability`], [`filter::analysis::find_poles_zeros`] and
//!   [`filter::application::minimum_phase`] use it; the last also keeps the magnitude now. So do
//!   [`tf_analysis::pole_zero_analysis`], [`filter_banks::IirStabilizer`] and
//!   [`filter::parallel::specialized::parallel_minimum_phase`], which had root finders of their own.
//! - [`beamforming::music::RootMUSIC`]: Jacobi's method for the eigenvectors, Aberth's for the roots, one
//!   root of each pair, and the sign of the angle.
//! - [`spectral::reassignment`] and [`synchrosqueezing::stft_synchrosqueeze`]: the scale of the frequency
//!   correction, the first frame's time, and phases at the frame's centre.
//! - [`filter::fir::firwin`]: the middle tap, the sign of the highpass filter, and a gain of 1.
//! - [`filter::iir::chebyshev`], [`filter::iir::bessel`] and
//!   [`filter::iir::butterworth::butter_bandpass_bandstop`]: the
//!   prototypes, the gain, and one function that maps a prototype to each filter type.
//!
//! The module paths follow scirs2-signal's. Its error type, the windows that the patch does
//! not change, `resample_poly`'s configuration and filter design, and `bilinear_pole_transform` and
//! `prewarp_frequency` are scirs2-signal's own.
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
//! 1993); orthonormal polynomials on a grid (Forsythe 1957) and their derivatives elsewhere
//! (Brubeck, Nakatsukasa and Trefethen 2021); the analog prototypes and the bilinear map as
//! stated by SciPy's documentation; the reverse Bessel polynomials (Thomson 1949); balancing (Parlett and Reinsch 1969), the double-shift QR
//! algorithm (Francis 1961 and 1962) and the rounding error of Horner's rule (Adams 1967); the
//! iterative Wiener filter (Lim and Oppenheim 1979), the median of a power spectrum (Allen et al. 2012), reassignment (Auger and
//! Flandrin 1995) and synchrosqueezing (Thakur and Wu 2011), Leja's order of the roots (Calvetti and Reichel 2003), root-MUSIC
//! (Barabell 1983) with Jacobi's method (Forsythe and Henrici 1960) and Aberth's (1973), the bicoherence (Kim and Powers 1979) and densities of the third order (Hinich 1982).
//!
//! **Verified accuracy** (`reports/scirs2-signal-fix-0.1.0.md`, every point of
//! the datasets right): the error relative to max(|value|, scale), with the
//! scale of each dataset's header, is at most 1e-15, for `hilbert`,
//! `minimum_phase` and `RootMUSIC` 2e-15 and for `bessel` 2e-14. CI
//! keeps each below its bound in `crates/check-scirs2-signal/src/fix.rs`. Off the
//! grid: findings 091, 092, 099, 114, 123, 124, 125, 127, 146, 248 to 256, 258 to 260 and 321 to 332, "Fix". The patch also
//! changes `sysid::estimate_frequency_response` (finding 254), the frequencies of the three
//! Wigner-Ville distributions in `time_frequency` (finding 257), `cqt::inverse_constant_q_transform`
//! (finding 091), the Kaiser-Bessel derived window of `window::applications::filter_design` (finding 253),
//! `get_window_simd_ultra` (finding 254), `TransferFunction::to_zpk` (finding 324), `root_locus` and the Pisarenko method (finding 325),
//! the poles of ARMA and ARX models (finding 328), `TlsESPRIT`, `ESPRIT` and `MUSICEstimator` (finding 329), and the Kaiser
//! windows of the filter banks, of `batch_generate_windows` and of `dpss_approximation` (finding 330), which have no copy here.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::manual_div_ceil,
    clippy::manual_is_multiple_of,
    clippy::needless_range_loop,
    clippy::unnecessary_lazy_evaluations
)]

pub mod beamforming;
pub mod denoise_enhanced;
pub mod detrend;
pub mod filter;
pub mod filter_banks;
pub mod higher_order;
pub mod hilbert;
pub mod parallel_filtering_v2;
pub mod resampling;
pub mod savgol;
pub mod spectral;
pub mod synchrosqueezing;
pub mod tf_analysis;
pub mod time_frequency;
pub mod wiener;
pub mod window;
