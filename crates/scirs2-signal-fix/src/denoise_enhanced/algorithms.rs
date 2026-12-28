//! The Wiener filter of `scirs2_signal::denoise_enhanced`, with the fix.

use scirs2_core::ndarray::Array1;
use scirs2_fft::{fft, ifft};
use scirs2_signal::denoise_enhanced::{WienerConfig, WienerNoiseEstimation};
use scirs2_signal::error::SignalResult;

/// The Wiener filter on the spectrum of the signal, with zeros behind it up to a power of two: every bin
/// X is multiplied by |X|^2 / (|X|^2 + N), with N the length of the signal times a constant variance, or
/// the average power of the upper quarter of the frequencies or of the quietest eighth of the bins.
///
/// Within 1e-15 of the reference on the points of `wiener_filter` whose length is a power of two,
/// relative to max(|value|, scale), with the scale the sum of the |x_k|.
///
/// # Errors
///
/// If a transform fails.
///
/// # Panics
///
/// If the samples of `signal` are not next to each other in memory.
#[rustfmt::skip]
pub fn denoise_wiener_1d(signal: &Array1<f64>, config: &WienerConfig) -> SignalResult<Array1<f64>> {
    let n = signal.len();

    // Pad to power of 2 for efficient FFT
    let padded_size = n.next_power_of_two();
    let mut padded_signal = vec![0.0; padded_size];
    padded_signal[..n].copy_from_slice(signal.as_slice().expect("Operation failed"));

    // Convert to complex for FFT
    let complex_signal: Vec<_> = padded_signal
        .iter()
        .map(|&x| scirs2_core::numeric::Complex64::new(x, 0.0))
        .collect();

    // Compute FFT
    let signal_fft = fft(&complex_signal, None)?;

    // Estimate noise power spectral density
    let noise_psd = match config.noise_estimation {
        // The noise is in the n samples only, not in the zeros behind them (Parseval)
        WienerNoiseEstimation::Constant(noise_power) => noise_power * n as f64,
        WienerNoiseEstimation::HighFrequency => {
            // Estimate from high-frequency components: the upper quarter of the frequencies, which
            // is on both sides of the Nyquist frequency in the middle of the transform. (Its end
            // holds the low negative frequencies.)
            let high_freq = (3 * padded_size).div_ceil(8)..5 * padded_size / 8 + 1;
            let count = high_freq.len().max(1);
            signal_fft[high_freq]
                .iter()
                .map(|c| c.norm_sqr())
                .sum::<f64>()
                / count as f64
        }
        WienerNoiseEstimation::MinimumStatistics => {
            // Estimate using minimum statistics in frequency domain
            let window_size = (padded_size / 8).max(1);
            let mut min_power = f64::INFINITY;

            for i in 0..=padded_size - window_size {
                let window_power: f64 = signal_fft[i..i + window_size]
                    .iter()
                    .map(|c| c.norm_sqr())
                    .sum::<f64>()
                    / window_size as f64;
                min_power = min_power.min(window_power);
            }
            min_power
        }
    };

    // Apply Wiener filter
    let mut filtered_fft = Vec::with_capacity(padded_size);
    for i in 0..padded_size {
        let signal_power = signal_fft[i].norm_sqr();
        let wiener_gain = if signal_power > 0.0 {
            signal_power / (signal_power + noise_psd)
        } else {
            0.0
        };
        filtered_fft.push(signal_fft[i] * wiener_gain);
    }

    // Inverse FFT
    let filtered_complex = ifft(&filtered_fft, None)?;

    // Extract real part and trim to original size
    let filtered: Vec<f64> = filtered_complex[..n].iter().map(|c| c.re).collect();

    Ok(Array1::from_vec(filtered))
}
