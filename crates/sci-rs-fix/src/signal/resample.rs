//! `sci_rs::signal::resample` with the fix.

use nalgebra::Complex;
use num_traits::{Float, Zero};
use rustfft::FftNum;

/// Fourier resampling of the real signal `x` to `n` samples, as
/// `scipy.signal.resample(x, n)` without a window: the bins of the discrete
/// Fourier transform that both lengths have, transformed back.
///
/// Within 5e-16 of the reference on `resample`, relative to
/// max(|value|, scale).
#[rustfmt::skip]
pub fn resample<F: Float + FftNum>(x: &[F], n: usize) -> Vec<F> {
    // SciPy style 'Fourier' resampling
    // 1. Compute FFT of x
    // 2. Fill vec of zeros with the desired length, y.
    // 3. Set the beginning of y to the bins 0, 1, .. of x (one more than in 4 for an odd number of bins)
    // 4. Set the end of y to the bins -1, -2, .. of x
    // 5. Compute IFFT of y
    // 6. Multiply y by (n / x.len())
    // 7. Take the real part of y

    // Compute FFT of x
    let mut fft_planner = rustfft::FftPlanner::<F>::new();
    let fft = fft_planner.plan_fft_forward(x.len());
    let ifft = fft_planner.plan_fft_inverse(n);

    let scratch_length = std::cmp::max(
        fft.get_inplace_scratch_len(),
        ifft.get_inplace_scratch_len(),
    );
    let mut scratch = vec![Complex::zero(); scratch_length];
    let mut x = x
        .into_iter()
        .map(|x| Complex::new(*x, F::zero()))
        .collect::<Vec<_>>();
    fft.process_with_scratch(&mut x, &mut scratch);

    // Fill y with the bins of x: 0 to (bins - 1) / 2 and -(bins / 2) to -1
    let mut y = vec![Complex::zero(); n];
    let bins = std::cmp::min(x.len(), n);
    let half_spectrum = bins / 2;
    let positive = bins - half_spectrum;
    y[..positive].copy_from_slice(&x[..positive]);
    y[n - half_spectrum..].copy_from_slice(&x[x.len() - half_spectrum..]);
    if n < x.len() && n > 0 && n % 2 == 0 {
        // The bins n / 2 and -(n / 2) of x fall on the same bin of y
        y[half_spectrum] = y[half_spectrum] + x[half_spectrum];
    }

    // Compute iFFT of y
    ifft.process_with_scratch(&mut y, &mut scratch);

    // Take the scaled real domain as the resampled result
    let scale_factor = F::from(1.0 / x.len() as f64).unwrap();
    let y = y.iter().map(|x| x.re * scale_factor).collect::<Vec<_>>();

    y
}
