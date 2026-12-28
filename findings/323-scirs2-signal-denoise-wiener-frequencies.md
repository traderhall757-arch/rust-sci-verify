# 323: scirs2-signal denoise_wiener_1d takes low frequencies for high ones

- **Crate / version:** scirs2-signal 0.6.6 (`denoise_enhanced::denoise_wiener_1d` with `WienerNoiseEstimation::HighFrequency`, the default)
- **Severity:** high (silently wrong: 61% of a slow tone is taken out of a signal without noise)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150 while fixing finding 258). **Fixed** in the held patch.
- **Affected inputs:** every signal with power below a quarter of the sampling frequency.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_signal::denoise_enhanced::{WienerConfig, denoise_wiener_1d};
use std::f64::consts::TAU;
fn main() {
    // Two slow tones, in the bins 4 and 7 of 256, with no noise at all
    let x: Array1<f64> = (0..256)
        .map(|k| (TAU * 4.0 * k as f64 / 256.0).cos() + 0.1 * (TAU * 7.0 * k as f64 / 256.0).cos())
        .collect();
    let y = denoise_wiener_1d(&x, &WienerConfig::default()).unwrap();
    let part = |x: &Array1<f64>, f: f64| {
        x.iter().enumerate().map(|(k, v)| v * (TAU * f * k as f64 / 256.0).cos()).sum::<f64>() / 128.0
    };
    println!("{:.4} of 1, {:.4} of 0.1", part(&y, 4.0), part(&y, 7.0));
    println!("{:?}", denoise_wiener_1d(&Array1::zeros(4), &WienerConfig::default()).unwrap().to_vec());
}
```

Output:

```text
0.9845 of 1, 0.0388 of 0.1
[NaN, NaN, NaN, NaN]
```

## Expected

The default is documented as "Estimate from high-frequency components". The signal has none, so the noise is 0 and both tones stay.

| Tone | Crate | mpmath | By hand |
|---|---|---|---|
| bin 4, amplitude 1 | 0.9845 | 1 | the crate's noise is the mean power of the bins 192 to 255, (128^2 + 12.8^2) / 64 = 258.6, and 128^2 / (128^2 + 258.6) = 0.9845 |
| bin 7, amplitude 0.1 | 0.0388 | 0.1 | 0.1 * 12.8^2 / (12.8^2 + 258.6) = 0.0388 |
| four zeros | NaN | 0 | silence filtered is silence |

SciPy has no such function.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150): the noise is the mean power of the bins from 3/8 to 5/8 of the transform, the quarter around the Nyquist frequency, so the upper quarter of the frequencies as the
code's 3/4 intends. An empty bin stays empty. `MinimumStatistics` no longer returns zeros for signals of fewer than 8 samples (its window of an eighth of the bins had the length 0).

Off-grid (`denoising_estimates_the_noise` in `crates/check-scirs2-signal/src/fix_spectra.rs`): random walks of 1 to 64 samples, against the definition on transforms summed term by term. Scratch scan (splitmix64, seed 15023): 300 slow
tones in a bin below 1/8 of the sampling frequency, 256 to 4,096 samples, without noise: the release changes each, by 0.1% to 1.5% of its size, the fix none by more than 1.2e-15.

## Notes

- Root cause (`src/denoise_enhanced/algorithms.rs`): `signal_fft[padded_size * 3 / 4..]`. In a transform of N samples the bins from N / 2 on are the negative frequencies, from the Nyquist frequency back to 0, so its last quarter are those from -fs / 4 to 0.
- Arbiter route (checklist step 2): `test_scirs2_signal_findings_321_to_323`. No row in the gap map.
