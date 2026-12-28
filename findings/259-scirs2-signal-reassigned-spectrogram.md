# 259: scirs2-signal reassigned_spectrogram moves the energy to wrong places

- **Crate / version:** scirs2-signal 0.6.6 (`time_frequency::reassigned_spectrogram`)
- **Severity:** high (silently wrong: a tone of 20.5 Hz is moved to -47 Hz)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 146 while fixing finding 091 in the same file). **Fixed** in the held patch (part 150).
- **Affected inputs:** the reassigned frequencies and times of every signal, and the distribution made from them. The plain
  spectrogram that is returned with them (`original`) is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::time_frequency::{hann_window, reassigned_spectrogram};
use std::f64::consts::TAU;
fn main() {
    // A tone of 20.5 Hz, 256 samples a second
    let x: Vec<f64> = (0..512).map(|i| (TAU * 20.5 * i as f64 / 256.0).cos()).collect();
    let r = reassigned_spectrogram(&x, &hann_window(65), 32, Some(128), Some(256.0)).unwrap();
    let (frame, nf) = (4, r.original.n_freq);
    println!("the middle of the frame: {}", (4.0 * 32.0 + 32.0) / 256.0);
    for f in 9..12 {
        let i = frame * nf + f;
        println!("bin at {} Hz: moved to {:.3} Hz, {:.4} s", r.original.freq_axis[f], r.reassigned_freqs[i], r.reassigned_times[i]);
    }
}
```

Output:

```text
the middle of the frame: 0.625
bin at 18 Hz: moved to -335.075 Hz, 0.7520 s
bin at 20 Hz: moved to -47.297 Hz, 0.7520 s
bin at 22 Hz: moved to 226.542 Hz, 0.7519 s
```

## Expected

| Bin | Crate | mpmath | The signal |
|---|---|---|---|
| 18 Hz | -335.075 Hz, 0.7520 s | 20.512 Hz, 0.6250 s | a steady tone of 20.5 Hz, so every bin next to it moves to 20.5 Hz |
| 20 Hz | -47.297 Hz, 0.7520 s | 20.496 Hz, 0.6250 s | and, by symmetry, |
| 22 Hz | 226.542 Hz, 0.7519 s | 20.492 Hz, 0.6250 s | stays at the middle of its frame, 0.625 s |

SciPy has no such function; the second opinion is the known frequency and time of the signal.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150). **The definition** is that of F. Auger and P. Flandrin, "Improving the readability of time-frequency and time-scale
representations by the reassignment method", IEEE Trans. Signal Processing 43 (1995), 1068-1089: f - Im(D / X) fs / (2 pi) with D the transform with the window's derivative, and the middle of the frame + Re(T / X) / fs with T the transform with
the window times the distance to its middle.

**The derivative of a window given as samples** is the central difference (w_(k+1) - w_(k-1)) / 2 with zeros beyond the ends, for k from -1 to L. It has a property that no estimate of the slope alone has: for a tone, whatever the window is, D / X is exactly
-i sin(d) where the derivative gives -i d (d: the distance from the tone to the bin in radians per sample), so what is left of the distance is d^2 / 6 of it: 4e-4 for the bin next to a tone with 128 bins. The two terms next to the window take the
samples before and after the frame, or the nearest one at the ends of the signal.

Compared before the choice, on tones with 11 windows (share of the distance to the tone that is left, median, for complex tones):

| Way | Hann, 65 | Hann, 33 | Gaussian ending at 0.028 | Boxcar |
|---|---|---|---|---|
| central differences with zeros beyond the ends (chosen) | 4e-4 | 1.5e-3 | 4e-4 | 0.015 |
| one-sided at the ends, plus the jumps there | 1.5e-3 | 5.9e-3 | 5e-3 | 0.015 |
| cubic spline through the samples, plus the jumps | 6e-4 | 2.6e-3 | 5e-3 | 0.015 |
| cubic spline alone | 6e-4 | 2.6e-3 | 0.04 | 1.0 (nothing moves) |

(Here with the terms next to the window put on its end samples; with the samples outside, as in the fix, the boxcar has 4e-4 too, inside the signal.) Also rejected: the phase between two frames one sample apart (K. Kodera et al. 1978),
which is exact for a tone, but is another method than the one that the crate's documentation describes.

Two more changes: the time axis has the middle of the window, start + (L - 1) / 2, half a sample earlier than before, so that a steady tone stays in its frame and an impulse goes to its own sample; and what counts as an empty bin follows
the size of the signal instead of the fixed 2.2e-16, so signals of size 1e-9 are reassigned too, and no energy is dropped.

`time_frequency::reassigned_spectrogram` on the dataset `reassigned_spectrogram`: the release is wrong at all 18 points, the fix at none.

Off-grid (scratch scans, splitmix64, seeds 14606 and 15001): 300 tones between 0.1 and 0.4 of the sampling frequency with Hann windows of 33 to 151 samples: a bin next to the tone is moved further away from it
than it was at all 300 in the release, by at least 34 times the distance; with the fix it ends within 1.2e-4 cycles per sample of the tone. 500 random signals with Hann, Gaussian and random windows of 3 to 24 samples against mpmath: the release wrong at all, the fix at none (worst 9.4e-16 of the scale).

## Notes

- Root cause (`src/time_frequency.rs`): the reassigned frequency is f - Im(X_d / X) fs / (2 pi), with X_d the transform with the window's **derivative** (F. Auger and P. Flandrin,
  IEEE Trans. Signal Processing 43 (1995), 1068-1089). `d_window`, documented as "Derivative window", is the window times the distance to its middle instead. The time uses the window times the sample's index from
  the frame's **start**, but adds it to the frame's middle, so everything is half a window late.
- Arbiter route (checklist step 2): `test_scirs2_signal_findings_257_to_260`, with the exact derivative of the Hann window; for the dataset, whose derivative is the central difference (the fix moves the three bins above to 20.509, 20.497 and
  20.494 Hz), `test_reassigned_spectrogram_matches_the_shifted_windows`, which needs no derivative, and `test_reassigned_spectrogram_moves_tones_and_impulses`.
- No row in the gap map.
