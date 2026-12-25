# 259: scirs2-signal reassigned_spectrogram moves the energy to wrong places

- **Crate / version:** scirs2-signal 0.6.6 (`time_frequency::reassigned_spectrogram`)
- **Severity:** high (silently wrong: a tone of 20.5 Hz is moved to -47 Hz)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 146 while fixing finding 091 in the same file). **Not fixed;** planned for part 150.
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

None yet: it needs the derivative of a window that the caller gives as samples, which is a choice of method.

Off-grid (scratch scan, splitmix64, seed 14606): 300 tones between 0.1 and 0.4 of the sampling frequency with Hann windows of 33 to 151 samples: a bin next to the tone is moved further away from it
than it was at all 300, by at least 34 times the distance.

## Notes

- Root cause (`src/time_frequency.rs`): the reassigned frequency is f - Im(X_d / X) fs / (2 pi), with X_d the transform with the window's **derivative** (F. Auger and P. Flandrin,
  IEEE Trans. Signal Processing 43 (1995), 1068-1089). `d_window`, documented as "Derivative window", is the window times the distance to its middle instead. The time uses the window times the sample's index from
  the frame's **start**, but adds it to the frame's middle, so everything is half a window late.
- Arbiter route (checklist step 2): `test_scirs2_signal_findings_257_to_260`, with the exact derivative of the Hann window.
- No row in the gap map.
