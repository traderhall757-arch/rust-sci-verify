# 331: scirs2-signal's synchrosqueezing moves nothing

- **Crate / version:** scirs2-signal 0.6.6 (`spectral::reassignment::reassigned_spectrogram` and `synchrosqueezed_stft`, `synchrosqueezing::stft_synchrosqueeze`)
- **Severity:** high (silently wrong: 53% of a tone's energy in its bin instead of 99.96%, and the squeezed bins cancel)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** every signal and window.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_signal::spectral::reassignment::{reassigned_spectrogram, synchrosqueezed_stft};
use scirs2_signal::synchrosqueezing::stft_synchrosqueeze;
use std::f64::consts::PI;
fn main() {
    let fs = 1000.0;
    let x: Vec<f64> = (0..512).map(|i| (2.0 * PI * 103.0 * i as f64 / fs).cos()).collect();
    // Bin 7 is at 109.375 Hz, the nearest to the tone. How much of a frame's energy is there?
    let (p, times, _) = reassigned_spectrogram(&x, 64, 16, fs).unwrap();
    println!("{:.4}, energy of the frames {:.1} {:.1} {:.1}", p[[7, 5]] / p.column(5).sum(), p.column(0).sum(), p.column(1).sum(), p.column(2).sum());
    // The bins of a frame add up to the signal at its centre, times 32 / fs
    let (s, _, _) = synchrosqueezed_stft(&x, 64, 16, fs).unwrap();
    let t = (times[5] * fs).round() as usize;
    println!("{:.4}, the signal is {:.4}", s.column(5).iter().map(|z| z.re).sum::<f64>() * fs / 32.0, x[t]);
    let hann: Vec<f64> = (0..64).map(|k| 0.5 - 0.5 * (2.0 * PI * k as f64 / 63.0).cos()).collect();
    let q = stft_synchrosqueeze(&x, &hann, 16, None, fs, None).unwrap();
    println!("{:.4}", q[[7, 5]] / q.column(5).sum());
}
```

Output:

```text
0.5317, energy of the frames 0.0 0.0 378.0
0.0006, the signal is -0.9745
0.4182
```

## Expected

A tone of 103 Hz, sampled at 1,000 Hz; the nearest bin is at 109.4 Hz.

| Quantity | Crate | mpmath | Meaning |
|---|---|---|---|
| share of the frame's energy in the nearest bin, `reassigned_spectrogram` | 0.5317 | 0.9996 | the method moves nearly all of it there |
| energy of the first two frames | 0 | 378 | they hold the tone like the others |
| sum of a frame of `synchrosqueezed_stft` | 0.0006 | -0.9733 | the signal at the frame's centre, -0.9745, but for the window's leakage |
| share of the nearest bin, `stft_synchrosqueeze` | 0.4182 | 0.9808 | |

SciPy has no such functions; the definition on NumPy's transforms gives the dataset's values too.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150, second pull request): the definition of finding 259 (Auger and Flandrin 1995, with central differences), so f - Im(D / X) fs / (2 pi) without another division by the transform's length; frames counted from the first frame's time; and phases that refer to the frame's centre (Thakur and Wu 2011). The release is wrong at all 14 points of the new dataset
`squeezed_transform` in all three functions, the fix at none.

Off-grid (scratch scan, seed 15101): 118 random signals and tones of 4 to 59 samples: the release wrong at 111, 118 and 103, the fix at none (worst 7.2e-17 of the scale).

## Notes

- Root cause: `fs / (2 pi nfft)` in `src/spectral/reassignment.rs` (twice) and `src/synchrosqueezing.rs`; the first also divides the absolute time by the hop, though the first frame's time is half a window.
- `cwt_synchrosqueeze`, in the same file, has another formula and was not checked.
- Arbiter route (checklist step 2): `test_squeezed_transform_keeps_the_energy_and_the_signal`; the frequencies are those of the dataset `reassigned_spectrogram`, whose route is tested against shifted windows.
