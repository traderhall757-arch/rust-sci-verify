# 098: rubato Fft process_all is shifted by a fraction of a sample when an FFT size is odd

- **Crate / version:** rubato 5.1.1 (`Fft` with `Resampler::process_all`, default feature `fft_resampler`)
- **Severity:** high (silently wrong: errors of 0.08 to 0.18 on a full-scale sine)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository can judge rubato; part 86's `resample` and `resample_poly` datasets follow SciPy's definitions, which rubato's chunked FFT with its own filter does not, so it differs from them by far more than rounding even when aligned)
- **Affected inputs:** every ratio and chunk size for which `fft_size_in` or `fft_size_out` is odd (for example 44100 to 48000 with chunk 1024, FFT sizes 1029 and 1120): the startup delay that `process_all` trims is off by 1/3 to 0.54 of a sample. Separately, the output is one frame too long when input length x ratio is an exact integer that the f64 ratio rounds up.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add rubato@=5.1.1
// README use case: resample a whole clip 44100 -> 48000 with Fft, chunk 1024, FixedSync::Both.
use rubato::audioadapter::Adapter;
use rubato::audioadapter_buffers::direct::SequentialSliceOfVecs;
use rubato::{Fft, FixedSync, Resampler};

fn main() {
    let (fs_in, fs_out, n) = (44100usize, 48000usize, 44100usize);
    let f = 1000.0; // 1 kHz tone, far inside the passband
    let x: Vec<f64> = (0..n).map(|i| (2.0 * std::f64::consts::PI * f * i as f64 / fs_in as f64).sin()).collect();
    let data = vec![x];
    let input = SequentialSliceOfVecs::new(&data, 1, n).unwrap();
    let mut r = Fft::<f64>::new(fs_in, fs_out, 1024, 1, FixedSync::Both).unwrap();
    let out = r.process_all(&input, n, None).unwrap();
    println!("fft_size_in {} fft_size_out {} output_delay {} frames {}", r.fft_size_in(), r.fft_size_out(), r.output_delay(), out.frames());
    // Compare interior output frames with the exact tone at t = m / fs_out (delay trimmed by process_all),
    // and with the tone shifted by half an input sample.
    for shift_in in [0.0, 0.5] {
        let mut e: f64 = 0.0;
        for m in 2000..out.frames() - 2000 {
            let t = m as f64 / fs_out as f64 + shift_in / fs_in as f64;
            let exact = (2.0 * std::f64::consts::PI * f * t).sin();
            e = e.max((out.read_sample(0, m).unwrap() - exact).abs());
        }
        println!("shift {shift_in} input samples: max |y - sin| = {e:.3e}");
    }
}
```

Output:

```text
fft_size_in 1029 fft_size_out 1120 output_delay 560 frames 48001
shift 0 input samples: max |y - sin| = 7.118e-2
shift 0.5 input samples: max |y - sin| = 9.889e-11
```

## Expected

| Input (1 kHz sine, 44100 Hz to 48000 Hz, 44100 samples, chunk 1024) | Crate | mpmath (true value) | SciPy `resample_poly` |
|---|---|---|---|
| max error over interior samples | 7.1e-2 | 0 (exact sine at t = m/48000) | 1.27e-3 (worst of the 11 configurations) |
| same, compared half an input sample later | 9.9e-11 | | |
| output length | 48001 | 48000 | 48000 |

mpmath: the sum of the input sinusoids evaluated at the output times m * fs_in / fs_out at
50 digits (same doubles at 100), interior samples only (fft_size_in + 20 samples dropped at
each end). Second route: over 11 configurations the error is 7.6e-2 to 1.8e-1 exactly when the
predicted offset (delay * fs_in / fs_out - floor(fft_size_in / 2)) is non-zero, and 1.6e-11 to
5.4e-10 after shifting by that offset.

## Notes

- Root cause: the anti-alias filter is centred at the integer `totpoints / 2` input samples
  (`src/sinc.rs:33`), while `output_delay` returns the integer `fft_size_out / 2`
  (`src/synchro.rs:693`) and `process_all` trims that many frames (`trim_startup_delay` in
  `src/lib.rs`). When either FFT size is odd, the true delay (fft_size_in / 2) *
  fft_size_out / fft_size_in is not a whole number of output frames.
- Length: `(self.resample_ratio() * input_len as f64).ceil()` at `src/lib.rs:337` (also
  `:466`) rounds up an f64 ratio such as 1120/1029. Scan (`default_rng(20261211)`, 300
  standard audio-rate pairs with lengths a multiple of fs_in / gcd): 22 of 300 lengths are one
  too long, for example 88200 to 96000 with 7350 samples gives 8001 instead of 8000.
- Off-grid (scratch scan, `default_rng(20261211)`): 200 configurations, fs_in and fs_out in
  1..12, chunk 64-2048, random `FixedSync`, a sine at 10% of the lower Nyquist frequency.
  All 93 configurations with a non-zero predicted offset have error at least 2.9e-2; 85 of
  the 86 aligned ones are below 1e-6 (the exception, 10 to 1 with a short FFT, puts the tone in
  the filter's documented reduced passband).
- rubato is a different algorithm from SciPy's `resample_poly` (polyphase FIR) and
  `resample` (one whole-signal FFT); it was judged on its own documented behaviour. When
  aligned it is 2e-4 to 1.3e-3 from SciPy's `resample_poly` and 2.7e-11 to 4.3e-11 from
  SciPy's `resample`.
- Gap-map rows `scipy.signal.resample_poly` and `scipy.signal.resample` (wrong).
- Part 86 (2026-12-14) added the `resample` and `resample_poly` datasets. They judge sci-rs
  `resample` (finding 145) and scirs2-signal `resample_poly` (finding 146), which follow
  SciPy's definitions, but not rubato: its aligned output is still 2e-4 to 1.3e-3 from
  `resample_poly` and about 3e-11 from `resample`, the filter's own error. A dataset for rubato
  would compare band-limited signals with a tolerance for the filter's accuracy, a change to
  the conventions for the owner to decide.
