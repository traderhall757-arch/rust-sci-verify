# 098: rubato Fft process_all is shifted by a fraction of a sample when an FFT size is odd

- **Crate / version:** rubato 5.1.1 (`Fft` with `Resampler::process_all`, default feature `fft_resampler`)
- **Severity:** high (silently wrong: errors of 0.08 to 0.18 on a full-scale sine at a tenth of the band, and above 1 near its end)
- **Status:** approved (Claude, checklist complete, 2026-12-25; part 119 added the dataset that can judge rubato; drafted in the part 63b spot check, 2026-12-11)
- **Affected inputs:** every ratio and chunk size for which `fft_size_in` or `fft_size_out` is odd and the two rates differ (for example 44100 to 48000 Hz in chunks of 1024, the README's case, FFT sizes 1029 and 1120): the whole clip is shifted, by half an input sample
  if only `fft_size_in` is odd, by half an output sample if only `fft_size_out` is odd, and by half the difference of the two if both are. That is 104 of the 490 `resample_bandlimited` points, and 3 more that also lose the clip's end (finding 271). Of the 110 pairs of
  11 usual rates from 8000 to 192000 Hz it is 34 in chunks of 1024 with a fixed input or output and 46 with both fixed. Both sizes even, or equal rates: right.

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

| Input (1 kHz sine, 44100 Hz to 48000 Hz, 44100 samples, chunk 1024) | Crate | mpmath (true value) | SciPy `resample_poly` with the filter that rubato documents |
|---|---|---|---|
| max error, frames 2000 to 46000 | 7.1e-2 | 0 (exact sine at t = m/48000) | 7.1e-12 |
| same, compared half an input sample later | 9.9e-11 | | |

mpmath: the sine at the output times m * fs_in / fs_out, at 50 digits (same doubles at 100). In the dataset the signals are tones under a Gaussian, so that the
whole clip is judged and no frame has to be left out at the ends.

## Notes

- **What it is judged by:** the limit 8e-8 of full scale comes from the filter that rubato documents, never from its results (owner, question 3 of 2026-12-24; `docs/conventions.md`, "Resampling by a filter of the crate's own"). Where nothing is shifted rubato keeps it: the
  381 points with even FFT sizes or equal rates, read to their end, pass, worst 2.6e-8. The smallest error of a failing point is 0.016.
- Root cause: the anti-alias filter is centred at the integer `totpoints / 2` input samples
  (`src/sinc.rs:33`), while `output_delay` returns the integer `fft_size_out / 2`
  (`src/synchro.rs:693`) and `process_all` trims that many frames (`trim_startup_delay` in
  `src/lib.rs`). When either FFT size is odd, the true delay (fft_size_in / 2) *
  fft_size_out / fft_size_in is not a whole number of output frames. Confirmed: compared at times moved by the difference, every shifted clip of the scan below is right.
- Off-grid (checklist step 4; scratch scan, splitmix64, seeds 11901, 11903 and 11904): 24,000 clips of 300 to 9,000 samples, half of them between usual audio rates and half with rates from 1 to 40, chunks of 64 to
  4,096, the three `FixedSync` modes, a pulse anywhere in the documented passband and in the clip, every output frame compared. All 11,325 clips with an odd FFT size are wrong (errors up to 1.28) and right to 7.8e-8 once the shift is taken out
  (and the clip read to its end, finding 271); all 12,520 clips with even sizes, or equal rates, that are read to their end are right, worst 6.7e-8.
- Workaround: a chunk size that makes both FFT sizes even, for example 44100 to 48000 Hz in chunks of 2048 with both sides fixed (FFT sizes 2058 and 2240), or an input fixed at 1024 (294 and 320; a fixed output has finding 271). `fft_size_in()` and `fft_size_out()` tell.
  44100 to 16000 Hz (441 to 160) and 8000 to 11025 Hz (320 to 441) need an even number of blocks.
- `Fft::new` documents FFT blocks of about 256 frames, but with `FixedSync::Both` it takes the whole chunk as one block (1029 for a chunk of 1024), so the delay is longer than the documentation says. No result is wrong because of that.
- Part 63b's draft also had the output length; that is finding 270 now.
- rubato is a different algorithm from SciPy's `resample_poly` with its default filter and from
  `resample` (one whole-signal FFT), so the datasets of those names (part 86) can't judge it. When
  aligned it is 2e-4 to 1.3e-3 from the first and 2.7e-11 to 4.3e-11 from the second.
- Gap-map rows `scipy.signal.resample_poly` and `scipy.signal.resample`.
