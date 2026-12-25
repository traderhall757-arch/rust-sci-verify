# 271: rubato process_all drops the end of a clip when the output size is fixed

- **Crate / version:** rubato 5.1.1 (`Resampler::process_all` and `process_all_into_buffer`, here `Fft` with `FixedSync::Output`)
- **Severity:** high (silently wrong: up to one FFT block of the clip's end is replaced by silence, for example the last 293 samples, 6.6 ms, from 44100 to 48000 Hz)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 119)
- **Affected inputs:** `FixedSync::Output` where the chunk is not a whole number of FFT blocks, for some lengths: from 44100 to 48000 Hz in chunks of 1024 a quarter of all lengths (3,528 of 14,143 between 1,000 and 100,000), from 48000 to 44100 Hz 15%. 5 of the 490
  `resample_bandlimited` points, all with a pulse at the clip's end. A fixed input or both sides fixed: never.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add rubato@=5.1.1
use rubato::audioadapter::Adapter;
use rubato::audioadapter_buffers::direct::SequentialSliceOfVecs;
use rubato::{Fft, FixedSync, Resampler};

fn main() {
    // A clip of silence with one short pulse near its end, 44100 to 48000 Hz.
    let (n, center) = (3000, 2958.75);
    let g = |t: f64| (std::f64::consts::TAU * 0.1 * (t - center)).cos() * (-0.5 * ((t - center) / 5.3).powi(2)).exp();
    let clip = [(0..n).map(|i| g(i as f64)).collect::<Vec<f64>>()];
    let input = SequentialSliceOfVecs::new(&clip, 1, n).unwrap();
    for fixed in [FixedSync::Input, FixedSync::Output] {
        let mut r = Fft::<f64>::new(44100, 48000, 1024, 1, fixed).unwrap();
        let y = r.process_all(&input, n, None).unwrap();
        println!("fixed {fixed:?} (FFT sizes {} and {}):", r.fft_size_in(), r.fft_size_out());
        for m in [3210, 3215, 3220, 3225] {
            println!("  frame {m}: {:.9}, exact {:.9}", y.read_sample(0, m).unwrap(), g(m as f64 * 44100.0 / 48000.0));
        }
    }
}
```

Output:

```text
fixed Input (FFT sizes 294 and 320):
  frame 3210: 0.189017015, exact 0.189017015
  frame 3215: -0.644264513, exact -0.644264513
  frame 3220: 0.969939010, exact 0.969939010
  frame 3225: -0.642458544, exact -0.642458544
fixed Output (FFT sizes 294 and 320):
  frame 3210: -0.000014504, exact 0.189017015
  frame 3215: 0.000004429, exact -0.644264513
  frame 3220: 0.000008765, exact 0.969939010
  frame 3225: 0.000002368, exact -0.642458544
```

## Expected

| Frame of the 3,265 (3,000 samples, 44100 to 48000 Hz, chunk 1024) | Crate, output fixed | mpmath (true value) | SciPy `resample_poly` with the filter that rubato documents |
|---|---|---|---|
| 3210 | -0.0000145 | 0.18901701488457748 | 0.189017014885251 |
| 3215 | 0.0000044 | -0.6442645127652351 | -0.6442645127675316 |
| 3220 | 0.0000088 | 0.9699390103694145 | 0.969939010372872 |
| 3225 | 0.0000024 | -0.6424585441507908 | -0.6424585441530802 |

## Notes

- Root cause: `process_all_into_buffer` asks for `input_frames_next()` once, before its loop (`src/lib.rs:354`), and takes what is left for the last chunk as soon as it is no more than that. With a fixed output size the number changes from call to call: the first
  chunk needs 1,176 samples (4 blocks of 294), later ones 882 or 1,176. If 1,000 samples are left and the resampler takes 882, the other 118 are never read, and the loop goes on with silence. Confirmed: the same calls with `input_frames_next()` asked before each one lose nothing (next line).
- Off-grid (checklist step 4; the scratch scan of finding 098, 24,000 clips): 375 of the 8,064 clips with a fixed output size are not read to their end, never by more than one block. Where the pulse lay in the lost part the result is wrong (up to 1.0 of full scale); read with the
  number asked again each time, all 375 are right (and, where finding 098 applies too, once its shift is taken out).
- 3 of the 5 points of the dataset have an odd FFT size as well (finding 098) and are listed here only.
- Arbiter route and second opinion (checklist steps 2 and 3): as for finding 098, `test_resample_bandlimited_matches_the_sampling_theorem` and the SciPy column.
- Lead, not checked further: the loop is in the trait, so `Async` with `FixedAsync::Output` uses it too. In a quick scan (cubic, four ratios, 149 lengths each) one clip, from 48000 to 44100 Hz, left 3 samples unread.
- Workaround: a fixed input size, or both sides fixed, which the README suggests for whole clips.
- Gap-map rows `scipy.signal.resample_poly` and `scipy.signal.resample`.
