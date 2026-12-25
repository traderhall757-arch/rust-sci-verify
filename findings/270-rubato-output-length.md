# 270: rubato process_all returns one frame too many for whole numbers of blocks

- **Crate / version:** rubato 5.1.1 (`Resampler::process_all` and `process_all_into_buffer`, here with `Fft`)
- **Severity:** low (one extra frame at the end; the frames before it are not affected)
- **Status:** approved (Claude, checklist complete, 2026-12-25; part 119, before that part of draft finding 098)
- **Affected inputs:** clips whose length times the ratio is a whole number, for ratios whose double lies above the exact ratio: from 11025, 22050, 44100 or 88200 Hz to 24000, 48000, 96000 or 192000 Hz (16 of the 110 pairs of 11 usual rates). From 44100 to 48000 Hz it is 2,244 of the first 3,000 multiples of 147
  samples, one second of audio (44100 samples) among them. 16 of the 440 `resample_length` points.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add rubato@=5.1.1
use rubato::audioadapter::Adapter;
use rubato::audioadapter_buffers::direct::SequentialSliceOfVecs;
use rubato::{Fft, FixedSync, Resampler};

fn main() {
    // Whole numbers of 147 samples at 44100 Hz are whole numbers of 160 frames at 48000 Hz.
    for (fs_in, fs_out, n) in [(44100, 48000, 147), (44100, 48000, 44100), (88200, 96000, 7350), (48000, 44100, 48000)] {
        let clip = [vec![0.0; n]];
        let input = SequentialSliceOfVecs::new(&clip, 1, n).unwrap();
        let mut r = Fft::<f64>::new(fs_in, fs_out, 1024, 1, FixedSync::Both).unwrap();
        let frames = r.process_all(&input, n, None).unwrap().frames();
        println!("{fs_in} to {fs_out} Hz, {n} samples: {frames} frames, exact {}", (n * fs_out).div_ceil(fs_in));
    }
}
```

Output:

```text
44100 to 48000 Hz, 147 samples: 161 frames, exact 160
44100 to 48000 Hz, 44100 samples: 48001 frames, exact 48000
88200 to 96000 Hz, 7350 samples: 8001 frames, exact 8000
48000 to 44100 Hz, 48000 samples: 44100 frames, exact 44100
```

## Expected

| Clip | Crate | mpmath (ceil(n fs_out / fs_in), whole numbers) | SciPy `len(resample_poly)` |
|---|---|---|---|
| 147 samples, 44100 to 48000 Hz | 161 | 160 | 160 |
| 44100 samples, 44100 to 48000 Hz | 48001 | 48000 | 48000 |
| 7350 samples, 88200 to 96000 Hz | 8001 | 8000 | 8000 |
| 48000 samples, 48000 to 44100 Hz | 44100 | 44100 | 44100 |

`process_all` documents "exactly the resampled frames (no leading silence and no trailing padding)". Frame 48000 lies at 1 s, where the clip has ended.

## Notes

- Root cause: `(self.resample_ratio() * input_len as f64).ceil()` (`src/lib.rs:337`, and `:466` for the size of the buffer). The ratio 160 / 147 as a double is a little too large, so the product can round to just above
  the whole number and `ceil` takes the next one. `Fft` knows both sizes as whole numbers, so `(input_len * fft_size_out).div_ceil(fft_size_in)` would be exact.
- Arbiter route (checklist step 2): `test_resample_length_counts_the_frames_within_the_clip` compares it with the definition, the last frame that lies before the clip's end.
- Off-grid (checklist step 4): the formula, which the crate follows at all 1,500 random clips tried (scratch scan, splitmix64, seed 11902, whole numbers of blocks up to 12,000 samples, all three `FixedSync` modes, chunks of 64 to 2,048; 166 of
  them one frame too long), was evaluated for all 11,978,000 whole numbers of blocks up to 10 s between the 110 pairs: 33,660 are one too long, all from the 16 pairs above, and none is off in another way. None of the 1,524,733 other lengths up to 20,000 is wrong.
- The documentation's own example only asserts at least 48000 frames for 44100 samples.
- Found by the part 63b spot check (22 of 300 random lengths). Gap-map rows `scipy.signal.resample_poly` and `scipy.signal.resample`.
