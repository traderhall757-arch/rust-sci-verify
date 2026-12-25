# 248: scirs2-signal resample_poly uses the wrong cutoff for factors above 100

- **Crate / version:** scirs2-signal 0.6.6 (`resampling::resample_poly`)
- **Severity:** high (silently wrong: 0.0100 instead of 0.0050 for a factor of 200)
- **Status:** approved (Claude, checklist complete, 2026-12-24; found in part 113 while fixing
  finding 146)
- **Affected inputs:** every up/down whose larger factor, after dividing by the greatest common
  divisor, is above 100 times `cutoff`: above 100 with SciPy's filter (`cutoff` 1), above 90 with the
  crate's default (0.9). That includes 44,100 to 48,000 Hz (160/147), also through `resample`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::resampling::{ResamplingConfig, WindowType, resample_poly};

fn main() {
    // SciPy's default filter for up 1: 10 * down taps on each side, Kaiser beta 5.0,
    // cutoff 1/down of Nyquist (the crate divides cutoff by down). The one output for
    // the signal [1.0] is the middle tap, about 1/down.
    for down in [50, 100, 101, 150, 200, 400] {
        let config = ResamplingConfig {
            cutoff: 1.0,
            window: WindowType::Kaiser { beta: 5.0 },
            filter_half_length: Some(10 * down),
            ..ResamplingConfig::default()
        };
        println!("down {down}: {:?}", resample_poly(&[1.0], 1, down, Some(&config)).unwrap());
    }
}
```

Output (`cargo run`):

```text
down 50: [0.020013497876304888]
down 100: [0.010006750776284438]
down 101: [0.010007277037486068]
down 150: [0.00999524930021885]
down 200: [0.010003633519140015]
down 400: [0.010001849081463754]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| x = 1; up 1, down 100 | 0.010006750776284438 | 0.010006750776284438 | 0.01000675 (agrees) |
| x = 1; up 1, down 101 | 0.010007277037486068 | 0.00990767404787805 | 0.00990767 |
| x = 1; up 1, down 200 | 0.010003633519140015 | 0.005003375617898589 | 0.005003375617898589 |
| x = 1; up 1, down 400 | 0.010001849081463754 | 0.0025016878376685242 | 0.00250169 |

## Fix

Part 113 (2026-12-24): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not submitted (rule 8). The
cutoff is `config.cutoff / max(up, down)` for every factor. A `config.cutoff` of 0 or less, which the
release raised to 0.01 without a word, is now refused by the crate's filter design ("Cutoff must be in
(0, 1]"). Checked as `scirs2_signal_fix::resampling::resample_poly` by
`large_factors_get_their_own_cutoff` in `crates/check-scirs2-signal/src/fix.rs`, which also shows that the
release is wrong there.

## Notes

- Root cause: `src/resampling/mod.rs`, in `resample_poly`: `cutoff.min(1.0).max(0.01)`. The
  filter then lets through up to 0.01 of the higher rate's band however large the factor is: twice the
  right band at 200, four times at 400. When downsampling, frequencies that the new rate can't hold
  fold back into the result; when upsampling, copies of the signal's spectrum stay in it.
- No dataset holds it: the pairs of `reference/data/resample_poly.jsonl` go up to 5. At factors
  with up > 1 finding 146 applies as well, so the Reproduction uses up = 1, where that one does nothing.
- Arbiter route (checklist step 2): the dataset's (`_resample_poly_parts`), equal at 50 and 100
  digits; `test_resample_poly_matches_the_upfirdn_route` compares it with the independent route
  (the window from its Bessel series, the taps by direct sinc, the full convolution) at 1/101 too since part
  113, and by hand at 1/200 and 101/100 (at most 1e-50 apart). Second opinion (step 3): SciPy, in the table.
- Off-grid (step 4; scratch scan, numpy `default_rng(24801)`): standard normal signals of 1 to 1,199
  samples at every down from 2 to 400 with up = 1, `cutoff` 1 and 0.9, SciPy's length of filter, compared with
  SciPy at a relative 1e-13 of max(|r|, sum |x_j h_k|): the release is wrong at all 300 above 100 for `cutoff` 1 and at all
  310 above 90 for 0.9, and right at the other 188; the fix is right at all 798 (worst 2.6e-15).
