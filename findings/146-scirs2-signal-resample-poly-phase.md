# 146: scirs2-signal resample_poly holds the phase-0 value when upsampling

- **Crate / version:** scirs2-signal 0.6.6 (`resampling::resample_poly`)
- **Severity:** high (silently wrong values for every up > 1)
- **Status:** approved (Claude, checklist complete, 2026-12-14; found and checked in part 86 with the `resample_poly` dataset)
- **Affected inputs:** every up > 1 after reducing up/down by their gcd: each output whose upsampled index (out * down) is not a multiple of up repeats the value of the phase-0 branch instead of using its own taps. Pure downsampling (up = 1 after reducing) is right. Checked with SciPy's filter (cutoff 1/max(up, down) of Nyquist, Kaiser beta 5.0, 2 * 10 * max + 1 taps); the defect is in the polyphase loop, not the filter, so the crate's own default filter has it too.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::resampling::{ResamplingConfig, WindowType, resample_poly};

fn main() {
    // SciPy's default filter for up 3, down 1: 2 * 10 * 3 + 1 taps,
    // Kaiser beta 5.0, cutoff 1/3 of Nyquist (the crate divides cutoff by 3).
    let config = ResamplingConfig {
        cutoff: 1.0,
        window: WindowType::Kaiser { beta: 5.0 },
        filter_half_length: Some(10),
        ..ResamplingConfig::default()
    };
    let x = [1.0, 2.0, 3.0];
    println!("up 3:   {:?}", resample_poly(&x, 3, 1, Some(&config)).unwrap());
    let half = ResamplingConfig { filter_half_length: Some(20), ..config.clone() };
    let x9: Vec<f64> = (1..=9).map(f64::from).collect();
    println!("down 2: {:?}", resample_poly(&x9, 1, 2, Some(&half)).unwrap());
}
```

Output (`cargo run`):

```text
up 3:   [1.0006061735537775, 1.0006061735537775, 1.0006061735537775, 2.001212347107555, 2.001212347107555, 2.001212347107555, 3.0018185206613324, 3.0018185206613324, 3.0018185206613324]
down 2: [0.7869469014848792, 3.2377033668843485, 4.65899515931582, 7.642471764843203, 6.582822974622214]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| x = 1, 2, 3; up 3, down 1 | y[0..3] = 1.0006061735537775 three times | 1.0006061735537776, 1.178303632208379, 1.4641738325246631 | 1.0006061735537772, 1.1783036322083789, 1.4641738325246632 |
| same | y[4] = 2.001212347107555 | 2.6810665560298037 | 2.681066556029804 |
| x = 1..9; up 1, down 2 | y[1] = 3.2377033668843485 | 3.237703366884348 | 3.2377033668843485 (agrees) |

## Notes

- Root cause: in `resample_poly` (`src/resampling/mod.rs`, lines 262-283) the loop for output
  `out` computes `phase = (out * q) % p` and `in_base = (out * q) / p`, then accepts tap k only
  when `(half_len - k) % p == 0`, which selects the phase-0 branch whatever the phase; with
  `in_idx = in_base - (half_len - k) / p` the result is the value at the upsampled index
  `out * q - phase`. The correct branch is `(half_len - k) % p == (p - phase) % p` (tap index
  k = out * q + half_len - p * j, as in SciPy's `upfirdn`). The crate's `polyphase_sample`
  (lines 298-322) does it right, but runs only when the main loop's sum is exactly 0.0. A test
  model of the crate's loop reproduces the dataset's failing set exactly, and the same model
  using `polyphase_sample` alone agrees with mpmath within 1.1e-16 relative at every point, so
  the filter design itself matches SciPy's `firwin`.
- Off-grid (scratch scan, numpy `default_rng(8686)`): 2,000 random (up, down) in 1..8 each
  with standard normal signals of length 1-119; 272 pairs skipped where the crate cannot be
  given SciPy's tap count (it makes 2 * half * up + 1 taps, so 10 * max must be a multiple of
  up after reducing). Compared with SciPy at a relative 1e-9: wrong at 1,080 of the 1,081 with
  up > 1 (the one right is a one-sample signal whose only output is at phase 0), right (within
  1.5e-15) at all 647 with up = 1.
- Dataset (part 86): `reference/data/resample_poly.jsonl`, 319 points, 11 (up, down) pairs on
  signals of length 1, 3, 8 and 17; 222 fail, all 232 with up > 1 except the 10 one-sample
  signals at 2/3 and 2/5.
- Arbiter route (checklist step 2): the dataset's values come from SciPy's definition (gcd
  reduction, firwin taps with a Kaiser window, the upfirdn sum) in mpmath at 50 and 100 digits;
  `test_resample_poly_matches_the_upfirdn_route` checks it against an independent route (the
  window from its own Bessel series, the taps by direct sinc, the full upsample-filter-
  downsample convolution). Second opinion (step 3): SciPy is within 0.85 * 2^-53 of
  max(|r|, s) at every point (`test_resampling_scipy_within_the_tolerance_reason`).
- Gap-map row `scipy.signal.resample_poly` (fail).
