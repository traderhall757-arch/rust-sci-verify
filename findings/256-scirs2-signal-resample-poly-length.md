# 256: scirs2-signal resample_poly uses too short a filter for downsampling

- **Crate / version:** scirs2-signal 0.6.6 (`resampling::resample_poly`, and `resample`, which calls it)
- **Severity:** high (silently wrong: frequencies that the new rate cannot hold stay in the signal, up to 57% of their size at
  1/16, and appear as other frequencies)
- **Status:** approved (Claude, checklist complete, 2026-12-25; a lead of finding 146, confirmed in part 143)
- **Affected inputs:** every down > up after dividing by their greatest common divisor, with the default configuration or
  a `filter_half_length`; worse the larger down / up. Upsampling has the documented length.

`ResamplingConfig::filter_half_length` is documented as the "number of zero-crossings on each side", and the quality presets are
such numbers (10 for the default). The zero crossings of the filter are max(up, down) samples of the
upsampled signal apart. The crate takes `up` samples for each, so when downsampling by 16 the filter ends after 10 / 16 of
the first one.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::resampling::{resample_poly, ResamplingConfig, WindowType};
fn main() {
    // SciPy's default filter: 10 zero crossings on each side, cutoff 1, Kaiser window with beta 5
    let scipy = ResamplingConfig {
        filter_half_length: Some(10),
        cutoff: 1.0,
        window: WindowType::Kaiser { beta: 5.0 },
        ..ResamplingConfig::default()
    };
    println!("{:?}", resample_poly(&[1.0], 1, 8, Some(&scipy)).unwrap());
    let x: Vec<f64> = (1..=9).map(f64::from).collect();
    println!("{:?}", resample_poly(&x, 1, 8, Some(&scipy)).unwrap());
    // The largest output, away from the ends, for a tone at 1.5 times the new Nyquist frequency,
    // with the crate's default filter
    for down in [2, 8, 16, 50] {
        let step = 1.5 * std::f64::consts::PI / down as f64;
        let x: Vec<f64> = (0..100 * down).map(|i| (step * i as f64).cos()).collect();
        let y = resample_poly(&x, 1, down, None).unwrap();
        println!("1/{down}: {:.6}", y[15..85].iter().map(|v| v.abs()).fold(0.0, f64::max));
    }
}
```

Output:

```text
[0.13292237049060895]
[1.7118715591693507, 3.9752123058106705]
1/2: 0.000383
1/8: 0.195460
1/16: 0.571093
1/50: 0.940185
```

## Expected

| Input | Crate | mpmath | SciPy `resample_poly` |
|---|---|---|---|
| [1], 1/8 | 0.13292237049060895 | 0.1250831935330283 | agrees |
| 1 to 9, 1/8 | [1.71187, 3.97521] | [2.2397107043503515, 4.249208737922907] | agrees |
| tone, 1/8 | 0.195 | - | 0.00034 (its own filter) |
| tone, 1/16 | 0.571 | - | 0.00033 |

## Fix

Part 143 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held,
not submitted (rule 8). The filter has 2 half max(up, down) + 1 taps, as SciPy's. The tones above are left
at 0.0004 or less for every factor. Checked as `scirs2_signal_fix::resampling::resample_poly` with 10 zero crossings, SciPy's number,
at every point of `resample_poly` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)): all 319 pass, worst 1.1e-16.

Off-grid (scratch scan against SciPy, `default_rng(14306)`, 10 zero crossings, cutoff 1, beta 5): 1,000 random signals of up to 199
samples, factors up to 12 and downsampling up to 199: the release is wrong at all 607 with down > up, the fix at none of
the 1,000 (worst 1.4e-15). (The release is wrong at the 313 with up > down as well, for the reason of finding 146.)

What stays a choice of the crate: its default cutoff 0.9 and beta 6, where SciPy has 1 and 5.

## Notes

- Root cause: `src/resampling/mod.rs`, `let filter_len = 2 * filter_half * p.max(1) + 1`: `p` is `up`; the cutoff two lines
  above uses `p.max(q)`.
- Code that set `filter_half_length` to 10 `down` to get around this (as this project's checks did for finding 146) gets a filter
  `down / up` times too long after the fix: right, but slower.
- No dataset point shows it by itself: the check of the release gives it the longer filter, to keep finding 146 apart. The test
  `downsampling_removes_what_the_new_rate_cannot_hold` in `crates/check-scirs2-signal/src/fix.rs` shows the release wrong and the
  fix right.
- Arbiter route (checklist step 2): the dataset's, against `_resample_poly_upfirdn`, for the two examples in
  `test_scirs2_signal_findings_254_to_256_fail_rule_c`; SciPy agrees (step 3).
