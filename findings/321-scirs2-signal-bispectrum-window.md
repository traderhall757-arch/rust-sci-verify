# 321: scirs2-signal bispectrum applies its window twice

- **Crate / version:** scirs2-signal 0.6.6 (`higher_order::bispectrum`, and `cumulative_bispectrum`, which adds it up)
- **Severity:** high (silently wrong: 3.375 instead of 8 at frequency 0 of a constant)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150 while fixing finding 260 in the same file). **Fixed** in the held patch.
- **Affected inputs:** every signal with a window other than none or "boxcar"; the frequencies for odd `nfft` (also of `bicoherence`, `skewness_spectrum` and `biamplitude`); a panic where
  `n_segments` asks for more segments than fit.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_signal::higher_order::bispectrum;
fn main() {
    // The Hann window for 4 samples is [0, 0.5, 1, 0.5], so at frequency 0 the sum is 2 and its cube is 8
    let ones = Array1::from_elem(4, 1.0);
    let (b, f, _) = bispectrum(&ones, 4, Some("hann"), None, 1.0).unwrap();
    println!("{:.4} at {:?}", b[[0, 0]], f.to_vec());
    // 7 bins have the frequencies k / 7
    let (_, f, _) = bispectrum(&ones, 7, None, None, 1.0).unwrap();
    println!("{:.4}", f);
    // 100 segments of 4 samples do not fit into 8 samples
    let r = std::panic::catch_unwind(|| bispectrum(&Array1::from_elem(8, 1.0), 4, None, Some(100), 1.0).is_ok());
    println!("{r:?}");
}
```

Output:

```text
3.3750 at [0.0, 0.25, 0.5]
[0.0000, 0.1667, 0.3333, 0.5000]
thread 'main' panicked at src/higher_order.rs:412:12: attempt to subtract with overflow
Err(Any { .. })
```

## Expected

The argument is documented as "Window function name (e.g., "hann", "hamming")".

| Input | Crate | mpmath | By hand |
|---|---|---|---|
| four ones, "hann", (0, 0) | 3.375 | 8 | the window's sum is 0 + 1/2 + 1 + 1/2 = 2, and X(0)^2 conj(X(0)) = 2^3; the crate has the sum of squares, 1.5^3 |
| `nfft` = 7, last frequency | 0.5 | 3/7 = 0.4286 | bin 3 of 7 |

SciPy has no such function.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150): the segments are multiplied by the window once, the frequencies are k fs / nfft, and as many segments are averaged as fit. The release is wrong at 24 of the 43 points
of the new dataset `bispectrum`, the fix at none.

Off-grid (scratch scan, seed 15001): 500 random signals of 4 to 90 samples with 2 to 20 bins, with and without the Hann window, against mpmath: the release wrong at 399, the fix at none (worst 3.1e-16 of the scale).

## Notes

- Root cause (`src/higher_order.rs`): `compute_welch_bispectrum` multiplies the segment by the window and passes it to `compute_direct_bispectrum`, which does so again. The axes are `linspace(0, fs / 2, nfft / 2 + 1)`, right for even `nfft` only. The start of a segment beyond the
  signal's end is subtracted from the end.
- Arbiter route (checklist step 2): the dataset's direct transforms against the two-dimensional transform of the triple correlation, `test_higher_order_spectra_match_the_triple_correlation`, and `test_scirs2_signal_findings_321_to_323` for the values above.
- **Not changed:** `biamplitude` and `trispectrum` transform the first `nfft` samples of a longer signal, under a window for its whole length. Their documentation doesn't say what a longer signal gives.
- No row in the gap map.
