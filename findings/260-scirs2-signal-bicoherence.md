# 260: scirs2-signal bicoherence is not between 0 and 1

- **Crate / version:** scirs2-signal 0.6.6 (`higher_order::bicoherence`, `detect_phase_coupling`, which compares it with a
  threshold, and `skewness_spectrum`)
- **Severity:** high (silently wrong: up to 2.5e8 for a quantity between 0 and 1)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 146 while checking the file for finding 091). **Fixed** in the held patch (part 150).
- **Affected inputs:** every signal.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_signal::higher_order::bicoherence;
fn main() {
    let x = Array1::from(vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    let (b, _) = bicoherence(&x, 8, None, None, 1.0).unwrap();
    println!("{:.4}", b);
}
```

Output:

```text
[[22.6274, 11.3137, 11.3137, 11.3137, 22.6274],
 [11.3137, 8.0000, 8.0000, 11.3137, 0.0000],
 [11.3137, 8.0000, 11.3137, 0.0000, 0.0000],
 [11.3137, 11.3137, 0.0000, 0.0000, 0.0000],
 [22.6274, 0.0000, 0.0000, 0.0000, 22.6274]]
```

## Expected

The documentation says "The bicoherence is a normalized version of the bispectrum, with values between 0 and 1".

| Impulse of 8 samples, one segment | Crate | mpmath | By hand |
|---|---|---|---|
| (0, 0) | 22.6274 | 1 | with one segment, abs(X1 X2 conj(X12)) / (abs(X1 X2) abs(X12)) = 1 |
| (0, 1/8) | 11.3137 | 1 | the same |
| (1/8, 1/8) | 8.0000 | 1 | the same |

SciPy has no such function.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150). **The definition** is that of Y. C. Kim and E. J. Powers, "Digital bispectral analysis and its applications to nonlinear wave interactions", IEEE Trans. Plasma Science 7
(1979), 120-131: |<X1 X2 conj(X12)>| / sqrt(<|X1 X2|^2> <|X12|^2>), with the averages over the same segments. By the inequality of Cauchy and Schwarz it is at most 1, as the crate's documentation promises. Rejected: the
root of P1 P2 P12, the skewness function's denominator (M. J. Hinich 1982), which can be exceeded; and the square, which Kim and Powers use too, because the crate returns the root.

- Beyond f1 + f2 = fs / 2 the value is 0, as before, now also in the corner (fs / 2, fs / 2). A bin that is 0 but for rounding counts as 0, whatever the size of the signal (before: below 1e-10).
- `skewness_spectrum` keeps the formula that its code states, |B(f, f)| / P(f)^1.5. Both are densities from the same segments now, over the window's sum of cubes and of squares, as Hinich's, so independent values have their own skewness
  at every frequency. Hinich's function itself has P(f) P(2f)^0.5 there; that would be another function, and is not taken.
- `detect_phase_coupling` returns an error for a signal that holds one segment only (fewer than 1.5 `nfft` samples): its bicoherence is 1 everywhere, so every pair of frequencies would be reported. `bicoherence` itself says so in its documentation.

| Function | Dataset | Release wrong | Fix wrong |
|---|---|---|---|
| `higher_order::bicoherence` | `bicoherence` | 43 of 43 | 0 |
| `higher_order::skewness_spectrum` | `skewness_spectrum` | 43 of 43 | 0 |

Off-grid (scratch scans, splitmix64, seeds 14607 and 15001): 300 random signals of 8 to 127 samples: in one segment the largest value of the release is above 1 at all 300, up to 2.5e8, in several segments up to 9.7e9; with the fix never above 1. 500 random signals of 4 to 90 samples with 2 to 20 bins against mpmath, for each of the
two functions: the release wrong at all, the fix at none (worst 2.2e-16 of the scale). Of three tones whose phases go together the fix gives above 0.8 at their pair of frequencies, of three with phases of their own below 0.4 (200 segments of 32 samples).

## Notes

- Root cause (`src/higher_order.rs`): the bispectrum is divided by the square root of the product of three powers, which (1) are divided by `nfft` where the bispectrum is not, (2) are doubled for the
  negative frequencies, (3) come from the whole signal under one window, not from the segments, and (4) do not bound the bispectrum even so. `skewness_spectrum` divides by the same powers.
- Arbiter route (checklist step 2): `test_scirs2_signal_findings_257_to_260`; the test also gets the crate's three values from (1) and (2). The datasets by the transform of the triple correlation: `test_higher_order_spectra_match_the_triple_correlation`, and `test_skewness_spectrum_of_independent_values`.
- No row in the gap map.
