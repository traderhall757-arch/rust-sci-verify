# 260: scirs2-signal bicoherence is not between 0 and 1

- **Crate / version:** scirs2-signal 0.6.6 (`higher_order::bicoherence`, and `detect_phase_coupling`, which compares it with a
  threshold)
- **Severity:** high (silently wrong: up to 2.5e8 for a quantity between 0 and 1)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 146 while checking the file for finding 091). **Not fixed;** planned for part 150.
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

None yet: there are two usual normalizations (Y. C. Kim and E. J. Powers 1979; the one of the skewness function), and only the first is bounded by 1. It also needs the average over the
same segments as the bispectrum, which the code does not keep.

Off-grid (scratch scan, splitmix64, seed 14607): 300 random signals of 8 to 127 samples in one segment: the largest value is above 1 at all 300, up to 2.5e8.

## Notes

- Root cause (`src/higher_order.rs`): the bispectrum is divided by the square root of the product of three powers, which (1) are divided by `nfft` where the bispectrum is not, (2) are doubled for the
  negative frequencies, (3) come from the whole signal under one window, not from the segments, and (4) do not bound the bispectrum even so. `skewness_spectrum` divides by the same powers.
- Arbiter route (checklist step 2): `test_scirs2_signal_findings_257_to_260`; the test also gets the crate's three values from (1) and (2).
- No row in the gap map.
