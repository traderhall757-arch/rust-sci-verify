# 330: scirs2-signal's filter banks use a wrong Kaiser window

- **Crate / version:** scirs2-signal 0.6.6 (`filter_banks::CosineModulatedFilterBank` with `FilterBankWindow::Kaiser`, `resampling::multirate::PerfectReconstructionFilterBank`; `window::optimization::batch_generate_windows` and `SimdWindowGenerator::kaiser_simd`, `window::dpss_approximation`)
- **Severity:** high (silently wrong: 0.110 instead of 0.017 at the ends of the prototype; the last three functions: low, 5e-9 here and up to 3e-8, and 0 or NaN for beta above 709)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** every beta and every length above 2.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_signal::filter_banks::{CosineModulatedFilterBank, FilterBankWindow};
use scirs2_signal::window::dpss_approximation;
use scirs2_signal::window::optimization::{batch_generate_windows, BatchWindowType};
fn main() {
    let bank = CosineModulatedFilterBank::new(5, 1, FilterBankWindow::Kaiser(5.0)).unwrap();
    println!("{:.6?}", bank.prototype.to_vec());
    // The fourth of 9 samples of a Kaiser window
    println!("{:.12}", batch_generate_windows(BatchWindowType::Kaiser(5.0), &[9], true).unwrap()[0][3]);
    println!("{:.12}", dpss_approximation(9, 2.5, true).unwrap()[3]);
    println!("{:?}", batch_generate_windows(BatchWindowType::Kaiser(800.0), &[5], true).unwrap()[0]);
}
```

Output:

```text
[0.110347, 0.240722, 0.297863, 0.240722, 0.110347]
0.868017154405
0.833117729226
[0.0, 0.0, NaN, 0.0, 0.0]
```

## Expected

| Input | Crate | mpmath | SciPy |
|---|---|---|---|
| prototype of 5 samples, beta = 5, first | 0.110347 | 0.016847 | `get_window(("kaiser", 5), 5, fftbins=False)` over its sum: 0.016847 |
| the same, middle | 0.297863 | 0.458900 | 0.458900 |
| 9 samples, beta = 5, the fourth | 0.868017154405 | 0.868017159478 | 0.868017159478 |
| 5 samples, beta = 800 | 0, 0, NaN, 0, 0 | 1 in the middle, 3.0e-47 beside it | NaN in the middle |

## Fix

In `fixes/scirs2-signal/` (part 150, second pull request; no copy in the fix crate, since one line changes in each; unit tests in the patch check them against `window::kaiser`): I0(beta sqrt(1 - x^2)) / I0(beta) with the I0 of finding 092 (`bessel_i0_ratio`, which is in the fix crate). The release is wrong at 63 and 70 of the 70 points of the new dataset `kaiser_prototype`, with the patch at none.

Off-grid (scratch scan, seed 15101): 120 random windows of 2 to 59 samples with beta from 0.1 to 250: the filter bank wrong at 116, `batch_generate_windows` at all (worst 3.4e-8); with the patch none (worst 4.8e-16).

## Notes

- Root cause: `sqrt(beta * (1 - x * x))` in `src/filter_banks.rs` and `src/resampling/multirate.rs`, and four copies of a polynomial for I0 with 7 digits (Abramowitz and Stegun 9.8.1 and 9.8.2), which multiplies by exp(x).
- **A lead that is right:** the fifth copy, in `src/spectral/legacy.rs`, is for `f32`, where 7 digits are all there are.
- `dpss_approximation` stays what it says, a Kaiser window in place of the true sequence.
- Arbiter route (checklist step 2): `test_kaiser_prototype_matches_the_integral`.
