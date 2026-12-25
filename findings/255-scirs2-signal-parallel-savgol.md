# 255: scirs2-signal parallel_savgol_filter gives its output half a window late

- **Crate / version:** scirs2-signal 0.6.6 (`parallel_filtering_v2::parallel_savgol_filter`, also exported as
  `scirs2_signal::parallel_savgol_filter`)
- **Severity:** high (silently wrong: every feature of the signal moves by half a window, and a constant signal
  starts at -0.086 instead of 1)
- **Status:** approved (Claude, checklist complete, 2026-12-25; a lead of finding 099, confirmed in part 143)
- **Affected inputs:** every window above 1. For high orders (from about 6) the values are also wrong where they
  are shifted back.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_signal::parallel_savgol_filter;
fn main() {
    // The weights of 5 points and order 2 are [-3, 12, 17, 12, -3] / 35
    let mut x = Array1::zeros(12);
    x[5] = 35.0;
    println!("{:?}", parallel_savgol_filter(&x, 5, 2).unwrap().to_vec());
    let ones = Array1::from_elem(6, 1.0);
    println!("{:?}", parallel_savgol_filter(&ones, 5, 2).unwrap().to_vec());
}
```

Output:

```text
[0.0, 0.0, 0.0, 0.0, 0.0, -2.9999999999999973, 12.0, 16.999999999999996, 12.0, -2.9999999999999973, 0.0, 0.0]
[-0.08571428571428563, 0.25714285714285723, 0.7428571428571429, 1.0857142857142859, 1.0000000000000002, 1.0000000000000002]
```

## Expected

| Input | Crate | mpmath (exact fractions) | SciPy `savgol_filter` |
|---|---|---|---|
| 35 at sample 5 of 12, window 5, order 2 | 17 at sample 7 | [0, 0, 0, -3, 12, 17, 12, -3, 0, 0, 0, 0], 17 at sample 5 | agrees |
| six ones | -0.0857, 0.2571, 0.7429, 1.0857, 1, 1 | six ones | agrees |

## Fix

Part 143 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held,
not submitted (rule 8). The outputs are centered, and the first and last half window come from the
polynomials of the first and last window, so the result is that of `savgol_filter` (finding 099) in its default mode,
as in the crate's other `parallel_savgol_filter`, in `filter::parallel`. The sums still run in parallel. The weights
are those of `savgol_coeffs`. A signal shorter than the window is an error. Checked as
`scirs2_signal_fix::parallel_filtering_v2::parallel_savgol_filter` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)):
all 8 points pass (8 failed), worst 4.7e-16.

Off-grid (scratch scan against exact fractions, `default_rng(14305)`): 600 random signals of up to 5,000 samples, windows up to 21,
orders up to 8, tolerance 1e-13 of the largest sample: the release is wrong at 536 (all but windows of one sample), the fix at none
(worst 4.7e-16). Shifted back by half a window and without the ends, the release is still wrong at 39.

## Notes

- Root cause: `src/parallel_filtering_v2.rs:894-902` passes the weights to `parallel_fir_filter`, which sums the samples
  up to and including each output (y_i = sum c_j x_(i - j)); the sum for the middle of the window is then at its end.
  Samples before the start count as 0, hence the ends. The documentation does not mention a delay.
- The weights come from the inverse of V^T V for the powers of the sample number (`compute_savgol_coefficients`), which
  loses about twice the digits of the problem.
- Dataset: the 8 points of `savgol_filter` (part 85) that smooth in the mode interp
  (`crates/check-scirs2-signal/src/expected.rs`); its arbiter route is finding 099's (checklist step 2), and SciPy is within
  2^-48 at every point (step 3).
- Correction to finding 099, "Notes": the weights are right for low orders only.
