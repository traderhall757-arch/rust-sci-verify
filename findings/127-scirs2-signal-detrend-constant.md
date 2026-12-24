# 127: scirs2-signal detrend("constant") sums the mean naively and loses digits on long arrays with a large offset

- **Crate / version:** scirs2-signal 0.6.6 (`detrend::detrend` with type "constant")
- **Severity:** low (beyond the array allowance only for long arrays whose spread is tiny next to their offset; at most about 3.3e-11 of the data's size in the scans)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 83 added the `detrend` dataset and its tested route; drafted in the part 63d spot check, 2026-12-11, judged wrong against "4 x SciPy"; rejudged under array rule C and set to inaccurate by the owner in part 72, 2026-12-12: "Overrule all three"; kept as a draft in part 64 until a dataset). The dataset itself passes: the failures need arrays of about 1e5 values or more, too long for a data file
- **Affected inputs:** judged by array rule C (owner, 2026-12-12; `docs/array-rule-proposal.md`): each element passes when |v_i - r_i| <= 1e-13 max(|r_i|, s_i), with s_i = |x_i| + mean |x|. The crate fails when the values are nearly equal (spread about 1e-8 of the offset or less) and the array is long: at offset 1e12 with a spread of about 100, 1.7 times the allowance at n = 1e5, 12 at n = 1e6, 330 at n = 1e7; at n = 1e6, 1.6 times at offset 1e11 and 30 at 1e13. Arrays of 4,000 or fewer values pass at every offset tried (0, 1e4, 1e8, 1e12), and so do arrays up to 1e7 values at offsets 1e4 and 1e8. Linear detrend (part 83's C scale adds the slope term |t_i - tbar| sum_k |t_k - tbar| |x_k| / sum_k (t_k - tbar)^2) fails the same way, because its mean is the same left-to-right sum: on the Reproduction's input, 1.70 times the allowance.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6 --no-default-features
use scirs2_signal::detrend::detrend;
fn main() {
    // n = 100000 samples: 1e12 + 1e-3*i + 1e-2*(U_i - 0.5), U_i from a 64-bit LCG (seed 2).
    let (n, mut s) = (100_000usize, 2u64);
    let x: Vec<f64> = (0..n).map(|i| {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        1e12 + 1e-3 * i as f64 + 1e-2 * ((s >> 11) as f64 / 9007199254740992.0 - 0.5)
    }).collect();
    let r = detrend(&x, Some("constant")).unwrap();
    println!("r[0] = {:.17e}", r[0]);
    println!("mean used = {:.17e}", x[0] - r[0]);
}
```

Output:

```text
r[0] = -5.03375244140625000e1
mean used = 1.00000000005034021e12
```

## Expected

The exact mean of the 100,000 doubles (integer arithmetic on their exact values; mpmath
`fsum` at 60 and 100 digits gives the same) is 1000000000049.9995..., so the exact
r[0] = -49.99681927368164 and max |r| = 50.002. The crate's mean is 0.3407 too large, and
every element is off by that amount (x_i - mean is exact here). Against the C allowance,
1e-13 x (|x_i| + mean |x|) = about 0.2, that is 1.70 times the allowance. SciPy 1.18.1
(pairwise summation) gives r[0] = -49.996826171875, an error of 6.9e-6 (3.4e-5 of the
allowance).

Part 63's original case, the same LCG with n = 4,000 at offset 1e8 (crate r[0] =
-1.99683915078639984, exact -1.99683954470232128), passes under C: part 69 measured 0.020
of the allowance.

## Fix

Milestone 12, part 112 (2026-12-24): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-s-length-nine-windows-and-detrend-s-mean.patch), held,
not submitted (rule 8). The sums of the constant and the linear type are pairwise,
in blocks of 128 terms (Higham 1993), and `detrend_axis` calls `detrend` for both.
Checked as `scirs2_signal_fix::detrend::detrend` and `detrend_axis` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)): all 274
points pass, as they did before (worst 3.9e-16). The Reproduction's 100,000 samples
are a test of their own in `crates/check-scirs2-signal/src/fix.rs`, against exact
fractions: the release is 1.70 times the allowance off for both types, the fix less than
0.01 times. Up to 128 samples the fix gives the release's bits.

Off-grid (scratch scan, `default_rng(11203)`): the shape of part 72's scans with
offsets 0, 1e4, 1e8, 1e11, 1e12 and 1e13, 100 to 100,000 samples, both types (624
cases), and 0, 1e8 and 1e12 with 1,000,000 samples (6 cases), all against exact
fractions: the fix is never above 0.009 of the allowance (at 100 samples, where
it is the release's sum), the release up to 9.0 times it at 100,000 and 12 at 1,000,000.
The scan also met a case this finding did not list: linear detrend of 1,000,000
samples **without** an offset, where the release is 32 times the allowance off,
because the sums for the slope are left-to-right as well. The patch covers them.

Not in the patch: `spectral/legacy.rs` has a copy of its own of both types
(`apply_detrend`, used by `periodogram`, `welch` and `stft`).

## Notes

- Root cause: `src/detrend.rs:92` computes the mean as `x.iter().sum() / n`, a left-to-right
  sum; NumPy uses pairwise summation. When the summands are nearly equal, the rounding
  errors of the running sum stop cancelling and grow with n; pairwise summation keeps
  them near log n. A Python copy of the left-to-right sum reproduces the crate bit for bit
  (checked on this input, on part 63's input and on four more long arrays). The same
  pattern is at line 102 (linear) and lines 519 and 547 (`detrend_axis`).
- History: part 63 judged the row wrong against max(1e-13, 4 x SciPy's normwise error);
  its worst was 1.25e-6 normwise at offset 1e8, n = 100. Array rule C drops the SciPy
  yardstick, and under C every case part 63 tested passes. The owner set the row to
  inaccurate in part 72 (`docs/judgment-calls-review.md`).
- Off-grid (part 72 scratch scans): x_i = OFF + 1e-3 i + N(0, 1e-2). numpy
  `default_rng(72)`: OFF in {0, 1e4, 1e8, 1e12}, n in {100, 1000, 4000} (40 arrays each),
  1e5 (10), 1e6 (4), 1e7 (2; not at offset 0). Worst ratio to the C allowance: 0.11 at
  offset 0, 0.81 at 1e4, 0.35 at 1e8, and at 1e12: 0.053 up to n = 4000, 1.7 at 1e5, 12 at
  1e6, 330 at 1e7. `default_rng(7202)`, n = 1e6, one array per offset: 0.10 at 1e9, 0.15 at
  1e10, 1.6 at 1e11, 5.3 at 3.14e11, 12 at 1e12, 15 at 2.7e12, 30 at 1e13. SciPy's worst
  anywhere is 0.0037 of the allowance.
- Gap-map row `scipy.signal.detrend` (`docs/gap-map/spot-checks.csv`; `scores.csv` basis
  `dataset here, crate wrong` since part 83, gap 1 as before).
- Dataset (part 83): `reference/data/detrend.jsonl`, 274 points at lengths 1 to 64 with
  constant and linear, including this finding's shape (offset 1e12, slow ramp, decimal noise)
  at 64 samples. The crate passes every point (worst 3.9e-16 of max(|r|, s)): at 64 samples
  the left-to-right mean errs by 0.0003 of the allowance (`test_detrend_finding_127_is_the_left_to_right_mean`).
  Part 83 scratch check, linear: the Reproduction's 1e5 samples, the crate's formulas copied
  in Python (left-to-right sums, centred slope, intercept form) against exact fractions,
  every 97th element: 1.70 times the allowance.
- Arbiter route (checklist step 2): the dataset detrends in exact fractions (the line through
  the centroid); `test_detrend_matches_the_normal_equations` compares it with the normal
  equations of the uncentred fit a + b t, also in exact fractions, on every grid point and
  on random signals of lengths 1 to 65 (identical results). Second opinion (step 3): SciPy
  agrees within the tolerance at every point (`test_detrend_scipy_agrees_at_every_point`;
  within 2^-48 of max(|r|, s) on the grid and on random signals up to length 300 with
  offsets to 1e12, `test_detrend_scale_bounds_a_double_evaluation`).
