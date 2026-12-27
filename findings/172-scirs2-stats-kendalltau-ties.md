# 172: scirs2-stats kendalltau p-values are wrong or NaN for tied samples, and tau-c is wrong

- **Crate / version:** scirs2-stats 0.6.6 (`kendalltau`; without default features)
- **Severity:** high (silently wrong: p = 1.2e-4 where it is 0.28; tau-c above 1)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** (1) every tau-b p-value of samples with ties: off by 0.2% to many orders of
  magnitude, or NaN (from n = 7 on in the scan, and at every n above 42). (2) tau-c, except where the smaller number
  of distinct values is 2 or tau is 0, and its p-value everywhere but where that is 1. tau-b itself is right, and so are its two-sided
  p-values without ties (n >= 4).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::kendalltau;
fn main() {
    // The example of SciPy's documentation: tau-b -0.4714, p 0.2827.
    let (x, y) = (array![12.0, 2.0, 1.0, 12.0, 2.0], array![1.0, 4.0, 7.0, 1.0, 0.0]);
    for v in ["b", "c"] {
        println!("tau-{v}: {:?}", kendalltau(&x.view(), &y.view(), v, "two-sided").unwrap());
    }
    // 20 values on five levels against the same levels, slightly shuffled.
    let x: Array1<f64> = (0..20).map(|i| f64::from(i / 4)).collect();
    let y: Array1<f64> = (0..20).map(|i| f64::from((i + 7 * (i % 3)) / 5)).collect();
    for v in ["b", "c"] {
        println!("n = 20, tau-{v}: {:?}", kendalltau(&x.view(), &y.view(), v, "two-sided").unwrap());
    }
}
```

Output:

```text
tau-b: (-0.47140452079103173, 0.2874831229500154)
tau-c: (-0.64, 0.00012303431036651035)
n = 20, tau-b: (0.5934081508817807, NaN)
n = 20, tau-c: (0.97, 5.5757356973980854e-142)
```

## Expected

| Input | Crate (tau, p) | mpmath (true value) | SciPy `method='asymptotic'` |
|---|---|---|---|
| x = [12, 2, 1, 12, 2], y = [1, 4, 7, 1, 0], tau-b | -0.47140452079103173, 0.2874831229500154 | -0.4714045207910317, 0.28274545993277456 | -0.4714045207910316, 0.28274545993277467 |
| the same, tau-c | -0.64, 0.00012303431036651035 | -0.48, 0.28274545993277456 | -0.48, 0.28274545993277467 |
| the n = 20 samples of the program, tau-b | 0.5934081508817807, NaN | 0.5934081508817807, 0.0010628017411495605 | 0.5934081508817806, 0.0010628017411495592 |
| the same, tau-c | 0.97, 5.5757356973980854e-142 | 0.60625, 0.0010628017411495605 | 0.60625, 0.0010628017411495592 |

The first is the example of SciPy's documentation.

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). `kendalltau` takes the variance of the score from the sizes of the
tied groups (Kendall, Rank Correlation Methods, chapter 4), in wide integers, and tau-c the smaller number of distinct values. The pairs are counted in 64 bits; before, the count overflowed
above about 65,000 values. Fixed in full: checked as `scirs2_stats_fix::correlation::kendalltau` and `kendall_tau` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 161 points of
`kendalltau` pass (101 failed, with finding 171) and all 12 of `kendalltau_long` (11 failed), worst 9.5e-15.

Off-grid (scratch scan, seed 12902): 600 tests on 2 to 8 levels, tau-b and tau-c: the release is wrong at 584, the fix at none (worst 2.5e-15). It is also faster: 0.48 instead
of 3.4 ms for 1,000 values.

## Notes

- Root cause: `src/correlation.rs:1783-1791`. The tie terms of the variance of S are sums over the
  groups of equal values, sum t (t - 1) (2 t + 5) with t the size of a group; the code puts the total number of
  tied pairs in place of t, which soon makes the variance negative (NaN). `:1794` and `:415` take m, the
  smaller number of distinct values, as `n.min(2)`, that is 2 for every sample, and the variance of tau-c is a
  formula in that m rather than in the data.
- Checklist step 2 (part 96): `_mp_kendalltau` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the sign-matrix definition of tau-b, Stuart's bound for tau-c, the variance of S over every ordering of tied samples, the example of SciPy's documentation and `mpmath.ncdf`.
- On `kendalltau` (tolerance 5e-13) 36 points fail this way: 24 tau-b p-values (6 NaN) and
  all 12 tau-c points; list `KENDALL_TIES` in `crates/check-scirs2-stats/src/expected.rs`. The other tied
  points, one-sided against the sign, are finding 171.
- On `kendalltau_long` (part 120, 12 samples of up to 8,000 values) all 11 with ties fail: 2 with NaN and 9 with a panic, `attempt to multiply with overflow`, because the same products (`:1783-1791`) pass 2^64 in `usize`.
  A release build wraps around instead: for the two groups of 20 and the yes-or-no answer of [finding 272](272-kendalls-tau-b-long-ties.md) at 4,000 values it gives p = 1.4e-11 where it is 2.1e-10. The 3,000 values without ties are right. List `KENDALL_LONG`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9604, samples of n = 4 to 60 on 2 to 8 levels:
  all 305 tau-b p-values not covered by finding 171 are wrong, 242 of them NaN, the others by 0.2% or more. tau-c
  is wrong in 495 of 544 tests (above 1 in size in 220).
- Gap-map row `scipy.stats.kendalltau`, where scirs2-stats is the other full match. For tied data
  anofox-statistics `kendall` is right to 10 digits (finding 100).
- Nothing was sent to the crate's authors.
