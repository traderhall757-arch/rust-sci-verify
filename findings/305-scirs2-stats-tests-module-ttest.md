# 305: scirs2-stats tests::ttest_ind and tests::ttest_rel ignore the alternative and the NaN policy

- **Crate / version:** scirs2-stats 0.6.6 (`tests::ttest_ind`, `tests::ttest_rel`; `ttest_rel` with "propagate"; without default features)
- **Severity:** high (silently wrong: 0.097 instead of 0.951 or 0.049)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** every one-sided test with the two functions of the module `tests`: they return the two-sided p-value and say so in the result's `alternative`. Every sample with a NaN and the policy "omit" or
  "raise": NaN instead of the test without it, or of an error. `scirs2_stats::ttest_ind` and `ttest_rel`, which live in `tests::ttest`, are not affected; but `ttest_rel` with "propagate" leaves
  pairs with a NaN out, as with "omit", where `ttest_ind` gives NaN.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::tests::ttest::{self, Alternative::{Greater, Less, TwoSided}};
use scirs2_stats::tests;
fn main() {
    let before = array![68.5, 70.2, 65.3, 72.1, 69.8];
    let after = array![67.2, 68.5, 66.1, 70.3, 68.7];
    let (x, y) = (before.view(), after.view());
    for side in [TwoSided, Less, Greater] {
        // The functions of the module and those of its submodule, which scirs2_stats::ttest_* are.
        let r = [tests::ttest_rel(&x, &y, side, "raise"), ttest::ttest_rel(&x, &y, side, "raise"),
            tests::ttest_ind(&x, &y, true, side, "raise"), ttest::ttest_ind(&x, &y, true, side, "raise")];
        let p = r.map(|r| r.unwrap().pvalue);
        println!("{side:?}: paired {:?} and {:?}, independent {:?} and {:?}", p[0], p[1], p[2], p[3]);
    }
    let gap = array![68.5, 70.2, f64::NAN, 72.1, 69.8];
    let p = |r: scirs2_stats::error::StatsResult<ttest::TTestResult<f64>>| r.map(|r| r.pvalue).map_err(|_| "an error");
    println!("NaN, omit: {:?} and {:?}", p(tests::ttest_ind(&gap.view(), &y, true, TwoSided, "omit")), p(ttest::ttest_ind(&gap.view(), &y, true, TwoSided, "omit")));
    println!("NaN, raise: {:?} and {:?}", p(tests::ttest_ind(&gap.view(), &y, true, TwoSided, "raise")), p(ttest::ttest_ind(&gap.view(), &y, true, TwoSided, "raise")));
    println!("NaN, propagate: ttest_ind {:?}, ttest_rel {:?}", p(ttest::ttest_ind(&gap.view(), &y, true, TwoSided, "propagate")), p(ttest::ttest_rel(&gap.view(), &y, TwoSided, "propagate")));
}
```

Output:

```text
TwoSided: paired 0.09710264452263173 and 0.09710264452263173, independent 0.4666269203325246 and 0.4666269203325246
Less: paired 0.09710264452263173 and 0.9514486777386841, independent 0.4666269203325246 and 0.7666865398337377
Greater: paired 0.09710264452263173 and 0.048551322261315866, independent 0.4666269203325246 and 0.2333134601662623
NaN, omit: Ok(NaN) and Ok(0.09707474455454435)
NaN, raise: Ok(NaN) and Err("an error")
NaN, propagate: ttest_ind Ok(NaN), ttest_rel Ok(0.0029639233856351144)
```

## Expected

| Test | Crate, module `tests` | mpmath (true value) | SciPy |
|---|---|---|---|
| paired, less | 0.09710264452263173 | 0.9514486777386842 | 0.9514486777386842 |
| paired, greater | 0.09710264452263173 | 0.04855132226131571 | 0.048551322261315706 |
| independent, less | 0.4666269203325246 | 0.7666865398337331 | 0.7666865398337354 |
| independent, greater | 0.4666269203325246 | 0.2333134601662669 | 0.2333134601662646 |
| NaN, omit | NaN | 0.0970747445545437 | 0.09707474455454417 |
| NaN, propagate, `ttest_rel` | 0.0029639233856351144 | NaN by its own rule | NaN |

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). Both functions call those of `tests::ttest` now, and `ttest_rel`
passes the NaN on. Fixed in full: checked as `scirs2_stats_fix::tests::ttest_ind` and `ttest_rel` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 130 and 324 points pass (87 and 258 failed), worst 1.5e-14 and 6.9e-14 (tolerances 1e-12 and 5e-12). The policy is tested in
`crates/check-scirs2-stats/src/fix_hypothesis.rs`. The result's `info`, which was empty in the two functions, describes the test as in the others.

Off-grid (scratch scan, seed 12905): 400 pairs of samples for `tests::ttest_ind` and 2,000 for `tests::ttest_rel`, all alternatives: the release is wrong at 395 and 1,490, the fix at none (worst 6.4e-14).

## Notes

- Root cause: `src/tests/mod.rs` names the parameters `_alternative` and `nan_policy` and uses neither. `src/tests/ttest.rs` runs the one-sample test on the
  differences with the policy "omit", whatever the caller's.
- Checklist step 2: the datasets `ttest_ind` and `ttest_1samp` with their tests in `reference/tests/test_functions.py`; the paired test is the one-sample test of the differences.
- Lists `TTEST_IND_SIDE` (64 points) and `TTEST_REL_SIDE` (216) in `crates/check-scirs2-stats/src/expected.rs`. The other failures of the two functions are findings
  [188](188-scirs2-stats-ttest-tail.md) and [189](189-scirs2-stats-ttest-size.md).
- Nothing was sent to the crate's authors.
