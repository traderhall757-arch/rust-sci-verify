# 308: scirs2-stats one_way_anova loses small p-values and depends on the unit and the offset

- **Crate / version:** scirs2-stats 0.6.6 (`tests::anova::one_way_anova`, also `scirs2_stats::one_way_anova`; without default features)
- **Severity:** high (silently wrong: p = 0 instead of 4.5e-24; F wrong in the 4th digit for data around 1e12)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) p below about 1e-5: the absolute error is about 1e-16, so the relative one 1e-16 / p, and p is 0 below 1e-16. (2) Data far from 0 compared with their spread: the relative error
  of F is about 1e-16 times offset / spread. (3) Values above about 1e153 or spreads below 1e-161: NaN; next to these limits wrong digits. `tukey_hsd` takes its mean square error from here.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::one_way_anova;
fn test(name: &str, groups: [Array1<f64>; 3]) {
    let r = one_way_anova(&[&groups[0].view(), &groups[1].view(), &groups[2].view()]).unwrap();
    println!("{name}: F = {:?}, p = {:?}", r.f_statistic, r.p_value);
}
fn main() {
    let groups = [array![0.125, 0.5, 0.25], array![0.625, 0.25, 0.875], array![0.75, 1.25, 1.0]];
    for shift in [0.0, 5.0, 100.0, 2000.0] {
        test(&format!("groups moved apart by {shift}"), [groups[0].clone(), &groups[1] + shift, &groups[2] + 2.0 * shift]);
    }
    for offset in [1e8, 1e12] {
        test(&format!("all plus {offset:e}"), groups.clone().map(|g| g + offset));
    }
    for unit in [1e-160, 1e-170, 1e160] {
        test(&format!("all times {unit:e}"), groups.clone().map(|g| g * unit));
    }
}
```

Output:

```text
groups moved apart by 0: F = 5.763157894736842, p = 0.0401219334747458
groups moved apart by 5: F = 1303.657894736842, p = 1.2102583157869162e-8
groups moved apart by 100: F = 457963.6578947368, p = 3.3306690738754696e-16
groups moved apart by 2000: F = 181959163.6578947, p = 0.0
all plus 1e8: F = 5.763157828858023, p = 0.04012193437962008
all plus 1e12: F = 5.763697504653491, p = 0.040114522609599024
all times 1e-160: F = 5.753731343283582, p = 0.04025169033481413
all times 1e-170: F = NaN, p = NaN
all times 1e160: F = NaN, p = NaN
```

## Expected

| Groups | Crate (F, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| moved apart by 5 | 1303.657894736842, 1.2102583157869162e-8 | 1303.657894736842, 1.210258311386811e-8 | 1303.6578947368107, 1.210258311386898e-8 |
| moved apart by 100 | 457963.6578947368, 3.3306690738754696e-16 | 457963.65789473685, 2.8110086542815067e-16 | 457963.65789193084, 2.811008654333177e-16 |
| moved apart by 2000 | 181959163.6578947, 0 | 181959163.65789473, 4.481691379854496e-24 | 181959164.2287164, 4.481691337676133e-24 |
| all plus 1e8 | 5.763157828858023, 0.04012193437962008 | 5.7631578947368425, 0.04012193347474575 | 5.763157894736842, 0.04012193347474575 |
| all plus 1e12 | 5.763697504653491, 0.040114522609599024 | 5.7631578947368425, 0.04012193347474575 | 5.763157894736842, 0.04012193347474575 |
| all times 1e-160 | 5.753731343283582, 0.04025169033481413 | 5.763157894736842, 0.040121933474745755 | 5.746268656716418, 0.040354811609255845 (also wrong) |
| all times 1e160 | NaN, NaN | 5.763157894736841, 0.04012193347474576 | NaN, NaN (also wrong) |

F does not change when all values are moved by an exact amount or multiplied by a constant.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The sums of squares are formed relative
to the first value and to a power of two next to the largest distance from it, in twice the working precision, and the p-value is the upper tail of the F distribution (`F::sf`). Checked as `scirs2_stats_fix::tests::anova::one_way_anova` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)),
all 48 points pass (20 failed), worst 1.2e-13 (tolerance 5e-12). The sums of squares in the result still have the size of the data's square, so they can overflow or underflow where F does not. Not fixed: means more than about 1e154
standard deviations apart, where F itself is above the largest double: the result is F = infinity and p = 0, although p can still be about 1e-155 for one degree of freedom of the error (it falls as F^(-df/2)).

Off-grid (scratch scan, seed 12905): 500 tests each of ordinary groups, of sizes 10^U(-140, 140), moved by 10^U(0, 15) and with means far apart: the release is wrong at 372, 349, 459 and 485, the fix at none (worst 2.7e-13). For 1,000 values a group the test takes 24 instead of
20 microseconds, for 10 it takes 0.7 instead of 0.24.

## Notes

- Root cause: `src/tests/anova.rs` computes `1 - cdf`, squares deviations from rounded means, and takes the between-group sum from differences of rounded means. The same faults as findings
  [188](188-scirs2-stats-ttest-tail.md), [189](189-scirs2-stats-ttest-size.md) and [191](191-scirs2-stats-ttest-offset.md).
- Checklist step 2: `_mp_f_oneway` in `reference/rsv_reference/functions.py` and the dataset `f_oneway`, with its tests.
- List `ANOVA` in `crates/check-scirs2-stats/src/expected.rs`: 20 points with p below 5e-6. The dataset's offset of 100 is too small for the loss of digits of (2).
- What stays (part 130): F itself is infinite where it exceeds 1.8e308, for groups 1e154 spreads apart, and p is then 0. The sums of squares are infinite only where their true values are above 1.8e308; F is right there.
- Nothing was sent to the crate's authors.
