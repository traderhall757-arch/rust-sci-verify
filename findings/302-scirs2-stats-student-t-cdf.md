# 302: scirs2-stats Student's t cdf and sf lose digits for many degrees of freedom and near 0

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::StudentT::cdf` and `sf`; without default features)
- **Severity:** medium (0 instead of 3.2e-301 for x = 1e300, a number beyond 1e150). For ordinary numbers a small inaccuracy (low): at most 9e-8 relative on the
  dataset, 4.4e-4 in the scan at 1e9 degrees of freedom
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) about 20 or more degrees of freedom: the relative error grows with df, 1e-12 at 100, 1e-11 at 1e4, 4e-9 at 1e6, 9e-8 at 1e8.
  (2) |x| below about 1e-8 sqrt(df): exactly 0.5, off by up to |x| 0.4. (3) |x| above about 1e154: 0, although the tail is an ordinary
  number for up to one degree of freedom. The p-values of the correlations, t-tests and regressions take the same tail.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::StudentT;
fn main() {
    for (df, x) in [(5.0, 1e-10), (1e4, 1.5), (1e6, 0.01), (1e8, 0.01), (1e8, 1.5), (1.0, 1e300)] {
        let t = StudentT::new(df, 0.0, 1.0).unwrap();
        println!("df = {df:e}, x = {x:e}: sf {:?}, cdf(-x) {:?}", t.sf(x), t.cdf(-x));
    }
}
```

Output:

```text
df = 5e0, x = 1e-10: sf 0.5, cdf(-x) 0.5
df = 1e4, x = 1.5e0: sf 0.06682298591091018, cdf(-x) 0.06682298591091018
df = 1e6, x = 1e-2: sf 0.49601064673046885, cdf(-x) 0.49601064673046885
df = 1e8, x = 1e-2: sf 0.4960106877789744, cdf(-x) 0.4960106877789744
df = 1e8, x = 1.5e0: sf 0.0668071982540826, cdf(-x) 0.0668071982540826
df = 1e0, x = 1e300: sf 0.0, cdf(-x) 0.0
```

## Expected

| df | x | Crate sf(x) | mpmath sf(x) (true value) | SciPy |
|---|---|---|---|---|
| 5 | 1e-10 | 0.5 | 0.4999999999620393 | 0.4999999999620393 |
| 1e4 | 1.5 | 0.06682298591091018 | 0.06682298591180981 | 0.06682298591180982 |
| 1e6 | 0.01 | 0.49601064673046885 | 0.49601064468277384 | 0.4960106446827738 |
| 1e8 | 0.01 | 0.4960106877789744 | 0.4960106436953425 | 0.4960106436953424 |
| 1e8 | 1.5 | 0.0668071982540826 | 0.06680720284735377 | 0.06680720284735372 |
| 1 | 1e300 | 0 | 3.1830988618379065e-301 | 0 (wrong too) |

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). The new `upper_tail` evaluates
I_x(df / 2, 1 / 2) from ln(1 + x^2 / df), by a recurrence with positive terms (DLMF 8.17.20) up to a first parameter of 15 and the expansion of DiDonato and
Morris (1992, section 9) for large parameters from there. Fixed in full: checked as `scirs2_stats_fix::distributions::student_t::StudentT::cdf` and `sf`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 1,007 points of each dataset pass (144 failed), worst 7.1e-14 (tolerance 2e-13).

Off-grid (scratch scan, seed 12901): 7,773 random points, df from 0.1 to 1e9 and tails down to 1e-290: the fix is within 1.9e-13 everywhere, the release
off by more than 2e-13 at 3,056. It is also faster: 145 instead of 209 ns at df = 5, 112 instead of 720 ns at 1e4. `ppf` and `isf` are unchanged.

## Notes

- Root cause: `src/distributions/student_t.rs` calls statrs's `beta_reg(df / 2, 1 / 2, h)` with h = df / (df + x^2) rounded: near h = 1 that rounding is all of x^2 / df, and
  `beta_reg` itself loses digits as its parameters grow ([finding 010](010-statrs-students-t.md) is the same fault in statrs's own Student's t).
- Checklist step 2: `_mp_t_sf` in `reference/rsv_reference/functions.py`, the datasets `t_cdf` and `t_sf` of finding 010, with its tests. SciPy is right at all
  but 5 of these points, those with x = 1e300 or 1e-10 at df <= 1.
- Lists `T_CDF` and `T_SF` in `crates/check-scirs2-stats/src/expected.rs`. `BISERIAL_TAIL` holds two points of `point_biserialr` whose p-value (n = 30) is off by 1.1e-12 for this reason.
- Nothing was sent to the crate's authors.
