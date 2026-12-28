# 210: scirs2-stats StudentT has no variance for infinitely many degrees of freedom

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::StudentT`, `var` and `std` of the `Distribution` trait; without default features)
- **Severity:** medium (NaN instead of the variance of the normal distribution)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** df = infinity only, which `StudentT::new` accepts. Every finite df is right, up to 1e20 on the dataset.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_stats::distributions::StudentT;
use scirs2_stats::traits::Distribution;
fn main() {
    for df in [10.0, 1e20, f64::INFINITY] {
        let t = StudentT::new(df, 0.0, 2.0).unwrap();
        println!("df = {df:e}: var = {:?}, std = {:?}", t.var(), t.std());
    }
}
```

Output:

```text
df = 1e1: var = 5.0, std = 2.23606797749979
df = 1e20: var = 4.0, std = 2.0
df = inf: var = NaN, std = NaN
```

## Expected

| Case | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| df = inf, scale 2 | NaN | 4.0 | 4.0 |

With infinitely many degrees of freedom Student's t is the normal distribution, with variance scale^2.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). `var` is the square of the scale for infinitely many
degrees of freedom. `cdf` and `sf`, which gave 0.5 there, and `pdf` take them as the normal distribution too. Fixed in full: checked as `scirs2_stats_fix::distributions::student_t::StudentT, mean and var` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 104 points of `t_moment` pass (3 failed).

## Notes

- Root cause: `src/distributions/student_t.rs:352` computes df / (df - 2), which is inf / inf. statrs treats infinity apart and is right there.
- Checklist step 2 (part 101): `_mp_t_moment` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the beta function form of E[T^2] and, for df = 5, 10 and 30, the integral over the density.
- On `t_moment` 3 of the 104 points of order 1 and 2 fail (`T_VARIANCE` in `crates/check-scirs2-stats/src/expected.rs`), the second moments at df = inf. The mean is right there.
- Off-grid: the formula gives inf / inf for every scale; a scan has nothing to add. Finite df up to the largest double cannot give NaN, since df - 2 is then finite and positive.
- Gap-map row `scipy.stats.t.moment`, where statrs is the matched crate.
- Nothing was sent to the crate's authors.
