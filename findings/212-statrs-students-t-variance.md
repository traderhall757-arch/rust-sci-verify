# 212: statrs StudentsT::variance overflows for a large scale and many degrees of freedom

- **Crate / version:** statrs 0.19.1 (`distribution::StudentsT`, `variance` of the `Distribution` trait, and `std_dev`, its root)
- **Severity:** high (silently wrong: infinity where the variance is 1e300); for df up to 1e20 only for scales above about 1e144
  **Kept high in part 124** (2026-12-26): scales from 1e144 to 1e150 are ordinary sizes by the rule on extreme numbers ([README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 123, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** df scale^2 above the largest double, 1.8e308, while the variance itself is below it, so the more degrees of freedom the smaller the scale: 1e149 at df = 1e10, 1e144 at 1e20.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1 nalgebra@0.35
use statrs::distribution::StudentsT;
use statrs::statistics::Distribution;
fn main() {
    for (df, scale) in [(1e10, 1.0), (5.0, 1e150), (1e10, 1e150), (1e20, 1e150)] {
        let t = StudentsT::new(0.0, scale, df).unwrap();
        println!("df = {df:e}, scale = {scale:e}: variance = {:?}", t.variance());
    }
}
```

Output:

```text
df = 1e10, scale = 1e0: variance = Some(1.0000000002)
df = 5e0, scale = 1e150: variance = Some(1.6666666666666668e300)
df = 1e10, scale = 1e150: variance = Some(inf)
df = 1e20, scale = 1e150: variance = Some(inf)
```

## Expected

| Case | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| df = 1e10, scale 1e150 | inf | 1.0000000001999998e300 | 1.0000000002e300 |
| df = 1e20, scale 1e150 | inf | 9.999999999999999e299 | 9.999999999999999e299 |

The variance is scale^2 df / (df - 2).

## Notes

- Root cause: `src/distribution/students_t.rs:313` computes `freedom * scale * scale / (freedom - 2.0)`, whose product overflows before the division. scale^2 (df / (df - 2)) does not, as in scirs2-stats.
- Checklist step 2 (part 101): `_mp_t_moment` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the beta function form of E[T^2] and, for df = 5, 10 and 30, the integral over the density.
- On `t_moment` 2 of the 152 points fail (`T_VARIANCE` in `crates/check-statrs/src/expected.rs`), both second moments at scale 1e150.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10107, 5,000 pairs with scale 10^U(-150, 150) and df 10^U(0.31, 20): 31 are infinite, those with log10(df scale^2) above 308.3; the other 4,969 are right.
- Gap-map row `scipy.stats.t.moment`. The spot check of part 63 (scales near 1) had passed.

## Fix

Part 123 (2026-12-26), part 10 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The variance is `scale * (freedom / (freedom - 2)) * scale`, whose steps leave the range of `f64` only where the result does. `std_dev` was the root of the variance, so it was infinite from a scale of 1.3e154 on and 0 below about 1e-162, where the true value is an
ordinary number; it has a method of its own now, `scale * sqrt(freedom / (freedom - 2))`, as `Normal` has. No signature changes.

- **On the data:** both points of `t_moment` pass; the worst error of all 152 is 4.0e-16 (2.5e-16 from the standard deviation).
- **Off the grid** (seed 12303, 50,000 pairs, scales over the whole range, degrees of freedom from 2 + 2^-51 to 1e308): the release is wrong at 2,884 for the variance and 13,566 for the standard deviation, the patch at none, worst 3.2e-16.
- **Speed:** the same. `MultivariateStudent::variance` has the old order of operations and is not changed: it is in no finding.
