# 285: statrs MultivariateStudent::variance is NaN for infinite degrees of freedom

- **Crate / version:** statrs 0.19.1 (`distribution::MultivariateStudent::variance`)
- **Severity:** medium (NaN where an answer exists; the infinity in place of a finite value takes numbers beyond 1e150)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** infinite degrees of freedom, which the constructor accepts as the normal distribution: every variance and covariance is NaN. Also scales whose product with the degrees of freedom exceeds 1.8e308, where the variance is infinite.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::MultivariateStudent;
use statrs::statistics::VarianceN;

fn main() {
    let variance = |scale, freedom| {
        let d = MultivariateStudent::new(vec![0.0], vec![scale], freedom).unwrap();
        d.variance().unwrap()[(0, 0)]
    };
    println!("{:?}", variance(1.0, f64::INFINITY));
    println!("{:?}", variance(1e300, 1e10));
    println!("{:?}", variance(1e149, 1e149)); // fine
    println!("{:?}", variance(1.0, 4.0)); // fine
}
```

Output:

```text
NaN
inf
1e149
2.0
```

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 `t.var` times the scale |
|---|---|---|---|
| scale 1, infinite degrees of freedom | NaN | 1 | 1.0 |
| scale 1e300, 1e10 | inf | 1.0000000002e300 | 1.0000000002000001e+300 |
| scale 1e149, 1e149 | 1e149 | 1e149 | 1e149 |
| scale 1, 4 | 2 | 2 | 2.0 |

scale df / (df - 2), with the scale matrix's own entry as the scale; its limit for infinite df is the scale.

## Notes

- Root cause: `src/distribution/multivariate_students_t.rs`, `variance`: `self.scale.clone() * self.freedom / (self.freedom - 2.0)` is inf / inf, and the product overflows first. `StudentsT::variance` had the same fault ([finding 212](212-statrs-students-t-variance.md)).
- Checklist step 2: the reference is `t_moment` (`_mp_t_moment`, order 2, location 0; tested in `reference/tests/test_functions.py` since part 101): in one dimension the variance is that second moment.
- On those 24 points of `t_moment` 3 fail (`MVT_VARIANCE`): infinite degrees of freedom, and a scale of 1e150 (entry 1e300) with 1e10 and 1e20.
- Off-grid (as finding 279, the same seeds): scales 10^U(-10, 10) and 10^U(-300, 300) with degrees of freedom up to 1e300, 12,000 inputs each: wrong at 1 and 1,422.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The factor df / (df - 2) is formed first, and is 1 for infinite degrees of freedom, as in part 10 for `StudentsT`. No signature changes.

- **On the data:** all 24 points pass, worst 2.0e-16.
- **Off the grid:** none of the 24,000 inputs above is wrong, worst 2.5e-16.
