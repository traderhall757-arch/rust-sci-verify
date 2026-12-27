# 299: statrs DiscreteUniform mean, variance and mode overflow near the ends of i64

- **Crate / version:** statrs 0.19.1 (`distribution::DiscreteUniform::mean`, `variance` and `mode`)
- **Severity:** high (silently wrong in release mode: a mean of -4.2e18 for the numbers from 5e18 to 5e18 + 10, and a mode that is not in the support; a panic in debug mode)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** `mean` and `mode` where min + max leaves the range of `i64`, `variance` where max - min does, and `mode` for sums beyond 2^53, which it rounds to a double. 5 of 13 points of `reference/data/randint_stats.jsonl`; the list is `RANDINT_STATS` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). `median` has the fault of `mean`; medians are skipped (`docs/status.md`), so no dataset holds it and it is left as it is.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::DiscreteUniform;
use statrs::statistics::{Distribution, Mode};
use std::panic::catch_unwind;

fn main() {
    const E18: i64 = 1_000_000_000_000_000_000;
    for (min, max) in [(9_007_199_254_740_993, 9_007_199_254_740_993), (5 * E18, 5 * E18 + 10), (-5 * E18, 5 * E18)] {
        let d = DiscreteUniform::new(min, max).unwrap();
        println!("{:?}", catch_unwind(|| d.mean()));
        println!("{:?}", catch_unwind(|| d.variance()));
        println!("{:?}", catch_unwind(|| d.mode()));
    }
}
```

Output in release mode (mean, variance and mode for each pair of bounds):

```text
Ok(Some(9007199254740992.0))
Ok(Some(0.0))
Ok(Some(9007199254740992))
Ok(Some(-4.223372036854776e18))
Ok(Some(10.0))
Ok(Some(-4223372036854775808))
Ok(Some(0.0))
Ok(Some(5.945623787228953e36))
Ok(Some(0))
```

In debug mode the mean and mode of the second pair and the variance of the third panic ("attempt to add with overflow", "attempt to subtract with overflow").

## Expected

| min, max | Function | statrs, release | True value | SciPy 1.18.1 |
|---|---|---|---|---|
| 9007199254740993, the same | mode | 9007199254740992 | 9007199254740993 | |
| 5e18, 5e18 + 10 | mean | -4.223372036854776e18 | 5.000000000000000005e18 | NaN from doubles, -4.2e18 from whole numbers |
| 5e18, 5e18 + 10 | mode | -4223372036854775808 | 5000000000000000005 | |
| -5e18, 5e18 | variance | 5.945623787228953e36 | 8.333333333333333e36 | 8.333333333333333e36 from doubles (1.9e17 from whole numbers) |

SciPy has no mode of a distribution.

## Notes

- **Root cause:** `(self.min + self.max) as f64 / 2.0`, `(self.max - self.min) as f64` and, in `mode`, the floor of the first as an `i64`, in `src/distribution/discrete_uniform.rs`. The cdf and the probabilities had the same fault (finding 072).
- **Arbiter** (checklist step 2): whole numbers of any size. `reference/tests/test_functions.py` compares the mean and variance with sums over all values where there are at most a million, and with ((b - a + 1)^2 - 1) / 12 elsewhere.
- **Off the grid** (step 4): 3,000 random pairs within 2^53 (seed 12835): no mean or variance fails (limit 1e-15), 2 modes do. 3,000 of any size: 10 pairs of moments and 636 modes.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The sum and the difference are formed in 128 bits, and the mode is their whole-number half, rounded down as before. No signature changes.

- **On the data:** every point passes, worst 1.7e-16; the modes are exact.
- **Off the grid:** on the same random points none fails, worst 3.4e-16.
- **Speed:** 12 ns instead of 1.3 for mean and variance together.
