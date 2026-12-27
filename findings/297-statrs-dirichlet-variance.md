# 297: statrs Dirichlet variance cancels for one large parameter, and is 0 or NaN for sizes far from 1

- **Crate / version:** statrs 0.19.1 (`distribution::Dirichlet::variance`)
- **Severity:** high (silently wrong: 9.54e-26 where the variance is 1.00e-25, and 0 for parameters of 1e103)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** the variance of an entry whose parameter is large against the sum of the others (relative error about 1e-16 times that ratio), and every entry where the cube of the sum leaves the range of `f64` (a sum above 5.6e102, or below about 1e-154, where it is NaN). 15 of 51 points of `reference/data/dirichlet_cov.jsonl`; the list is `DIRICHLET_COV` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::Dirichlet;
use statrs::statistics::VarianceN;

fn main() {
    for alpha in [vec![1000.0, 0.001], vec![1e10, 1e-5], vec![1e103, 2e103]] {
        let v = Dirichlet::new(alpha).unwrap().variance().unwrap();
        println!("{:e} {:e} {:e}", v[(0, 0)], v[(1, 0)], v[(1, 1)]);
    }
}
```

Output (release and debug mode, the entries (0, 0), (1, 0) and (1, 1)):

```text
9.989980029783719e-10 -9.98998003001995e-10 9.98998003001995e-10
9.536743163108798e-26 -9.999999998999973e-26 9.999999998999973e-26
0e0 -0e0 0e0
```

## Expected

| alpha | Entry | statrs | True value (exact fractions) | SciPy 1.18.1 |
|---|---|---|---|---|
| 1000, 0.001 | (0, 0) | 9.989980029783719e-10 | 9.98998003001995e-10 | 9.989980029610129e-10 |
| 1e10, 1e-5 | (0, 0) | 9.536743163108798e-26 | 9.999999998999972e-26 | 9.992007220627198e-26 |
| 1e103, 2e103 | (0, 0) | 0 | 7.407407407407407e-105 | 7.407407407407407e-105 |

## Notes

- **Root cause:** `x * (sum - x) / (sum * sum * (sum + 1.0))` in `src/distribution/dirichlet.rs`. With two entries the two variances are equal, but `sum - x` for the larger one has only the digits of the smaller one that survive in the sum.
- **Arbiter** (checklist step 2): the closed form with 4,000 extra bits, equal to exact fractions from the second moments at every point of the grid (`reference/tests/test_functions.py`). SciPy subtracts from the total too and fails at 8 points.
- **Off the grid** (step 4, against exact fractions, limit 1e-13): 3,000 random entries with 2 to 8 parameters from 1e-6 to 1e9 (seed 12834): 286 fail. 3,000 with sizes from 1e-150 to 1e150: 593.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The mean of an entry and what all the others take are formed as shares of the sum, the latter as a sum of the other shares, and the variance is their product over sum + 1. No signature changes.

- **On the data:** every point passes, worst 3.2e-16.
- **Off the grid:** on the same random points none fails, worst 1.2e-15.
- **Speed:** 66 ns instead of 38 for 3 parameters, 1.7 us as before for 50.
