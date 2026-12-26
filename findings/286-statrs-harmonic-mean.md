# 286: statrs harmonic_mean loses digits for long data and is 0 for tiny values

- **Crate / version:** statrs 0.19.1 (`statistics::Statistics::harmonic_mean`)
- **Severity:** medium (0 in place of a finite value, only for numbers below 1e-150; the loss of digits is low)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** samples of more than about 10,000 values: the error grows with their number, 1.4e-13 for 1e4 values, 1.3e-12 for 1e5, 1.7e-11 for 1e6 and 1.5e-10 for 1e7. Values below 5.6e-309, or many values below about 1e-300: the result is 0. Values above 4.5e307 lose the last digits, and many of the largest ones give infinity.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::statistics::Statistics;

fn main() {
    println!("{:?}", vec![3.0; 1_000_000].harmonic_mean());
    println!("{:?}", vec![7.0; 1_000_000].harmonic_mean());
    println!("{:?}", vec![1e-305; 10_000].harmonic_mean());
    println!("{:?}", [1e-309, 2e-309].harmonic_mean());
    println!("{:?}", vec![3.0; 100].harmonic_mean()); // fine
}
```

Output:

```text
3.0000000000098286
7.000000000011887
0.0
0.0
3.0000000000000036
```

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 `hmean` |
|---|---|---|---|
| 3, 1e6 times | 3.0000000000098286 | 3 | 2.9999999999999996 |
| 7, 1e6 times | 7.000000000011887 | 7 | 7.0000000000000036 |
| 1e-305, 1e4 times | 0 | 1e-305 | 0 |
| 1e-309, 2e-309 | 0 | 1.333333333333333e-309 | 0 |
| 3, 100 times | 3.0000000000000036 | 3 | 2.999999999999999 |

n / sum(1 / x_i); the mean of equal values is that value. For the tiny values, where SciPy is wrong too, the second opinion is exact fractions (in the tests).

## Notes

- Root cause: `src/statistics/iter_statistics.rs`, `harmonic_mean`: a plain running sum of the reciprocals, whose rounding errors add up (the geometric mean had this, [finding 118](118-statrs-geometric-mean.md)), and which overflows for tiny values.
- Checklist step 2: `_mp_hmean`, tested in `reference/tests/test_functions.py` against exact fractions and an evaluation in doubles, which stays below 1e-15.
- On `hmean` (new, 66 points, 2 of them tagged pole) 24 fail (`HMEAN`), all long samples of ordinary numbers, by at most 1.2e-11. SciPy passes every point.
- Off-grid (as finding 279, the same seeds): 1 to 12 values, once or repeated 1,000 and 20,000 times, of sizes 10^U(-3, 3), 10^U(-300, 300) and 10^U(-323, -300), 3,000 samples each: 685, 630 and 1,732 wrong.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). A compensated sum (Dekker's two-sum), as for the geometric mean, with the reciprocals scaled by a power of two on each side of 1. No signature changes.

- **On the data:** all points pass, worst 2.4e-16.
- **Off the grid:** none of the 9,000 samples above is wrong, worst 3e-16.
- **Speed:** 3.1 ns a value instead of 1.0.
