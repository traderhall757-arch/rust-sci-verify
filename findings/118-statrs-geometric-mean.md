# 118: statrs geometric_mean adds logs one by one and loses digits for long samples

- **Crate / version:** statrs 0.19.1 (`statistics::Statistics::geometric_mean`)
- **Severity:** low (inaccuracy: up to 5.5e-9 relative for 1e6 values, never above 1e-6)
- **Status:** approved (Claude, checklist complete, 2026-12-23). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 123, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** samples from about 100 values on, growing with the length and with |log x|: 1.7e-13 for 1e5 copies of 3,
  2.1e-11 for 1e6 copies, 1.9e-9 for 1e5 copies of 1e300. Zeros and negative values give SciPy's answers (0 and NaN).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::statistics::Statistics;
fn main() {
    for (v, n) in [(1e300, 100_000), (3.0, 100_000), (3.0, 1_000_000)] {
        println!("{n} times {v:e}: {:?}", vec![v; n].geometric_mean());
    }
}
```

Output:

```text
100000 times 1e300: 9.999999980927658e299
100000 times 3e0: 2.9999999999994933
1000000 times 3e0: 3.00000000006274
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `gmean` |
|---|---|---|---|
| 1e5 copies of 1e300 | 9.999999980927658e299 | 1e300 | 1.0000000000002036e300 |
| 1e5 copies of 3 | 2.9999999999994933 | 3 | 3.0000000000000004 |
| 1e6 copies of 3 | 3.00000000006274 | 3 | 2.9999999999999996 |

The geometric mean of equal values is that value.

## Notes

- Root cause: `src/statistics/iter_statistics.rs:69` adds the logs one at a time (`sum += x.borrow().ln()`) and
  line 71 takes exp(sum / n); the rounding error of the sum grows with n. NumPy's mean, which SciPy uses,
  sums pairwise.
- Checklist step 2 (part 97): `_mp_gmean` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the n-th root of the exact rational product, and a plain
  double evaluation with a compensated sum that stays inside the tolerances.
- On `gmean` 16 of 38 points fail, by 1.0e-13 to 5.6e-10, and on `gmean_wide` 15 of 28, by 5.4e-13 to 2.9e-9; the shortest failing
  samples have 300 and 100 values. Long samples are a short pattern repeated up to 1e6 times, given in the data as the
  pattern and the count, so the lists `GMEAN` and `GMEAN_WIDE` in `crates/check-statrs/src/expected.rs` stay short. For
  1e5 copies of 3 the error 1.7e-13 is just above `gmean`'s 1e-13.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9709, 500 patterns of 10 values 10^U(c - 0.5, c + 0.5), c uniform in (-300, 300), repeated 1 to 1e5 times: 308
  fail, none of 75 at n = 10, 1 of 84 at 100, 42 of 71 at 1e3, 76 of 80 at 1e4, 98 of 99 at 1e5 and all 91 at 1e6; worst errors 1.4e-13, 6.5e-13, 4.7e-12, 4.5e-11,
  6.1e-10 and 5.5e-9. Random samples without repetition do better, because their rounding errors partly cancel:
  2 of 12 fail at n = 1e4 (seed 9710; worst 2.7e-12), and part 63c's scan reached 1.9e-11 at 1e6. SciPy passes all 512.
- Gap-map row `scipy.stats.gmean`.

## Fix

Part 123 (2026-12-26), part 10 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The rounding errors of the sum of the logarithms are added up beside it (Neumaier's compensated sum, 1974). Zeros, infinities, negative values and empty data give what they gave.

- **On the data:** all 16 points of `gmean` and all 15 of `gmean_wide` pass; the worst errors are 1.5e-14 and 1.4e-13, most of it from the exponential of the mean logarithm, as for one value.
- **Off the grid** (seed 12302, 2,120 samples up to 1e6 values, sizes 1e-300 to 1e300): the release is wrong at 917, by up to 4.4e-9, the patch at none, worst 1.4e-13.
- **Speed:** 5.3 ns per value instead of 4.8.
- `harmonic_mean` adds its reciprocals the same way and is not changed: it is in no finding and has no dataset.
