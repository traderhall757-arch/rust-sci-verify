# 207: scirs2-stats iqr loses digits for samples far from 0

- **Crate / version:** scirs2-stats 0.6.6 (`iqr` and `iqr_simd`, methods "linear", the default, and "midpoint"; without default features)
- **Severity:** high (silent: a relative error of up to 7.4e-8 at 1e8 times the spread, 9.5e-4 at 1e12); up to 1e-11 at 1e4
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** data far from 0 compared with their spread, for example times since 1970. The methods "lower", "higher" and "nearest" subtract two values once and are not affected.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::iqr;
fn main() {
    // Quarters, so that adding 1e8, 1e12 or 1e15 is exact and the range is the same at every offset.
    let x = array![0.0, 0.25, 0.5, 1.5];
    for a in [0.0, 1e8, 1e12, 1e15] {
        println!("plus {a:e}: {:?}", iqr(&(&x + a).view(), Some("linear")).unwrap());
    }
    // Tenths at 1e8: the doubles differ from 0, 0.1, 0.4, 0.9 by a little, their range is known exactly.
    println!("{:?}", iqr(&array![1e8, 1e8 + 0.1, 1e8 + 0.4, 1e8 + 0.9].view(), Some("linear")).unwrap());
}
```

Output:

```text
plus 0e0: 0.5625
plus 1e8: 0.5625
plus 1e12: 0.5625
plus 1e15: 0.5
0.45000001788139343
```

## Expected

| Sample | Crate | mpmath (exact) | SciPy 1.18.1 |
|---|---|---|---|
| (0, 0.25, 0.5, 1.5) + 1e15 | 0.5 | 0.5625 | 0.5 (also wrong) |
| 1e8 + (0, 0.1, 0.4, 0.9), as doubles | 0.45000001788139343 | 0.45000001043081284 | 0.45000001788139343 (also wrong) |

The first sample is exact at every offset, so its range is 0.5625 at each. The second route is the plain double evaluation of the dataset's tests, which works with differences of the values and is right at every offset.

## Notes

- Root cause: `src/dispersion.rs:399-416` rounds each interpolated quartile to a double near the data's size before `iqr` subtracts them (line 205), so the range is off by up to about |x| 2^-53. (x_c - x_a) + w3 (x_d - x_c) - w1 (x_b - x_a), with the four values around the quartiles, loses nothing.
  Judged strictly, as findings 185 and 191 (question 7 for the owner in `docs/status.md`, until decided).
- Checklist step 2 (part 101): `_mp_iqr` in `reference/rsv_reference/functions.py` (exact order statistics and weights in fractions), tested in
  `reference/tests/test_functions.py` against the standard library's inclusive quartiles, definitions by counting the values below and by comparing every
  index's distance, SciPy's documented example, and a plain double evaluation from differences that stays inside the tolerance at every offset and scale.
- On `iqr_offset` 13 of 24 points fail in `iqr` (`IQR_OFFSET` and `IQR_OFFSET_TEN` in `crates/check-scirs2-stats/src/expected.rs`), the same 13 as in SciPy. `iqr_simd` fails at 10 of them through this cause and at the 4 with 10 values through [finding 206](206-scirs2-stats-iqr-simd.md).
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10102, 300 samples of 2 to 50 normal values with both methods at each offset: none of 600 fail at 1e2, 329 at 1e4 (worst 8.8e-12), 309 at 1e6 (1.1e-9), 309 at 1e8 (3.9e-8), 291 at 1e10 (1.2e-5), 318 at 1e12 (9.5e-4).
- Gap-map row `scipy.stats.iqr`.
- No patch is written here; nothing was sent to the crate's authors.
