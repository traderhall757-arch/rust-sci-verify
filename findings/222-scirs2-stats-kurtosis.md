# 222: scirs2-stats kurtosis always returns 1.7 for five values, and loses digits, fails or invents a value elsewhere

- **Crate / version:** scirs2-stats 0.6.6 (`kurtosis`; without default features)
- **Severity:** high (silently wrong: 1.7 or 1.8 for every sample of five values; 1 where the kurtosis is undefined); low to medium for the rest
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Every sample of exactly five values: Pearson's kurtosis is always 1.7 (1.8 unbiased), Fisher's always -1.3 (-1.2). (2) Constant data whose rounded mean differs from the constant: a made-up value where it is 0 / 0. (3) Data far from 0
  compared with their spread: 3e-9 at 1e8 times, 2e-5 at 1e12 times. (4) Data with a spread below about 1e-78 or above 1e76: NaN or an error.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::kurtosis;
fn main() {
    let show = |name: &str, x: &Array1<f64>| {
        println!("{name}: {:?}", kurtosis(&x.view(), false, true, None));
    };
    show("[0, 0, 0, 0, 1]", &array![0.0, 0.0, 0.0, 0.0, 1.0]);
    show("[3, 1, 4, 1, 5]", &array![3.0, 1.0, 4.0, 1.0, 5.0]);
    println!("[0, 0, 0, 0, 1], unbiased: {:?}", kurtosis(&array![0.0, 0.0, 0.0, 0.0, 1.0].view(), false, false, None));
    let v = array![0.0, 1.0, 2.0, 10.0]; // b2 = 2.2507103061856163 at every scale
    show("[0, 1, 2, 10]", &v);
    show("times 1e-90", &(&v * 1e-90));
    show("times 1e-200", &(&v * 1e-200));
    let w = array![0.0, 0.25, 0.5, 1.0, 4.0, 8.0]; // b2 = 2.7296023910444154 at every offset
    show("[0, 1/4, 1/2, 1, 4, 8]", &w);
    show("plus 1e8", &(&w + 1e8));
    show("plus 1e12", &(&w + 1e12));
    show("0.1 six times", &Array1::from_elem(6, 0.1));
}
```

Output:

```text
[0, 0, 0, 0, 1]: Ok(1.7)
[3, 1, 4, 1, 5]: Ok(1.7)
[0, 0, 0, 0, 1], unbiased: Ok(1.8)
[0, 1, 2, 10]: Ok(2.250710306185616)
times 1e-90: Ok(NaN)
times 1e-200: Err(DomainError("Standard deviation is zero, kurtosis undefined"))
[0, 1/4, 1/2, 1, 4, 8]: Ok(2.729602391044416)
plus 1e8: Ok(2.7296023832321827)
plus 1e12: Ok(2.7296663889591977)
0.1 six times: Ok(1.0)
```

## Expected

| Input (Pearson, biased) | Crate | mpmath (true value) | SciPy `kurtosis(fisher=False)` |
|---|---|---|---|
| [0, 0, 0, 0, 1] | 1.7 | 3.25 | 3.2499999999999996 |
| [3, 1, 4, 1, 5] | 1.7 | 1.4189453125 | 1.4189453124999998 |
| [0, 0, 0, 0, 1], unbiased | 1.8 | 8 | 7.999999999999997 |
| [0, 1, 2, 10] | 2.250710306185616 | 2.250710306185616 | 2.250710306185616 |
| the same x 1e-90 | NaN | 2.250710306185616 | NaN (also wrong) |
| the same x 1e-200 | error | 2.250710306185616 | NaN (also wrong) |
| [0, 1/4, 1/2, 1, 4, 8] + 1e8 | 2.7296023832321827 | 2.7296023910444154 | 2.729602383232182 (also wrong) |
| the same + 1e12 | 2.7296663889591977 | 2.7296023910444154 | 2.7296663889591977 (also wrong) |
| 0.1 six times | 1.0 | undefined (0 / 0) | NaN |

1.7 is the kurtosis of 1, 2, 3, 4, 5. The moments of the samples are exact fractions (Python's `fractions`), which is the second route where SciPy is wrong too: at every offset and scale above it gives the value in the third column.

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). The case for five values is gone, and `kurtosis` takes
the sums of `skew` ([finding 179](179-scirs2-stats-skew.md)); constant data are an error, as before, but now whatever their mean rounds to. Fixed in full: checked as `scirs2_stats_fix::kurtosis` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 41 points of `kurtosis` (15 failed) and all 60 of `kurtosis_offset` (41 failed) pass, worst 3.5e-16 (tolerance 1e-13).

Off-grid (scratch scan, seed 13041): 557 samples: the release is wrong at 219, the fix at none. `kurtosis` takes 5 to 6 times as long, 2.9 microseconds for 100 values.

## Notes

- Root cause of (1): `src/descriptive.rs`, about lines 610 to 660: `if x.len() == 5` returns fixed numbers, under a comment that names the crate's own test ("For test_kurtosis test"). The test passes 1, 2, 3, 4, 5, for which they are right.
- Root cause of the rest: the textbook formula in doubles, as in finding 179 (`skew`): the rounding of the mean is not corrected (3), the fourth powers over- or underflow (4), and a constant sample is recognized only when its rounded mean equals the constant (2).
- Checklist step 2 (part 102): `_mp_kurtosis` in `reference/rsv_reference/functions.py` (exact rational central moments), tested in `reference/tests/test_functions.py` against the raw power sums, a value worked out by hand and a plain double evaluation that stays inside the tolerance at every scale and offset.
- On `kurtosis` 15 of 41 points fail (4 samples of five values, 1 constant one, 10 extreme scales) and on `kurtosis_offset` 41 of 60 (12 samples of five values, 29 by the offset); lists `KURTOSIS_FIVE`, `KURTOSIS_CONSTANT`, `KURTOSIS_SIZE`, `KURTOSIS_FIVE_OFFSET` and `KURTOSIS_OFFSET` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10227, 900 samples of 4 to 40 values: 25 fail, exactly the samples of five values. Seed 10228, 900 samples moved by 10^U(0, 15): 692. Seed 10229, 900 samples of size 10^U(-220, 220): 581. Seed 10230, 300 constant samples: 186 get a finite value.
- Gap-map row `scipy.stats.kurtosis`, where scirs2-stats is another full match; the most downloaded one is ndarray-stats (findings 180 and 181).
- Nothing was sent to the crate's authors.
