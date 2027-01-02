# 181: ndarray-stats skewness gives NaN at extreme scales and sometimes -1 or 1 for constant data

- **Crate / version:** ndarray-stats 0.7.0 (`SummaryStatisticsExt::skewness`)
- **Severity:** high (silently wrong: -1 or 1 where the skewness is undefined); medium at extreme scales (NaN)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** (1) constant data whose rounded mean differs from the constant (0.1 three times, about 4 in 10 random
  constants), where g1 is 0 / 0. (2) Data whose spread is below about 1e-104 or above 1e102: NaN.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add ndarray-stats@=0.7.0 ndarray@=0.17.2
use ndarray::array;
use ndarray_stats::SummaryStatisticsExt;
fn main() {
    let v = array![0.0, 1.0, 10.0]; // g1 = 0.6809718997018468 at every scale
    for s in [1.0, 1e-100, 1e-110, 1e100, 1e110] {
        println!("times {s:e}: {:?}", (&v * s).skewness().unwrap());
    }
    for c in [5.0, 0.1] {
        println!("three times {c}: {:?}", array![c, c, c].skewness().unwrap());
    }
}
```

Output:

```text
times 1e0: 0.6809718997018468
times 1e-100: 0.6809718997018469
times 1e-110: NaN
times 1e100: 0.6809718997018467
times 1e110: NaN
three times 5: NaN
three times 0.1: 1.0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `skew` |
|---|---|---|---|
| 0.1 three times | 1.0 | undefined (0 / 0) | NaN |
| [0, 1, 10] x 1e-110 | NaN | 0.6809718997018468 | NaN |
| [0, 1, 10] x 1e110 | NaN | 0.6809718997018468 | NaN |

The NaN for 5 three times is an accepted answer (`docs/conventions.md`). SciPy gives NaN at the extreme scales too; the second route there is
the plain double evaluation of the dataset's tests, which scales the sample first and is right.

## Notes

- Root cause: `src/summary_statistics/means.rs:188` divides m3 by sqrt(m2)^3. The cubes underflow or overflow at
  extreme scales, giving 0 / 0 or inf / inf. For constant data (0.1 + 0.1 + 0.1) / 3 is not 0.1, every
  deviation is the same tiny d, and the wrong correction of
  [finding 180](180-ndarray-stats-skewness-correction.md) leaves m3 = -d^3 instead of 0 (m2 stays d^2 where it
  should become 0 too).
- Checklist step 2 (part 97): `_mp_skew` in `reference/rsv_reference/functions.py` (exact rational
  central moments), tested in `reference/tests/test_functions.py` against the raw power sums, a value
  worked out by hand, invariance under scaling, and a plain double evaluation (scaled sample, deviations
  corrected by their own mean) that stays inside the tolerance at every scale and offset.
- On `skew` 11 points fail: both samples times 1e-200, 1e-160, 1e-110, 1e110 and 1e200 (10) and 0.1 three
  times (1); lists `SKEW_SIZE` and `SKEW_CONSTANT` in `crates/check-ndarray-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound), n = 3 to 40: seed 9706, 900 exponential samples of size 10^U(-220, 220): 464 fail (454 NaN), below 2.9e-104 or above
  1e101; the 436 from 2.5e-104 to 5.4e100 pass. Seed 9708, 400 constant samples: -1 in 89, 1 in 75, NaN in the other 236.
- Gap-map row `scipy.stats.skew`, where ndarray-stats is another full match.
- **`kurtosis`** (checked in part 102) does the same: on its dataset 11 of 41 points fail, the 10 extreme scales (NaN) and one constant sample; lists `KURTOSIS_SIZE` and `KURTOSIS_CONSTANT`. 0.1 three or six times gives 1.0 instead of an undefined
  value, 5 ten times gives NaN, which is right; 0, 1/4, 1/2, 1, 4, 8 times 1e-90 or 1e90 gives NaN instead of 2.7296023910444154. Off-grid (scratch scan, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route): seed 10229, 900 samples of size 10^U(-220, 220): 581 fail, with a standard deviation below about 1e-78 or
  above 1e76; seed 10230, 300 constant samples: 124 finite values. Gap-map row `scipy.stats.kurtosis`, where ndarray-stats is the matched crate.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the ndarray-stats patch](../fixes/ndarray-stats/0001-Fix-the-skewness-kurtosis-and-geometric-mean-of-ndar.patch), held, not submitted (rule 8).
The deviations are in units of a power of two near the largest one, so their powers are doubles; the moments get their unit back one factor at a time. Constant data have moments of exactly 0, so skewness and kurtosis are 0 / 0, NaN. Fixed in full ([reports/ndarray-stats-fix-0.1.0.md](../reports/ndarray-stats-fix-0.1.0.md)): all 22 points pass.
Off the grid: the scan of finding 180.
