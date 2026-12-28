# 179: scirs2-stats skew returns 0 or NaN at extreme scales, -1, 0 or 1 for constant data, and loses digits far from 0

- **Crate / version:** scirs2-stats 0.6.6 (`skew`, in `descriptive.rs`; `bias` true, one thread, without default features)
- **Severity:** high (silently wrong: 0 where the true skewness is 0.68, and -1, 0 or 1 where it is undefined)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** (1) data whose spread is below about 1e-162 (0), from there to 1e-104 (NaN) or above 1e102 (NaN).
  (2) Constant data, where g1 is 0 / 0: 0, or -1 or 1 when the rounded mean differs from the
  constant. (3) Data far from 0 compared with their spread: a relative error of about 1e-11 at 1e4, 1e-7 at
  1e8 and 1e-3 at 1e12 times the spread, the same as SciPy's.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::skew;
fn main() {
    let v = array![0.0, 1.0, 10.0]; // g1 = 0.6809718997018468 at every scale
    for s in [1.0, 1e-110, 1e-170, 1e110] {
        println!("times {s:e}: {:?}", skew(&(&v * s).view(), true, None).unwrap());
    }
    let v = array![0.0, 0.25, 0.5, 1.0, 4.0]; // g1 = 1.3174202147343306 at every offset
    for a in [1e4, 1e8, 1e12] {
        println!("plus {a:e}: {:?}", skew(&(&v + a).view(), true, None).unwrap());
    }
    for c in [5.0, 0.1] {
        println!("three times {c}: {:?}", skew(&array![c, c, c].view(), true, None).unwrap());
    }
}
```

Output:

```text
times 1e0: 0.680971899701847
times 1e-110: NaN
times 1e-170: 0.0
times 1e110: NaN
plus 1e4: 1.317420214735077
plus 1e8: 1.317420202510862
plus 1e12: 1.317370146855303
three times 5: 0.0
three times 0.1: -1.0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `skew` |
|---|---|---|---|
| [0, 1, 10] x 1e-170 | 0.0 | 0.6809718997018468 | NaN |
| [0, 1, 10] x 1e110 | NaN | 0.6809718997018468 | NaN |
| [0, 1/4, 1/2, 1, 4] + 1e8 | 1.317420202510862 | 1.3174202147343306 | 1.3174202025108621 |
| 5 three times | 0.0 | undefined (0 / 0) | NaN |
| 0.1 three times | -1.0 | undefined (0 / 0) | NaN |

SciPy is wrong at the extremes and far from 0 too; the second route there is the plain double evaluation of
the dataset's tests, which is right at every scale and offset.

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). `skew` forms its sums in the private module `centered`: in units
of the spread of the data, relative to their exact mean and with compensated additions. Constant data give NaN, as in SciPy. Fixed in full: checked as `scirs2_stats_fix::skew` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 41 points of `skew` (12 failed) and all 60 of `skew_offset` (34 failed) pass, worst 5.1e-15 (tolerance 1e-13).

Off-grid (scratch scan, seed 13041): 557 samples of sizes from 1e-300 to 1e300 and up to 1e14 away from 0: the release is wrong at 167, the fix beyond 1e-13 at two whose skewness is next to 0 (2.2e-13, an absolute error of 2e-16). `skew` takes 5 to 6 times as long, 2.9 microseconds for 100 values, and gives
the same within 1e-15 for every number of workers.

## Notes

- Root causes: `src/descriptive.rs:461-463` sums plain squares and cubes of the deviations, which underflow and
  overflow; `:471` returns 0 when the sum of squares is 0 ("No variation, so no skewness", a comment in the code), which
  covers constant data and tiny data alike; and the deviations are taken from the rounded mean without a
  correction, so n equal values c whose rounded mean differs from c give (-d)^3 / (d^2)^1.5 = -1 or 1.
- Checklist step 2 (part 97): `_mp_skew` in `reference/rsv_reference/functions.py` (exact rational
  central moments), tested in `reference/tests/test_functions.py` against the raw power sums, a value
  worked out by hand, invariance under scaling, and a plain double evaluation (scaled sample, deviations
  corrected by their own mean) that stays inside the tolerance at every scale and offset.
- On `skew` 12 points fail: both samples times 1e-200, 1e-160, 1e-110, 1e110 and 1e200 (10) and the
  constant samples of n = 10 and 3 (2; n = 1 is an error); on `skew_offset` 34 of 60: 1 of 20 at loc = 10
  (1.6e-13), 16 at 1e4 and 17 at 1e8, by up to 2.1e-6. Lists `SKEW_SIZE`, `SKEW_CONSTANT` and `SKEW_OFFSET` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound), exponential samples of n = 4 to 40: seed 9706, 900 of size 10^U(-220, 220): 464 fail, below 2.9e-104 (110 of them exactly 0, up to
  1.7e-163) or above 1e101; the 436 from 2.5e-104 to 5.4e100 pass. Seed 9707, 900 moved by 10^U(0, 15): 707 fail,
  from 11 on; median error 8e-12 at 1e4 to 1e6, 6e-8 at 1e8 to 1e10. Seed 9708, 400 constant samples: 0 in 151, -1 in 126 and 1 in 123.
- `bias=False` was not checked (it multiplies the result by a constant), nor more than one thread.
  Gap-map row `scipy.stats.skew`, where scirs2-stats is another full match.
- Nothing was sent to the crate's authors.
