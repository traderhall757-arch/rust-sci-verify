# 102: statrs OnlineMoments skewness returns 0 or NaN for data at extreme scales, 0 for constant data, and loses digits far from 0

- **Crate / version:** statrs 0.19.1 (`statistics::OnlineMoments::<3>::skewness`, alias `OnlineSkewness`)
- **Severity:** high (silently wrong: 0 where the true skewness is 0.68, and 0 where it is undefined)
- **Status:** approved (Claude, checklist complete, 2026-12-23). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 123, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** (1) data whose spread is below about 1e-104 (wrong finite values, mostly exactly 0) or above about
  1e102 (NaN). (2) Constant data, where g1 is 0 / 0: always 0. (3) Data far from 0 compared with their spread: the relative
  error is about 1e-16 times that ratio, 1e-12 at 1e4, 1e-8 at 1e8 and 1e-4 at 1e12.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::statistics::{Accumulate, OnlineSkewness};
fn g1(x: &[f64]) -> Option<f64> {
    x.iter().copied().fold(OnlineSkewness::default(), OnlineSkewness::push).skewness()
}
fn main() {
    // true g1 of [0, 1, 10] (any scale s): 0.6809718997018468
    for s in [1.0, 1e-100, 1e-110, 1e-160, 1e100, 1e110] {
        println!("scale {s:e}: {:?}", g1(&[0.0, s, 10.0 * s]));
    }
    // true g1 of [0, 1/4, 1/2, 1, 4] (moved by any whole a): 1.3174202147343306
    for a in [1e4, 1e8, 1e12] {
        println!("plus {a:e}: {:?}", g1(&[0.0, 0.25, 0.5, 1.0, 4.0].map(|v| v + a)));
    }
    // constant data: g1 = 0/0 (undefined); SciPy returns NaN
    println!("constant: {:?}", g1(&[5.0; 10]));
}
```

Output:

```text
scale 1e0: Some(0.6809718997018467)
scale 1e-100: Some(0.6809718997018467)
scale 1e-110: Some(0.0)
scale 1e-160: Some(0.0)
scale 1e100: Some(0.6809718997018469)
scale 1e110: Some(NaN)
plus 1e4: Some(1.3174202147340912)
plus 1e8: Some(1.317420218655962)
plus 1e12: Some(1.3174362779001356)
constant: Some(0.0)
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `skew` |
|---|---|---|---|
| [0, 1, 10] | 0.6809718997018467 | 0.6809718997018468 | 0.6809718997018469 |
| [0, 1, 10] x 1e-110 | 0.0 | 0.6809718997018468 | NaN |
| [0, 1, 10] x 1e110 | NaN | 0.6809718997018468 | NaN |
| [0, 1/4, 1/2, 1, 4] + 1e8 | 1.317420218655962 | 1.3174202147343306 | 1.3174202025108621 |
| 5 ten times | 0.0 | undefined (0 / 0) | NaN |

g1 = m3 / m2^1.5 does not depend on scale or offset (the values above are exact doubles at every offset). SciPy is wrong
at the extremes and far from 0 too; the second route there is the plain double evaluation of the dataset's
tests, which is right at every scale and offset.

## Notes

- Root causes: (1) `src/statistics/online.rs:167` forms cubes of the deviations, which underflow below about
  1e-103 and overflow above about 1e102, and `:126-128` returns `Some(0.0)` when the denominator is 0;
  (2) the same line returns 0 for constant data; (3) the running mean (`:162`) is rounded at every step, and
  its error enters m3 to first order.
- The draft (part 63b) had called the 0 for constant data a convention difference; by `docs/conventions.md` a finite
  value where a function is undefined is crate wrong (as findings 003, 018 and 170; question 6, decided 2026-12-24, in
  `docs/status.md`). It had also called offset data right, because its allowance was four times SciPy's
  own error; the repository's rules give no allowance from SciPy.
- Checklist step 2 (part 97): `_mp_skew` in `reference/rsv_reference/functions.py` (exact rational
  central moments), tested in `reference/tests/test_functions.py` against the raw power sums, a value
  worked out by hand, invariance under scaling, and a plain double evaluation (scaled sample, deviations
  corrected by their own mean) that stays inside the tolerance at every scale and offset.
- On `skew` 12 points fail: both samples times 1e-200, 1e-160, 1e-110, 1e110 and 1e200 (10) and the
  constant samples of n = 10 and 3 (2; for n = 1 it returns None); on `skew_offset` 33 of 60: 14 of 20 at loc = 1e4
  and 19 of 20 at 1e8, by 1.1e-13 to 2.5e-7, none at loc = 10. Lists `SKEW_SIZE`, `SKEW_CONSTANT` and `SKEW_OFFSET` in
  `crates/check-statrs/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound), exponential samples of n = 4 to 40: seed 9706, 900 of size 10^U(-220, 220): 466 fail, all below 2.9e-104 (229, of which
  217 exactly 0) or above 1.9e103 (237, NaN); the 434 from 1.4e-103 to 5.4e100 pass. Seed 9707, 900 moved by
  10^U(0, 15): 675 fail, from 180 on; median error 1e-12 at 1e4 to 1e6, 1e-8 at 1e8 to 1e10, 1e-4 at 1e12 to 1e14, 4 to 8 times
  smaller than that of scirs2-stats, which computes as SciPy does. Seed 9708: 0 for all 400 constant samples.
- `bias=False` has no counterpart. Gap-map row `scipy.stats.skew`.

## Fix

Part 123 (2026-12-26), part 10 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). `skewness` no longer uses the rounded mean. The accumulator keeps the first observation and the sums of the first three powers of the deviations from it, in twice the working precision (Knuth's two-sum and a fused multiply-add) and scaled by a power of two,
and forms g1 = (n^2 s3 - 3 n s1 s2 + 2 s1^3) / (n s2 - s1^2)^(3/2) at the end, so no division enters the sums. The first observation is at most sqrt(n - 1) standard deviations from the mean, which bounds what can cancel between the sums. For constant data it
returns `Some(NaN)`, as SciPy (question 6); `None` still means fewer than two observations, so a caller that unwraps does not panic. No signature changes; the mean and the variance of the accumulator are the same to the last bit.

- **On the data:** all 12 points of `skew` and all 33 of `skew_offset` pass; the worst error on both is 2.5e-16.
- **Off the grid** (seed 12301, 5,660 samples: sizes from the smallest subnormal number to the ends of the range, positions up to 1e15 away, an outlier first, values that grow by up to 1e8 each, 2 to 2,001 values, constant data): the release is wrong at 4,268, the patch at none, worst 4.0e-16.
- **Speed:** 32 ns per value instead of 7. `OnlineMoments::<2>` and `Statistics::mean` and `variance`, which use it, take the same time as before.
