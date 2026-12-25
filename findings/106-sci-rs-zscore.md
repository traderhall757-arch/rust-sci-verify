# 106: sci-rs zscore loses digits on offset and long data, fails at extreme scales, and returns 1 or -1 for constant data

- **Crate / version:** sci-rs 0.4.1 (`stats::zscore`)
- **Severity:** high (silently wrong: infinite scores or 0 at extreme scales, 1 or -1 where the score is undefined, up to 5e-4 off in long samples far from 0)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Data with a spread below about 1e-155 (infinite scores, or few digits) or above about 1e154 (every score 0). (2) Constant data
  whose rounded mean differs from the constant (6 in 10 random constants): every score is 1 or every score is -1 where it is 0 / 0. (3) Data far from 0 compared with their
  spread: about 3e-13 off at 1e3 times, 3e-9 at 1e7 times, 4e-7 at 1e9 times. (4) Long samples whose rounding errors add up: from about 1e4 values
  on. Samples of up to 1,000 values near 0 are right (worst error 1e-15).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add sci-rs@=0.4.1
use sci_rs::stats::zscore;

fn z(x: &[f64]) -> Vec<f64> {
    zscore(x.iter()).collect()
}

fn main() {
    // true z of [0, 1, 10] at any scale s (mpmath): [-0.8153742483272113, -0.5929994533288809, 1.4083737016560922]
    for s in [1.0, 1e-160, 1e-200, 1e160] {
        println!("scale {s:e}: {:?}", z(&[0.0, s, 10.0 * s]));
    }
    // constant data: z is 0/0 (undefined); SciPy returns NaN
    println!("constant 0.1 x10: {:?}", z(&[0.1; 10]));
    println!("constant 0.1 x3: {:?}", z(&[0.1; 3]));
    println!("constant 5 x3: {:?}", z(&[5.0; 3]));
    // offset: x = 1e8 + [0, 1, 10] has the same true z as [0, 1, 10]
    println!("offset 1e8: {:?}", z(&[1e8, 1e8 + 1.0, 1e8 + 10.0]));
    // long: [0, 1, 10] repeated 1e5 times has the same true z as well
    println!("n = 3e5: {:?}", &z(&[0.0, 1.0, 10.0].repeat(100_000))[..3]);
    // true first value (mpmath): -1.4999843768387253; SciPy: -1.4999843871886533
    let big: Vec<f64> = (0..100_000).map(|i| 1e8 + (i % 7) as f64 * 0.37).collect();
    println!("offset 1e8, n = 1e5, first: {:?}", z(&big)[0]);
}
```

Output:

```text
scale 1e0: [-0.8153742483272112, -0.5929994533288808, 1.4083737016560922]
scale 1e-160: [-0.8153765735906613, -0.593001144429572, 1.408377718020233]
scale 1e-200: [-inf, -inf, inf]
scale 1e160: [-0.0, -0.0, 0.0]
constant 0.1 x10: [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
constant 0.1 x3: [-1.0, -1.0, -1.0]
constant 5 x3: [NaN, NaN, NaN]
offset 1e8: [-0.8153742494317587, -0.5929994544334285, 1.4083737005515446]
n = 3e5: [-0.8153742483289872, -0.5929994533301725, 1.40837370165916]
offset 1e8, n = 1e5, first: -1.5000420968439456
```

## Expected

| Input | Crate, first value | mpmath (true value) | SciPy `zscore` |
|---|---|---|---|
| 1e160 x [0, 1, 10] | -0.0 | -0.8153742483272113 | -0.0 (also wrong) |
| 1e-160 x [0, 1, 10] | -0.8153765735906613 | -0.8153742483272113 | -0.8153765735906613 (also wrong) |
| 1e-200 x [0, 1, 10] | -inf | -0.8153742483272113 | NaN (also wrong) |
| 1e8 + [0, 1, 10] | -0.8153742494317587 | -0.8153742483272113 | -0.8153742494317587 (also wrong) |
| [0, 1, 10], 1e5 times | -0.8153742483289872 | -0.8153742483272113 | -0.8153742483272112 |
| 1e8 + 0.37 (i mod 7), n = 1e5 | -1.5000420968439456 | -1.4999843768387253 | -1.4999843871886533 (also wrong) |
| ten copies of 0.1 | 1.0 | undefined (0 / 0) | NaN |

z does not depend on scale, offset or repetition, which is the second route for the first five rows: [0, 1, 10] has mean 11/3 and variance
182/9, so its scores are (3 v - 11) / sqrt(182).

## Fix

Milestone 12, part 145 (2026-12-25): [the sci-rs patch](../fixes/sci-rs/0001-Fix-resample-b-a-lengths-lfilter_zi-and-zscore.patch),
held, not submitted (rule 8). The values are multiplied by a power of 2 that brings the largest to about 1 (exact, so no square overflows or
underflows); the sums are compensated (Kahan 1965); and what a rounded mean still lacks, the mean of the deviations from it, is taken off
each deviation (the corrected two-pass algorithm; Chan, Golub and LeVeque 1983). For constant data every deviation is then exactly 0 and
every score NaN, as in SciPy. Fixed in full: checked as `sci_rs_fix::stats::zscore`
([reports/sci-rs-fix-0.1.0.md](../reports/sci-rs-fix-0.1.0.md)), all 65 points of `zscore` (21 failed) and all 69 of `zscore_offset` (40
failed) pass, worst 1.9e-16. SciPy fails 48 of these points.

**The same fault in four more functions**, confirmed in part 145 and fixed by the same patch, since they shared the code: `mean`
(the sum), `variance`, `stdev` and `autocorr` (all of it). In the release:

| Input | Function | Crate | True value |
|---|---|---|---|
| ten copies of 0.1 | `stdev` | 1.4e-17 | 0 |
| ten copies of 0.1 | `autocorr`, lag 1 | 0.9 | undefined (0 / 0) |
| 1e-200 x [0, 1, 10] | `stdev` | 0 | 4.496912521077347e-200 |
| 1e160 x [0, 1, 10] | `stdev`; `autocorr`, lag 1 | inf; NaN | 4.496912521077347e160; -0.11721611721611722 |
| 1e8 + 0.37 (i mod 7), n = 1e5 | `variance` | 0.547593154844854 | 0.5475931530195336 |
| 0.1, 1e6 times | `mean` | 0.10000000000133288 | 0.1 |

`stdev` and `variance` are checked on the two datasets by the scores that follow from them, z_i = mean_j (x_i - x_j) / sd, and `mean` on `zscore`
with them (worst 5.4e-16). The one sample whose standard deviation is subnormal and the 14 whose variance is no normal double are left out there, and
tested by themselves. `autocorr` has no dataset and so no copy in the fix crate; unit tests in the patch and the random check below cover it.

Off-grid (scratch scan against exact integer arithmetic, Python `random.Random(1000 s + p)` for the seeds s = 14501 to 14514 and 16 parts p): 21,836
random samples, with the tolerance 1e-13 and the scale of the datasets. `zscore`, wrong in the release / in the fix:

| Samples | Number | Release | Fix |
|---|---|---|---|
| ordinary: N(0, 1), 2 to 3,000 values | 4,000 | 0 (worst 2.2e-15) | 0 (worst 2.7e-16) |
| ordinary: four distributions, sizes 1e-3 to 1e3, up to 10 sizes from 0 | 4,000 | 0 (1.8e-14) | 0 (3.0e-16) |
| N(0, 1) + 10^U(a, a + 2), a = 0, 2, 4, 6, 8, 12 | 2,400 | 1,770 | 0 (2.4e-16) |
| sizes 1e-306 to 1e306 | 2,988 | 1,805 | 0 (2.6e-16) |
| subnormal values | 400 | 400 | 0 (1.9e-16) |
| constant, up to 3,000 values | 4,000 | 2,793 | 0 |
| constant but for one value 1 or 2 units in the last place away, up to 30,000 values | 2,000 | 1,993 | 0 (2.0e-16) |
| one outlier of up to 1e17 | 2,000 | 0 (3.4e-14) | 0 (2.5e-16) |
| seven values repeated 1,000 to 20,000 times, near 0, 1e4 or 1e8 | 48 | 30 | 0 (1.7e-16) |

On ordinary data (the first two rows) the release's error is the smaller one in 624 of 8,000 samples, by less than 2^-52 each time. On the same samples the
fix is right for `variance` (within 4.5e-16), `stdev` (3.2e-16) and `autocorr` (2.2e-16 of the variance) at all, where the release is wrong at 4,589, 6,031
and 6,801, and for `mean` (2.8e-16 of mean |x|) at all but one, where the release is wrong at 248. That one, of values near 1e308, is a lead: **`mean` still
overflows where the plain sum does**, because it takes integers and so cannot scale. 4,000 single-precision samples (seed 14515, sizes
1e-30 to 1e30) against the fix in double precision: worst 1.2e-7, where 2,280 are more than 5e-6 off in the release.

The price is time: `zscore` goes through the iterator 6 times instead of 4 and takes 12 ms instead of 3 ms for 1e6 values here; `stdev` 10 ms
instead of 1, `mean` 2 ms instead of 0.6.

**Fault (1) in two more functions**, seen in part 145 and fixed in part 117 (2026-12-25) in the same patch: `rmssd` squared the differences without a scale, and `median` of an
even number of values halved a sum that can overflow. In the release `rmssd` of 1e-200 x [1, 2, 4, 7] is 0 (true 2.160246899469287e-200) and of 1e160 times it infinity, and the `median` of
two copies of the largest double is infinity. Neither has a dataset, so unit tests in the patch and a random check cover them (scratch scan against mpmath and exact fractions, splitmix64):

| Samples | Number | Release wrong | Fix wrong |
|---|---|---|---|
| `rmssd`, ordinary sizes (1e-3 to 1e3; seed 11702) | 2,000 | 0 (worst 5.1e-16) | 0 (worst 2.2e-16) |
| `rmssd`, sizes 1e-306 to 1e306 (the same seed) | 4,000 | 2,033 | 0 (2.2e-16) |
| `median`, half of them near the largest double, half of every size (seed 11701) | 6,000 | 1,714 | 0 (exact), and the release's bits wherever it was right |

`rmssd` takes about 2 ns more per value.

**Seen beside it, not changed:** `mean` (above); `rms_fast32` and `autocorr_fast32`, single-precision functions for arrays of a fixed length, square without a scale and add
plainly, which their purpose, speed, explains (sizes beyond about 1e19 or below 1e-19); `mod_zscore` divides by a median deviation that is 0 when more than half of the values are equal, which its
definition implies. Another fault of `autocorr_fast32`, on ordinary data, is [finding 261](261-sci-rs-autocorr-fast32.md).

## Notes

- Root causes: `src/stats.rs:134-135` computes the mean with a plain running sum, whose error grows with the length and with the distance from 0 and is not corrected (3, 4); `:171`
  forms `delta * delta`, which underflows below about 1e-154 and overflows above about 1e154 (1); `:392-394` divides by the standard deviation
  without a check, so constant 0.1 data give a rounding residue divided by itself (2). The NaN for constant 5 is an accepted answer.
- Checklist step 2 (part 103): `_mp_zscore` in `reference/rsv_reference/functions.py` (deviations and variance in exact fractions), tested in `reference/tests/test_functions.py` against the
  pairwise differences (no mean), the invariants sum z = 0 and sum z^2 = n, the hand calculation above, and a plain double evaluation that stays within 2^-51 of the
  scale at every size, offset and length. Judged by rule C with the scale |z_i| + mean |z|; how far the data lie from 0 is not in the scale (owner, 2026-12-24, question 7 in `docs/status.md`).
- On `zscore` 21 of 65 points fail (14 by size, 3 long samples, 4 constant ones) and on `zscore_offset` 40 of 69; lists `ZSCORE_SIZE`, `ZSCORE_LONG`, `ZSCORE_CONSTANT` and `ZSCORE_OFFSET` in
  `crates/check-sci-rs/src/expected.rs`. SciPy fails the 14 and 34 of the 40.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference in exact integers, judged with the dataset's tolerance and scale): seed 10302, 2,060 samples N(0, 1) of 2 to 20,000
  values: none fails, worst 3.1e-15. Seed 10303, 300 samples per range, N(0, 1) + 10^U(a, a + 2), n 3 to 1,000: 3, 215, 297, 299 and 299 fail for a = 0, 2, 4, 6, 8, with median errors 3.2e-15,
  2.7e-13, 3.4e-11, 2.7e-9 and 3.5e-7 (SciPy 5.4e-16, 5.5e-14, 5.1e-12, 5.4e-10, 5.1e-8). Seed 10304, sizes 10^U(-300, 300): all fail outside 1e-155 to 1e155, 85 of 300 between 1e150 and
  1e155, none between 1e-155 and 1e150. Seed 10305, 5,000 constant samples of 1 to 100 values: 2,958 get 1 or -1. Seed 10306, seven random values repeated 1,000, 1e4 and 1e5 times: 3, 40 and 40 of 40 fail (up to 3.1e-11).
- Gap-map row `scipy.stats.zscore`. Nothing was sent to the crate's authors.
