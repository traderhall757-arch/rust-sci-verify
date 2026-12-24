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
- Gap-map row `scipy.stats.zscore`. No patch is written here; nothing was sent to the crate's authors.
