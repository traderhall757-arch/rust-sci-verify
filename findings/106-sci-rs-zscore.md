# 106: sci-rs zscore loses digits on offset data, overflows at extreme scales, and returns 1 for constant data

- **Crate / version:** sci-rs 0.4.1 (`stats::zscore`)
- **Severity:** high (silently wrong: 3.9e-5 normwise error on data near 1e8, inf or 0 at extreme scales)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** data with a large offset (errors 5 to 10 times SciPy's in a scan, 5600 times on a patterned case), data with spread below about 1e-154 (inf) or above about 1e154 (0), and constant data (all values plus or minus 1 where z is 0/0). Well-conditioned data are right (worst 7e-15).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add sci-rs@=0.4.1
use sci_rs::stats::zscore;

fn z(x: &[f64]) -> Vec<f64> {
    zscore(x.iter()).collect()
}

fn main() {
    // true z of [0, 1, 10] at any scale s (mpmath): [-0.8153742483272113, -0.5929994533288809, 1.4083737016560922]
    for s in [1.0, 1e-160, 1e160] {
        println!("scale {s:e}: {:?}", z(&[0.0, s, 10.0 * s]));
    }
    // constant data: z is 0/0 (undefined); SciPy returns NaN
    println!("constant 0.1 x10: {:?}", z(&[0.1; 10]));
    // offset: x = 1e8 + [0, 1, 10] has the same true z as [0, 1, 10]
    println!("offset 1e8: {:?}", z(&[1e8, 1e8 + 1.0, 1e8 + 10.0]));
    // true first value (mpmath): -1.4999843768387253; SciPy: -1.4999843871886533
    let big: Vec<f64> = (0..100_000).map(|i| 1e8 + (i % 7) as f64 * 0.37).collect();
    println!("offset 1e8, n=1e5, first: {:?}", z(&big)[0]);
}
```

Output:

```text
scale 1e0: [-0.8153742483272112, -0.5929994533288808, 1.4083737016560922]
scale 1e-160: [-0.8153765735906613, -0.593001144429572, 1.408377718020233]
scale 1e160: [-0.0, -0.0, 0.0]
constant 0.1 x10: [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
offset 1e8: [-0.8153742494317587, -0.5929994544334285, 1.4083737005515446]
offset 1e8, n=1e5, first: -1.5000420968439456
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `zscore` |
|---|---|---|---|
| s x [0, 1, 10], s = 1e160, first value | -0.0 | -0.8153742483272113 | -0.0 |
| s = 1e-160, first value | -0.8153765735906613 | -0.8153742483272113 | -0.8153765735906613 |
| 1e8 + 0.37 (i mod 7), n = 1e5, first value | -1.5000420968439456 | -1.4999843768387253 | -1.4999843871886533 |
| ten copies of 0.1 | 1.0 each | undefined (0/0) | NaN |

mpmath: z_i = (x_i - mean) / sqrt(m2) from exact rationals of the double inputs, sqrt at 50
digits (same doubles at 100). z does not depend on scale or offset, which is the second
route. SciPy is also wrong at both extreme scales; mpmath decides.

## Notes

- Root causes: `src/stats.rs:134-135` computes the mean with a naive fold; `stats.rs:171`
  forms `delta * delta`, which underflows below about 1e-154 and overflows above about
  1e154; `stats.rs:392-394` divides by the standard deviation with no check for a zero or
  rounding-level value, so constant 0.1 data give dev / dev = 1.
- Off-grid (scratch scan, seed 6314): 60 cases, offset 10^U(0, 10), n up to 5e4, data
  N(0, 1). Worst normwise error for offsets up to 1e2, 1e4, 1e6, 1e8 and 1e10: 1.3e-14,
  2.2e-12, 5e-10, 2e-8, 8.3e-7 (SciPy 4.5e-15, 1.8e-13, 1.8e-11, 5.7e-9, 1e-7); the median
  ratio of crate to SciPy error is 3.7 to 9.7.
- Gap-map row `scipy.stats.zscore` (wrong).
