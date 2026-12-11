# 118: statrs geometric_mean adds logs one by one and loses digits for long samples

- **Crate / version:** statrs 0.19.1 (`statistics::Statistics::geometric_mean`)
- **Severity:** low (inaccuracy: up to 1.9e-9 relative at n = 1e5, 1.9e-11 in the scan)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** long samples with large |log x|: 1.7e-13 for 1e5 copies of 3, 2.3e-12 for n = 1e5 near 1e200, 1.9e-9 for 1e5 copies of 1e300; zeros, negatives, infinities and subnormals give SciPy's answers.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::statistics::Statistics;
fn main() {
    // 100000 copies of 1e300: the geometric mean is exactly 1e300
    let v = vec![1e300f64; 100_000];
    println!("geometric_mean = {:?}", v.geometric_mean());
    let w = vec![3.0f64; 100_000];
    println!("geometric_mean(3.0 x 1e5) = {:?}", w.geometric_mean());
}
```

Output:

```text
geometric_mean = 9.999999980927658e299
geometric_mean(3.0 x 1e5) = 2.9999999999994933
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `gmean` |
|---|---|---|---|
| 1e5 copies of 1e300 | 9.999999980927658e299 | 1e300 | 1.0000000000002036e300 |
| 1e5 copies of 3 | 2.9999999999994933 | 3 | 3.0000000000000004 |

The geometric mean of equal values is that value; mpmath's exp(fsum(log x)/n) at 50 and 100
digits agrees.

## Notes

- Root cause: `src/statistics/iter_statistics.rs:69` adds the logs one at a time
  (`sum += x.borrow().ln()`) and line 71 takes exp(sum/n); the rounding error of the sum
  grows with n. NumPy's mean, which SciPy uses, sums pairwise.
- Off-grid (part 63c scratch scan): Python `random.Random(63)`, n in {1e3, 1e4, 1e5, 1e6},
  5 samples each with values 10^U(c - 0.1, c + 0.1), c uniform in (-300, 300): worst errors
  2.9e-13, 8.2e-13, 2.2e-12, 1.9e-11, growing with n.
- Gap-map row `scipy.stats.gmean` (`docs/gap-map/spot-checks.csv`).
