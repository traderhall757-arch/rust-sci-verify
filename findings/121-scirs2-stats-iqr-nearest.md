# 121: scirs2-stats iqr with "nearest" rounds ties away from zero, not to even as NumPy does

- **Crate / version:** scirs2-stats 0.6.6 (`iqr` with interpolation `Some("nearest")`)
- **Severity:** medium (a different order statistic, so a wrong IQR, for every n = 3 mod 4)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** the "nearest" method whenever a quartile index is exactly k + 1/2, which happens for every sample size n = 3 (mod 4). Other n, and the other interpolation methods checked, agree with NumPy.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::array;
fn main() {
    // n = 7: 25th percentile index 1.5, 75th index 4.5. NumPy/SciPy "nearest" rounds half
    // to even (indices 2 and 4): IQR = 5 - 3 = 2.
    let x = array![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
    println!("n=7 nearest: {:?}", scirs2_stats::iqr(&x.view(), Some("nearest")).unwrap());
    // n = 3: indices 0.5 and 1.5 -> 0 and 2 in NumPy: IQR = 7 - 1 = 6.
    let y = array![1.0, 2.0, 7.0];
    println!("n=3 nearest: {:?}", scirs2_stats::iqr(&y.view(), Some("nearest")).unwrap());
}
```

Output:

```text
n=7 nearest: 3.0
n=3 nearest: 5.0
```

## Expected

n = 7: the quartile indices are 1.5 and 4.5; NumPy's `percentile(method="nearest")`, which
SciPy's `iqr(x, interpolation="nearest")` uses, rounds half to even, giving indices 2 and 4
and IQR 5 - 3 = 2. n = 3: indices 0.5 and 1.5 round to 0 and 2, so IQR = 7 - 1 = 6. The
values are exact order statistics; SciPy 1.18.1 returns 2.0 and 6.0.

## Notes

- Root cause: `src/dispersion.rs:382` uses `index.round()`, which rounds half away from zero.
  NumPy rounds half to even (`np.around`).
- Off-grid (part 63d scratch scan, numpy `default_rng(65)`, 2,000 normal samples, n uniform in
  1..200): 512 of 512 samples with n = 3 (mod 4) differ from SciPy, 0 of the other 1,488.
- Gap-map row `scipy.stats.iqr` (`docs/gap-map/spot-checks.csv`).
