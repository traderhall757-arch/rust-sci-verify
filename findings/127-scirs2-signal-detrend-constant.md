# 127: scirs2-signal detrend("constant") sums the mean naively and loses digits with a large offset

- **Crate / version:** scirs2-signal 0.6.6 (`detrend::detrend` with type "constant")
- **Severity:** low (up to 268 times SciPy's error; above 1e-6 only at offset 1e8 with a spread of about 1)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** data with an offset much larger than its spread, for example 1e8 + O(1): constant detrend errors 1e-8 to 1.25e-6 normwise where SciPy stays at 4e-9 to 5.5e-7. Data near zero are fine; linear detrend stays within about 2 times SciPy.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6 --no-default-features
use scirs2_signal::detrend::detrend;
fn main() {
    // n = 4000 samples: 1e8 + 1e-3*i + 1e-2*(U_i - 0.5), U_i from a 64-bit LCG (seed 2).
    let (n, mut s) = (4000usize, 2u64);
    let x: Vec<f64> = (0..n).map(|i| {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        1e8 + 1e-3 * i as f64 + 1e-2 * ((s >> 11) as f64 / 9007199254740992.0 - 0.5)
    }).collect();
    let r = detrend(&x, Some("constant")).unwrap();
    eprintln!("r[0] = {:.17e}", r[0]);
    for v in &r { println!("{:e}", v); }
}
```

Output:

```text
stderr: r[0] = -1.99683915078639984e0
(stdout: the 4,000 detrended values)
```

## Expected

The exact residuals (mean in exact fractions) give r[0] = -1.99683954470232128 and max |r| =
1.99844894461706279; mpmath `fsum` at 60 and 100 digits gives the same. Normwise error
max |v - ref| / max |ref| over the 4,000 values: crate 1.97e-7, SciPy 1.18.1 4.21e-9
(r[0] = -1.99683955311775208).

## Notes

- Root cause: `src/detrend.rs:92` computes the mean as `x.iter().sum() / n`, a left-to-right
  sum; NumPy uses pairwise summation. A Python emulation of the left-to-right sum reproduces the
  crate's error exactly. The same pattern is at line 102 (linear) and lines 519 and 547
  (`detrend_axis`).
- Off-grid (part 63d scratch scan, Python `random.Random(63)`, x_i = OFF + 1e-3 i + N(0, 1e-2),
  40 arrays per offset, type and n in {100, 1000, 4000}), counting arrays beyond
  max(1e-13, 4 x SciPy's error on the same array): constant detrend 0 of 120 at offset 0,
  73 of 120 at 1e4 (worst 1.0e-10), 76 of 120 at 1e8 (worst 1.25e-6 at n = 100, where SciPy
  has 1.3e-7 on that array). Linear detrend: at most 10 of 40 beyond, error ratios at most 2.3.
- Gap-map row `scipy.signal.detrend` (`docs/gap-map/spot-checks.csv`).
