# 102: statrs OnlineMoments skewness returns 0 or NaN for data at extreme scales

- **Crate / version:** statrs 0.19.1 (`statistics::OnlineMoments::<3>::skewness`, alias `OnlineSkewness`)
- **Severity:** high (silently wrong: 0 where the true skewness is 0.68 to 1.66)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** data whose spread is below about 1e-104 (wrong finite values, mostly exactly 0) or above about 1e102 (NaN). Ordinary, offset and n = 1e5 data are right (worst 6.8e-14; on offset data the crate beats SciPy).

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
constant: Some(0.0)
```

## Expected

| Input (s x [0, 1, 10]) | Crate | mpmath (true value) | SciPy `skew` |
|---|---|---|---|
| s = 1 | 0.6809718997018467 | 0.6809718997018468 | 0.6809718997018469 |
| s = 1e-110 | 0.0 | 0.6809718997018468 | NaN |
| s = 1e-160 | 0.0 | 0.6809718997018468 | NaN |
| s = 1e110 | NaN | 0.6809718997018468 | NaN |

mpmath: g1 = m3 / m2^1.5 from exact rational central moments of the double inputs, the power
at 50 digits (same double at 100). g1 does not depend on the scale s, which is the second
route. SciPy is also wrong at the most extreme scales (NaN); mpmath decides.

## Notes

- Root cause: `src/statistics/online.rs:126-128` returns `Some(0.0)` when the denominator is
  0, which happens when m2^1.5 underflows; `online.rs:167` and `:171` form cubes of the
  deviations (`delta * delta_n^2`, `delta * delta2`), which underflow below about 1e-103 and
  overflow above about 1e102.
- Off-grid (scratch scan, seed 6313): 400 data sets 10^e x Exp(1), n = 20, e ~ U(-170, 170):
  error at most 1e-13 for e in [-103.0, 101.6]; wrong finite values for e <= -106 (exactly 0
  for e <= -107.7); NaN for e >= 102.4. SciPy is right for e in [-104, 101.6] and NaN outside.
- Constant data give `Some(0.0)` where g1 is 0/0 (SciPy NaN); recorded as a convention
  difference, as for spearman in finding 088. `bias=False` has no counterpart.
- Gap-map row `scipy.stats.skew` (wrong).
