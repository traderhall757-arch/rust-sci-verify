# 093: find_peaks reports different peaks from SciPy on plateaus, steps and with distance plus prominence

- **Crate / version:** find_peaks 0.1.5 (`PeakFinder::find_peaks`)
- **Severity:** high (silently different peak sets on integer-valued or quantized data;
  963 of 1,000 random integer series differ)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** series with equal neighbouring values (flat steps, plateaus), plateaus
  with a threshold, and distance combined with prominence. Continuous-valued data without
  ties gives the same peaks as SciPy (0 of 1,000 differ). Heights and prominences of the
  peaks that both report agree exactly.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add find_peaks@=0.1.5
use find_peaks::PeakFinder;
fn mids(y: &[f64], f: impl Fn(&mut PeakFinder<f64, usize>)) -> Vec<usize> {
    let mut pf = PeakFinder::new(y);
    f(&mut pf);
    let mut v: Vec<usize> = pf.find_peaks().iter().map(|p| p.middle_position()).collect();
    v.sort();
    v
}
fn main() {
    println!("{:?}", mids(&[0.0, 5.0, 3.0, 3.0, 1.0], |_| {}));
    println!("{:?}", mids(&[5.0, 5.0, 4.0, 6.0, 2.0], |_| {}));
    println!("{:?}", mids(&[0.0, 2.0, 2.0, 0.0], |_| {}));
    println!("{:?}", mids(&[0.0, 11.0, 9.5, 9.5, 9.5, 10.0, 0.0, 8.0, 0.0],
                          |p| { p.with_min_prominence(1.0); p.with_min_distance(3); }));
    println!("{:?}", mids(&[0.0, 3.0, 3.0, 3.0, 0.0], |p| { p.with_min_difference(0.5); }));
}
```

## Expected

| Input (options) | Crate | SciPy `find_peaks` (exact rule) |
|---|---|---|
| [0, 5, 3, 3, 1] | [1, 3] | [1] (3, 3 is a step down, not a peak) |
| [5, 5, 4, 6, 2] | [1, 3] | [3] (a plateau touching the edge is not a peak) |
| [0, 2, 2, 0] | [2] | [1] (middle of an even plateau rounds down) |
| [0, 11, 9.5, 9.5, 9.5, 10, 0, 8, 0] (prominence >= 1, distance >= 3) | [1, 7] | [1] |
| [0, 3, 3, 3, 0] (threshold 0.5) | [2] | [] |

Peak indices are exact; the reference is SciPy's documented definition, checked by hand on
each case (mpmath is not needed).

## Notes

- Root causes (`src/lib.rs`): `:114` and `:181`/`:198` (the default difference limit 0
  is inclusive, so equal neighbours count as rises and the backward difference is reset);
  `:39` (`middle_position` takes the upper middle); `:181-198` (threshold applied at the
  plateau edges, not to the plateau); `:387`/`:394` (prominence is filtered before distance,
  SciPy does distance first); `:284` (`sort_unstable` makes the distance tie order
  arbitrary).
- Off-grid (scratch scans): integer series 0..5 of length 50, `default_rng(11)`: 963 of 1,000
  differ; normal floats, `default_rng(12)`: 0 of 1,000 differ.
- Gap-map row `scipy.signal.find_peaks`.

- Part 63d (2026-12-11) checked `PeakFinder::find_peaks` against `scipy.signal.argrelmax`
  (gap-map row `scipy.signal.argrelmax`): besides the plateau and step differences above, a NaN,
  +inf or -inf first value removes every peak, and a plateau of +inf is never reported.
  `PeakFinder::new(&[f64::NAN, 0.0, 1.0, 0.0]).find_peaks()` is empty (SciPy `find_peaks` and
  `argrelmax` report index 2); `[0.0, inf, inf, 0.0]` gives no peak (SciPy `find_peaks` reports
  the plateau 1..3). Cause: `src/lib.rs:107` takes `y[0] - y[0]` as zero, which is NaN for a
  non-finite y[0], and it becomes the default lower limit at line 114, so the `>=` tests at
  lines 64-65 never pass; for the +inf plateau, line 177 computes inf - inf = NaN. Scan: Python
  `random.Random(63)`, 2,000 arrays of 20 normal values per pattern: a non-finite first value
  loses every peak in 2,000 of 2,000; a +inf pair inside differs in 2,000 of 2,000; a single
  interior NaN or +inf, 0 of 2,000.
