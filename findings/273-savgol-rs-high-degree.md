# 273: savgol-rs savgol_filter loses digits for polynomials of degree 3 and more

- **Crate / version:** savgol-rs 0.1.0 (`savgol_filter`)
- **Severity:** high (silently wrong: the first sample off by 6e-4 at window 101 and degree 7, by up to 2.1e-3 off the grid)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** degree 3 from windows of about 20 samples on (about 6e-13 at 51 samples, 5e-12 at 101); degree 5 (up to 2e-7), degree 6 (1e-5) and
  degree 7 (2e-3), more for longer windows and most in the first and last half window. Degrees 0 to 2 are right for windows up to 101 samples (within 1e-13).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add savgol-rs@=0.1.0
use savgol_rs::{SavGolInput, savgol_filter};

fn main() {
    // 111 decimals between -0.5 and 0.5.
    let x: Vec<f64> = (0..111).map(|j| f64::from((104_729 * j + 17) % 997 - 500) / 1000.0).collect();
    for (window_length, poly_order) in [(101, 2), (101, 3), (101, 5), (101, 7), (21, 7)] {
        let input = SavGolInput { data: &x, window_length, poly_order, derivative: 0 };
        let y = savgol_filter(&input).unwrap();
        println!("({window_length}, {poly_order}): y[0] = {:?}, y[55] = {:?}", y[0], y[55]);
    }
}
```

Output:

```text
(101, 2): y[0] = -0.18350706526963015, y[55] = -0.00016531653165314944
(101, 3): y[0] = -0.24509300354070931, y[55] = -0.00016531653165358724
(101, 5): y[0] = -0.521561963940725, y[55] = -0.02976354926963806
(101, 7): y[0] = -0.6296123203114755, y[55] = -0.02307610580355382
(21, 7): y[0] = -0.48299999774439106, y[55] = -0.05699999999756824
```

## Expected

| (window, degree), output | Crate | mpmath (true value) | SciPy `savgol_filter` |
|---|---|---|---|
| (101, 2), y[0] | -0.18350706526963015 | -0.18350706526963376 | -0.1835070652696336 |
| (101, 3), y[0] | -0.24509300354070931 | -0.24509300354100779 | -0.24509300354100744 |
| (101, 5), y[0] | -0.521561963940725 | -0.52156202808758702 | -0.5215620280875773 |
| (101, 7), y[0] | -0.6296123203114755 | -0.62997874823950072 | -0.6299787482397844 (also off, by 4.5e-13) |
| (101, 7), y[55] | -0.02307610580355382 | -0.023076104330717924 | -0.023076089387217943 (also off, by 1.5e-8) |
| (21, 7), y[0] | -0.48299999774439106 | -0.483 | -0.4829999999999997 |

## Notes

- Root cause: least squares in powers of the position. `src/lib.rs:37-47` solves for the weights of the middle from the matrix of x^k, x from -w/2 to w/2, by a singular value decomposition that drops
  singular values below 1e-14; `:83-84` fits the first and last window with `polyfit_rs::polyfit`, also a singular value decomposition, on powers of 0, 1, ..., w - 1, not scaled and up to 100^7 at window 101, and then evaluates the powers at the ends.
  Polynomials that are orthogonal on the window lose nothing here: the held patch for scirs2-signal uses them ([finding 099](099-scirs2-signal-savgol-filter.md)).
- Checklist steps 2 and 3: the dataset's weights are exact fractions from the normal equations, tested in `reference/tests/test_functions.py` against weights from polynomials that are orthogonal on the window, also in fractions; the values of the table were computed by that second route.
- On `savgol_filter_high` (21 points, tolerance 1e-13 under rule C) 16 fail this way; list `SAVGOL_FILTER_HIGH_DIGITS` in `crates/check-savgol-rs/src/expected.rs`. SciPy, which solves in powers too but by a better method, fails 9 of the 21, by up to 2.7e-8.
  All 14 points of `savgol_filter` in mode `interp` are right, worst 3.6e-15.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(12012)`, reference the dataset's fractions): 700 random signals, windows 3 to 101, degrees 0 to 7, derivatives 0 to 3. Degrees 0 to 2 are right; the middle is wrong in 172 and the edges in 336, by up to
  4.8e-12 at degree 3, 1.9e-7 at 5, 1.3e-5 at 6 and 2.1e-3 at 7. The 35 panics are [finding 274](274-savgol-rs-derivative-above-degree.md).
- Gap-map row `scipy.signal.savgol_filter`, where savgol-rs is right for degrees up to 2 in mode `interp`. No patch is written here; nothing was sent to the crate's authors.
