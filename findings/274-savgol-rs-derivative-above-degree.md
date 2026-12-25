# 274: savgol-rs savgol_filter panics for a derivative two or more above the degree

- **Crate / version:** savgol-rs 0.1.0 (`savgol_filter`)
- **Severity:** medium (a panic where the answer is zeros)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** every window and signal with `derivative >= poly_order + 2`. One above the degree gives zeros, as it should.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add savgol-rs@=0.1.0
use savgol_rs::{SavGolInput, savgol_filter};

fn main() {
    // Derivatives above the degree of the polynomial are zero.
    let x: Vec<f64> = (0..9).map(|i| f64::from(i * i)).collect();
    for (poly_order, derivative) in [(2, 2), (2, 3), (2, 4), (0, 2)] {
        let run = || savgol_filter(&SavGolInput { data: &x, window_length: 5, poly_order, derivative });
        println!("degree {poly_order}, derivative {derivative}: {:?}", std::panic::catch_unwind(run).ok());
    }
}
```

Output:

```text
degree 2, derivative 2: Some(Ok([2.0, 2.0, 2.0000000000000053, 2.0000000000000098, 2.000000000000014, 2.0000000000000178, 2.0000000000000284, 2.0000000000000044, 2.0000000000000044]))
degree 2, derivative 3: Some(Ok([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]))
thread 'main' panicked at savgol-rs-0.1.0/src/lib.rs:54:11:
range start index 1 out of range for slice of length 0
degree 2, derivative 4: None
thread 'main' panicked at savgol-rs-0.1.0/src/lib.rs:54:11:
range start index 1 out of range for slice of length 0
degree 0, derivative 2: None
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| squares of 0 to 8, window 5, degree 2, derivative 4 | panic | 0 at every sample | 0 at every sample |
| the same, degree 0, derivative 2 | panic | 0 at every sample | 0 at every sample |

The derivative of a polynomial above its degree is zero.

## Notes

- Root cause: `src/lib.rs:54`. `poly_derivative` takes `coeffs[1..]`, and `fit_edge` (`:87`) calls it once per derivative, so after `poly_order + 1` calls the list is empty and the next one is out of range. The weights of the middle (`:33`) handle the case.
- Checklist step 2: as in [finding 273](273-savgol-rs-high-degree.md); the zeros follow from the definition.
- On `savgol_filter_high` 2 of 21 points fail this way, (5, 2, 4) and (7, 0, 2); list `SAVGOL_FILTER_HIGH_DERIV` in `crates/check-savgol-rs/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; seed 12012, as in finding 273): of 700 random calls the 35 with a derivative two or three above the degree panic, and no other does.
- Gap-map row `scipy.signal.savgol_filter`. No patch is written here; nothing was sent to the crate's authors.
