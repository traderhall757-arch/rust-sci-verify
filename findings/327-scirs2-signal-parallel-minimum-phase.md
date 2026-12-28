# 327: scirs2-signal parallel_minimum_phase returns made-up filters

- **Crate / version:** scirs2-signal 0.6.6 (`filter::parallel::parallel_minimum_phase`)
- **Severity:** high (silently wrong: from 64 coefficients on the result does not depend on the filter)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** every filter with a zero. Up to 63 coefficients it returns them in reverse, which turns a filter of minimum phase into one of maximum phase.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_signal::filter::parallel::parallel_minimum_phase;
fn main() {
    // A zero at 0.5: of minimum phase already
    println!("{:?}", parallel_minimum_phase(&[1.0, -0.5], true, None).unwrap());
    // From 64 coefficients on: two different filters
    let mut a = vec![0.0; 64];
    a[0] = 1.0;
    let mut b = a.clone();
    b[0] = 5.0;
    b[1] = -1.0;
    let (a, b) = (parallel_minimum_phase(&a, true, None).unwrap(), parallel_minimum_phase(&b, true, None).unwrap());
    println!("{:?} {}", &b[60..], a == b);
}
```

Output:

```text
[-0.5, 1.0]
[-10.934999999999865, -12.150000000000048, 0.9000000000000062, 1.0] true
```

## Expected

| Input | Crate | mpmath | Why |
|---|---|---|---|
| [1, -0.5] | [-0.5, 1] | [1, -0.5] | its zero is inside the unit circle already |
| two filters of 64 coefficients | the same result | the filters themselves | both have all zeros inside |

SciPy's `minimum_phase` is another function (its result has the square root of the magnitude, or needs a symmetric filter).

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150, second pull request): it calls `minimum_phase` (finding 249). The release is wrong at 39 of the 48 points of the new dataset `minimum_phase`, the fix at none.

**A fault of the held patch itself,** found here: its `minimum_phase` multiplied the zeros in the order in which they are found, which loses digits as a filter gets longer: 1e-11 of the magnitude at 33 coefficients, 1% at 64, everything at 80. It takes them in Leja's order now (Calvetti and Reichel 2003), and is
within 1.4e-15 of max(|value|, scale) for up to 90 coefficients. The release's `minimum_phase` is wrong at 44 of the 48 points (finding 249).

Off-grid (scratch scan, seed 15101): 119 random filters of 2 to 70 coefficients: the release's two functions wrong at 108 and 109, the fix at none (worst 1.2e-15).

## Notes

- Root cause (`src/filter/parallel/specialized.rs`): "Simple minimum phase approximation", `result.reverse()`, and "for demonstration, create synthetic roots".
- Arbiter route (checklist step 2): `test_minimum_phase_has_the_magnitude_and_jensens_leading_coefficient`.
