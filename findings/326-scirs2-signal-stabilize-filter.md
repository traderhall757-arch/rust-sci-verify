# 326: scirs2-signal IirStabilizer replaces filters by other ones

- **Crate / version:** scirs2-signal 0.6.6 (`filter_banks::IirStabilizer::stabilize_filter` with `RadialProjection` and `BalancedTruncation`)
- **Severity:** high (silently wrong: another filter, also where nothing is to be done)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** every filter with a pole.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_signal::filter_banks::{IirStabilizer, StabilizationMethod};
fn main() {
    let b = array![1.0];
    // Poles 0.3 +- 0.6i and 0.25: stable already. Then a pole at 0.5; then poles at 2 and 0.5
    for a in [array![1.0, -0.85, 0.6, -0.1125], array![1.0, -0.5], array![1.0, -2.5, 1.0]] {
        let (_, stable) = IirStabilizer::stabilize_filter(&b, &a, StabilizationMethod::RadialProjection).unwrap();
        println!("{:?} -> {:?}", a.to_vec(), stable.to_vec());
    }
}
```

Output:

```text
[1.0, -0.85, 0.6, -0.1125] -> [1.0]
[1.0, -0.5] -> [-0.5, 1.0]
[1.0, -2.5, 1.0] -> [0.495, -1.49, 1.0]
```

## Expected

Coefficients are highest power first, as `a[0]` is the leading one everywhere else in the module.

| `a` | Crate | mpmath | Why |
|---|---|---|---|
| [1, -0.85, 0.6, -0.1125] | [1] | the same | its poles have the moduli 0.671 and 0.25 |
| [1, -0.5] | [-0.5, 1] | the same | the pole 0.5 became 2 |
| [1, -2.5, 1] | [0.495, -1.49, 1] | [1, -1.49, 0.495] | the poles 2 and 0.5 become 0.99 and 0.5 |

SciPy has no such function; NumPy's roots give the same.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150, second pull request): all roots, by `find_polynomial_roots`; their product with the leading coefficient of `a`, highest power first; and `a` itself where no pole moves. The release is wrong at all 48 points of the new dataset `stabilized_filter`, the fix at none.

Off-grid (scratch scan, seed 15101): 119 random polynomials of degree 1 to 69: the release wrong at all, the fix at none (worst 4.9e-16).

## Notes

- Root cause (`src/filter_banks.rs`): roots for degree 1 and 2 only, a product that uses the real parts of the roots and lists the lowest power first, and no leading coefficient.
- **Not changed:** the method `ZeroPlacement` cuts every coefficient to at most 0.95 and does not always give a stable filter ([1, -2, -2] becomes [1, -0.95, -0.95], with a pole at 1.56). What it should do instead is not documented.
- Arbiter route (checklist step 2): `test_stabilized_filter_matches_the_factors`.
