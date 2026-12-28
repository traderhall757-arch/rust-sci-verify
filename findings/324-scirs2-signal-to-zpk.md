# 324: scirs2-signal TransferFunction::to_zpk gives wrong poles, and stable systems are called unstable

- **Crate / version:** scirs2-signal 0.6.6 (`lti::TransferFunction::to_zpk`, `is_stable` of `TransferFunction` and `StateSpace`)
- **Severity:** high (silently wrong: "unstable" for a stable system, and every pole)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** every polynomial of degree 3 or more whose coefficients after the first are not the same backwards. Degrees 1 and 2 are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_signal::lti::{LtiSystem, TransferFunction};
fn main() {
    // (z^2 - 0.6 z + 0.45)(z - 0.25): poles 0.3 +- 0.6i and 0.25, all inside the unit circle
    let tf = TransferFunction::new(vec![1.0], vec![1.0, -0.85, 0.6, -0.1125], Some(true)).unwrap();
    for p in tf.to_zpk().unwrap().poles {
        println!("{:.6} {:+.6}i", p.re, p.im);
    }
    println!("stable: {}, {}", tf.is_stable().unwrap(), tf.to_ss().unwrap().is_stable().unwrap());
    // (z - 1.25)(z^2 - 0.6 z + 0.45) times z^2 is unstable
    let tf = TransferFunction::new(vec![1.0], vec![1.0, -1.85, 1.2, -0.5625, 0.0, 0.0], Some(true)).unwrap();
    println!("stable: {}", tf.is_stable().unwrap());
}
```

Output:

```text
0.769169 +0.000000i
-0.328334 +0.998642i
-0.328334 -0.998642i
stable: false, false
stable: false
```

## Expected

| Input | Crate | mpmath | NumPy |
|---|---|---|---|
| poles of 1 / (z^3 - 0.85 z^2 + 0.6 z - 0.1125) | 0.769, -0.328 +- 0.999i | 0.25, 0.3 +- 0.6i | `np.roots`: as mpmath |
| stable? | no | yes, the largest modulus is 0.671 | yes |

## Fix

In `fixes/scirs2-signal/` (part 150, second pull request; no copy in the fix crate, since the method belongs to a trait of the crate; a unit test in the patch checks it): it calls `find_polynomial_roots`, the root finder of finding 249. The release is wrong at 31 of the 41 points of the dataset `tf2zpk`, with the patch at none.

Off-grid (scratch scan, seed 15101): 119 random polynomials of degree 1 to 12: the release has wrong poles at 95 and calls stable systems unstable 14 times; the patch neither (worst 2.9e-15 of max(|root|, scale)).

## Notes

- Root cause (`src/lti/systems.rs`, `poly_roots_real`): the last column of the companion matrix holds the coefficients in reverse. Its eigenvalue iteration also gives up without a word after 200 n steps.
- Arbiter route (checklist step 2): that of `tf2zpk`, and `test_scirs2_signal_findings_324_to_331` builds the polynomials above from their roots.
