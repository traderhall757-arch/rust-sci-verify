# 325: scirs2-signal pole_zero_analysis loses digits or returns poles at 0

- **Crate / version:** scirs2-signal 0.6.6 (`tf_analysis::pole_zero_analysis` and `root_locus`; the Pisarenko method of `parametric_advanced_enhanced::high_resolution_spectral_estimation` and `sysid_enhanced::statistics::compute_stability_margin` have the same cause)
- **Severity:** high (silently wrong: all poles 0 for z^6 + z^3 + 0.5, and 1/s called stable)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** polynomials of degree 3 or more, by 1e-5 or completely; `is_stable` for poles on the imaginary axis (at 1 in discrete time within 1e-10).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_signal::lti::TransferFunction;
use scirs2_signal::tf_analysis::{pole_zero_analysis, root_locus};
fn main() {
    // (z^2 - 0.6 z + 0.45)(z^2 + 1.2 z + 0.5625): poles 0.3 +- 0.6i and -0.6 +- 0.45i
    let den = vec![1.0, 0.6, 0.2925, 0.2025, 0.253125];
    let tf = TransferFunction::new(vec![1.0], den, Some(true)).unwrap();
    for p in pole_zero_analysis(&tf).unwrap().poles {
        println!("{:.9} {:+.9}i", p.re, p.im);
    }
    // z^6 + z^3 + 0.5: six poles of modulus 0.5^(1/6) = 0.890899
    let tf = TransferFunction::new(vec![1.0], vec![1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5], Some(true)).unwrap();
    let moduli: Vec<String> = pole_zero_analysis(&tf).unwrap().poles.iter().map(|p| format!("{:.6}", p.norm())).collect();
    println!("{moduli:?}");
    let locus = root_locus(&tf, &[0.0]).unwrap();
    println!("{:.6}", locus.points[0].poles[0].norm());
    // An integrator
    let tf = TransferFunction::new(vec![1.0], vec![1.0, 0.0], None).unwrap();
    println!("1/s stable: {}", pole_zero_analysis(&tf).unwrap().is_stable);
}
```

Output:

```text
-0.600017574 +0.450002062i
-0.600017574 -0.450002062i
0.300017574 +0.599990493i
0.300017574 -0.599990493i
["0.000000", "0.000000", "0.000000", "0.000000", "0.000000", "0.000000"]
0.000000
1/s stable: true
```

## Expected

| Input | Crate | mpmath | NumPy |
|---|---|---|---|
| poles of the quartic | 0.300017574 +- 0.599990493i, -0.600017574 +- 0.450002062i | 0.3 +- 0.6i, -0.6 +- 0.45i | `np.roots`: as mpmath |
| moduli of the roots of z^6 + z^3 + 0.5 | 0 | 0.5^(1/6) = 0.890899 | as mpmath |
| 1/s | stable | not stable: its step response grows without limit, and `TransferFunction::is_stable` says so | |

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150, second pull request): the roots come from `find_polynomial_roots`, and a pole must be to the left of the axis, or inside the unit circle. The release is wrong at 20 of the 41 points of the dataset `tf2zpk`, the fix at none.

Off-grid (scratch scan, seed 15101): 119 random polynomials of degree 1 to 12: the release wrong at 81, the fix at none (worst 2.9e-15).

## Notes

- Root cause (`src/tf_analysis.rs`): the eigenvalues of the companion matrix are those of `scirs2_linalg::eig` 0.6.6, whose iteration stops at 5 digits for some matrices, and which returns 0 for others. scirs2-linalg has no check in this repository.
- Left as it is: the stability margin of a state-space model in `sysid_enhanced`, which needs the eigenvalues of a full matrix and still takes them from `scirs2_linalg::eig`.
- Arbiter route (checklist step 2): as for 324; six roots of one modulus by hand.
