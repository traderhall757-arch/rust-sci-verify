# 328: scirs2-signal gives wrong poles for ARMA models and an infinite stability margin for ARX models

- **Crate / version:** scirs2-signal 0.6.6 (`parametric::arma_spectrum_enhanced`, its `pole_zero_analysis`; `sysid_enhanced::enhanced_system_identification`, its `stability_margin`)
- **Severity:** high (silently wrong: a pole at -2 for a stable model)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Fixed** in the held patch.
- **Affected inputs:** every AR and MA polynomial of degree 2 or more, and those of degree 1 but for the sign; every ARX model.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{array, Array1};
use scirs2_signal::parametric::arma_spectrum_enhanced;
use scirs2_signal::sysid_enhanced::{enhanced_system_identification, EnhancedSysIdConfig, ModelStructure};
fn main() {
    // z^2 - 1.62 z + 0.81: poles 0.81 +- 0.392301i, modulus 0.9
    let one = array![1.0];
    let r = arma_spectrum_enhanced(&array![1.0, -1.62, 0.81], &one, 1.0, &array![0.1, 0.2], 1.0, None).unwrap();
    println!("{:.6?} margin {:.6}", r.pole_zero_analysis.poles, r.pole_zero_analysis.stability_margin);
    // y[t] = 0.9 y[t-1] + 0.2 u[t-1]
    let u = Array1::from_shape_fn(400, |i| (i as f64 * i as f64 * 0.01).sin());
    let mut y = Array1::<f64>::zeros(400);
    for t in 1..400 {
        y[t] = 0.9 * y[t - 1] + 0.2 * u[t - 1];
    }
    let config = EnhancedSysIdConfig { model_structure: ModelStructure::ARX, max_order: 2, order_selection: false, ..Default::default() };
    let r = enhanced_system_identification(&u, &y, &config).unwrap();
    println!("{:?}\nmargin {}", r.model, r.validation.stability_margin);
}
```

Output:

```text
[Complex { re: -2.000000, im: 0.000000 }, Complex { re: 1.000000, im: 0.000000 }] margin 0.000000
ARX { a: [-0.9000003892088897], shape=[1], strides=[0], layout=CFcf (0xf), const ndim=1, b: [0.1999988267884044], shape=[1], strides=[0], layout=CFcf (0xf), const ndim=1, delay: 1 }
margin inf
```

## Expected

| Model | Crate | mpmath | Why |
|---|---|---|---|
| 1 - 1.62 z^-1 + 0.81 z^-2 | poles -2 and 1, margin 0 | 0.81 +- 0.392301i, margin 0.1 | the modulus is sqrt(0.81) |
| y[t] = 0.9 y[t-1] + ..., as identified | margin inf | 0.1 | one pole at 0.9 |

NumPy's `roots` agrees with mpmath.

## Fix

In `fixes/scirs2-signal/` (part 150, second pull request; no copy in the fix crate, since the poles are one part of a large result; unit tests in the patch check them): the roots of the whole polynomials, by `find_polynomial_roots`, with the leading 1 that an ARX model leaves out. The release is wrong at 37 of the 41 points of the dataset `tf2zpk` (divided by their leading coefficients), with the patch at none.

Off-grid (scratch scan, seed 15101): 119 random polynomials of degree 1 to 12: the release wrong at 108, the patch at none (worst 2.9e-15).

## Notes

- Root cause: `src/parametric/arma_estimation.rs` cuts off the leading 1 and builds a matrix of one row too many (a comment in the file says that the root finder is wrong); `src/sysid_enhanced/legacy/functions_2.rs` takes the first coefficient of `a` for the leading one, which the models that it fits don't store.
- **Seen, not changed:** `sysid_enhanced::statistics::compute_stability_margin` takes the same type of model with a leading 1, as its own unit test does. Which of the two the type means is not documented.
- Arbiter route (checklist step 2): as for 324; the quadratic by its formula.
