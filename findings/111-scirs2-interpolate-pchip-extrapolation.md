# 111: scirs2-interpolate PchipInterpolator loses digits when extrapolating as a polynomial

- **Crate / version:** scirs2-interpolate 0.6.6 (`interp1d::pchip::PchipInterpolator` with `PchipExtrapolateMode::Polynomial`)
- **Severity:** low (inaccuracy: up to 1.75e-12 relative, about 12 correct digits instead of 15)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** points far outside the data with polynomial (SciPy-style) extrapolation, at about 10 or more end-interval widths; values inside the data range and the default linear extrapolation are right (at most 4e-16).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::array;
use scirs2_interpolate::interp1d::pchip::{PchipExtrapolateMode, PchipInterpolator};

fn main() {
    let x = array![1.723281058162034, 1.9668737634323652, 2.0037910859897554, 2.878128346358518,
        3.676197988241059, 4.137360787289096, 4.879561474538505, 4.946889732020868,
        5.0528761222261664, 5.600793718955677, 9.894866180054983, 9.922588688596237];
    let y = array![-4.007349698920924, -4.3500351741283065, -4.3995007448284955, -5.4214106091639325,
        -6.1699415363294765, -6.5461579283622395, -7.085928719877014, -7.13147339508116,
        -7.202134204732889, -7.548759608998007, -9.553166742510845, -9.563332006471521];
    let p = PchipInterpolator::new(&x.view(), &y.view(), true).unwrap()
        .with_extrapolate_mode(PchipExtrapolateMode::Polynomial);
    // SciPy PchipInterpolator(x, y)(12.382380977726498) = -554.4298804087457
    // mpmath (exact slopes + Hermite cubic, 50 digits) = -554.42988040874649455
    println!("{:?}", p.evaluate(12.382380977726498).unwrap());
}
```

Output:

```text
-554.4298804077771
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `PchipInterpolator` |
|---|---|---|---|
| x = 12.382380977726498 (data in the program) | -554.4298804077771 | -554.42988040874649455 | -554.4298804087457 (relative error 1.4e-15) |

mpmath: SciPy's slopes (weighted harmonic mean, one-sided three-point end rule) and the
Hermite cubic at 50 and 100 digits; the same value in exact fractions.

## Notes

- Root cause (lead): `src/interp1d/pchip.rs:220` evaluates every piece in the Hermite basis
  form (`src/numerical_stability_modules/extended_exponent.rs:1250`, `basis_value` at
  1000-1010); far past the last knot the basis functions grow like u^3 and cancel. SciPy
  evaluates power-form coefficients in local coordinates. The crate has a power-form path
  (1251-1254); whether switching fixes it was not tested.
- Off-grid (part 63c scratch scan): 200 data sets, numpy `default_rng(63)`, n uniform in
  [4, 15], sorted x uniform in (0, 10), y a random walk or monotone, extrapolation at 1%,
  10% and 30% of the span on each side: interior 0 of 1000 beyond max(1e-13, 4 x SciPy);
  polynomial extrapolation 6 of 1200 beyond (worst 1.6e-12).
- Gap-map row `scipy.interpolate.PchipInterpolator` (`docs/gap-map/spot-checks.csv`).
