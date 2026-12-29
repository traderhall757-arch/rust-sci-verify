# 111: scirs2-interpolate PchipInterpolator loses digits when extrapolating data far from 0

- **Crate / version:** scirs2-interpolate 0.6.6 (`interp1d::pchip::PchipInterpolator` with `PchipExtrapolateMode::Polynomial`; `interpnd::make_interp_nd`, method `Pchip`, with `ExtrapolateMode::Extrapolate`)
- **Severity:** low (inaccuracy: relative errors of up to 2.2e-8 at 100 and 3.6e-7 at 1,000 widths of the end interval outside the data); only absurdly far out does it reach the leading digits (2e-4 at 100,000 widths)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** points outside the data by about 10 widths of the end interval or more, with values y far from 0 compared with their changes (from about 1e4 times the spread on). A narrow end interval makes this easy to meet. The error is about 2 (distance / width)^3 |y| 2^-53. Values inside the data and the default linear extrapolation are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::array;
use scirs2_interpolate::interp1d::pchip::{PchipExtrapolateMode, PchipInterpolator};

fn main() {
    let x = array![0.0, 1.0, 2.5, 4.0, 6.0, 6.01];
    let y = array![5.0, 6.5, 6.1, 7.2, 5.02, 5.0];
    // The same curve moved up: the last interval is 0.01 wide, 9.015 is 300 widths beyond it.
    for offset in [0.0, 1e4, 1e8] {
        let p = PchipInterpolator::new(&x.view(), &(&y + offset).view(), true).unwrap()
            .with_extrapolate_mode(PchipExtrapolateMode::Polynomial);
        println!("+{offset:e}: {:?}", p.evaluate(9.015).unwrap());
    }
    // A straight line, 1000 + x, far beyond its four points.
    let (x, y) = (array![0.0, 1.0, 2.0, 3.0], array![1000.0, 1001.0, 1002.0, 1003.0]);
    let p = PchipInterpolator::new(&x.view(), &y.view(), true).unwrap()
        .with_extrapolate_mode(PchipExtrapolateMode::Polynomial);
    println!("line: {:?} {:?}", p.evaluate(1003.0).unwrap(), p.evaluate(100003.0).unwrap());
}
```

Output:

```text
+0e0: 117764.91907521803
+1e4: 127764.9190961835
+1e8: 100117764.89180611
line: 2003.0 101024.0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `PchipInterpolator` |
|---|---|---|---|
| y as given, x = 9.015 | 117764.91907521803 | 117764.91907524210807 | 117764.91907524208 |
| y + 1e4 | 127764.9190961835 | 127764.9190822212897 | 127764.91908222117 |
| y + 1e8 | 100117764.89180611 | 100117764.85151414082 | 100117764.85151415 |
| line, x = 1003 | 2003.0 | 2003 | 2003.0 |
| line, x = 100003 | 101024.0 | 101003 | 101003.0 |

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). Outside the data the end piece is evaluated in the power form y0 + u (a + u (q2 + u q3)), which starts from the difference of the two ordinates; the crate has it already, for its cubic spline. Inside the data nothing changes, not even the last bit.
On grids the values of one axis are rounded before the next axis continues them, so there the whole calculation runs on the differences from one node when all nodes of the window are between half and twice that node (the differences are exact then). All 26 points of `pchip_extrapolate` (3 failed) and all 47 of `interpn_extrapolate` (1 failed for this reason) pass, worst errors 1.7e-16 and 3.0e-16 ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; `numpy.random.default_rng(13111 + the sum of the letters' codes of the dataset's name)`, true values by the routes of the datasets, tolerance 1e-13): 420 curves, 1 to 1,000 widths outside, up to 1e11 from zero. The release is wrong at 298, the fix at none (worst 1.9e-16). On grids: see finding [231](231-scirs2-interpolate-interp1d-extrapolation.md).

What changes for users: only values outside the data with `PchipExtrapolateMode::Polynomial`; the same time (12 nanoseconds).

## Notes

- Root cause: `src/interp1d/pchip.rs:220` evaluates the end piece in the Hermite basis form
  (`basis_value`, `src/numerical_stability_modules/extended_exponent.rs`), h00 y_i + h01 y_(i+1) + ...: inside the data
  h00 and h01 lie between 0 and 1, but at u widths they are about 2 u^3 and -2 u^3, and their products with y cancel. SciPy
  evaluates powers of the distance, whose coefficients come from the difference y_(i+1) - y_i. **Confirmed** (part
  106; the draft had it as an untested lead): a scratch copy that calls the crate's own power form (`Form::Power`) there is right at
  all 600 points of the scan below (worst 2e-16 of the scale).
- **Corrected in part 106.** The draft's example (a 12-point curve near -9, 89 widths out, off by 1.75e-12 relative) is no failure by
  rule C: the terms of its end cubic are 55 times larger than the result, so an error of 3.2e-14 of the scale is
  within what rounding may cost (1e-13). What remains, and what the draft did not see, is that the error grows with
  the distance of y from 0, which costs a sound method nothing (data far from 0 are judged strictly, owner, 2026-12-24).
- Checklist step 2 (part 106): `_mp_pchip` in `reference/rsv_reference/functions.py` (exact fractions), tested in
  `reference/tests/test_functions.py` against the slopes in the form of Fritsch and Butland's paper, the parabola through three points at the
  ends and Newton's divided differences for each cubic. Every point agrees to 45 digits.
- On `pchip_extrapolate` 3 of 26 points fail (`PCHIP_EXTRAPOLATE` in `crates/check-scirs2-interpolate/src/expected.rs`), the
  curves with y + 1e4 or y + 1e8, by up to 3.9e-10 of the scale. All 26 points of `pchip`, inside the data, pass.
- Off-grid (scratch scan, not committed, rule 6; `numpy.random.default_rng(10603)`, 600 curves of 4 to 15 points, half of them rising, both sides at 1, 10, 100 or 1,000
  widths of the end interval): with y + 0 or + 100 none of 240 is wrong; with y + 1e4 76 of 120, + 1e6 84 of 120, + 1e8 76 of 120; at 1 width none. SciPy fails none. Inside the data 0 of 300
  random curves (seed 10606), some with x + 1e5, are wrong.
- **Work-around:** subtract y[0] from all y first and add it to the result: none of the 600 is wrong then (worst 9.5e-15).
- On grids (part 110): `make_interp_nd` with `Pchip` gives the same numbers as the first example above, digit for digit. On `interpn_extrapolate` 1 of 47 points fails (`INTERPN_EXTRAPOLATE_PCHIP` in the same file). Scan (Rust `StdRng`, seed 11016, 100 random grids in two
  dimensions, values + 1e4): 23 wrong at 3 widths outside, 98 at 10.
- Gap-map rows `scipy.interpolate.PchipInterpolator` and `scipy.interpolate.interpn`. The cubic and quadratic kinds of `interp1d` lose digits in the same
  place for another reason, finding [231](231-scirs2-interpolate-interp1d-extrapolation.md). Nothing was sent to the crate's authors.
