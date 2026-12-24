# 234: rusty-fitpack splev loses digits when extrapolating data far from 0

- **Crate / version:** rusty-fitpack 0.1.2 (`splev` with e = 0 on the splines of `splrep`)
- **Severity:** low (inaccuracy: at most 5.8e-9 of the curve's size in the scans, typically 1e-12 to 1e-11). SciPy's `UnivariateSpline` loses the same digits, and scirs2-interpolate has the same fault (finding 231)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** points outside the data by a few widths of the end interval or more, with values y far from 0 compared with their changes (from about 1e4 times the spread on). Values inside the data are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add rusty-fitpack@=0.1.2
use rusty_fitpack::{splev, splrep};

fn main() {
    let x = vec![0.0, 1.0, 1.5, 3.5, 4.0];
    for offset in [0.0, 1e4, 1e8] {
        let y = [0.3, -1.2, 0.8, 2.5, 0.3].iter().map(|v| v + offset).collect();
        // The interpolating cubic (s = 0), then 3 beyond the last point and 20 before the first.
        let (t, c, k) = splrep(x.clone(), y, None, None, None, Some(3), None, Some(0.0), None, None, None, None);
        println!("+{offset:e}: {:?}", splev(t, c, k, vec![-20.0, 14.0], 0));
    }
}
```

Output:

```text
+0e0: [23416.711214953273, -534.8775700934578]
+1e4: [33416.711214908864, 9465.122429905226]
+1e8: [100023416.71104813, 99999465.1224308]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `UnivariateSpline(s=0)` |
|---|---|---|---|
| y as given, x = -20 | 23416.711214953273 (right) | 23416.711214953271 | 23416.711214953273 |
| y + 1e4, x = -20 | 33416.711214908864 | 33416.711214950200 | 33416.711214908864 (also wrong) |
| y + 1e8, x = -20 | 100023416.71104813 | 100023416.71120237 | 100023416.71104813 (also wrong) |
| y + 1e8, x = 14 | 99999465.1224308 | 99999465.122427849 | 99999465.1224308 (also wrong) |

Second opinion where SciPy is wrong too: the same curve without the offset, where crate and SciPy agree with mpmath to 16 digits.

## Notes

- Root cause, confirmed by the work-around: the spline is a sum of B-splines whose coefficients are of the size of y. Far outside the data the B-splines (`fpbspl`) grow with the distance and have
  opposite signs, so that y cancels. FITPACK, and so SciPy, does the same.
- Checklist step 2 (part 107): `_mp_smoothing_spline` and `_mp_knots_spline` in `reference/rsv_reference/functions.py` (exact fractions), tested in `reference/tests/test_functions.py`
  against truncated powers at every point.
- On the datasets, run from a scratch project because rusty-fitpack is GPL-3.0 (question 12 in `docs/status.md`): 1 of 93 points of `univariate_spline_extrapolate` (y + 1e8) and 2 of 72 of
  `lsq_spline_extrapolate` (y + 1e4 and y + 1e8), the same points as SciPy. Inside the data every point with s = 0 or with an s that a polynomial meets is right.
- Off-grid (scratch scans, not committed, rule 6; 150 curves each of 8 to 19 points, degree 1 to 5, both sides at 0.5, 3 and 20 widths of the end interval and at half the range; crate / SciPy wrong):
  interpolating (`numpy.random.default_rng(10703)`) 0 / 0 with y as drawn and with y + 100, 118 / 118 with y + 1e4, 118 / 118 with y + 1e6, 122 / 122 with y + 1e8; least squares with 1 or 2 knots
  (seed 10702) 0 / 0, 0 / 0, 86 / 86, 92 / 92 and 95 / 95.
- **Work-around:** subtract y[0] from all y first and add it to the result: none of the 900 curves with an offset of 1e4 or more is wrong then.
- `splrep` with given knots also loses digits when some weights are 1,000 times larger than others, as SciPy does: finding 232 has the counts.
- Gap-map rows `scipy.interpolate.InterpolatedUnivariateSpline` and `UnivariateSpline`. Nothing was sent to the crate's authors.
