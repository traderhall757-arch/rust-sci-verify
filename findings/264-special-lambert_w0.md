# 264: special lambert_w0 is wrong near 0, and lambert_w0 and lambert_wm1 lose digits next to -1/e

- **Crate / version:** special 0.14.2, `special::LambertW::lambert_w0` and `lambert_wm1` (default features), which call the `lambert_w` crate 2.0.5
- **Severity:** high (silently wrong, with the wrong sign: `1e-20.lambert_w0()` is -1.04e-17 instead of 1e-20; `1e-12` is 5.6e-5 off)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** 113 of the 300 points of `reference/data/lambertw0.jsonl` (`lambert_w0`) and 18 of the 106 of `reference/data/lambertwm1.jsonl` (`lambert_wm1`), tolerance 1e-13; lists `LAMBERT_W0` and `LAMBERT_WM1` in `crates/check-special/src/expected.rs`. They are the points, and the values bit for bit, of `puruspe::lambert_w0` and `lambert_wm1` (finding 063, groups 1 to 3): `lambert_w0` for |x| below about 1e-4 (95 points), both within about 2e-8 of -1/e (17 points each), and -1 at the double nearest -1/e, which is below -1/e and has no real value.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add special@=0.14.2
use special::LambertW;
fn main() {
    for x in [1e-20, 1e-12, -1e-10, -0.3678794411714423, -0.36787944117144233] {
        println!("W0({x:e}) = {:e}", x.lambert_w0());
    }
    for x in [-0.3678794411714423, -0.36787944117144233] {
        println!("W-1({x:e}) = {:e}", x.lambert_wm1());
    }
}
```

Output:

```text
W0(1e-20) = -1.0418799310537393e-17
W0(1e-12) = 9.999442638262756e-13
W0(-1e-10) = -1.0000002130362144e-10
W0(-3.678794411714423e-1) = -9.999999826278985e-1
W0(-3.6787944117144233e-1) = -1e0
W-1(-3.678794411714423e-1) = -1.0000000173721015e0
W-1(-3.6787944117144233e-1) = -1e0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| W0(1e-20) | -1.0418799310537393e-17 | 1e-20 | 1e-20 |
| W0(1e-12) | 9.999442638262756e-13 | 9.99999999999e-13 | 9.99999999999e-13 |
| W0(-1e-10) | -1.0000002130362144e-10 | -1.0000000001000001e-10 | -1.0000000001000001e-10 |
| W0(-0.3678794411714423) | -0.9999999826278985 | -0.9999999846957459 | -0.9999999875524939 (also wrong) |
| W0(-0.36787944117144233) | -1 | no real value (x < -1/e) | no real value |
| W-1(-0.3678794411714423) | -1.0000000173721015 | -1.0000000153042543 | -1.0000000000000002 (also wrong) |

Where SciPy is wrong too, the second opinion is the series at the branch point (`test_real_lambertw_near_branch_point_matches_its_series`).

## Fix

Part 133 (2027-01-02), in [the special patch](../fixes/special/0001-Fix-the-incomplete-beta-and-gamma-functions-polygamm.patch), held, not submitted (rule 8), copied in `crates/special-fix`. The method is that of the puruspe patch for finding [063](063-puruspe-lambert_w0.md): a module in front of the `lambert_w` crate takes the series at the branch point (DLMF 4.13.6) within 1e-3 of -1/e, with -1/e as the sum of two doubles, and the Maclaurin series (DLMF 4.13.5) for |x| up to 0.02, and calls the crate elsewhere. So special's users need no release of the other crate. Both functions are NaN at -0.36787944117144233, which is below -1/e. All 300 points of `lambertw0` and 106 of `lambertwm1` pass, worst 6.6e-16 ([reports/special-fix-0.1.0.md](../reports/special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13345)`, 4,000 points for each function, mpmath): the release is wrong at 2,232 and 1,058, half of the points being next to -1/e, the fix at none.

What changes for users: 10 instead of 8 nanoseconds for `lambert_w0`. The `f32` version, which has the same fault near 0, calls the one for `f64` and takes 11 instead of 4 nanoseconds.

## Notes

- **Root cause:** finding 063. The `lambert_w` crate works with x + 1/e formed with a rounded 1/e: near 0 that drops the digits of x, and next to -1/e it shifts x by 1.24e-17. Version 2.0.5 gives the same values as 1.2.34, which puruspe uses.
- Arbiter: mpmath at 50 and at 100 digits rounds to the same double at every point (the generator checks it), and the route is tested against independent ones in `reference/tests/test_functions.py` (the real Lambert W datasets of part 41).
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(11807)`): at 15,300 values of x (the grid, 5,000 each spread evenly from -0.3678 to 5, over 10^-320 to 10^300, and next to -1/e) `special` and `puruspe` return the same bits for both functions, so the scans and ranges of finding 063 hold here.
- `special::LambertW` has no complex version. Nothing was sent to the crates' authors.
