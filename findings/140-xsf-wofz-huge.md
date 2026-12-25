# 140: xsf wofz returns 0 instead of a subnormal value at the largest |z|

- **Crate / version:** xsf 0.7.0 (`wofz`, the Faddeeva function w(z) = exp(-z^2) erfc(-iz))
- **Severity:** low (silently 0, but only where the true value is subnormal, below 4.5e-309; SciPy 1.18.1 gives the same 0)
- **Status:** fixed upstream (xsf 0.8.0, checked in part 147, 2026-12-25); before that approved (Claude, checklist complete, 2026-12-15); checklist steps 1 to 5 were done in part 71 (2026-12-12), and part 91 added the `wofz` checks to `check-xsf` on `faddeeva` and the new `faddeeva_huge` dataset, so the expected failures now cite it
- **Affected inputs:** z in the upper half plane where x + y^2/x (for |x| > y) or y + x^2/y (otherwise) overflows. This needs |z| above about 1.27e308, where |w(z)| is below 4.5e-309. The lower half plane takes the same branch for -z. Every other point checked is within the allowance.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0 num-complex@0.4
use num_complex::Complex64;
fn main() {
    for (x, y) in [(f64::MAX, f64::MAX), (1e308, 1e308), (9e307, 9e307), (1.7e308, 4e307)] {
        let w = xsf::wofz(Complex64::new(x, y));
        println!("wofz({x:e} + {y:e}i) = {:e} + {:e}i", w.re, w.im);
    }
}
```

Output:

```text
wofz(1.7976931348623157e308 + 1.7976931348623157e308i) = 0e0 + 0e0i
wofz(1e308 + 1e308i) = 0e0 + 0e0i
wofz(9e307 + 9e307i) = 0e0 + 0e0i
wofz(1.7e308 + 4e307i) = 7.39920765308534e-310 + 3.144663252561263e-309i
```

## Expected

| Input z | Crate | mpmath (true value, real and imaginary part) | SciPy `wofz` |
|---|---|---|---|
| `f64::MAX` (1 + i) | 0 + 0i | 1.5692043669927216e-309 (both) | 0 + 0i |
| 1e308 (1 + i) | 0 + 0i | 2.8209479177387814e-309 (both) | 0 + 0i |
| 9e307 (1 + i) | 0 + 0i | 3.1343865752653125e-309 (both) | 0 + 0i |
| 1.7e308 + 4e307i | 7.39920765308534e-310 + 3.144663252561263e-309i | 7.3992076530853288e-310 + 3.1446632525612647e-309i | same as the crate |

The last row is a nearby point that is right, for comparison. Judged relative to the smallest normal double (the repository's rule for subnormal values), the errors of the first three rows are 0.071, 0.13 and 0.14.

SciPy is wrong in the same way, so the second opinion is a second mpmath route. The repository's Faddeeva route and the asymptotic series w(z) = i/(sqrt(pi) z) (1 + 1/(2 z^2) + ...) agree to all printed digits at 50 and at 100 digits.

## Notes

- Root cause (`src/xsf/faddeeva.rs:598-615`, in `w`, the branch x + |y| > 1e7 that uses w(z) = i/(sqrt(pi) z)): the result is computed as `FRAC_1_SQRT_PI / (xs + yax * ya)` with `yax = ya / xs` (line 603), or `FRAC_1_SQRT_PI / (xya * xs + ya)` with `xya = xs / ya` (line 613). Each denominator is |z|^2 / x or |z|^2 / y, which overflows to inf once it passes `f64::MAX`, so the quotient is 0. The true value 1/(sqrt(pi) |z|) is still a subnormal number there. The code is a translation of the MIT-licensed Faddeeva package used by SciPy, which is why SciPy gives the same 0.
- Severity is low because only subnormal results are lost, the same grading as approved finding 012 (statrs `gamma_ur` flushes a subnormal result to 0).
- Checklist step 2: the repository's Faddeeva route is tested in `reference/tests/test_functions.py`, including `test_faddeeva_asymptotic_series_matches_erfc_route`.
- Off-grid (part 71 scratch scan): numpy `default_rng(7101)`, |z| log-uniform in [1e300, `f64::MAX`], angle uniform over the upper half plane and its edges, 1,614 points with both parts finite. 12 fail, every one a point where the denominator overflows (error 0.11 to 0.14 relative to the smallest normal double; true values 1.3e-310 to 3.1e-309); SciPy fails at the same 12. All other points are within 1e-13.
- On the repository's `faddeeva` dataset (1,755 points), the 2 failures are z = (+-`f64::MAX`) + `f64::MAX` i, both also SciPy's (both wrong).
- On the `faddeeva_huge` dataset (part 91: 324 points, x in +-{0, 1e300, ..., `f64::MAX`} and y in {0, 1e300, ..., `f64::MAX`}, crossing |z| = 1.27e308), 118 points fail, every one a point where x + y^2/x (for |x| > y) or y + x^2/y overflows, and both parts are 0 (lists `WOFZ` and `WOFZ_HUGE` in `crates/check-xsf/src/expected.rs`). The other 206 points pass, including the axes and every point with |z| below 1.27e308. SciPy fails at the same 118. The dataset's mpmath values are tested against the leading term i/(sqrt(pi) z) of the asymptotic series (`test_faddeeva_huge_matches_the_leading_term_of_the_asymptotic_series`).
- Gap-map row `scipy.special.wofz` (`docs/gap-map/spot-checks.csv`).

## Fixed in 0.8.0

Checked in part 147 (2026-12-25) with the program above and `xsf@=0.8.0`: 1.56920436699272e-309, 2.82094791773878e-309 and 3.134386575265314e-309 for both parts of the first three lines, the true values.

- On `faddeeva` all 1,755 points pass (worst 5.8e-14) and on `faddeeva_huge` all 324 (worst 2.2e-16), so the lists `WOFZ` and `WOFZ_HUGE` are gone. SciPy 1.18.1 still fails at the 120.
- Off-grid (scratch scan, not committed, rule 6; numpy `default_rng(14711)`): 2,000 points in the upper half plane, |z| log-uniform up to `f64::MAX`, half of them from 1e300 and half from 9e307. 0.7.0 fails 162, 0.8.0 none (worst 3.8e-16).
