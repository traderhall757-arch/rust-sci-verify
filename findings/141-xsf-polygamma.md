# 141: xsf polygamma returns inf, NaN or 0 when n! or the Hurwitz zeta factor leaves the double range

- **Crate / version:** xsf 0.7.0 (`polygamma`)
- **Severity:** high (silently wrong: `polygamma(100, 7175)` is -0 instead of -2.46e-230, and `polygamma(171, 11)` is inf instead of 9.42e129; SciPy 1.18.1 gives the same values)
- **Status:** fixed upstream (xsf 0.8.0, checked in part 147, 2026-12-25); before that approved (Claude, checklist complete, 2026-12-15); checklist steps 1, 3, 4 and 5 were done in part 71 (2026-12-12); part 91 added the `polygamma` dataset, whose mpmath route is tested in `reference/tests/test_functions.py` (step 2), and the `polygamma` check to `check-xsf`, so the expected failures now cite it
- **Affected inputs:**
  - Every n of 171 or more: inf or -inf where the true value is finite, and NaN where it underflows.
  - For n from about 10 to 170: a window of x where the result is 0 but the true value is a normal or subnormal number. The window is about 1.4e16 to 1e17 for n = 20, 2.2e6 to 5e7 for n = 50, 1.8e3 to 5.6e4 for n = 100, 140 to 7.1e3 for n = 150, and 79 to 4.5e3 for n = 170. Just below the window a few digits are lost (2.3e-11 at n = 10, x = 2e31).
  - n = 0 and 1 (digamma and trigamma) and every other point checked are within the allowance.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
fn main() {
    for (n, x) in [(100, 7175.0), (50, 1e7), (170, 1000.0), (50, 1e6), (10, 2e31), (171, 11.0), (171, 200.0), (200, 6.0)] {
        println!("polygamma({n}, {x:e}) = {:e}", xsf::polygamma(n, x));
    }
}
```

Output:

```text
polygamma(100, 7.175e3) = -0e0
polygamma(50, 1e7) = -0e0
polygamma(170, 1e3) = -0e0
polygamma(50, 1e6) = -6.082970712101285e-238
polygamma(10, 2e31) = -3.543750000082104e-308
polygamma(171, 1.1e1) = inf
polygamma(171, 2e2) = NaN
polygamma(200, 6e0) = -inf
```

## Expected

| Input (n, x) | Crate | mpmath (true value) | SciPy `polygamma` |
|---|---|---|---|
| (100, 7175) | -0 | -2.4594393159947835e-230 | -0 |
| (50, 1e7) | -0 | -6.0828338474022025e-288 | -0 |
| (170, 1000) | -0 | -4.6422754818855408e-206 | -0 |
| (50, 1e6) | -6.082970712101285e-238 | -6.0829707121012831e-238 | same as the crate |
| (10, 2e31) | -3.543750000082104e-308 | -3.5437500000000013e-308 | same as the crate |
| (171, 11) | inf | 9.4240242604692937e129 | inf |
| (171, 200) | NaN | 3.6079589312146981e-87 | NaN |
| (200, 6) | -inf | -3.079550377088854e218 | -inf |

The row (50, 1e6) is right, for comparison. At (10, 2e31) the error is 2.3e-11 relative.

SciPy is wrong in the same way, so the second opinion is a second mpmath route.

- For (100, 7175), (100, 2000) and (10, 2e31), the asymptotic series psi^(n)(x) = (-1)^(n+1) [(n-1)!/x^n + n!/(2 x^(n+1)) + sum over k of B_2k (2k+n-1)! / ((2k)! x^(2k+n))], summed in mpmath at 80 digits with 40 and with 60 terms, agrees with `mpmath.polygamma` to all printed digits.
- For (171, 11), (171, 200) and (200, 6), (-1)^(n+1) n! zeta(n+1, x) in mpmath agrees with `mpmath.polygamma` at 50 and at 100 digits.
- mpmath's Hurwitz zeta is not a usable route at n = 100 and x in the thousands. At (100, 7175) it gives -2.45943931605e-230 at 50 digits and -2.45943931602e-230 at 100, so it changes with the precision, while `mpmath.polygamma` and the series do not.

## Notes

- Root cause (`src/scipy_special/polygamma.rs:17-24`): for n of 1 or more the result is `sign * gamma(n + 1) * zeta(n + 1, x)`, a product of two doubles.
  - `gamma(n + 1)` overflows to inf for n of 171 or more (171! is about 1.24e309). The product is then inf, or NaN where `zeta` underflows to 0.
  - For smaller n, `zeta(n + 1, x)`, about x^(-n)/n, underflows to 0 (or keeps few digits as a subnormal) while n! times it is still a normal number. So the result is 0, or loses digits just before that.
  - The file is a translation of SciPy's `_basic.py` (lines 1539-1579 at SciPy commit 38ecfef), which is why SciPy gives the same values.
  - The asymptotic series above, or a scaled product, would stay in range.
- Off-grid (part 71 scratch scans, numpy `default_rng`):
  - Seed 71: n in {2, 3, 4, 5, 10, 20, 50, 100}, x log-uniform in [1e-5, 1e6] (120 per n) and 40 non-integer x per n in (-20, 0); 1,280 points. 13 fail, all at n = 100 with x from about 1924 to 31367, where the result is -0 and the true value is normal (for example -2.46e-230). SciPy fails at the same 13.
  - Seed 7101: n in {3, 5, 10, 20, 50, 100, 150, 170, 171, 200}, x log-uniform in [1e-3, 1e300] (60 per n); 600 points. 121 fail: all 60 at n = 171 and all 60 at n = 200 (inf, -inf or NaN), and one at n = 10, x = 1.94e31 (4.6e-12). SciPy fails at the same 121.
  - A grid of 801 x values per n, log-spaced over [1, 1e40], gave the windows listed under "Affected inputs".
- Allowance: max(1e-13, 2 kappa 2^-53) with kappa = |x psi^(n+1)(x) / psi^(n)(x)|.
- n = 0 and n = 1 pass the repository's `digamma` and `trigamma` datasets (918 and 882 points within tolerance; the rest are pole conventions).
- On the `polygamma` dataset (part 91; tolerance 1e-13, which covers the loss (n + 1) 2^-53 that the condition number allows at n = 300): 263 of 1,344 points fail, all also SciPy's (both wrong). 220 are at n of 171 or more (list `POLYGAMMA_FACTORIAL` in `crates/check-xsf/src/expected.rs`): +inf or -inf where the true value is finite (47), NaN where it is a normal or subnormal number (46) and NaN where it rounds to 0 (127). 43 are at n from 10 to 170 (list `POLYGAMMA_ZETA`): 0 where the true value is normal or subnormal (40), and digits lost just below the window (3: (10, 2e31) at 2.3e-11, (50, 2.2e6) at 0.44, (150, 100) at 1.0e-12). The 229 conventions are the poles at x = 0 (21) and 208 `overflow` points where xsf returns an infinity of the right sign. The other 852 points pass.
- The dataset's mpmath route (`mpmath.polygamma`) is tested against the recurrence shifted up to n + 40 followed by the asymptotic series (DLMF 5.15.5, 5.15.8) at 21 points including every point in the table above, against (-1)^(n+1) n! zeta(n + 1, x) where that is stable, and against the closed forms at x = 1 and 1/2 (DLMF 5.15.2, 5.15.3).
- Gap-map row `scipy.special.polygamma` (`docs/gap-map/spot-checks.csv`).

## Fixed in 0.8.0

Checked in part 147 (2026-12-25) with the program above and `xsf@=0.8.0`: every line is within 1e-15 of the true value, for example -2.459439315994783e-230 for (100, 7175), 9.424024260469295e129 for (171, 11) and -3.0795503770888537e218 for (200, 6). 0.8.0 rescales the product where one of its factors leaves the double range.

- On `polygamma` no point fails (worst 7.9e-16): 852 pass as before, the 263 that failed are now right (`SciPy wrong`, because SciPy 1.18.1 still fails there) and the 229 conventions are unchanged. The lists `POLYGAMMA_FACTORIAL` and `POLYGAMMA_ZETA` are gone.
- Off-grid (scratch scan, not committed, rule 6; numpy `default_rng(14712)`): 1,600 points, n in {2, 3, 5, 10, 20, 50, 100, 150, 170, 171, 200, 300} with x = 10^U(-3, 6) and 10^U(-3, 40), and n in {2, 3, 5, 10, 50, 101, 170, 200} with x in U(-20, 0). 0.7.0 fails 274, 0.8.0 none (worst 7.8e-16).
