# 116: xsf gammainccinv is off by up to 4.4e-4 at subnormal q

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`gammainccinv`, the gamma distribution's isf)
- **Severity:** low (tiny inaccuracy: at most 4.4e-4 relative, and only for subnormal q; SciPy 1.18.1 has the same error)
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft from part 63c, 2026-12-11, corrected in part 99: severity low instead of high, and the error reaches 4.4e-4)
- **Affected inputs:** subnormal q only, up to about 5.8e-312 (1.6e-5 off at a = 59). The largest error found is 4.4e-4, at a = 1000 and q = 5e-324. Every normal q is right (worst on the dataset within the tolerance of 2e-13).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0
// isf of the gamma distribution (scale 1) at the smallest subnormal q = 2^-1074
fn main() {
    for a in [0.5, 100.0, 1e4] {
        println!("gammainccinv({a:e}, 5e-324) = {:?}", xsf::gammainccinv(a, 5e-324));
    }
}
```

Output:

```text
gammainccinv(5e-1, 5e-324) = 740.4426275781653
gammainccinv(1e2, 5e-324) = 1076.5500545077361
gammainccinv(1e4, 5e-324) = 14354.77956029844
```

## Expected

| Input (a, q = 2^-1074) | Crate | mpmath (true value) | SciPy `gamma.isf` |
|---|---|---|---|
| (0.5, 5e-324) | 740.4426275781653 | 740.5633273776781 | 740.4426275781653 |
| (100, 5e-324) | 1076.5500545077361 | 1076.5746549423422 | 1076.5500545077361 |
| (1e4, 5e-324) | 14354.77956029844 | 14354.600345250454 | 14354.77956029844 |

SciPy is wrong in the same way, so the second opinion is a second mpmath route: at each true
value, `mpmath.gammainc(a, x, inf, regularized=True)` equals q (ratio 1.0 at 60 digits), while
at the crate's values the ratio is 1.128, 1.023 and 0.947. The repository's `gamma_ppf` route
agrees with the reference.

## Notes

- Root cause (lead, `src/xsf/cephes/igami.rs:261-273`, `igamci`): it starts from
  `find_inverse_gamma(a, 1 - q, q)` and takes 3 Halley steps with `igamc(a, x) - q` and
  `igam_fac(a, x)` in doubles, which have few significant bits at subnormal size; lines 264-265
  return the unrefined start when `fac` underflows. The code is a translation of SciPy's, which
  is why SciPy gives the same values.
- Off-grid, part 63c (scratch scan): Python `random.Random(63)`, 60 points, a log-uniform in
  [1e-5, 1e6], q = 2^(k - 1074) (1 + u), k a random integer in 0..101: subnormal q at least
  1e-320 worst 1.26e-5 (a = 51.3, q = 2.2e-312); q below 1e-320 worst 2.2e-6; normal q (27
  points) worst 1.5e-16.
- Gap-map row `scipy.stats.gamma.isf` (`docs/gap-map/spot-checks.csv`).
- Severity (part 99): the draft said high although only subnormal arguments are affected. Findings 147 and 150 grade
  that as low, and so do 085 and 135, the same kind of error for the chi-squared and beta distributions.
- Checklist step 2 (part 99): `_mp_gamma_isf` and `_mp_chi2_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the closed forms for a = 1 and 1/2, the finite sum for whole a, `mpmath.gammainc` and the separate `gamma_sf` route. A plain double evaluation in the tests meets the tolerance at every subnormal q, so the points are the crate's to get right.
- On `gamma_isf` 19 of 352 points with q > 0 fail, 12 at q = 5e-324 and 7 at 1e-315; list `GAMMAINCCINV` in
  `crates/check-xsf/src/expected.rs`.
- Off-grid, part 99 (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9901, 300 points, a = 10^U(-2, 5), q subnormal: 155 fail, 51 by more than 1e-6.
  Seed 9902, 500 points, q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): none.
- The case that part 63c had left out, a = 1e10 with q >= 0.5, is right: at q = 0.5, 0.75, 0.9, 0.99, 0.999, 1 - 1e-5,
  1 - 1e-10 and 1 - 1e-15 the crate is within 9e-17 (one Newton step from its value with P(a, x) at 30 digits).
- No patch is written here; nothing was sent to the crate's authors.
- **xsf 0.8.0** (part 147, 2026-12-25): not fixed. The program above prints the same digits, and the same points of the datasets fail with the same values. File and line numbers above are those of 0.7.0.
