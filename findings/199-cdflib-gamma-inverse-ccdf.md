# 199: cdflib Gamma::inverse_ccdf (gamma isf) returns an error for q below 2.2e-298

- **Crate / version:** cdflib 0.4.4 (`Gamma::new(shape, 1).inverse_ccdf(q)`)
- **Severity:** medium (an error instead of an answer at tiny q); low for the digits lost elsewhere (at most 6e-12 at a normal q)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** q at or below 2.2e-298 for shapes above 1: error `UncertainAccuracy`. Small shapes (0.03 and below in the scan) with q near 1, where the answer underflows to 0: error `NoSolution`, which the crate documents. Scattered errors of 1e-12 to 6e-12 for shapes of 1 to 2 at q near 1 and for shapes below 1 at q from 1e-41 to 1e-56. Right otherwise.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::Gamma;
fn main() {
    for (a, q) in [(5.0, 0.05), (100.0, 1e-100), (2.0, 1e-300), (100.0, 1e-300), (0.5, 5e-324), (0.01, 1.0 - 1e-10), (2.0, 0.99999), (0.5, 1e-50)] {
        println!("({a}, {q:e}) -> {:?}", Gamma::new(a, 1.0).inverse_ccdf(q));
    }
}
```

Output:

```text
(5, 5e-2) -> Ok(9.153519026637573)
(100, 1e-100) -> Ok(483.2195302225619)
(2, 1e-300) -> Err(GammaIncInv(UncertainAccuracy { value: 697.3242113793502 }))
(100, 1e-300) -> Err(GammaIncInv(UncertainAccuracy { value: 1017.2867947518789 }))
(0.5, 5e-324) -> Ok(740.4426265295857)
(0.01, 9.999999999e-1) -> Err(GammaIncInv(NoSolution))
(2, 9.9999e-1) -> Ok(0.004478816318432876)
(0.5, 1e-50) -> Ok(112.19237415953297)
```

## Expected

| Input (shape, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (2, 1e-300) | error (its value 697.3242113793502) | 697.3242113793526 | 697.3242113793526 |
| (100, 1e-300) | error (its value 1017.2867947518789) | 1017.3104288547139 | 1017.3104288547139 |
| (0.5, 5e-324) | 740.4426265295857 | 740.5633273776781 | 740.4426275781653 (also wrong) |
| (0.01, 1 - 1e-10) | error `NoSolution` | 0 (1e-1000 or so, underflows) | 0 |
| (2, 0.99999) | 0.004478816318432876 | 0.0044788163184475704 | 0.004478816318447572 |
| (0.5, 1e-50) | 112.19237415953297 | 112.19237415939824 | 112.19237415939826 |

At (0.5, 5e-324) SciPy is wrong too; `mpmath.gammainc(1/2, x, inf, regularized=True)` at the true value equals q to 80 digits.

## Notes

- Root cause: `src/special/gamma.rs`, `schroder_q` (CDFLIB's `gaminv`), returns its starting value as "accuracy cannot be certified" (ierr = -8) without a single step when q <= 1e10 times the smallest normal double, 2.2e-298. The starting value is 0.002% off at (100, 1e-300). The digits lost elsewhere: a lead only, the iteration's stopping rule. CDFLIB's design, faithfully translated.
- Checklist step 2 (part 99): `_mp_gamma_isf` and `_mp_chi2_isf` in `reference/rsv_reference/functions.py` (Newton's method on log Q, with q itself), tested in `reference/tests/test_functions.py` against the closed forms for a = 1 and 1/2, the finite sum for whole a, `mpmath.gammainc` and the separate `gamma_sf` route.
- On `gamma_isf` 73 of 352 points with q > 0 fail; lists `GAMMA_ERROR` (63) and `GAMMA_DIGITS` (10) in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9902, 500 points, a = 10^U(-2, 5), q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): 13 fail: 8 errors (q of 2.9e-308 and 6.1e-302, and 6 underflowing answers for small shapes) and 5 errors of 8.4e-13 to 5.8e-12. Seed 9901, 300 points with a subnormal q: 264 fail, 223 with an error.
- Gap-map row `scipy.stats.gamma.isf`, where cdflib is the other full match. xsf's `gammainccinv` is right there for every normal q (finding 116).
- No patch is written here; nothing was sent to the crate's authors.
