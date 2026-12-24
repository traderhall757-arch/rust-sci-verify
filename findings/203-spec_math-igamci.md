# 203: spec_math igamci and chdtri are off by up to 1.6e-4 at subnormal q

- **Crate / version:** spec_math 0.1.6 (`cephes64::igamci`, the gamma isf, and `cephes64::chdtri`, the chi-squared isf)
- **Severity:** low (tiny inaccuracy: up to 1.6e-4 at subnormal q and 4.7e-11 at shape 1e6; SciPy 1.18.1 gives the same values)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** subnormal q up to about 5.8e-312; and shape 1e6 with q near 1 (4.7e-11 at q = 1 - 1e-10, 1.7e-12 at 1 - 1e-15). Right elsewhere.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add spec_math@=0.1.6
use spec_math::cephes64::{chdtri, igamci};
fn main() {
    for (a, q) in [(0.5, 5e-324), (100.0, 5e-324), (1e4, 5e-324), (100.0, 1e-310), (1e6, 1.0 - 1e-10)] {
        println!("igamci({a}, {q:e}) = {:?}", igamci(a, q));
    }
    println!("chdtri(1, 5e-324) = {:?}", chdtri(1.0, 5e-324));
}
```

Output:

```text
igamci(0.5, 5e-324) = 740.4426275781653
igamci(100, 5e-324) = 1076.5500545077361
igamci(10000, 5e-324) = 14354.77956029844
igamci(100, 1e-310) = 1042.7818999519436
igamci(1000000, 9.999999999e-1) = 993651.808789288
chdtri(1, 5e-324) = 1480.8852551563307
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| igamci(0.5, 5e-324) | 740.4426275781653 | 740.5633273776781 | 740.4426275781653 (also wrong) |
| igamci(100, 5e-324) | 1076.5500545077361 | 1076.5746549423422 | 1076.5500545077361 (also wrong) |
| igamci(1e4, 5e-324) | 14354.77956029844 | 14354.600345250454 | 14354.77956029844 (also wrong) |
| igamci(100, 1e-310) | 1042.7818999519436 | 1042.7818999519436 | 1042.7818999519436 |
| igamci(1e6, 1 - 1e-10) | 993651.808789288 | 993651.8087428524 | 993651.808789288 (also wrong) |
| chdtri(1, 5e-324) | 1480.8852551563307 | 1481.1266547553562 | 1480.8852551563307 (also wrong) |

SciPy is wrong in the same way, so the second opinion is a second mpmath route: `mpmath.gammainc(a, x, inf, regularized=True)` at the true values equals q to 80 digits; for shape 1e6, where it does not converge, the separate `gamma_sf` route does to 35.

## Notes

- Root cause: `src/cephes64/igami.rs:279` (`igamci`), the code of finding 116: the Halley steps form igamc(a, x) - q in doubles, which have few significant bits at subnormal size. At shape 1e6 the error is `igam`'s own (lead: SciPy's `gammainc` is 2.1e-10 off at a = 1e6, x = 990000, see `gamma_cdf`); xsf, a newer translation, does not have it.
- Checklist step 2 (part 99): `_mp_gamma_isf` and `_mp_chi2_isf` in `reference/rsv_reference/functions.py` (Newton's method on log Q, with q itself), tested in `reference/tests/test_functions.py` against the closed forms for a = 1 and 1/2, the finite sum for whole a, `mpmath.gammainc` and the separate `gamma_sf` route.
- On `gamma_isf` 22 of 352 points with q > 0 fail (20 with a subnormal q), on `chi2_isf` 17 of 330; lists `IGAMCI` and `CHDTRI` in `crates/check-spec-math/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9901, 300 points, a = 10^U(-2, 5) (df = 2a), q subnormal: 169 fail, worst 4.0e-5, largest failing q 5.8e-312. Seed 9902, 500 points, q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): none.
- Gap-map rows `scipy.stats.gamma.isf` and `scipy.stats.chi2.isf`; not listed there as a match, checked because the crate is already in the build.
- No patch is written here; nothing was sent to the crate's authors.
