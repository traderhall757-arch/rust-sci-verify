# 152: xsf gammainc and gammaincc return 0 where the true value is subnormal

- **Crate / version:** xsf 0.7.0 (`gammainc`, `gammaincc`: P(a, x) and Q(a, x))
- **Severity:** low (only results below the smallest normal double, 2.2e-308, are affected; wrong under this repository's error metric, see `docs/conventions.md`)
- **Status:** fixed upstream (xsf 0.8.0, checked in part 147, 2026-12-25); before that approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** points where P(a, x) or Q(a, x) is subnormal and is computed through the prefactor x^a e^-x / Gamma(a). In the scan below the lost values run from 1.1e-320 to 5.9e-310 for P (error up to 0.027 of the smallest normal double) and from 1.4e-320 to 7.2e-312 for Q (x from 721 to 950, a from 1.2 to 65). No failure where the result is a normal double.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
fn main() {
    for (a, x) in [(200.0, 2.0), (50.0, 1e-5), (2.74, 2.4e-113)] {
        println!("gammainc({a}, {x:e}) = {:e}", xsf::gammainc(a, x));
    }
    for (a, x) in [(5.0, 750.0), (1.72, 721.26), (5.0, 700.0)] {
        println!("gammaincc({a}, {x}) = {:e}", xsf::gammaincc(a, x));
    }
}
```

Output:

```text
gammainc(200, 2e0) = 0e0
gammainc(50, 1e-5) = 0e0
gammainc(2.74, 2.4e-113) = 0e0
gammaincc(5, 750) = 0e0
gammaincc(1.72, 721.26) = 0e0
gammaincc(5, 700) = 9.920391479800146e-295
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| P(200, 2) | 0 | 2.7852507e-316 | 0 |
| P(50, 1e-5) | 0 | 3.28791718e-315 | 0 |
| P(2.74, 2.4e-113) | 0 | 6.04215773194487e-310 | 0 |
| Q(5, 750) | 0 | 2.52052905e-316 | 0 |
| Q(1.72, 721.26) | 0 | 7.223539347786e-312 | 0 |
| Q(5, 700) | 9.920391479800146e-295 | 9.920391479800145e-295 | 9.92039147980046e-295 |

SciPy 1.18.1 flushes the same way, so the second opinion is a second mpmath route: `mpmath.gammainc(..., regularized=True)` at 80 digits rounds to the same double as the dataset's series / continued fraction (DLMF 8.7.1, 8.9.2) at every row.

## Notes

- Root cause: `src/xsf/cephes/igam.rs`, `igam_fac`: `if ax < -MAXLOG { return 0.0; }` with `ax` the logarithm of the prefactor and `MAXLOG` = 709.78. e^ax is a subnormal double, not 0, down to ax = -745.13. (The same shortcut as in statrs, finding 012, which has further causes that xsf does not share.)
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9400)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 6,500 points for P (2,500 with a log-uniform in [0.01, 1000] and x = a 10^U(-4, 1); 4,000 aimed at log P between -747 and -712) and 3,500 for Q (2,000 with x in [600, 1000]). P fails 2,245, Q 53; every one has a subnormal true value and a returned 0. scirs2-special 0.6.6 fails none of the 10,000.
- On the datasets (tolerance 5e-13): 1 of 192 points of `gammainc`, 1 of 538 of `gamma_cdf` and 1 of 538 of `gamma_sf` fail; all 51 of `gammainc_large` pass. Lists `GAMMAINC`, `GAMMAINC_CDF`, `GAMMAINCC` in `crates/check-xsf/src/expected.rs`.
- No patch is written here; nothing was sent to the crate's authors.

## Fixed in 0.8.0

Checked in part 147 (2026-12-25) with the program above and `xsf@=0.8.0`: 2.7852507e-316, 3.28791718e-315, 6.04215773194487e-310, 2.52052905e-316 and 7.223539347786e-312 for the first five lines, the true values.

- On `gammainc`, `gammainc_large`, `gamma_cdf` and `gamma_sf` every point passes, also through `chdtr`, `chdtrc` and `gdtrc` (worst 2.6e-15, in 0.7.0 1.3e-13 apart from the lost points), so the lists `GAMMAINC`, `GAMMAINC_CDF` and `GAMMAINCC` are gone. SciPy 1.18.1 still returns 0 at the three points.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(14710)`): 2,500 points for P (1,500 of them with log P from -747 to -712) and 1,500 for Q with x in U(600, 1000). 0.7.0 fails 866 and 70, 0.8.0 none (worst 2.1e-15 and 9.4e-16).
