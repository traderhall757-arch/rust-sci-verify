# 220: xsf gamma, beta and F quantiles lose digits at subnormal p

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`gammaincinv`, `betaincinv`, `fdtri`)
- **Severity:** low (inaccuracy at p below 2.2e-308 only: up to 5e-5 for gamma and 2% for beta and F in the scans, 22% at p = 5e-324)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** subnormal p (below 2.2e-308). Right for every normal p, except for the F digits of finding 219.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0
fn main() {
    for a in [100.0, 1e5] {
        println!("gammaincinv({a:e}, 5e-324) = {:?}", xsf::gammaincinv(a, 5e-324));
    }
    for (a, b) in [(2.0, 10.0), (100.0, 100.0)] {
        println!("betaincinv({a}, {b}, 5e-324) = {:?}", xsf::betaincinv(a, b, 5e-324));
    }
    for (d1, d2) in [(5.0, 30.0), (100.0, 100.0)] {
        println!("fdtri({d1}, {d2}, 5e-324) = {:?}", xsf::fdtri(d1, d2, 5e-324));
    }
    println!("betaincinv(2, 10, 1e-300) = {:?}", xsf::betaincinv(2.0, 10.0, 1e-300));
}
```

Output:

```text
gammaincinv(1e2, 5e-324) = 0.022219456182968594
gammaincinv(1e5, 5e-324) = 88322.97883789663
betaincinv(2, 10, 5e-324) = 3.6324191059237104e-163
betaincinv(100, 100, 5e-324) = 0.00015121512675069588
fdtri(5, 30, 5e-324) = 2.300796230077267e-130
fdtri(100, 100, 5e-324) = 9.114709632532633e-8
betaincinv(2, 10, 1e-300) = 1.3483997249264843e-151
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| gammaincinv(100, 5e-324) | 0.022219456182968594 | 0.02221945618306204 | 0.022219456182968594 (also wrong) |
| gammaincinv(1e5, 5e-324) | 88322.97883789663 | 88323.39377026785 | 88322.97883789663 (also wrong) |
| betaincinv(2, 10, 5e-324) | 3.6324191059237104e-163 | 2.9971672863836146e-163 | NaN |
| betaincinv(100, 100, 5e-324) | 1.5121512675069588e-4 | 1.515108851352581e-4 | 1.519531246460537e-4 (also wrong) |
| fdtri(5, 30, 5e-324) | 2.300796230077267e-130 | 2.9335835947147714e-130 | NaN |
| fdtri(100, 100, 5e-324) | 9.114709632532633e-8 | 9.116314356672434e-8 | 6.965561801840973e-8 (also wrong) |
| betaincinv(2, 10, 1e-300) | 1.3483997249264843e-151 | 1.3483997249264841e-151 | NaN |

SciPy is wrong at the subnormal rows, so the second route is forward: `mpmath.gammainc` and `mpmath.betainc` (regularized) at the true values equal p to 15 digits or more.

## Notes

- Root cause: `src/xsf/cephes/igami.rs:213` (`igami`) and `incbi.rs`: the last steps form `igam(a, x) - p` in doubles, and a subnormal tail has few significant bits. It is the cause of finding 116 (`gammainccinv`) at the other tail, and `fdtri` is built on `incbi`.
- Checklist step 2: the quantile routes in `reference/rsv_reference/functions.py` are tested in `reference/tests/test_functions.py` by round trips through the separate cdf routes and against closed forms.
- Failing points: 5 of 432 on `gamma_ppf`, 54 of 1,620 on `betaincinv` and 54 of 1,620 on `f_ppf`, all at p = 5e-324, and 55 of 1,127 on `f_isf` (1 / `fdtri(d2, d1, q)`) at q = 5e-324 and 1e-315; lists `GAMMAINCINV`, `BETAINCINV`, `FDTRI` and `FDTRI_ISF` in `crates/check-xsf/src/expected.rs`. The owner decided on 2026-12-01 that points at 5e-324 stay failures.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): subnormal p: seed 10218, 150 F points: 93 fail, worst 1.5e-2. Seed 10220, 150 gamma points: 52 fail, worst 5.0e-5. Seed 10222, 100 beta points: 49 fail, worst 1.9e-2. Normal p: seeds 10217 (500 F), 10219 (400 gamma) and 10221 (300 beta): none.
- Gap-map rows `scipy.stats.gamma.ppf` and `f.ppf`, where xsf is the other full match, and `chi2.ppf`, `beta.ppf` and `f.isf`.
- No patch is written here; nothing was sent to the crate's authors.
- **xsf 0.8.0** (part 147, 2026-12-25): not fixed. The program above prints the same digits, and the same points of the datasets fail with the same values. File and line numbers above are those of 0.7.0.
