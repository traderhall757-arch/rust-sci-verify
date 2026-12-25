# 085: xsf chdtri (chi-squared isf) is up to 6.7e-4 off at subnormal q

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`xsf::chdtri(df, q)`, SciPy's `chi2.isf`)
- **Severity:** low (tiny inaccuracy: at most 6.7e-4 relative, and only for subnormal q; the grading of findings 116 and 150)
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft from part 63, 2026-12-11, corrected in part 99: the error reaches 6.7e-4, not 1.6e-4, and starts at q = 5.8e-312, not 1.9e-315)
- **Affected inputs:** subnormal q only, up to about 5.8e-312 (1.6e-5 off at df = 118). The largest error found is 6.7e-4, at df = 1000 and q = 5e-324. Every normal q is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0
fn main() {
    println!("chdtri(1, 5e-324) = {:?}", xsf::chdtri(1.0, 5e-324));
}
```

## Expected

| Input (df, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 5e-324) | 1480.8852551563307 | 1481.1266547553562 | 1480.8852551563307 (identical, also wrong) |

mpmath: twice the upper gamma quantile, the repository's `_mp_gamma_quantile(df/2, q, False, z)`
(tested for the `gamma_ppf` dataset). Forward check: the upper tail Q(1/2, x/2) at the crate's
value is 5.575e-324, at the reference 4.9407e-324 (`_mp_gamma_sf` and `mpmath.gammainc` agree).

## Notes

- Root cause: `src/xsf/cephes/igami.rs:261-267` (`igamci`): the Halley refinement forms
  (igamc(a, x) - q) x / (-fac) in doubles; with subnormal q and igamc that ratio has only a
  few significant bits, and line 264 returns early when `fac` underflows. It is a
  translation of SciPy's own code, which behaves identically.
- Off-grid, part 63 (scratch scan, `default_rng(63)`): q = 10^U(-323.3, -290) with df from the set
  above, 60 points: 5 errors above 1e-6, all at q <= 1.4e-318.
- Gap-map row `scipy.stats.chi2.isf`.
- Checklist step 2 (part 99): `_mp_gamma_isf` and `_mp_chi2_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the closed forms for a = 1 and 1/2, the finite sum for whole a, `mpmath.gammainc` and the separate `gamma_sf` route. A plain double evaluation in the tests meets the tolerance at every subnormal q, so the points are the crate's to get right.
- On `chi2_isf` 17 of 330 points with q > 0 fail, 10 at q = 5e-324 and 7 at 1e-315; list `CHDTRI` in
  `crates/check-xsf/src/expected.rs`.
- Off-grid, part 99 (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9901, 300 points, df = 2 10^U(-2, 5), q subnormal: 155 fail, 51 by more than 1e-6.
  Seed 9902, 500 points, q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): none.
- No patch is written here; nothing was sent to the crate's authors.
- **xsf 0.8.0** (part 147, 2026-12-25): not fixed. The program above prints the same digits, and the same points of the datasets fail with the same values. File and line numbers above are those of 0.7.0.
