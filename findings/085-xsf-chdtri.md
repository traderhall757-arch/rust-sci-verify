# 085: xsf chdtri (chi-squared isf) is up to 1.6e-4 off at deep-subnormal q

- **Crate / version:** xsf 0.7.0 (`xsf::chdtri(df, q)`, SciPy's `chi2.isf`)
- **Severity:** low (only q below about 1.9e-315 is affected; the result is a normal number
  off by up to 1.6e-4 relative)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** errors above 1e-13 only for q <= about 1.9e-315, above 1e-6 for
  q <= about 1.4e-318. Elsewhere (df in {0.5, 1, 2, 7, 50, 1e4}, q from 1e-300 to 1 - 1e-15)
  the worst error is 5.45e-14.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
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
- Off-grid (scratch scan, `default_rng(63)`): q = 10^U(-323.3, -290) with df from the set
  above, 60 points: 5 errors above 1e-6, all at q <= 1.4e-318.
- Gap-map row `scipy.stats.chi2.isf`.
