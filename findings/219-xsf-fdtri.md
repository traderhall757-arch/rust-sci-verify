# 219: xsf fdtri (F quantile) is off by up to 5.6e-13 when a parameter is about 1e5 (in part fixed in 0.8.0)

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`fdtri(d1, d2, p)`, and 1 / `fdtri(d2, d1, q)` as the F isf)
- **Severity:** low (tiny inaccuracy: in 0.8.0 up to 5.6e-13 on the data and 7.3e-13 in the scan; in 0.7.0 also 4.6e-12 at the smallest normal q)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** some points with a parameter of about 1.7e4 or more (1e5 is the largest in the data). Right elsewhere for every normal p.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
fn main() {
    for (d1, d2, p) in [(0.5, 1e5, 0.99999), (1e5, 5.0, 0.25), (5.0, 1e5, 0.75), (5.0, 30.0, 0.95)] {
        println!("fdtri({d1:e}, {d2:e}, {p}) = {:?}", xsf::fdtri(d1, d2, p));
    }
}
```

Output:

```text
fdtri(5e-1, 1e5, 0.99999) = 34.16136229706341
fdtri(1e5, 5e0, 0.25) = 0.7546258704324343
fdtri(5e0, 1e5, 0.75) = 1.3251599755345722
fdtri(5e0, 3e1, 0.95) = 2.53355454755927
```

## Expected

| Input (d1, d2, p) | Crate | mpmath (true value) | SciPy `fdtri` |
|---|---|---|---|
| (0.5, 1e5, 0.99999) | 34.16136229706341 | 34.16136229705152 | 34.16136229705151 |
| (1e5, 5, 0.25) | 0.7546258704324343 | 0.754625870432015 | 0.7546258704320151 |
| (5, 1e5, 0.75) | 1.3251599755345722 | 1.3251599755353087 | 1.3251599755353085 |
| (5, 30, 0.95) | 2.53355454755927 | 2.5335545475592705 | 2.53355454755927 |

## Notes

- Root cause: `src/xsf/cephes/fdtr.rs:361-394`: the quantile is (d2 - d2 w) / (d1 w) from the beta quantile w. With one parameter near 1e5 w is close to 1, and forming 1 - w from the rounded w loses the digits that w has in common with 1. The other form of the branch, d2 w / (d1 (1 - w)), does the same at the other end. At the smallest normal q the beta quantile itself (`incbi`) stops early; `betaincinv` refines that value, `fdtri` does not.
- Checklist step 2: `_mp_f_ppf` and `_mp_f_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against closed forms and by the round trip through the separate cdf and sf routes.
- On `f_ppf` 10 of 1,620 points fail this way and on `f_isf` 7 of 1,127, all with a parameter of 1e5; lists `FDTRI_DIGITS` and `FDTRI_ISF_DIGITS` in `crates/check-xsf/src/expected.rs`. The points at subnormal p are finding 220.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10217, 500 points with a normal p and both parameters 10^U(-0.3, 5): none, so it takes a parameter at the top of that range. Nothing beyond 1e5 was tried.
- Gap-map rows `scipy.stats.f.ppf`, where xsf is the other full match, and `scipy.stats.f.isf`.
- No patch is written here; nothing was sent to the crate's authors.

## xsf 0.8.0: fixed in part

Checked in part 147 (2026-12-25). The output, the table and the notes above are those of 0.7.0.

- The program above prints 34.16136229705151 and 1.3251599755353087 in lines 1 and 3, which are right now. Line 2, (1e5, 5, 0.25), still gives 0.7546258704324343.
- 15 of the 17 points are right now: 8 of 10 on `f_ppf` and all 7 on `f_isf`. **Two are left:** (1e5, 5, 0.25), off by 5.6e-13, and (1e5, 10, 0.25), off by 2.0e-13, both a large d1 with a small d2 (`FDTRI_DIGITS` in `crates/check-xsf/src/expected.rs`; the list `FDTRI_ISF_DIGITS` is gone).
- 0.8.0 takes 1 - w from a refined inverse of the complement instead of subtracting (`fdtri` and `fdtri_x` in `src/xsf/cephes/fdtr.rs`). What is still lost at the two points is not traced; the refinement itself is the lead.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(14714)`, 700 points each, one parameter 10^U(4, 5) and the other 10^U(-0.3, 2), p in the bulk and in both tails): for the quantile 0.7.0 fails 10 and 0.8.0 5 (worst 7.3e-13 for both, at (59512.4, 3.404, 0.300)), for the isf 13 (worst 8.4e-13) and 5 (worst 3.4e-13).
  All ten that are left have a large parameter from 1.7e4 up, a small one from 2.9 to 8.6 and p between 0.11 and 0.48.
