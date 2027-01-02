# 100: anofox-statistics kendall p-value has about 10 correct digits

- **Crate / version:** anofox-statistics 0.10.1 (`correlation::kendall`); the normal tail comes from statrs 0.18.0 (`Normal::sf`, through `erfc`)
- **Severity:** low (inaccuracy: relative error up to 1.0e-10)
- **Status:** approved (Claude, checklist complete, 2026-12-23); draft from the part 63b spot check (2026-12-11) until part 96 added the `kendalltau` dataset
- **Affected inputs:** every p-value with |z| >= 0.7071 (|z| / sqrt 2 >= 0.5), relative error 2e-11 to
  1.0e-10 against the normal approximation that the crate documents. tau-a, tau-b, tau-c and z are
  right (worst 2.2e-16).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::correlation::{kendall, KendallVariant};

fn main() {
    let x = [1.0, 2.0, 3.0, 4.0, 5.0];
    let y = [1.0, 2.0, 3.0, 5.0, 4.0];
    let r = kendall(&x, &y, KendallVariant::TauB).unwrap();
    // S = 8, var(S) = 50/3, z = 8/sqrt(50/3); exact normal-approximation
    // p = erfc(z/sqrt 2) = 0.0500435212487051 (mpmath, 50 and 100 digits)
    println!("tau_b = {:?}  z = {:?}  p = {:?}", r.estimate, r.statistic, r.p_value);
    let p_ref = 0.0500435212487051_f64;
    println!("p rel error = {:.3e}", (r.p_value - p_ref).abs() / p_ref);
}
```

Output:

```text
tau_b = 0.8  z = 1.9595917942265424  p = 0.050043521246457175
p rel error = 4.492e-11
```

## Expected

| Input | Crate p | mpmath (true value) | SciPy `kendalltau(method='asymptotic')` |
|---|---|---|---|
| x = 1..5, y = [1, 2, 3, 5, 4] (z = 1.9596) | 0.050043521246457175 | 0.0500435212487051 | 0.050043521248705106 |

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The tail of the normal distribution is the patch's own now, for every test of the crate: the midpoint rule for an integral of erfc with the residue of its pole (C. Chiarella and A. Reichel, Math. Comp. 22 (1968), 137-143; D. B. Hunter and T. Regan, Math. Comp. 26 (1972), 539-541), right to 15 digits. statrs 0.18.0, from which the release takes it, has no release with a fix, so nothing else would have helped. All points of `kendalltau` and `kendalltau_long` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 9.7e-15).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route at 40 digits or more, limit 1e-12): seeds 13201 to 13203 and 13211, the release is wrong at 260 of 303 samples; the fix at none of any seed, 13221 and 13224 included (worst 1.3e-14). The speed is the same.

## Notes

- Root cause: `src/correlation/kendall.rs:312` returns `2.0 * normal.sf(z_stat.abs())`;
  statrs 0.18.0 `Normal::sf` calls `erfc`, whose `erf_impl` carries mistyped interval constants.
  That is the bug of [finding 004](004-statrs-erfc.md) (statrs 0.19.1; 0.18.0 has the same code).
- **Correction to the draft:** constant input (tau = 0, p = 1 where tau is 0 / 0) is not a
  convention difference but crate wrong by `docs/conventions.md`; now finding 170.
- Checklist step 2 (part 96): `_mp_kendalltau` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the sign-matrix definition of tau-b, Stuart's bound for tau-c, the variance of S over every ordering of tied samples, the example of SciPy's documentation and `mpmath.ncdf`.
- On `kendalltau` (the 67 two-sided points, tolerance 5e-13) 47 fail this way (2.4e-11 to 9.9e-11):
  every one with |z| >= 0.7071 and none below; list `KENDALL` in
  `crates/check-anofox-statistics/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9604, 485 two-sided samples of n = 4 to 60, half
  with ties, tau-b and tau-c: 416 fail (worst 1.03e-10); the smallest failing |z| is 0.7071, the
  largest passing one 0.7006. tau is right in all (worst 2.2e-16).
- On `kendalltau_long` (part 120, 12 long samples of up to 8,000 values, tolerance 5e-13) 11 fail the same way, every one with |z| >= 0.7071; list `KENDALL_LONG`. tau is right in all, and the variance doesn't overflow.
- The crate always uses the normal approximation, as it documents; SciPy's default is the exact
  distribution for samples without ties up to n = 33. No crate here computes the exact p-value,
  so the dataset does not cover it. Distance from SciPy's default p: 0.40 relative at n = 5, 0.17 at n = 8
  and 10, 0.065 at n = 20, 0.034 at n = 33 (part 63b).
- Gap-map row `scipy.stats.kendalltau`.
- Nothing was sent to the crate's authors.
