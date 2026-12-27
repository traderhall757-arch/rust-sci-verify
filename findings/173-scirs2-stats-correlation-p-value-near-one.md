# 173: scirs2-stats pearsonr and spearmanr p-values lose digits near |r| = 1 and drop to 0

- **Crate / version:** scirs2-stats 0.6.6 (`pearsonr`, `spearmanr`; without default features)
- **Severity:** high (silently wrong: 0 where the true p-value is 1.8e-9; at n = 30, 2.8e13 times the true value)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** samples whose 1 - r^2 is below about 1e-2; the relative error grows about as
  (n / 2) 1e-16 / (1 - r^2), as in finding 088: 1e-7 at 1 - r^2 = 1e-8, 1e-3 at 1e-12, no correct
  digit from about 1e-15, and p is 0 where r rounds to +-1.
  For `spearmanr` this needs nearly sorted data (n from about 34). The coefficients are accurate.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::{pearsonr, spearmanr};
fn main() {
    let x = array![1.0, 2.0, 3.0];
    for d in [1e-5, 1e-7, 1e-8] {
        let y = array![1.0, 2.0, 3.0 + d];
        println!("n = 3, {d:e} off a line: {:?}", pearsonr(&x.view(), &y.view(), "two-sided").unwrap());
    }
    let x: Array1<f64> = (0..100).map(f64::from).collect();
    let mut y = x.clone();
    y.swap(0, 1);
    println!("n = 100, two swapped: {:?}", spearmanr(&x.view(), &y.view(), "two-sided").unwrap());
}
```

Output:

```text
n = 3, 1e-5 off a line: (0.9999999999958333, 1.8377630607685361e-6)
n = 3, 1e-7 off a line: (0.9999999999999996, 1.8972747694479854e-8)
n = 3, 1e-8 off a line: (1.0, 0.0)
n = 100, two swapped: (0.99998799879988, 3.448065872967321e-228)
```

## Expected

| Input | Crate p | mpmath p (true value) | SciPy p |
|---|---|---|---|
| x = [1, 2, 3], y = [1, 2, 3 + 1e-5] | 1.8377630607685361e-6 | 1.8377537959772615e-06 | 1.8377630607685389e-06 (also wrong) |
| y = [1, 2, 3 + 1e-7] | 1.8972747694479854e-8 | 1.837762889843518e-08 | 1.8972747694479864e-08 (also wrong) |
| y = [1, 2, 3 + 1e-8] | 0 | 1.8377629643815408e-09 | 1.3415758552508146e-08 (also wrong) |
| spearmanr, 0..99 with the first two swapped | 3.448065872967321e-228 | 3.448065872919154e-228 | 3.448065874529638e-228 (also wrong) |

SciPy 1.18.1 has the same problem, so the second opinion is the second mpmath route of finding 088.

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). 1 - r^2 comes from the residuals of the regression line, in twice the working
precision, and the p-value from r / sqrt(1 - r^2) instead of r. Fixed in full: checked as `scirs2_stats_fix::correlation::pearsonr` and `spearmanr`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 16 points of `pearsonr_near` pass (all failed), and those of `pearsonr` and `spearmanr`, worst 1.6e-14.

Off-grid (scratch scan, seed 12902): 600 samples 10^U(-17, -1) off a line: the release is wrong at 419, the fix at none (worst 7.7e-14; SciPy has the same fault).

## Notes

- Root cause: `src/correlation/pvalue.rs:95` forms 1 - r^2 as (1 - |r|) (1 + |r|). That avoids
  a second rounding, as its comment says, but r itself was already rounded, and 1 - |r| keeps that
  error: 2^-53 / (1 - r^2). Finding 088 describes the way out (residuals, or whole-number rank
  sums); this crate has no cut-off, so it returns 0 only where r rounds to 1.
- Checklist step 2 (part 96): `_mp_corr_test` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the centred formula for r, the null density of r
  itself for the p-value (closed forms for n = 3 and 4, quadrature above), and a plain double
  evaluation that stays inside the tolerances.
- On the datasets `pearsonr` fails 10 of 157 defined points of `pearsonr` this way (c = 0.01; 2.6e-12 to 9.2e-12,
  tolerance 1e-12) and all 16 of `pearsonr_near` (0 at 2 of them), `spearmanr` 2 of 149 (1.4e-11);
  lists `PEARSON_LINE`, `PEARSON_NEAR` and `SPEARMAN_SWAPPED` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9601, the 1,500 samples of finding 088: 1,021 fail,
  28 of them with p = 0 (the largest true p among these 5.3e-9); 2 of the 392 with 1 - r^2
  above 1e-2 fail (worst 1.4e-12). Seed 9602, 599 nearly sorted rank samples: 132 fail (worst 4.9e-10). Seed
  9608, moderate correlations with n = 32 to 1000: none of 500 fails.
- Gap-map rows `scipy.stats.pearsonr` and `scipy.stats.spearmanr`.
- Nothing was sent to the crate's authors.
