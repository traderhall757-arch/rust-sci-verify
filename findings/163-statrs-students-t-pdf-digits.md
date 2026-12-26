# 163: statrs StudentsT::pdf and ln_pdf lose digits as the degrees of freedom grow

- **Crate / version:** statrs 0.19.1 (`StudentsT::pdf`, `StudentsT::ln_pdf`)
- **Severity:** low (inaccuracy: up to 2.2e-7 relative just below df = 1e8, where the crate switches to the normal density, finding 083)
- **Status:** approved (Claude, checklist complete, 2026-12-23). Fixed in `crates/statrs-fix` by patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 122, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** df from about 30 (`ln_pdf`) or 44 (`pdf`) up to 1e8, at every x. The worst errors of the scan below per decade of df, `pdf` / `ln_pdf`: 6.3e-13 / 3.0e-13 for 100 to 1e3, 7.8e-12 / 2.3e-12 to 1e4, 9.5e-11 / 3.5e-11 to 1e5, 1.2e-9 / 5.1e-10 to 1e6, 1.1e-8 / 5.9e-9 to 1e7, 2.2e-7 / 4.3e-8 to 1e8.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, StudentsT};
fn main() {
    for (df, x) in [(100.0, 0.25), (1e4, 3.0), (1e5, 7.0), (1e6, 2.0), (1e7, 5.0)] {
        let d = StudentsT::new(0.0, 1.0, df).unwrap();
        println!("df={df:e} x={x}: pdf = {:e}, ln_pdf = {:e}", d.pdf(x), d.ln_pdf(x));
    }
}
```

Output:

```text
df=1e2 x=0.25: pdf = 3.8558595819826696e-1, ln_pdf = -9.529911323697342e-1
df=1e4 x=3: pdf = 4.438718612391567e-3, ln_pdf = -5.417389545002448e0
df=1e5 x=7: pdf = 9.187424828275546e-12, ln_pdf = -2.541318543340425e1
df=1e6 x=2: pdf = 5.399106102075789e-2, ln_pdf = -2.918936782339152e0
df=1e7 x=5: pdf = 1.4867408748860665e-6, ln_pdf = -1.341892416183171e1
```

## Expected

| Input (df, x) | Crate pdf / ln_pdf | mpmath (true value) pdf / logpdf | SciPy pdf / logpdf |
|---|---|---|---|
| (100, 0.25) | 0.38558595819826696 / -0.9529911323697342 | 0.3855859581983448 / -0.9529911323695296 | 0.3855859581983565 / -0.9529911323694992 |
| (1e4, 3) | 0.004438718612391567 / -5.417389545002448 | 0.004438718612380153 / -5.417389545006515 | 0.004438718612389364 / -5.417389545004439 (also wrong) |
| (1e5, 7) | 9.187424828275546e-12 / -25.41318543340425 | 9.187424829045876e-12 / -25.413185433295624 | 9.187424829045865e-12 / -25.413185433295624 |
| (1e6, 2) | 0.05399106102075789 / -2.918936782339152 | 0.053991060997102186 / -2.9189367832113393 | 0.053991060997102214 / -2.918936783211339 |
| (1e7, 5) | 1.4867408748860665e-6 / -13.41892416183171 | 1.4867408492760154e-06 / -13.418924183229151 | 1.4867408492760158e-06 / -13.418924183229151 |

SciPy 1.18.1 loses up to 2.1e-12 at df = 1e4 (its `poch`); there the second opinion is the
second mpmath route (`_mp_t_pdf`, a power and mpmath's beta function).

## Fix

Part 122 (2026-12-26), patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)), the same change as for finding 083: the ratio of the two gamma functions comes from the patched `beta(v / 2, 1 / 2)`, which subtracts no logarithms, and the power from `ln_1p`. The rounding errors
of k^2, of its quotient by v and of v + 1, which the exponent magnifies by up to 745, are put back.

- **Datasets:** all 103 points of `t_pdf` and 134 of `t_logpdf` pass.
- **Off the grid** (finding 083, "Fix"): for df from 1e3 to 1e20 the worst errors are 6.8e-14 (`pdf`) and 4.8e-16 (`ln_pdf`).

## Notes

- Root cause: `src/distribution/students_t.rs:409-410` and `:438-441` subtract
  `ln_gamma(freedom / 2)` from `ln_gamma((freedom + 1) / 2)`. Both are of size df log(df) / 2 and
  their difference is about log(df) / 2, so the error grows with df. Second, `1.0 + d * d /
  freedom` is rounded before `powf` or `ln` multiplies its error by df / 2 (`ln_1p` avoids that).
  The gamma ratio's own series in 1 / df (DLMF 5.11.8) has neither problem: with it a plain
  double evaluation stays within the datasets' tolerances for every df from 100 to 1e20
  (`test_t_tolerance_is_within_reach_of_a_double_evaluation`).
- On the datasets (1,470 points each) `pdf` fails 103 points this way (df = 100, tolerance 2e-13,
  and 1e4 to 1e7) and `ln_pdf` 134 (df = 30 to 1e7, tolerance 1e-13); lists `T_PDF_LN_GAMMA` and
  `T_LOGPDF_LN_GAMMA` in `crates/check-statrs/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9506, df = 10^U(0, 8), x U(-20, 20): `pdf` fails 959 of 1,500, `ln_pdf`
  712; none below df = 44, none by more than 1e-6.
- Gap-map rows `scipy.stats.t.pdf` and `scipy.stats.t.logpdf` (with finding 083).
- Nothing was sent to the crate's authors.
