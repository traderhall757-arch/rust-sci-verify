# 083: statrs StudentsT::pdf is 0 and ln_pdf is -inf for |x| above 1.34e154, and both are the normal density from df = 1e8

- **Crate / version:** statrs 0.19.1 (`StudentsT::pdf`, `StudentsT::ln_pdf`)
- **Severity:** high (silently wrong: `ln_pdf` is -inf where the true value is about -537, and -5e19 where it is -1.4e9; `pdf` is 0 where the true value is a normal double)
- **Status:** approved (Claude, checklist complete, 2026-12-23); draft from the part 63 spot check (2026-12-11) until part 95 added the `t_pdf` and `t_logpdf` datasets. Fixed in `crates/statrs-fix` by patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 122, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs** (d = (x - location) / scale):
  - every df below 1e8 once d^2 / df overflows: |d| >= 1.3407807929942642e154 (the square root of the largest double), or that times sqrt(df) for df below 1. `ln_pdf` is then -inf; `pdf` is 0, which is wrong where the true value is representable (df below about 1);
  - every df from 1e8 up: both return the normal density. In the body the error is about (x^4 - 2 x^2 - 1) / (4 df): 1.4e-6 at x = 5 and 3.7e-3 at x = 35 for df = 1e8, below the tolerance only from df of about 1e16. In the far tail, where t falls like a power of x, `ln_pdf` has nothing to do with the true value.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, StudentsT};
fn main() {
    for (df, x) in [
        (0.5, 1e155),
        (1e-5, 1e200),
        (5.0, 1e155),
        (5.0, 1e300),
        (1e8, 5.0),
        (1e8, 35.0),
        (1e8, 1e10),
    ] {
        let d = StudentsT::new(0.0, 1.0, df).unwrap();
        println!("df={df:e} x={x:e}: pdf = {:e}, ln_pdf = {:e}", d.pdf(x), d.ln_pdf(x));
    }
}
```

Output:

```text
df=5e-1 x=1e155: pdf = 0e0, ln_pdf = -inf
df=1e-5 x=1e200: pdf = 0e0, ln_pdf = -inf
df=5e0 x=1e155: pdf = 0e0, ln_pdf = -inf
df=5e0 x=1e300: pdf = 0e0, ln_pdf = -inf
df=1e8 x=5e0: pdf = 1.4867195147342977e-6, ln_pdf = -1.3418938533204672e1
df=1e8 x=3.5e1: pdf = 3.940396277136024e-267, ln_pdf = -6.134189385332047e2
df=1e8 x=1e10: pdf = 0e0, ln_pdf = -5e19
```

## Expected

| Input (df, x) | Crate pdf / ln_pdf | mpmath (true value) pdf / logpdf | SciPy pdf / logpdf |
|---|---|---|---|
| (0.5, 1e155) | 0 / -inf | 5.070727650733029e-234 / -537.1814274324471 | 0 / -inf (also wrong) |
| (1e-5, 1e200) | 0 / -inf | 4.976706098481294e-206 / -472.7277609105833 | 0 / -inf (also wrong) |
| (5, 1e155) | 0 / -inf | 0 / -2137.544442336215 | 0 / -inf (also wrong) |
| (5, 1e300) | 0 / -inf | 0 / -4140.793473241035 | 0 / -inf (also wrong) |
| (1e8, 5) | 1.4867195147342977e-6 / -13.418938533204672 | 1.4867216481779682e-06 / -13.418937098204918 | 1.486721648177968e-06 / -13.418937098204918 |
| (1e8, 35) | 3.940396277136024e-267 / -613.4189385332047 | 3.955182327273964e-267 / -613.4151931288046 | 3.95518232727404e-267 / -613.4151931288046 |
| (1e8, 1e10) | 0 / -5e19 | 0 / -1381551070.5309265 | 0 / -1381551070.5309267 |

Where SciPy 1.18.1 is also wrong (it forms x * x too), the second opinion is a second mpmath
route: the density written with a power and mpmath's beta function (`_mp_t_pdf`), and for
df = 1 to 4 the closed forms, both tested at |x| up to 1e200 and more.

## Fix

Part 122 (2026-12-26), patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): `pdf` and `ln_pdf` are `c exp(-e) / scale` with c = 1 / (sqrt(v) B(v / 2, 1 / 2)) from the patched `beta` (DLMF 5.12.1) and e = (v + 1) / 2 ln_1p(k^2 / v). Where k^2 leaves the range of `f64`
the quotient comes from k / sqrt(v), or its logarithm from ln|k| and ln v. The normal density is used for infinite degrees of freedom only.

- **Datasets** ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): all 141 points of `t_pdf` and 410 of `t_logpdf` pass, and so do those of finding 163. Worst errors 7.1e-14 and 1.3e-15.
- **Off the grid:** 60,000 random points (seeds 12201 to 12204, 8 regions: ordinary, df 1e3 to 1e20 with x to 38, x to 1e308, df from 5e-324 to 1e300, other locations and scales). With location 0 and scale 1 none is beyond 2e-13 (worst 1.3e-13,
  `ln_pdf` 4.8e-15). With other locations and scales the quotient (x - location) / scale is rounded, as in `Normal::pdf`, and the density magnifies that: worst 2.5e-13, and 3.3e-13 for scales below 1e-300, 59 points in all. The released crate is beyond
  2e-13 at 18,387.
- **Speed:** 143 ns a call instead of 46 for df 1 to 100, 109 instead of 46 for 1e3 to 1e7; `ln_pdf` about the same.

## Notes

- Root cause: `src/distribution/students_t.rs:411` (`pdf`) and `:439` (`ln_pdf`) form
  `d * d / self.freedom`, which overflows; then `powf` gives 0 and `ln` gives -inf. Writing it in
  logs for large |d|, log1p(d^2 / df) = 2 log|d| - log(df) + log1p(df / d^2), keeps it finite.
  The switch to the normal density at df >= 1e8 is at `:405-406` and `:434-435`. Finding 010
  (`cdf`, `sf`) has the same overflow.
- **Corrections to the draft:** `pdf` is wrong for df up to about 1 (the draft said 0.72), and for
  df below 1 the overflow starts at 1.34e154 sqrt(df), not 1.34e154. The switch to the normal
  density costs up to 3.7e-3 in `pdf` and everything in the tail of `ln_pdf` (the draft had seen
  1.4e-7 and 7.2e-7 at df = 1e9).
- Checklist step 2 (part 95): `_mp_t_density` and `_mp_t_logpdf` in
  `reference/rsv_reference/functions.py` are tested in `reference/tests/test_functions.py` against
  the beta-function form at every grid point up to df = 1e10, the closed forms for df = 1 to 4,
  and the expansion around the normal density for df from 1e8 to 1e20.
- On the datasets (1,470 points each), `pdf` fails 141 points this way (32 zero, 109 from the
  normal switch) and `ln_pdf` 410 (209 are -inf; 237 have df >= 1e8); lists `T_PDF` and `T_LOGPDF`
  in `crates/check-statrs/src/expected.rs`. The other failures are finding 163.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9505, 1,500 points, df = 10^U(-3, 7), x = 10^U(145, 308): `ln_pdf` is
  -inf at 1,419, `pdf` 0 at 382 (df up to 0.78). Seed 9507, df = 10^U(8, 16), x U(-38, 38): `pdf`
  fails 1,412 of 1,500 (worst 3.9e-3), `ln_pdf` 1,294 (worst 6.1e-6).
- Gap-map rows `scipy.stats.t.pdf` and `scipy.stats.t.logpdf`. The Milestone 7 patch
  covers `cdf`, `sf` and the quantile; part 122's covers the densities.
- Nothing was sent to the crate's authors.
