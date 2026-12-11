# 083: statrs StudentsT::pdf is 0 and ln_pdf is -inf for |x| above 1.34e154

- **Crate / version:** statrs 0.19.1 (`StudentsT::pdf`, `StudentsT::ln_pdf`)
- **Severity:** high (silently wrong: `ln_pdf` is -inf where the true value is about -537;
  `pdf` is 0 where the true value is a normal double, for df below about 0.72)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every df once |x - location| / scale >= 1.3407807929942642e154
  (= sqrt(f64::MAX)); for `pdf` only where the true value is representable (df < about 0.72).
  Second, smaller effect: for df >= 1e8 both switch to the normal density, which is off by
  1.4e-7 (`pdf`, df = 1e9, x = 5) and 7.2e-7 (`ln_pdf`, x = 38).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, StudentsT};
fn main() {
    for (df, x) in [(0.5, 1e155), (1.0, 1e155), (5.0, 1e155), (5.0, 1e300)] {
        let d = StudentsT::new(0.0, 1.0, df).unwrap();
        println!("df={df} x={x:e}: pdf = {:e}, ln_pdf = {:e}", d.pdf(x), d.ln_pdf(x));
    }
}
```

Output: `pdf = 0e0, ln_pdf = -inf` on every line.

## Expected

| Input (df, x) | Crate pdf / ln_pdf | mpmath (true value) | SciPy |
|---|---|---|---|
| (0.5, 1e155) | 0 / -inf | pdf 5.07e-234, logpdf -537.1814274324471 | 0 / -inf (also wrong) |
| (5, 1e300) | 0 / -inf | pdf 0 (underflow), logpdf -4140.79 | 0 / -inf (also wrong) |

mpmath: the repository's `_mp_t_pdf` (A&S 26.7.1, used by the `t_*` datasets) and a
gamma-ratio form agree at 50 and 100 digits; SciPy is also wrong here, so the second opinion
is the second mpmath route.

## Notes

- Root cause: `src/distribution/students_t.rs:411` (`pdf`) and `:439` (`ln_pdf`) form
  `d * d / self.freedom`, which overflows to inf for |d| >= sqrt(f64::MAX); then `powf`
  gives 0 and `ln` gives -inf. Writing it as (d / sqrt(df))^2 or in logs,
  log1p((d/sqrt df)^2) = 2 log|d/sqrt df| + log1p(df/d^2), keeps it finite. The df >= 1e8
  branch is at `:405-406` and `:434-435`. Finding 010 (`cdf`/`sf`) has the same overflow.
- Off-grid (scratch scan, `default_rng(63)`): df = 10^U(-1, 7), |x| = 10^U(100, 308),
  600 points: `pdf` 39 wrong (df 0.10..0.72, value 0); `ln_pdf` 459 wrong (all df, -inf).
- Gap-map rows `scipy.stats.t.pdf`, `scipy.stats.t.logpdf`.
