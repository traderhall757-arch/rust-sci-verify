# 165: scirs2-stats StudentT::pdf is silently wrong for large df and for |x| above 1.34e154

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::StudentT::pdf`; without default features)
- **Severity:** high (silently wrong: 5.6e-11 instead of 0.399 at df = 1e20, x = 0; too large by a factor of 1e47 at df = 1.5e16)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** every x for df from about 100, with an error that grows with df: up to 9.2e-12 for df up to 1e4, 1.5e-9 to 1e6, 1.3e-7 to 1e8, 1.3e-5 to 1e10, 0.2% to 1e12, 30% to 1e14, and no correct digit beyond. Also 0 where x^2 / df overflows (|x| from 1.34e154, less for df below 1) but the density is still a double (df up to about 1).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::StudentT;
fn main() {
    for (df, x) in [(1e4, 0.0), (1e8, 0.0), (1e12, 0.0), (1e14, 2.0), (1e16, 10.0), (1e20, 0.0), (0.5, 1e155)] {
        let d = StudentT::new(df, 0.0, 1.0).unwrap();
        println!("StudentT(df={df:e}).pdf({x:e}) = {:e}", d.pdf(x));
    }
}
```

Output:

```text
StudentT(df=1e4).pdf(0e0) = 3.98932306969936e-1
StudentT(df=1e8).pdf(0e0) = 3.989422834892981e-1
StudentT(df=1e12).pdf(0e0) = 3.980894198714857e-1
StudentT(df=1e14).pdf(2e0) = 5.284138471385786e-2
StudentT(df=1e16).pdf(1e1) = 1.0881805734908371e-30
StudentT(df=1e20).pdf(0e0) = 5.641895835477559e-11
StudentT(df=5e-1).pdf(1e155) = 0e0
```

## Expected

| Input (df, x) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1e4, 0) | 0.398932306969936 | 0.3989323069691077 | 0.39893230696993565 (also wrong) |
| (1e8, 0) | 0.3989422834892981 | 0.398942279404077 | 0.3989422794040764 |
| (1e12, 0) | 0.3980894198714857 | 0.39894228040133295 | 0.39894228040133295 |
| (1e14, 2) | 0.05284138471385786 | 0.053990966513189 | 0.053990966513188965 |
| (1e16, 10) | 1.0881805734908371e-30 | 7.694598626708304e-23 | 7.694598626708378e-23 |
| (1e20, 0) | 5.641895835477559e-11 | 0.3989422804014327 | 0.39894228040143215 |
| (0.5, 1e155) | 0 | 5.070727650733029e-234 | 0 (also wrong) |

Where SciPy 1.18.1 is also wrong, the second opinion is the second mpmath route of finding 083.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). `pdf` takes Gamma((n + 1) / 2) / Gamma(n / 2) from the
series of the ratio (DLMF 5.11.14) after a recurrence up to 15, and (1 + t^2 / n)^(-(n + 1) / 2) from `ln_1p` with the rounding errors of its argument and of n + 1 put back. Infinitely many degrees of freedom are
the normal distribution. Fixed in full: checked as `scirs2_stats_fix::distributions::student_t::StudentT::pdf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 1,470 points of `t_pdf` pass (292 failed), worst 7.0e-14 (tolerance 2e-13).

Off-grid (scratch scan, seed 13022): 500 densities above 1e-290 with n from 1e-5 to 1e10 and t up to 1e20: the release is wrong at 95, the fix at none (worst 4.9e-14).

## Notes

- Root cause: `src/distributions/student_t.rs:142-146` subtracts `ln_gamma(df / 2)` from
  `ln_gamma(df / 2 + 0.5)`, two numbers of size df log(df) / 2 whose difference is about
  log(df) / 2 (the pattern of finding 163, but with no switch to the normal density, so the loss
  has no limit; from df of about 1.8e16 the added 0.5 is lost altogether and the ratio becomes 1).
  In the same expression `x * x / df` overflows for |x| above 1.34e154.
- On `t_pdf` (1,470 points, tolerance 2e-13) 292 points fail, 132 by more than 1e-6 (32 are 0
  from the overflow); list `T_PDF` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9509, df = 10^U(-1, 20), x U(-38, 38): 1,203 of 1,500 fail, 750 by more
  than 1e-6; none with df below 100; the worst is a factor of 4.4e47 (df = 1.5e16, x = -24.3).
- Nothing was sent to the crate's authors.
