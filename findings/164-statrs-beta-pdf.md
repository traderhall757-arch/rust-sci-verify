# 164: statrs Beta::pdf loses digits once a shape is above 80, all of them from about 1e14

- **Crate / version:** statrs 0.19.1 (`Beta::pdf` where a or b is above 80, through `Beta::ln_pdf`)
- **Severity:** high (silently wrong: 3.2e-5 off at a = b = 1e10, 100% and more from about 1e14); for shapes up to 1e5 only an inaccuracy of at most 8e-10
- **Status:** approved (Claude, checklist complete, 2026-12-23). Fixed in `crates/statrs-fix` by patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 122, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** every x with max(a, b) above 80, with an error of roughly m log(m) 2^-53 for m = max(a, b). The scans below give up to 1.3e-12 for m up to 1e3, 4.0e-11 up to 1e4, 2.7e-10 up to 1e5, 2.4e-8 up to 1e7, 6.7e-6 up to 1e9, 3.7e-4 up to 1e11, 4.4% up to 1e13 and any value above 1e14.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Beta, Continuous};
fn main() {
    for (a, b, x) in [(100.0, 100.0, 0.5), (1000.0, 1000.0, 0.5), (1e5, 1e5, 0.5), (1.0, 1e5, 0.0)] {
        println!("Beta({a:e}, {b:e}).pdf({x}) = {:e}", Beta::new(a, b).unwrap().pdf(x));
    }
}
```

Output:

```text
Beta(1e2, 1e2).pdf(0.5) = 1.1269695801849064e1
Beta(1e3, 1e3).pdf(0.5) = 3.5678022291701694e1
Beta(1e5, 1e5).pdf(0.5) = 3.568243769266114e2
Beta(1e0, 1e5).pdf(0) = 9.999999996897009e4
```

## Expected

| Input (a, b, x) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (100, 100, 0.5) | 11.269695801849064 | 11.269695801851285 | 11.269695801851285 |
| (1e3, 1e3, 0.5) | 35.678022291701694 | 35.67802229170864 | 35.678022291708636 |
| (1e5, 1e5, 0.5) | 356.8243769266114 | 356.82437719980396 | 356.8243771998043 |
| (1, 1e5, 0) | 99999.99996897009 | 100000 | 99999.99999999999 |

SciPy 1.18.1 (Boost) agrees with mpmath within the tolerance at every row. So does the direct
product x^(a - 1) (1 - x)^(b - 1) / B(a, b) with mpmath's beta function, tested at every grid
point, and exact rational arithmetic for whole shapes with a + b up to 200.

## Fix

Part 122 (2026-12-26), patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): for both shapes above 1 the density is a + b - 1 times the binomial probability of k = a - 1 in n = a + b - 2 trials, in Loader's saddle-point form for real arguments (from the paper of 2000, not
R's code, which is GPL), with n x and n (1 - x) formed in two doubles. With a shape of at most 1 it is the plain formula in logarithms with the patched `beta` (finding 139), where nothing large
cancels. `ln_pdf` has the same form, so its own copy of finding 115's cancellation is gone.

- **Dataset** ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): all 432 points of `beta_pdf` pass. Worst error 5.2e-14.
- **Off the grid:** 90,000 random points (seeds 12201 to 12204, 12 regions: shapes 0.1 to 100, to 1e5, 1e5 to 1e16, to 1e300, one small and one huge, both tiny, both next to 1, x from 5e-324 and up to 1 - 2^-53). With shapes up to 1e30 none is beyond
  2e-13 (worst 9.9e-14; `ln_pdf` 5.7e-14, or 2.7e-14 absolute where the density is close to 1). Above, the doubles next to x are standard deviations apart; where x lies close to the mean all the same, the error grows like the square root of the shapes, to 1.4e-11 at
  about 1e38 (83 points beyond 2e-13). The released crate is beyond 2e-13 at 47,472.
- **Limit:** NaN where a + b overflows, as before.
- **Speed:** 164 ns a call instead of 75 for shapes 0.1 to 60, 125 instead of 53 for 100 to 1e5; `ln_pdf` 157 instead of 57 and 117 instead of 48.

## Notes

- Root cause: `src/distribution/beta.rs:369-370` switches to `ln_pdf(x).exp()` when a shape is
  above 80, and `ln_pdf` (`:396-398`) forms `ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)`, three
  numbers of size m log(m) whose sum is about log(m). It repeats inline what `ln_beta` does
  (finding 115), so fixing `ln_beta` alone would not fix it. The part 63 spot check had recorded
  this as a note in finding 115 (errors up to 7.7e-10 at shapes up to 1e5); it is a finding of its
  own because it is a separate piece of code with its own errors.
- On `beta_pdf` (1,985 points, tolerance 2e-13) 432 points fail: 31 with m = 100 (worst 2.6e-13),
  144 with m = 1e3 (1.1e-12), 131 with m = 1e5 (7.9e-10) and 126 with m = 1e10 (3.2e-5; 120 of them
  above 1e-6); list `BETA_PDF` in `crates/check-statrs/src/expected.rs`. Every point with both
  shapes up to 80 passes, the ends of the support included.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9508, 1,500 points, a, b = 10^U(-1, 5), x within 6 standard deviations:
  1,031 fail, none by more than 1e-6; 11 of them have both shapes below 80 (at most 2.8e-13, the
  direct product of three gamma values). Seed 9515, a, b = 10^U(5, 16), within 5: all 600 fail,
  528 by more than 1e-6, worst a factor of 5e40.
- Gap-map row `scipy.stats.beta.pdf`, until part 95 scored under finding 115's note.
- Nothing was sent to the crate's authors.
