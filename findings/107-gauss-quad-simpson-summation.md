# 107: gauss-quad Trapezoid and Simpson lose digits in long samples of nearly equal values, and overflow in the sum

- **Crate / version:** gauss-quad 0.3.2 (`Trapezoid::integrate`, `Simpson::integrate`)
- **Severity:** medium (silently wrong: infinity in place of a finite value), but only where the sum of the samples is above the largest double, 1.8e308; low for the digits lost in long samples (at most 4.3e-11 for 2 million samples)
  Was high until part 124 (2026-12-26): the infinity needs values above 1e150, and the lost digits are low by themselves. With values and widths from 1e-150 to 1e150 (part 124, 300 integrals by each method) the result differs from that of the same data near 1 by 1.4e-14 at most (rule in [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Long runs of equal, repeating or nearly equal values, from about 7,000 samples on: 1.6e-13 at 10,000, 1.9e-12 at 100,000 and 1.3e-11 at a million samples of 0.1. Samples that vary at random and smooth functions stay
  within 1.2e-13 up to 2 million. (2) Values whose sum is above 1.8e308 although the result, the sum times a small step, is not: 1e306 with 1,000 steps on [0, 1].

## Reproduction

```rust
// cargo new repro && cd repro && cargo add gauss-quad@=0.3.2
use gauss_quad::{Simpson, Trapezoid};
use std::num::NonZeroU32;

fn main() {
    // A constant, whose integral over [0, 1] is the constant itself.
    for (c, steps) in [(0.1, 1_000), (0.1, 10_000), (0.1, 100_000), (0.1, 1_000_000), (1e306, 1_000)] {
        let t = Trapezoid::new(NonZeroU32::new(steps).unwrap());
        let s = Simpson::new(NonZeroU32::new(steps / 2).unwrap()); // it halves every step
        println!("{c:e}, {steps} steps: {:?} {:?}", t.integrate(0.0, 1.0, |_| c), s.integrate(0.0, 1.0, |_| c));
    }
    // The work-around: pieces of 1,000 steps.
    let t = Trapezoid::new(NonZeroU32::new(1_000).unwrap());
    let pieces: f64 = (0..1_000).map(|i| t.integrate(f64::from(i) / 1e3, f64::from(i + 1) / 1e3, |_| 0.1)).sum();
    println!("1e-1, 1000 pieces of 1000 steps: {pieces:?}");
}
```

Output:

```text
1e-1, 1000 steps: 0.09999999999999859 0.1000000000000009
1e-1, 10000 steps: 0.10000000000001588 0.10000000000000904
1e-1, 100000 steps: 0.1000000000001885 0.10000000000001318
1e-1, 1000000 steps: 0.10000000000133288 0.09999999999910579
1e306, 1000 steps: inf inf
1e-1, 1000 pieces of 1000 steps: 0.09999999999999946
```

## Expected

| Integral of a constant over [0, 1] | Crate, trapezoid | Crate, Simpson | mpmath (true value) | SciPy `trapezoid`, `simpson` on the same samples |
|---|---|---|---|---|
| 0.1, 10,000 steps | 0.10000000000001588 | 0.10000000000000904 | 0.1 | 0.1, 0.1 |
| 0.1, 100,000 steps | 0.1000000000001885 | 0.10000000000001318 | 0.1 | 0.10000000000000006, 0.09999999999999999 |
| 0.1, 1,000,000 steps | 0.10000000000133288 | 0.09999999999910579 | 0.1 | 0.09999999999999996, 0.09999999999999996 |
| 1e306, 1,000 steps | inf | inf | 1e306 | 1.0000000000000002e306, inf (also wrong) |

Both rules are exact for a constant, so the true value is the constant itself.

## Notes

- Root cause: `src/trapezoid/mod.rs:81-83` and `src/simpson/mod.rs:77-81` and `:85-89` add the values one after the other (iterator `.sum()`): the sum grows while the values stay the same size, so every addition rounds the same way once they are equal or nearly so, and the errors add up instead of cancelling. NumPy, and so SciPy, adds in pairs of halves. The sum is multiplied by the step only at the end, so it can overflow first.
- Checklist step 2 (part 105): `_mp_trapezoid`, `_mp_simpson`, `_mp_trapezoid_function` and `_mp_simpson_function` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the exact area under the lines or parabolas through the samples (in fractions), the weighted sum term by
  term, the Euler-Maclaurin error against the integral, and a plain double evaluation with a compensated sum, which stays within a tenth of the tolerance.
- On `trapezoid` 8 of 40 points fail and on `simpson` 7 of 35 (`TRAPEZOID` and `SIMPSON` in `crates/check-gauss-quad/src/expected.rs`): one overflow each, where SciPy fails too, and long samples of 0.1, 101.3, 0.1 to 0.7 and 20.1, 20.4, 19.8. All 95 points of `trapezoid_function` and `simpson_function`, ordinary functions with up to a million steps, pass.
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, reference `math.fsum`, exact to 1e-16; wrong means off by more than 1e-13; samples passed as a function, step 0.01; trapezoid / Simpson): seed 10501, 150 constants from 0.01 to 1000, 100 to 2 million samples: 78 / 66 wrong, worst 4.3e-11 / 1.3e-11, the shortest with 7,205 / 11,057 samples. Seed 10502, 150 repeating patterns of 2 to 50 values with one decimal: 53 / 49 wrong, worst 7.6e-12 / 6.4e-12. Seed 10503, 150 samples of random numbers (uniform, normal, rounded to one decimal): none. Seed 10504, 150 smooth functions: none. Seed 10505, 100 lines 1 + s x with s from 1e-10 to 1, 1e5 to 8 million samples: 24 / 17 wrong, worst 8.3e-11. Seed 10506, 400 samples of 3 to 1,001 values between 1e304 and 1.7e308 with a step of 1 / n: infinity at the 243 whose sum is above the largest double / at 289, where Simpson's weighted sum is; the others are right.
- **Work-around:** split the range into pieces of about 1,000 steps and add their results. In the scans 10501 to 10505 no result was wrong that way (worst 3.8e-14, computed with numeris). For huge values, divide them by a constant first.
- **Corrected in part 105:** the draft (part 63b) named `Simpson` alone, from about 1.3 million intervals on. Its numbers for the integrand 1 + s x stand (N = 1e7, s = 1e-8: 1.0000000050334086 instead of 1.000000005; N = 1e8: 1.0000000067648538), but scan 10505 finds a loss there from 105,787 samples on and constant samples show it from about 7,000 on, and `Trapezoid` has it too, which the spot check, at up to 100,000 steps of varying functions, passed.
- The parallel versions (`par_integrate`, feature `rayon`, not in the dataset because the split depends on the machine) add up each thread's share on its own and lose less: in scan 10501 17 / 31 wrong, worst 1.4e-12, on 4 cores.
- The crate takes a function, not samples as SciPy does. The check passes the samples as a function with a step of dx from 0, which works for any equally spaced data.
- Gap-map rows `scipy.integrate.trapezoid` and `scipy.integrate.simpson`. Findings [228](228-numeris-trapezoid-simpson-summation.md) and [229](229-scirs2-integrate-trapezoid-simpson-summation.md) are the same fault in two other crates.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the gauss-quad patch](../fixes/gauss-quad/0001-Keep-the-rounding-errors-of-long-sums-in-Trapezoid-S.patch), held, not submitted (rule 8).
The same sum as in finding 228 (Ogita, Rump and Oishi), in `src/summation.rs`, used by `Trapezoid`, `Simpson` and `Midpoint` and by their `par_integrate`. Fixed in full: checked as `gauss_quad_fix::Trapezoid::integrate` and `Simpson::integrate` ([reports/gauss-quad-fix-0.1.0.md](../reports/gauss-quad-fix-0.1.0.md)), all points pass (15 failed), worst 3.1e-16.

Off-grid (scratch scan, `random.Random(13423)`, reference exact fractions, 300 integrals by each rule with 200 to a million steps): the release is off by more than 1e-13 at 131 (trapezoid), 108 (Simpson) and 152 (midpoint), worst 1.8e-11; the patched crate at none, worst 2.1e-16. `Midpoint`, which SciPy has no match for and no dataset covers, has the same fault and is in the patch.
The three rules take 2.3 to 3 times as long where the function itself costs nothing.
