# 228: numeris trapezoid and simpson lose digits in long samples of nearly equal values, and overflow in the sum

- **Crate / version:** numeris 0.7.1 (`quad::trapezoid`, `quad::simpson`, feature `quad`)
- **Severity:** medium (silently wrong: infinity in place of a finite value), but only where the sum of the samples is above the largest double, 1.8e308; low for the digits lost in long samples (at most 4.3e-11 for 2 million samples)
  Was high until part 124 (2026-12-26): the infinity needs values above 1e150, and the lost digits are low by themselves. With values and widths from 1e-150 to 1e150 (part 124, 300 integrals by each method) the result differs from that of the same data near 1 by 1.4e-14 at most (rule in [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Long runs of equal, repeating or nearly equal values, from about 7,000 samples on: 1.6e-13 at 10,000, 1.9e-12 at 100,000 and 1.3e-11 at a million samples of 0.1. Samples that vary at random and smooth functions stay
  within 1.2e-13 up to 2 million. (2) Values whose sum is above 1.8e308 although the result, the sum times a small step, is not: 1e306 with 1,000 steps on [0, 1].

## Reproduction

```rust
// cargo new repro && cd repro && cargo add numeris@=0.7.1 --features quad
use numeris::quad::{simpson, trapezoid};

fn main() {
    // A constant, whose integral over [0, 1] is the constant itself.
    for (c, steps) in [(0.1, 1_000), (0.1, 10_000), (0.1, 100_000), (0.1, 1_000_000), (1e306, 1_000)] {
        let f = |_: f64| c;
        println!("{c:e}, {steps} steps: {:?} {:?}", trapezoid(f, 0.0, 1.0, steps), simpson(f, 0.0, 1.0, steps));
    }
    // The work-around: pieces of 1,000 steps.
    let pieces: f64 = (0..1_000).map(|i| trapezoid(|_| 0.1, f64::from(i) / 1e3, f64::from(i + 1) / 1e3, 1_000)).sum();
    println!("1e-1, 1000 pieces of 1000 steps: {pieces:?}");
}
```

Output:

```text
1e-1, 1000 steps: 0.09999999999999859 0.09999999999999908
1e-1, 10000 steps: 0.10000000000001588 0.1000000000000031
1e-1, 100000 steps: 0.1000000000001885 0.10000000000016901
1e-1, 1000000 steps: 0.10000000000133288 0.10000000000083424
1e306, 1000 steps: inf inf
1e-1, 1000 pieces of 1000 steps: 0.09999999999999946
```

## Expected

| Integral of a constant over [0, 1] | Crate, trapezoid | Crate, Simpson | mpmath (true value) | SciPy `trapezoid`, `simpson` on the same samples |
|---|---|---|---|---|
| 0.1, 10,000 steps | 0.10000000000001588 | 0.1000000000000031 | 0.1 | 0.1, 0.1 |
| 0.1, 100,000 steps | 0.1000000000001885 | 0.10000000000016901 | 0.1 | 0.10000000000000006, 0.09999999999999999 |
| 0.1, 1,000,000 steps | 0.10000000000133288 | 0.10000000000083424 | 0.1 | 0.09999999999999996, 0.09999999999999996 |
| 1e306, 1,000 steps | inf | inf | 1e306 | 1.0000000000000002e306, inf (also wrong) |

Both rules are exact for a constant, so the true value is the constant itself.

## Notes

- Root cause: `src/quad/mod.rs:404-407` and `:439-447` add the values one after the other: the sum grows while the values stay the same size, so every addition rounds the same way once they are equal or nearly so, and the errors add up instead of cancelling. NumPy, and so SciPy, adds in pairs of halves. The sum is multiplied by the step only at the end, so it can overflow first.
- Checklist step 2 (part 105): `_mp_trapezoid`, `_mp_simpson`, `_mp_trapezoid_function` and `_mp_simpson_function` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the exact area under the lines or parabolas through the samples (in fractions), the weighted sum term by
  term, the Euler-Maclaurin error against the integral, and a plain double evaluation with a compensated sum, which stays within a tenth of the tolerance.
- On `trapezoid` 8 of 40 points fail and on `simpson` 6 of 35 (`TRAPEZOID` and `SIMPSON` in `crates/check-numeris/src/expected.rs`): one overflow each, where SciPy fails too, and long samples of 0.1, 101.3, 0.1 to 0.7 and 20.1, 20.4, 19.8. All 95 points of `trapezoid_function` and `simpson_function`, ordinary functions with up to a million steps, pass.
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, reference `math.fsum`, exact to 1e-16; wrong means off by more than 1e-13; samples passed as a function, step 0.01; trapezoid / Simpson): seed 10501, 150 constants from 0.01 to 1000, 100 to 2 million samples: 78 / 70 wrong, worst 4.3e-11 / 3.9e-11, the shortest with 7,205 / 8,457 samples. Seed 10502, 150 repeating patterns of 2 to 50 values with one decimal: 53 / 45 wrong, worst 7.6e-12 / 1.1e-11. Seed 10503, 150 samples of random numbers (uniform, normal, rounded to one decimal): none. Seed 10504, 150 smooth functions: none / 1 (1.2e-13 with 1.8 million samples). Seed 10505, 100 lines 1 + s x with s from 1e-10 to 1, 1e5 to 8 million samples: 24 / 22 wrong, worst 8.3e-11. Seed 10506, 400 samples of 3 to 1,001 values between 1e304 and 1.7e308 with a step of 1 / n: infinity at the 243 whose sum is above the largest double / at 289, where Simpson's weighted sum is; the others are right.
- **Work-around:** split the range into pieces of about 1,000 steps and add their results. In the scans 10501 to 10505 no result was wrong that way (worst 3.8e-14, computed with numeris). For huge values, divide them by a constant first.
- `simpson` panics for an odd number of steps, as documented; SciPy has a correction for that case. Not counted (no crate here has it).
- Gap-map rows `scipy.integrate.trapezoid` and `scipy.integrate.simpson`, where gauss-quad is the match (finding [107](107-gauss-quad-simpson-summation.md), the same fault).
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the numeris patch](../fixes/numeris/0001-Fix-adaptive_simpson-for-waves-jumps-and-infinite-en.patch), held, not submitted (rule 8).
The sums keep their rounding errors (T. Ogita, S. M. Rump and S. Oishi, SIAM J. Sci. Comput. 26 (2005) 1955-1988), and go on in units of 2^64 once a value or the sum is near the largest double. Fixed in full: checked as `numeris_fix::trapezoid` and `simpson` ([reports/numeris-fix-0.1.0.md](../reports/numeris-fix-0.1.0.md)), all points pass (14 failed), worst 3.3e-16.

Off-grid (scratch scan, `random.Random(13423)`, reference exact fractions, 300 integrals by each rule with 200 to a million steps over constant and repeating values): the release is off by more than 1e-13 at 145 (trapezoid) and 128 (Simpson), worst 1.7e-11; the patched crate at none, worst 1.6e-16. Both take 2.2 to 2.6 times as long where the function itself costs nothing.
