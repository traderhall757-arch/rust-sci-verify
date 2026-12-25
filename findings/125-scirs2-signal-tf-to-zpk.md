# 125: scirs2-signal tf_to_zpk loses, duplicates or misplaces roots of polynomials of degree 3 and more

- **Crate / version:** scirs2-signal 0.6.6 (`filter::tf_to_zpk`, through `find_polynomial_roots`)
- **Severity:** high (roots silently missing: a 4-zero numerator returns 1 zero; butter(8, 0.3) gets 0 of 8 poles)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 84 added the `tf2zpk` dataset and its tested route; drafted in the part 63d spot check, 2026-12-11)
- **Affected inputs:** numerators or denominators of degree 3 or more: 31 of the 41 `tf2zpk` points, every one with such a polynomial (142 of 150 random cases in the part 63d scan); the 10 pairs of degree 2 and below pass. Roots that are found are accurate only to about 1e-10.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::tf_to_zpk;

fn main() {
    // (z - 0.5)^3 (z + 0.25) over z^2 - 0.5 z + 0.25: zeros 0.5 (x3), -0.25
    let b = [1.0, -1.25, 0.375, 0.0625, -0.03125];
    let a = [1.0, -0.5, 0.25];
    let (z, p, k) = tf_to_zpk(&b, &a).unwrap();
    println!("repeated: zeros = {:?}\n          poles = {:?}\n          k = {k}", z, p);
    // denominator with roots 0.5, -0.5, 0.25: z^3 - 0.25 z^2 - 0.25 z + 0.0625
    let a3 = [1.0, -0.25, -0.25, 0.0625];
    let (_, p3, _) = tf_to_zpk(&[1.0], &a3).unwrap();
    println!("cubic: poles = {:?} (expected 0.5, -0.5, 0.25)", p3);
}
```

Output:

```text
repeated: zeros = [Complex { re: -0.25, im: 0.0 }]
          poles = [Complex { re: 0.25, im: 0.4330127018922193 }, Complex { re: 0.25, im: -0.4330127018922193 }]
          k = 1
cubic: poles = [Complex { re: 0.5000000001252884, im: 0.0 }, Complex { re: -0.5, im: 3.988925999908099e-36 }, Complex { re: -0.5, im: -3.98892599990784e-36 }] (expected 0.5, -0.5, 0.25)
```

## Expected

`mpmath.polyroots` at 50 digits (same roots at 100): zeros of b are -0.25, 0.5, 0.5, 0.5;
the cubic's roots are -0.5, 0.25, 0.5. SciPy 1.18.1 `tf2zpk` returns all four zeros (the
triple root perturbed by up to 4.6e-6, as expected for a triple root in double precision) and the
cubic's poles [-0.5, 0.5, 0.25]. Rebuilding the cubic from the crate's roots gives
[1, 0.5, -0.25, -0.125] instead of [1, -0.25, -0.25, 0.0625].

## Fix

Milestone 12, part 114 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-and-fi.patch), held, not submitted (rule 8). `tf_to_zpk` uses `application::find_polynomial_roots`,
which finding 249 describes: the eigenvalues of the balanced companion matrix, refined where that is safe. Leading coefficients
below 1e-15, which are all those of a narrow filter's numerator, are no longer dropped, and the gain
comes from the first coefficient that is not 0. Fixed in full: checked as `scirs2_signal_fix::filter::transform::tf_to_zpk`
([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)), all 41 points pass (31 failed), worst 8.5e-16.

Off-grid (scratch scan against mpmath, `default_rng(11405)`, 1,500 pairs of polynomials up to degree 15): the release is
wrong at 1,452, the fix at none (worst 6.2e-15). SciPy is beyond the tolerance at 150 of them, because NumPy takes the
eigenvalues as they are.

## Notes

- Root cause (`src/filter/transform.rs`, `find_polynomial_roots`, called from `tf_to_zpk` at
  line 222): line 658 updates the derivative as `p' = p' z + p * power`, which is not Horner's
  rule (p' = p' z + p); for the cubic at z = 0.3 it gives 0.195 where p'(0.3) = -0.13, so
  Newton steps go astray. Lines 608-633 run independent Newton iterations from the roots of
  unity without deflation, so several can land on one root; line 637 silently drops every
  estimate with |p| >= 1e-6, so roots go missing; the stopping tolerance 1e-10 (line 605)
  limits accuracy even when an estimate converges.
- Off-grid (part 63d scratch scan, numpy `default_rng(63)`, 150 monic denominators of degree
  3..12 with distinct roots in |z| < 0.95): 14 of 17 fail at degree 3, 39 of 44 at degrees 4-6,
  89 of 89 at degrees 7-12 (a failure is a root off by more than 1e-6 or a wrong root count).
- Gap-map row `scipy.signal.tf2zpk` (`docs/gap-map/spot-checks.csv`).
- Dataset (part 84): `reference/data/tf2zpk.jsonl`, 41 pairs of polynomials with simple roots,
  degrees 0 to 8, including butter(4, 0.3) and butter(8, 0.3) denominators and the cubic
  above (the repeated-root case stays out: its condition is infinite). Zeros and poles are
  compared as sets (shared array rule 8, new in part 84), by array rule C with tolerance
  1e-13 and each root's condition under coefficient rounding as the scale (header).
- Arbiter route (checklist step 2): mpmath.polyroots at 50 and 100 digits;
  `test_tf2zpk_roots_are_the_companion_eigenvalues` compares every root with mpmath.eig of the
  companion matrix (1e-30), `test_tf2zpk_scale_is_the_root_condition` tests the scale,
  `test_filter_finding_values` checks the cubic's roots, and
  `test_filter_findings_fail_rule_c` checks that the crate's poles fail. Second opinion
  (step 3): SciPy is within 6.1 2^-53 of max(|r|, s) at every point
  (`test_filter_design_scale_bounds_scipy`).
