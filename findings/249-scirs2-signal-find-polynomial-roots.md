# 249: scirs2-signal calls unstable filters stable, because its second root finder loses roots

- **Crate / version:** scirs2-signal 0.6.6 (`filter::check_filter_stability`,
  `filter::find_poles_zeros` and `filter::minimum_phase`, through
  `filter::application::find_polynomial_roots`)
- **Severity:** high (silently wrong: "stable" for a filter whose output grows without limit; poles and zeros missing)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 114 while fixing
  finding 125)
- **Affected inputs:** `check_filter_stability` and `find_poles_zeros`: polynomials of degree 3 or
  more, 31 of the 41 pairs of the `tf2zpk` dataset. `minimum_phase`: those, and every filter with a zero
  outside the unit circle, whatever its degree. Degrees 1 and 2 are right for the first two, unless the
  first coefficient is below 1e-10, which they cut off.

Finding 125 is about `tf_to_zpk`, which has a root finder of its own. This one is a second copy
of the same method in another file, and what depends on it is worse than a missing root.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::{check_filter_stability, find_poles_zeros, minimum_phase};

fn main() {
    // (z - 1.5)(z - 0.75)(z - 0.4)(z - 0.25): the pole at 1.5 makes the filter unstable.
    let a = [1.0, -2.9, 2.6875, -0.95625, 0.1125];
    let r = check_filter_stability(&a).unwrap();
    println!("stable: {}, largest pole {}", r.is_stable, r.max_pole_magnitude);
    println!("poles {:?}", r.poles);
    // Its impulse response y[n] = x[n] - a1 y[n-1] - ... grows like 1.5^n.
    let mut y = vec![0.0f64; 60];
    for n in 0..60 {
        y[n] = if n == 0 { 1.0 } else { 0.0 };
        for k in 1..5.min(n + 1) {
            y[n] -= a[k] * y[n - k];
        }
    }
    println!("impulse response at 59: {:e}", y[59]);
    // (z + 1)^4 has four zeros at -1.
    let (z, _) = find_poles_zeros(&[1.0, 4.0, 6.0, 4.0, 1.0], &[1.0]).unwrap();
    println!("zeros of (z + 1)^4: {:?}", z);
    // (z - 2)(z - 1/2): the minimum phase filter is 2 (z - 1/2)^2 = [2, -2, 0.5].
    println!("minimum phase of [1, -2.5, 1]: {:?}", minimum_phase(&[1.0, -2.5, 1.0], true).unwrap());
}
```

Output:

```text
stable: true, largest pole 0.75000000013414
poles [Complex { re: 0.7500000000153039, im: 0.0 }, Complex { re: 0.75000000013414, im: -4.7578691272684353e-11 }, Complex { re: 0.4, im: 2.2664800386055745e-55 }, Complex { re: 0.75000000013414, im: 4.7578691272684353e-11 }]
impulse response at 59: 8.022211356421695e10
zeros of (z + 1)^4: [Complex { re: -1.0, im: 1.2246467991473532e-16 }]
minimum phase of [1, -2.5, 1]: [1.0, -1.0, 0.25]
```

## Expected

| Call | Crate | mpmath (true value) | SciPy / NumPy |
|---|---|---|---|
| `check_filter_stability(a)` | stable, largest pole 0.75 | unstable: poles 1.5, 0.75, 0.4, 0.25 | `np.roots`: the same four |
| zeros of (z + 1)^4 | one, -1 | four, all -1 | four near -1 |
| `minimum_phase([1, -2.5, 1])` | [1, -1, 0.25] | [2, -2, 0.5] | (`scipy.signal.minimum_phase` does something else) |

The documentation promises a result "preserving the magnitude response". The zeros of [1, -2.5, 1] are 2 and 1/2, and |H| at 0 is 0.5, as for [2, -2, 0.5]. The
crate's result has 0.25 there.

## Fix

Milestone 12, part 114 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not submitted (rule 8). `find_polynomial_roots` takes the
eigenvalues of the companion matrix: balanced (Parlett and Reinsch 1969), then the double-shift QR
algorithm (Francis 1961 and 1962). Roots that are well apart are refined by Newton's method until the
polynomial's value is as small as its rounding error (Adams 1967); roots close together are left as they are,
because only all of them together are right. `tf_to_zpk` uses it too. `minimum_phase` multiplies the
gain by |z| for every zero it reflects. Fixed in full: checked as
`scirs2_signal_fix::filter::application::find_polynomial_roots`, `minimum_phase`,
`filter::analysis::check_filter_stability` and `find_poles_zeros` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)),
all 41 points pass (31 failed), worst 8.5e-16 and for `minimum_phase` 1.3e-15.

Off-grid (scratch scans against mpmath):

- `check_filter_stability`, `default_rng(24901)`: 2,000 random denominators of degree 3 to 10. The release
  calls 458 of the 1,374 unstable ones stable, and has the wrong number of poles for 1,257; the fix is right at all.
- `minimum_phase`, `default_rng(24902)`: 600 random filters of degree 1 to 10. The release is
  off by more than 1e-9 at 528, the fix at none (worst 1.2e-12).
- 44,489 random and special polynomials up to degree 23 and 256 up to degree 298: the eigenvalues were
  found for all.

A multiple root is the hard case for every method in double precision: a root of
multiplicity m is right to about 1e-16^(1/m) only, here as in NumPy. Together the computed roots still give the
polynomial back. For very long filters the time grows with the cube of the length.

## Notes

- Root cause (`src/filter/application.rs`, `find_polynomial_roots`, line 588): Newton's method from n
  points on the unit circle, each by itself, so that several end at the same root and others at none. Estimates
  whose value is not below 1e-6 after 100 steps are dropped without a word, and coefficients below 1e-10 at
  the front are cut off. In `minimum_phase` the result is scaled back to the first coefficient of the input,
  which undoes the gain it has just computed.
- The dataset is `tf2zpk` of finding 125; `minimum_phase` is checked on the same polynomials, whose zeros are all
  inside the unit circle, and by the tests `minimum_phase_reflects_every_zero` and
  `a_pole_outside_the_unit_circle_is_found` in `crates/check-scirs2-signal/src/fix.rs`.
- Arbiter route (checklist step 2): the dataset's, tested against the eigenvalues of the companion
  matrix; `test_roots_finding_values` checks the table above from the factors and compares the magnitudes. Second
  opinion (step 3): NumPy, in the table.
- The crate has more root finders of its own, in `lti`, `tf_analysis`, `filter_banks`, `filter::parallel`, `beamforming::music`,
  `parametric::arma_estimation`, `sysid_enhanced` and `parametric_advanced_enhanced`. Part 150 checked them: all are wrong
  (findings 324 to 329), and the patch replaces them.
- **`minimum_phase` on filters of up to 90 coefficients** (dataset `minimum_phase`, part 150): the release is wrong at 44 of 48 points. The first
  version of the fix lost digits there too, from 33 coefficients on (finding 327, "Fix"); it takes the zeros in Leja's order now and is wrong at none.
