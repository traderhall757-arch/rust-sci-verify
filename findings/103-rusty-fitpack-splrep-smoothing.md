# 103: rusty-fitpack splrep with s > 0 never adds knots and panics

- **Crate / version:** rusty-fitpack 0.1.2 (`splrep` with a smoothing factor s > 0)
- **Severity:** medium (a panic instead of the smoothing spline; nothing silently wrong)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every smoothing fit that needs interior knots: every such case panics (300 of 300 in two scans) with "A theoretically impossible result was found". Fits where the least-squares polynomial already meets s return SciPy's knots and pass. Interpolating fits (s = 0) are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add rusty-fitpack@=0.1.2
use rusty_fitpack::{splev, splrep};

fn main() {
    // 21 points of sin(x) on [0, 10]; smoothing factor s = 0.01 (cubic, no weights)
    let x: Vec<f64> = (0..21).map(|i| i as f64 * 0.5).collect();
    let y: Vec<f64> = x.iter().map(|v| v.sin()).collect();
    let r = std::panic::catch_unwind(|| {
        splrep(x.clone(), y.clone(), None, None, None, Some(3), None, Some(0.01), None, None, None, None)
    });
    match r {
        Ok((t, c, k)) => {
            println!("t = {t:?}");
            let fp: f64 = splev(t, c, k, x.clone(), 0).iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum();
            println!("fp = {fp:?} (s = 0.01)");
        }
        Err(_) => println!("splrep panicked"),
    }
}
```

Output:

```text
(441 lines of "WE SHOULD ADD A KNOT" on stdout, then)
thread 'main' panicked at .../rusty-fitpack-0.1.2/src/fpcurf.rs:395:21:
Error. A theoretically impossible result was found during the iteration process
                         for finding a smoothing spline with fp = s.
                         Probably cause: s is too small.
splrep panicked
```

## Expected

| Input (21 points of sin x on [0, 10], k = 3, s = 0.01) | Crate | mpmath (true value) | SciPy `splrep` |
|---|---|---|---|
| interior knots | panic | [1.5, 2.5, 5.0, 7.5] (SciPy's) | [1.5, 2.5, 5.0, 7.5] |
| spline at x = 2.25 | panic | 0.7392126764716164 | 0.739212753469338 |

mpmath: on SciPy's knots, FITPACK's criterion (minimise the jumps of the k-th derivative
subject to fp(p) = s exactly) solved by bisection on log p at 50 digits (log10 p =
2.50662065936; same doubles at 100). SciPy's 1e-7 distance comes from FITPACK's 0.1% stopping
rule on fp.

## Notes

- Root cause: `src/fpcurf.rs:249-257` has `// TODO: call of fpknot is missing` and prints
  `WE SHOULD ADD A KNOT` (inside the per-point loop, so it floods stdout) instead of adding
  a knot; `src/lib.rs:28` has `//mod fpknot;` commented out. With no interior knots the
  smoothing-parameter iteration reaches the `panic!` at `fpcurf.rs:395`.
- Off-grid (scratch scan, `default_rng(63051)`): m uniform in 15..60, k in 1..5, x sorted
  U(0, 10), y = sin x + N(0, 0.2^2), s = fp0 x U(0.01, 0.95) where fp0 is the least-squares
  polynomial residual: 100 of 100 panic. 20 controls with s = 1.5 fp0 return SciPy's knots.
- Checklist step 2 (part 107): a panic is wrong whatever the right curve is. The table's curve is recomputed in `reference/tests/test_functions.py` (`test_the_smoothing_spline_of_finding_103`: jumps
  and residuals weighed against each other by bisection on SciPy's knots, a different program from the spot check's), with the same value. What a right answer has to give at the data points is the dataset
  `univariate_spline_smooth`: s is the accuracy that the function is asked for, and every point needs inner knots (tested).
- On that dataset (part 107, run from a scratch project because the crate is GPL-3.0, question 12 in `docs/status.md`) all 30 points panic; SciPy passes all 30. The points of `univariate_spline`, which need no choice of
  knots, are right (93 of 93, worst 2.1e-15), and so are 71 of 72 of `lsq_spline` (finding 232 has the other one).
- Second scan (part 107, `numpy.random.default_rng(10704)`, not committed): 200 fits of 15 to 39 points, degree 1 to 5, s such that the curve is within 1e-3 of each value: 200 of 200 panic. The program above was run
  again on 2026-12-24 with the same output.
- What to use instead: splinify 0.2.2 `SplineCurveFit::smoothing_spline` (degrees 2 to 5; needs gfortran), right at every point of `univariate_spline_smooth` that it accepts (28 of 30; finding 233 has the other two).
- The crate is a GPL-3.0 port of FITPACK; nothing was copied from it here.
- Gap-map row `scipy.interpolate.UnivariateSpline` (wrong). Extrapolating is finding 234.
