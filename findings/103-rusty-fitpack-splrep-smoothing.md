# 103: rusty-fitpack splrep with s > 0 never adds knots and panics

- **Crate / version:** rusty-fitpack 0.1.2 (`splrep` with a smoothing factor s > 0)
- **Severity:** medium (a panic instead of the smoothing spline; nothing silently wrong)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every smoothing fit that needs interior knots: all 100 such cases in a scan panic with "A theoretically impossible result was found". Fits where the least-squares polynomial already meets s return SciPy's knots and pass. Interpolating fits (s = 0) are right.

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
- The crate is a GPL-3.0 port of FITPACK; nothing was copied from it here.
- Gap-map row `scipy.interpolate.UnivariateSpline` (wrong).
