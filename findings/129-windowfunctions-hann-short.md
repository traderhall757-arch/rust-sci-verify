# 129: windowfunctions Hann returns NaN for length 1 and panics for length 0

- **Crate / version:** windowfunctions 0.1.1 (`window` with `WindowFunction::Hann`)
- **Severity:** low (length-1 and length-0 windows only)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** length 1 with `Symmetry::Symmetric` (NaN; SciPy and NumPy give 1.0) and length 0 (a panic in debug builds from a usize underflow; release returns an empty window). Lengths 2 to 1e6 match the closed form within 5.6e-16 normwise.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add windowfunctions@=0.1.1
use windowfunctions::{window, Symmetry, WindowFunction};
fn main() {
    for n in [1usize, 2, 3] {
        let s: Vec<f64> = window(n, WindowFunction::Hann, Symmetry::Symmetric).collect();
        let p: Vec<f64> = window(n, WindowFunction::Hann, Symmetry::Periodic).collect();
        println!("N={n} symmetric {:?} periodic {:?}", s, p);
    }
    let z: Vec<f64> = window(0, WindowFunction::Hann, Symmetry::Symmetric).collect(); // debug build: panics
    println!("N=0 symmetric {:?}", z);
}
```

Output:

```text
N=1 symmetric [NaN] periodic [0.0]
N=2 symmetric [0.0, 0.0] periodic [0.0, 1.0]
N=3 symmetric [0.0, 1.0, 0.0] periodic [0.0, 0.7499999999999999, 0.7500000000000002]

thread 'main' (12697) panicked at /root/.cargo/registry/src/index.crates.io-1949cf8c6b5b557f/windowfunctions-0.1.1/src/lib.rs:134:44:
attempt to subtract with overflow
note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace

(exit code 101; the release build prints the first three lines, then `N=0 symmetric []`)
```

## Expected

SciPy 1.18.1 `windows.hann(1)` = [1.0] (symmetric and periodic), `numpy.hanning(1)` = [1.0],
`windows.hann(0)` = []. For N >= 2 the closed form sin^2(pi k / (N - 1)) (or / N for the
periodic window) in mpmath at 50 digits matches the crate. The periodic N = 1 value 0.0 is the
closed form; SciPy special-cases it to 1.0, a convention, not counted.

## Notes

- Root cause: `src/lib.rs:134` uses `length - 1` as the symmetric window's divisor. For
  length 1 the divisor is 0 and line 213 evaluates cos(2 pi * 0 / 0) = NaN; for length 0 the
  subtraction underflows. SciPy's `_len_guards` returns ones for length <= 1. The same
  constructor serves the other cosine windows (Hamming, Blackman, Blackman-Harris), which
  probably share the length-1 NaN (not checked).
- Exhaustive scan (part 63d scratch): N = 1..3000, both symmetries, 6,000 windows against SciPy;
  the only non-finite output is N = 1 symmetric.
- Gap-map row `scipy.signal.windows.hann` (`docs/gap-map/spot-checks.csv`).
