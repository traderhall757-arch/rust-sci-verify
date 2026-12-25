# 129: windowfunctions Hann returns NaN for length 1 and panics for length 0

- **Crate / version:** windowfunctions 0.1.1 (`window` with `WindowFunction::Hann`)
- **Severity:** low (length-1 and length-0 windows only)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 81 added the `hann` dataset and its tested mpmath route; drafted in the part 63d spot check, 2026-12-11)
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

| Input | Crate | mpmath (dataset `hann`) | SciPy |
|---|---|---|---|
| M = 1, symmetric | [NaN] | [1] | [1] |
| M = 0, symmetric | panic (debug build) | [] | [] |

SciPy 1.18.1 `windows.hann(1)` = [1.0] (symmetric and periodic), `numpy.hanning(1)` = [1.0],
`windows.hann(0)` = []. The reference takes a window of length 1 to be [1] (SciPy's, NumPy's
and MATLAB's rule; the formula divides by M - 1 = 0) and of length 0 to be []. For N >= 2 the
closed form sin^2(pi k / (N - 1)) (or / N for the periodic window) in mpmath at 50 digits
matches the crate. The periodic N = 1 value 0.0 is the closed form; SciPy special-cases it to
1.0, a convention, so the dataset leaves that point out.

## Fix

Milestone 12, part 115 (2026-12-25): [the windowfunctions patch](../fixes/windowfunctions/0001-Fix-symmetric-windows-of-length-0-and-1.patch),
held, not submitted (rule 8). `window` gives [1] for a symmetric window of length 1 and [] for length 0, for
every window function, before it reaches the formulas. Fixed in full: checked as `windowfunctions_fix::window`
([reports/windowfunctions-fix-0.1.0.md](../reports/windowfunctions-fix-0.1.0.md)), all 39 points pass (2 failed),
worst 3.8e-16.

The release has the same fault in every window but the rectangular one (length 0) and all but the
rectangular and the triangular one (length 1), which this finding had left unchecked. Off-grid (scratch
scan, no random numbers): all 11 window functions, both symmetries, lengths 0 to 400, as `f64` and `f32`
(8,822 cases): the release and the fix differ at exactly those 19, and are the same bits everywhere else. Against SciPy
1.18.1 (leaving out the periodic length 1, a convention) the release is wrong at the 19, the fix at none
(worst 1.4e-15).

Beside it, and fixed in the same patch in part 117 (2026-12-25): `ExactSizeIterator::len` of the iterator gave the length of the whole
window also after some of its values were taken, so it disagreed with `size_hint`, which is right (after one value of a window of 5: 5
instead of 4). No value of a window is affected. `len_counts_what_is_left` in `crates/check-windowfunctions/src/fix.rs` shows the release wrong and the fix
right for every window function.

## Dataset (part 81)

`reference/data/hann.jsonl`: lengths 0 to 9, 16, 17, 32, 33, 64, 65, 100, 101, 256 and 257,
symmetric and periodic (39 points; the periodic length 1 left out), judged under rule C with
tolerance 1e-13 and the scale 1/2 + |cos(pi x)|/2 + |pi x sin(pi x)|/2. The crate is wrong at
exactly the 2 points above (listed in `crates/check-windowfunctions/src/expected.rs`); the
periodic length 0 gives [] and passes. SciPy passes every point.

Arbiter route (checklist step 2): `test_hann_is_sine_squared` compares the dataset's formula
(1/2 + cospi(x)/2) with sin^2(pi n / (L - 1)) at lengths 2 to 20, 32, 33, 64 and 65, and
`test_windows_match_independent_routes` with the cosine sum at the angle 2 pi n / (L - 1);
they agree to 45 and 40 digits.

## Notes

- Root cause: `src/lib.rs:134` uses `length - 1` as the symmetric window's divisor. For
  length 1 the divisor is 0 and line 213 evaluates cos(2 pi * 0 / 0) = NaN; for length 0 the
  subtraction underflows. SciPy's `_len_guards` returns ones for length <= 1. The same
  constructor serves the other cosine windows (Hamming, Blackman, Blackman-Harris), which
  share the length-1 NaN (checked in part 115, "Fix").
- Exhaustive scan (part 63d scratch): N = 1..3000, both symmetries, 6,000 windows against SciPy;
  the only non-finite output is N = 1 symmetric.
- Off-grid against mpmath (part 81 scratch scan): N = 1..600, both symmetries (1,199 windows,
  the periodic N = 1 left out), judged as the dataset judges them: the only failure is N = 1
  symmetric; every other window within 4.1 2^-53 of its scale.
- Gap-map row `scipy.signal.windows.hann` (`docs/gap-map/spot-checks.csv`).
