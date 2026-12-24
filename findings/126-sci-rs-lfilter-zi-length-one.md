# 126: sci-rs lfilter_zi_dyn panics in debug builds and writes out of bounds in release builds for a length-1 filter

- **Crate / version:** sci-rs 0.4.1 (`signal::filter::lfilter_zi_dyn`, through `linalg::companion`)
- **Severity:** high (memory-unsafe: a segmentation fault in release builds; a panic in debug builds)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 85 added the `lfilter_zi` dataset and its tested route; drafted in the part 63d spot check, 2026-12-11)
- **Affected inputs:** b and a of length 1 (a pure gain, which has no state; SciPy returns an empty array). Every longer filter checked gives correct values.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add sci-rs@=0.4.1
use sci_rs::signal::filter::lfilter_zi_dyn;

fn main() {
    // SciPy: lfilter_zi([2.0], [1.0]) -> array([]) (a pure gain has no state)
    let zi = lfilter_zi_dyn(&[0.5, 0.5], &[1.0, -0.3]);
    println!("order 1: {:?}", zi);
    let zi = lfilter_zi_dyn(&[2.0], &[1.0]);
    println!("order 0: {:?}", zi);
}
```

Output:

```text
cargo run (debug), exit code 101:
order 1: [0.9285714285714287]

thread 'main' (12652) panicked at /root/.cargo/registry/src/index.crates.io-1949cf8c6b5b557f/sci-rs-0.4.1/src/linalg/companion.rs:24:20:
attempt to subtract with overflow
note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace

cargo run --release: the process is killed by a segmentation fault (exit code 139) after printing
order 1: [0.9285714285714287]
```

## Expected

`lfilter_zi([2.0], [1.0])` has no state: SciPy 1.18.1 returns an empty array. The order-1
value is exact: (0.5 + 0.3 * 0.5) / (1 - 0.3) = 0.928571428571428..., which the crate gets
right.

## Fix

Milestone 12, part 111 (2026-12-24): [the sci-rs patch](../fixes/sci-rs/0001-Fix-resample-s-middle-bin-b-a-lengths-and-lfilter_zi.patch),
held, not submitted (rule 8). `lfilter_zi_dyn` returns an empty `Vec` for a filter
of length 1. `companion_dyn`, which is public and had the same fault when
called directly, refuses fewer than 2 coefficients, as SciPy's `companion`
does, and writes with bounds checks: an iterator that yields more
coefficients than the stated m also wrote out of bounds. Fixed in full:
checked as `sci_rs_fix::signal::filter::lfilter_zi_dyn` and
`sci_rs_fix::linalg::companion_dyn`
([reports/sci-rs-fix-0.1.0.md](../reports/sci-rs-fix-0.1.0.md)), all 12 points
pass (2 failed), worst 2.2e-15; in a release build both pure gains give an
empty state where 0.4.1 ends in a segmentation fault.

Off-grid (scratch scan, numpy `default_rng(11103)`): 3,000 random filters of
length 1 to 10, a fifth of the longer ones with leading zeros in a, against
the closed form in exact fractions: the release panics at the 278 of length
1 and nowhere else; the fix gives an empty state there and the release's
bits at the other 2,722.

## Notes

- Root cause: `src/linalg/companion.rs:24` iterates over `0..(m - 2)`, which underflows for
  m = 1 (called from `src/signal/filter/lfilter_zi.rs:56` with m = b.len()). In release builds
  the range wraps to a huge one, and the `unsafe { *m.get_unchecked_mut(i) = t }` at line 33
  writes out of bounds into a 0 x 0 matrix, which is undefined behaviour. `lfilter_zi.rs` also
  loops `for k in 1..m - 1` and writes `zi[0]` on an empty vector, so it needs an early return
  for m <= 1.
- Off-grid (part 63d scratch scan, numpy `default_rng(63)`, 100 random filters of length
  1..10): 10 of 10 length-1 inputs panic (debug), 0 of 90 longer ones. The values for longer
  filters were checked on 10 fixed cases against an exact rational solve (worst 3.5e-9, within
  4 x SciPy's error on the ill-conditioned butter(8, 0.05)).
- Gap-map row `scipy.signal.lfilter_zi` (`docs/gap-map/spot-checks.csv`).
- Dataset (part 85): `reference/data/lfilter_zi.jsonl`, 12 filters including two pure gains;
  the check runs each point in its own process, the two pure gains fail (panic in the test
  build) and the 10 longer filters pass, butter(6, 0.5) included.
- Arbiter route (checklist step 2): SciPy's `lfilter_zi` formula in exact rational
  arithmetic, at 50 and 100 digits; `test_lfilter_zi_gives_a_steady_step_response` checks it
  against an independent route: a unit step started from zi, run through the difference
  equation in a separate form (superposition of impulse responses, exact fractions), stays at
  sum(b) / sum(a) from the first sample. Second opinion (step 3):
  SciPy is within 2^-48 of max(|r|, s) at every point (`test_filtering_scale_bounds_scipy`).
