# 144: sci-rs sosfiltfilt_dyn panics when the signal is not longer than the padding

- **Crate / version:** sci-rs 0.4.1 (`signal::filter::sosfiltfilt_dyn`, through `signal::filter::pad`)
- **Severity:** medium (a panic where SciPy raises an error; no wrong value is returned)
- **Status:** approved (Claude, checklist complete, 2026-12-14; found and checked in part 85 with the `sosfiltfilt` dataset)
- **Affected inputs:** every signal whose length is at most the padding 3 (2 n + 1 - k) for n second-order sections (k = the number of sections with a zero b2 and a2): SciPy raises `ValueError("The length of the input vector x must be greater than padlen")`, the crate panics with `assertion failed: shape.0 > edge`. One sample longer and the crate agrees with SciPy.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add sci-rs@=0.4.1
use sci_rs::signal::filter::design::Sos;
use sci_rs::signal::filter::sosfiltfilt_dyn;

fn main() {
    // scipy.signal.butter(2, 0.3, output='sos'): one section, SciPy padlen 3 (2 + 1) = 9
    let sos = [Sos::new(
        [0.13110643991662593, 0.26221287983325187, 0.13110643991662593],
        [1.0, -0.7477891782585811, 0.27221493792500407],
    )];
    for n in [10usize, 9, 4] {
        let x: Vec<f64> = (0..n).map(|i| i as f64).collect();
        let r = std::panic::catch_unwind(|| sosfiltfilt_dyn(x.iter(), &sos));
        match r {
            Ok(y) => println!("len {n}: Ok, y[0] = {}", y[0]),
            Err(_) => println!("len {n}: PANIC"),
        }
    }
}
```

Output (`cargo run`, panic messages from the hook shortened to the first):

```text
thread 'main' panicked at .../sci-rs-0.4.1/src/signal/filter/ext.rs:51:14:
assertion failed: shape.0 > edge
len 10: Ok, y[0] = 0.0001683183551577372
len 9: PANIC
len 4: PANIC
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| butter(2, 0.3) sos, x = 0..9 (10 samples) | y[0] = 1.683183551577372e-4 | y[0] = 1.68318355155798383e-4 | 1.6831835515596083e-4 |
| same, x = 0..8 (9 samples, padlen 9) | panic | not defined (too short for the padding) | `ValueError` |
| same, x = 0..3 (4 samples) | panic | not defined | `ValueError` |

The undefined points are recorded in the `sosfiltfilt` dataset as `pole` points with empty
outputs (`docs/conventions.md`, array rule 3): an error is the accepted answer, a panic is not.

## Fix

Milestone 12, part 111 (2026-12-24): [the sci-rs patch](../fixes/sci-rs/0001-Fix-resample-s-middle-bin-b-a-lengths-and-lfilter_zi.patch),
held, not submitted (rule 8), adds `try_sosfiltfilt_dyn`: it returns
`Err(SignalTooShort { len, padlen })` for a signal not longer than the padding
and otherwise what `sosfiltfilt_dyn` returns. The owner chose a second function
over a new signature for the old one (`docs/status.md`, answer 16), so that no
caller breaks. **`sosfiltfilt_dyn` itself is not fixed:** it still panics, which
its documentation now says, and its 2 points stay expected failures in the fix
crate too.

Checked as `sci_rs_fix::signal::filter::try_sosfiltfilt_dyn`
([reports/sci-rs-fix-0.1.0.md](../reports/sci-rs-fix-0.1.0.md)): all 17 points
right (15 values, worst 2.4e-17; 2 errors where the result is undefined), and
the release's bits wherever the release returns.

Off-grid (scratch scan, numpy `default_rng(11104)`): 4,000 random Butterworth
designs (orders 1 to 6, the four band types, sections from SciPy) on standard
normal signals of a random length, half of them up to the padding: an error at
all 2,050 where SciPy raises `ValueError` and at no other, values at the other
1,950 within 1.9e-13 of SciPy's, relative to the largest sample.

## Notes

- Root cause: `sosfiltfilt_dyn` (`src/signal/filter/sosfiltfilt.rs:31`) calls
  `pad(Pad::Odd, None, x, 0, ntaps)`, which checks the length with `assert!(shape.0 > edge)`
  (`src/signal/filter/ext.rs:51`) instead of returning an error; `sosfiltfilt_dyn` returns a
  plain `Vec<F>`, so it has no way to report one. The padding rule itself matches SciPy
  (`3 (2 n + 1 - min(#b2 == 0, #a2 == 0))`).
- Off-grid (scratch scan, numpy `default_rng(20261214)`): 150 random Butterworth designs from
  SciPy (`butter(n, Wn, btype, output='sos')`, n 1-6, all four band types, Wn uniform in
  0.05..0.95) on standard normal signals of length padlen - 1, padlen and padlen + 1: the
  crate panics on all 300 signals where SciPy raises `ValueError` and returns on all 150 where
  SciPy returns.
- Dataset (part 85): `reference/data/sosfiltfilt.jsonl`, the two-section bandpass design on 15
  and 14 decimals (padding 15).
- Arbiter route (checklist step 2): the dataset's values come from a rational-arithmetic
  reimplementation of SciPy's `sosfiltfilt` (odd extension, `sosfilt_zi` steady state, cascade
  of transposed direct form II sections) in mpmath at 50 and 100 digits;
  `test_sosfiltfilt_engine_matches_a_rational_route` checks it against an independent route
  (exact fractions, each section's initial state from the steady-state linear system) and
  `test_sosfilt_is_the_cascade_of_its_sections` checks the cascade. Second opinion (step 3):
  SciPy is within 2^-48 of max(|r|, s) at every defined point and raises at the two pole
  points (`test_filtering_scale_bounds_scipy`).
- Gap-map row `scipy.signal.sosfiltfilt` (pass on the defined points).
