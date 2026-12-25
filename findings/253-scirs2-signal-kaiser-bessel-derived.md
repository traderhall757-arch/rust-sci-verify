# 253: scirs2-signal kaiser_bessel_derived is another function

- **Crate / version:** scirs2-signal 0.6.6 (`window::kaiser_bessel_derived(m, beta, sym)`, also
  `get_window("kaiser_bessel_derived", ..)`)
- **Severity:** high (silently wrong: most of the window is 0)
- **Status:** approved (Claude, checklist complete, 2026-12-25; a lead of finding 247, confirmed in part 143)
- **Affected inputs:** every even length and every beta checked. For odd lengths and periodic windows, for which
  the window is not defined, it returns numbers instead of an error.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::window::kaiser_bessel_derived;
fn main() {
    println!("{:?}", kaiser_bessel_derived(4, 8.6, true).unwrap());
    println!("{:?}", kaiser_bessel_derived(2, 0.0, true).unwrap());
    // Not defined: an odd length, a periodic window
    println!("{:?}", kaiser_bessel_derived(5, 8.6, true).unwrap());
    println!("{:?}", kaiser_bessel_derived(4, 8.6, false).unwrap());
}
```

Output:

```text
[0.6876110400749931, 0.0, 0.0, 0.0]
[0.0, 0.0]
[0.5797908637263874, 0.0, 0.16662544061409676, 0.16662544061409684, 0.0]
[0.5797908637263874, 0.0, 0.16662544061409676, 0.16662544061409684]
```

## Expected

| Input | Crate | mpmath | SciPy `windows.kaiser_bessel_derived` |
|---|---|---|---|
| (4, 8.6) | [0.688, 0, 0, 0] | [0.03645507165884399, 0.999335292957448, 0.999335292957448, 0.03645507165884399] | agrees within the tolerance |
| (2, 0) | [0, 0] | [0.7071067811865476, 0.7071067811865476] | agrees |
| (5, 8.6) | five numbers | not defined | error |
| (4, 8.6), periodic | four numbers | not defined | error |

## Fix

Part 143 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held,
not submitted (rule 8). The window is now what its definition says: the square root of
the running sums of a Kaiser window of m / 2 + 1 points, divided by the last sum, and the same in reverse. An odd
length and `sym` false are errors, as in SciPy. Checked as `scirs2_signal_fix::window::kaiser_bessel_derived`
([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)): all 32 points pass (32 failed), worst 1.7e-16.

Off-grid (scratch scan against mpmath, `default_rng(14301)`): every even length from 2 to 100 at beta 8.6 and 500
random windows of up to 398 points (beta 10^u with u uniform in -3..2.8), judged at 1e-13 of each value,
without a scale: the release is wrong at all 550, the fix at one, by 1.25e-13 at beta 624, where the first
samples are about e^(-beta / 2) and lose digits in proportion to beta. SciPy is off by the same there.

## Notes

- Root cause: `src/window/kaiser.rs:93-155` takes a Kaiser window as long as the result and, for each output,
  a sum of its samples times cosines, a kind of Fourier transform; the comment says "using Fourier transform". The
  definition has running sums and a Kaiser window of half the length. Sums below 0 are set to 0, hence the zeros.
- Dataset (part 143): `reference/data/kaiser_bessel_derived.jsonl`, 8 lengths from 2 to 64 with beta 0, 2, 8.6 and 14,
  judged by array rule C. The crate is wrong at all 32 (`crates/check-scirs2-signal/src/expected.rs`).
- Arbiter route (checklist step 2): `test_kaiser_bessel_derived_matches_an_integral_route` computes I0 from its
  integral, sums from the other end (the Princen-Bradley condition) and checks beta 0 in closed form. Second opinion
  (step 3): SciPy is within 2^-48 at every point (`test_kaiser_bessel_derived_scale_bounds_scipy`).
- The window has no row in the gap map's scores.
- **The second copy** (part 146): `window::applications::filter_design` had a private function of the same name for its window type
  `KaiserBesselDerived`, which returned only the rising half of a window twice as long, so `design_windowed_fir_filter` gave a filter that is not
  symmetric. The patch removes it and calls the public function: the whole window for an even length, and an error for an odd one, as
  above and in SciPy. No function of the crate picks this window by itself, so only code that asks for it notices. Off-grid (`default_rng(14603)`): 600 random
  lengths up to 399 and beta from 0.01 to 100 against SciPy's window times the ideal response: the release is wrong at all, the fix at none (worst 5.6e-16).
