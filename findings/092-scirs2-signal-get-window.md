# 092: scirs2-signal get_window returns wrong values for 9 of 18 window types

- **Crate / version:** scirs2-signal 0.6.6 (`window::get_window(name, m, periodic)`)
- **Severity:** high (silently wrong windows: errors up to 81 relative)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 81 added the `get_window` dataset and its tested mpmath route; drafted in the part 63 spot check, 2026-12-11)
- **Affected inputs:** bartlett and triang at every even length L of the underlying symmetric
  window (symmetric M even, periodic M odd); parzen, nuttall, cosine, barthann and kaiser
  (relative error up to 3.1e-8) at every length from 2; tukey (alpha 0.5) wherever
  alpha (L - 1) / 2 is not a whole number; lanczos at every length from 3 but L = 3.
  Correct at every point: hann, hamming, blackman, boxcar, flattop, bohman,
  blackmanharris, exponential, gaussian.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
fn main() {
    for (name, m) in [("bartlett", 4), ("triang", 4), ("parzen", 4), ("nuttall", 4),
        ("cosine", 4), ("barthann", 4), ("tukey", 4), ("kaiser", 4), ("lanczos", 5)] {
        println!("{name}({m}) = {:?}", scirs2_signal::window::get_window(name, m, false).unwrap());
    }
}
```

## Expected

Symmetric windows (`periodic = false`); the crate's tukey uses alpha 0.5 and kaiser beta 8.6,
so the reference uses the same parameters (dataset `get_window`, window codes in its header).

| Window | Crate | mpmath (dataset `get_window`) |
|---|---|---|
| bartlett(4) | [0, 0.6667, 1.3333, 0] | [0, 0.6667, 0.6667, 0] |
| triang(4) | [0.4, 0.8, 0.8, 0.4] | [0.25, 0.75, 0.75, 0.25] |
| parzen(4) | [0, 0.5556, 0.5556, 0] | [0.03125, 0.71875, 0.71875, 0.03125] |
| nuttall(4) | [-2.4e-17, 0.514746, 0.514746, -2.4e-17] | [0.0003628, 0.5292298, 0.5292298, 0.0003628] |
| cosine(4) | [0, 0.8660, 0.8660, 1.2e-16] | [0.3827, 0.9239, 0.9239, 0.3827] |
| barthann(4) | [0.76, 0.35, 0.35, 0.76] | [0, 0.73, 0.73, 0] |
| tukey(4, 0.5) | [1, 1, 1, 1] | [0, 1, 1, 0] |
| kaiser(4, 8.6) | end value 0.0013325139561609265 | 0.0013325139979024198 |
| lanczos(5) | [0, 2.5e-17, 1, 2.5e-17, 0] | [0, 0.6366, 1, 0.6366, 0] |

Reference: each window's defining formula (SciPy's, `scipy.signal.windows`) evaluated in
mpmath at 50 and 100 digits on exact rational sample positions (cospi and sinpi; kaiser with
`mpmath.besseli`). Second opinion: SciPy's `get_window` agrees within the tolerance at every
point of the dataset (most within 3 2^-53 of the scale).

## Fix

Milestone 12, part 112 (2026-12-24): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held,
not submitted (rule 8). Each of the nine windows gets the formula of its definition
(the patch's message lists them); I0 for the Kaiser window comes from its power
series up to 20 (DLMF 10.25.2) and its expansion for large arguments beyond (DLMF
10.40.1). `get_window("lanczos")` gives the Lanczos window through a new function,
`sinc_window`; the function `lanczos(m, a, sym)` stays what its parameter says, the
kernel of Lanczos interpolation with a lobes. Fixed in full: checked as
`scirs2_signal_fix::window::get_window`, `get_window_with_params` and the nine
functions by themselves ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)),
all 486 points pass (196 failed), worst 5.9e-16.

Off-grid (scratch scan, `default_rng(11202)` to `(11205)`), judged as the dataset
judges, against its mpmath route: every length from 1 to 100 and 255, 256, 999,
1,000, 2,047 and 2,048, symmetric and periodic (211 cases per window): the fix is wrong
at none (worst 2.4e-15, kaiser), the release at 105 (bartlett, triang), 158
(tukey), 207 (lanczos) and 210 (the other five). 1,000 random Kaiser windows (beta
10^u, u uniform in -3..2.8) and 1,000 random Tukey windows (alpha uniform in 0..1) of
length 2 to 199: the release is wrong at every one, the fix at none (worst
3.0e-15 and 2.8e-16).

The crate has five other copies of the polynomial for I0: in `window/optimization/simd_implementation.rs`
(the vectorized windows), `window/families/specialized.rs`, `filter_banks.rs` and `resampling/multirate.rs`, which finding 330 covers and the patch replaces
(part 150), and in `spectral/legacy.rs`, which is for `f32` and right to its 7 digits. (The ones in
`interpolate/spectral.rs`, `resampling/mod.rs` and `echo_cancellation/multi_delay.rs` add up the power series.)

## Dataset (part 81)

`reference/data/get_window.jsonl`: 18 window types (the 9 above and the 9 correct ones),
symmetric lengths 1 to 9, 16, 17, 32, 33, 64 and periodic lengths 2 to 9, 16, 17, 32, 33, 64:
486 points, judged under rule C with tolerance 1e-13 and the scale in the header (the sum of the
absolute values of the formula's terms plus the angle's rounding; |w| for the rational windows
and for gaussian and exponential). The crate is wrong at 196 points, all listed in
`crates/check-scirs2-signal/src/expected.rs`: barthann 26, bartlett 13, cosine 26, kaiser 26,
lanczos 23, nuttall 26, parzen 26, triang 13, tukey 17. The other 9 types pass all 234 of their
points.

Arbiter route (checklist step 2): `test_windows_match_independent_routes` in
`reference/tests/test_functions.py` compares every window at lengths 2 to 20, 32, 33, 64 and 65
with a second route (mpmath cos and sin of 2 pi n / (L - 1) for the cosine sums, SciPy's
branch-by-branch construction for the rational windows, the cosine-lobe autocorrelation by
quadrature for bohman, `mpmath.sinc` for lanczos, the sin^2 form for tukey, power series for
gaussian, exponential and the Kaiser I0); they agree to 40 digits.

## Notes

- Root causes (under `src/window/families/`): `triangular.rs:40` (bartlett: the rising
  branch runs to i <= n/2, one point too far for even lengths); `:80-82` (triang: the
  odd-length formula 2(i+1)/(n+1) is used for every length; SciPy uses (2i+1)/n for even
  lengths); `:116` (parzen: distance scaled by (n-1)/2 instead of n/2);
  `cosine.rs:172` (nuttall: coefficients 0.355768, 0.487396, 0.144232, 0.012604, Nuttall's
  continuous-first-derivative set, while the crate's own doc and SciPy name the
  minimum-sidelobe set 0.3635819, 0.4891775, 0.1365995, 0.0106411); `:242` (cosine window:
  sin(pi i/(n-1)) instead of sin(pi (i + 1/2)/n)); `:320` (barthann: cos(2 pi i/(n-1))
  instead of cos(2 pi (i/(n-1) - 1/2)), so the cosine term has the wrong sign);
  `exponential.rs:150-180` (tukey: the taper width is truncated to whole samples, so short
  windows get no taper at all); `:366` (kaiser: Abramowitz and Stegun polynomial for I0,
  accurate only to about 1e-7); `:212-221` (lanczos: a two-lobe Lanczos resampling kernel
  sinc(x) sinc(x/a) with x in [-a, a], not the Lanczos window sinc(2i/(M-1) - 1)).
- Off-grid (scratch scan): M from 1 to 100, symmetric and periodic (200 cases per window),
  cases differing from SciPy by more than 1e-11: bartlett 99, triang 99, parzen 198,
  nuttall 198, cosine 198, barthann 198, tukey 149, kaiser 198, lanczos 198.
- Off-grid against mpmath (part 81 scratch scan, no randomness): the same 200 cases per window
  less the periodic length 1 (199), judged as the dataset judges them (rule C, 1e-13): wrong
  cases bartlett 99, triang 99, parzen 198, nuttall 198, cosine 198, barthann 198, tukey 149,
  kaiser 198 (worst 3.1e-8), lanczos 195; the other 9 types none (worst 6.5e-16, flattop).
  The periodic length 1 is left out of the dataset: SciPy and the crate return [1], while the
  definition of the periodic window gives the end of the symmetric window of length 2.
- Gap-map row `scipy.signal.get_window`.
