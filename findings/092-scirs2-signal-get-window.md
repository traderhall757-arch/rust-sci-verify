# 092: scirs2-signal get_window returns wrong values for 9 of 18 window types

- **Crate / version:** scirs2-signal 0.6.6 (`window::get_window(name, m, periodic)`)
- **Severity:** high (silently wrong windows: errors up to 81 relative)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** bartlett, triang, parzen, nuttall, cosine, barthann, tukey, kaiser
  (error 1.2e-7) and lanczos, at nearly every length, symmetric and periodic. Correct:
  hann, hamming, blackman, boxcar, flattop, bohman, blackmanharris, exponential, gaussian.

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
so the reference uses the same parameters.

| Window | Crate | True value (closed form) |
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

Reference: each window's defining formula evaluated in mpmath at 50 and 100 digits
(kaiser with `mpmath.besseli(0, .)`); SciPy's `get_window` agrees to 1e-15.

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
- Gap-map row `scipy.signal.get_window`.
