# 250: scirs2-signal cheby1 designs filters with the wrong shape and a gain far from 1

- **Crate / version:** scirs2-signal 0.6.6 (`filter::cheby1` and
  `filter::iir::cheby1_bandpass_bandstop`)
- **Severity:** high (silently wrong: the 1 dB filter below has the gain 146 where it must have 0.89)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 114 while fixing
  finding 123)
- **Affected inputs:** every design checked: all 48 points of the `cheby1` dataset and 1,000 random ones, all four
  filter types, orders 1 to 12.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::cheby1;

// |H(e^{jw})| of b/a (b, a in powers of z^-1)
fn mag(b: &[f64], a: &[f64], w: f64) -> f64 {
    let (mut nr, mut ni, mut dr, mut di) = (0.0, 0.0, 0.0, 0.0);
    for (k, c) in b.iter().enumerate() { nr += c * (w * k as f64).cos(); ni -= c * (w * k as f64).sin(); }
    for (k, c) in a.iter().enumerate() { dr += c * (w * k as f64).cos(); di -= c * (w * k as f64).sin(); }
    ((nr * nr + ni * ni) / (dr * dr + di * di)).sqrt()
}

fn main() {
    // 4th-order Chebyshev I lowpass, 1 dB ripple, passband edge 0.3 (Nyquist = 1)
    let (b, a) = cheby1(4, 1.0, 0.3, "lowpass").unwrap();
    println!("b = {:?}\na = {:?}", b, a);
    let pi = std::f64::consts::PI;
    for f in [0.0, 0.15, 0.3, 0.5] {
        println!("|H| at {f}*Nyquist = {:.6e}", mag(&b, &a, f * pi));
    }
    println!("expected: between 10^(-1/20) = 0.891 and 1 up to 0.3*Nyquist, 0.891 there");
}
```

Output:

```text
b = [1.078409005277847, 4.313636021111388, 6.4704540316670816, 4.313636021111388, 1.078409005277847]
a = [1.0, -2.623878973297429, 3.1955498667564584, -2.005696146017371, 0.5523616916068419]
|H| at 0*Nyquist = 1.458092e2
|H| at 0.15*Nyquist = 1.852933e2
|H| at 0.3*Nyquist = 1.458092e2
|H| at 0.5*Nyquist = 2.457038e0
expected: between 10^(-1/20) = 0.891 and 1 up to 0.3*Nyquist, 0.891 there
```

## Expected

SciPy's definition (`cheb1ap`, `lp2lp`, `bilinear_zpk`, then polynomial expansion) in mpmath, equal
at 50 and 100 digits:

- b = [0.008363239555554522, 0.03345295822221809, 0.05017943733332714, 0.03345295822221809, 0.008363239555554522]
- a = [1.0, -2.3741231747266083, 2.7056566602050567, -1.5917092215474797, 0.41031508197431676]

SciPy 1.18.1 agrees with them to 4.5e-16. The gain at the passband edge is exactly 10^(-1/20).

## Fix

Milestone 12, part 114 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not submitted (rule 8). The poles come from
asinh(1/eps) / N, and the gain from the prototype, as in `scipy.signal.cheb1ap`. All four filter types go
through one function, `design_from_prototype`, which finding 123 uses too. Fixed in full: checked as
`scirs2_signal_fix::filter::iir::chebyshev::cheby1` and `cheby1_bandpass_bandstop`
([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)), all 48 points pass, worst 4.7e-17.

Off-grid (scratch scan against mpmath, tolerance 1e-13 by array rule C): 600 lowpass and highpass designs
(`default_rng(25001)`, orders 1 to 12) and 400 band designs (`default_rng(25002)`): the release is wrong at all
1,000, the fix at none (worst 2.5e-16).

## Notes

- Root causes (`src/filter/iir/chebyshev.rs`): lines 65 and 184 compute
  `ln(sqrt(1/eps + 1/eps^2 + 1)) / N` where asinh(1/eps) is `ln(1/eps + sqrt(1/eps^2 + 1))`, a misplaced
  parenthesis. And the gain leaves out the bilinear transform's factor and the prototype's product of the poles, so b
  is too large by a factor that depends on the design.
- Dataset (part 114): `reference/data/cheby1.jsonl`, 24 lowpass and highpass and 24 band designs, judged by array
  rule C with tolerance 1e-13 and the rounding size of SciPy's formula sequence as the scale (header).
- Arbiter route (checklist step 2): `test_chebyshev_band_and_type_1_filters_have_their_magnitude` compares every
  design with the closed form |H|^2 = 1 / (1 + eps^2 T_N(x)^2) (1e-20), `test_filter_finding_values` checks the
  coefficients above, and `test_filter_findings_fail_rule_c` checks that the crate's fail. Second opinion
  (step 3): SciPy, at every point (`test_filter_design_scale_bounds_scipy`).
- `cheby1` has no row in the gap map's scores, so no score changes.
