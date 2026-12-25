# 114: scirs2-signal frequency_response has the wrong phase when len(b) != len(a), and gives inf

- **Crate / version:** scirs2-signal 0.6.6 (`filter::frequency_response`)
- **Severity:** high (silently wrong: phase off by w (len(b) - len(a)), up to pi; magnitude inf where it is finite)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 84 added the `freqz` dataset and its tested route; drafted in the part 63c spot check, 2026-12-11)
- **Affected inputs:** phase: every filter whose numerator and denominator have different lengths (every FIR filter); magnitude: every frequency where |A(e^jw)| < 1e-10, whatever the scaling of the coefficients. Equal-length filters with |A| >= 1e-10 are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6 --no-default-features
use scirs2_signal::filter::frequency_response;
fn main() {
    // Two-tap average b = [1, 1], a = [1]: H = 1 + e^{-jw}, phase -w/2. At f = 0.5 (w = pi/2): -pi/4.
    let (m, p) = frequency_response(&[1.0, 1.0], &[1.0], &[0.5]).unwrap();
    println!("FIR [1,1]   f=0.5: mag {:e} phase {:e}", m[0], p[0]);
    // One-pole b = [1], a = [1, -0.9]: phase at f=0.5 is -atan(0.9).
    let (m, p) = frequency_response(&[1.0], &[1.0, -0.9], &[0.5]).unwrap();
    println!("IIR 1/(1-0.9z^-1) f=0.5: mag {:e} phase {:e}", m[0], p[0]);
    // Pure gain b = [1], a = [1e-11]: H = 1e11 at every frequency.
    let (m, _) = frequency_response(&[1.0], &[1e-11], &[0.0, 0.5]).unwrap();
    println!("gain 1/1e-11: mag {:?}", m);
    // Stable one-pole with |A(1)| = 1e-11: b = [1e-12], a = [1, -(1 - 1e-11)]: H(0) = 0.1 (approx).
    let (m, _) = frequency_response(&[1e-12], &[1.0, -(1.0 - 1e-11)], &[0.0]).unwrap();
    println!("one-pole near 1: mag {:?}", m);
}
```

Output:

```text
FIR [1,1]   f=0.5: mag 1.4142135623730951e0 phase 7.853981633974483e-1
IIR 1/(1-0.9z^-1) f=0.5: mag 7.432941462471664e-1 phase -2.3036114285814033e0
gain 1/1e-11: mag [inf, inf]
one-pole near 1: mag [inf]
```

## Expected

| Input (f in units of Nyquist) | Crate | mpmath (true value) | SciPy `freqz` |
|---|---|---|---|
| b = [1, 1], a = [1], f = 0.5, phase | 0.7853981633974483 | -0.7853981633974483 (-pi/4) | -0.7853981633974483 |
| b = [1], a = [1, -0.9], f = 0.5, phase | -2.3036114285814033 | -0.7328151017865066 (-atan 0.9) | -0.7328151017865067 |
| b = [1], a = [1e-11], magnitude | inf | 1e11 | 1e11 |
| b = [1e-12], a = [1, -(1 - 1e-11)], f = 0, magnitude | inf | 0.09999999172596358 | 0.09999999172596358 |

mpmath: H = B(e^-jw)/A(e^-jw) summed at 50 and 100 digits; the closed forms in brackets agree.

## Fix

Milestone 12, part 114 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not submitted (rule 8). `evaluate_transfer_function` sums c_k e^(-jwk)
for both polynomials, and is infinite only where the denominator is exactly 0 and the numerator is not. Fixed in
full: checked as `scirs2_signal_fix::filter::analysis::frequency_response` and
`filter::application::evaluate_transfer_function` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)), all 16 filters pass (10 failed), worst 5.9e-17.

Off-grid (scratch scan against mpmath, `default_rng(11401)`): 1,000 random filters with up to 40
and 12 coefficients, scaled by up to 1e-14, at 5 frequencies each: the release is wrong at 983,
the fix at none (worst 1.0e-16).

`analyze_filter` and `group_delay` call the same function and change with it. The group delay of a filter whose two
lengths differ was off by the difference of the lengths. `group_delay` also took the difference of two phases, which can jump
by 2 pi between them: [finding 262](262-scirs2-signal-group-delay.md), fixed in part 117.

## Notes

- Root cause (`src/filter/application.rs`): lines 560, 566 and 573 evaluate
  sum c_i z^(len - 1 - i) with z = e^+jw, which equals e^(jw (M - N)) B(e^-jw)/A(e^-jw), so the
  phase gains w (M - N) where M and N are the two lengths (the magnitude is unaffected); line
  576 returns infinity when `den_val.norm() < 1e-10`, an absolute threshold. Both are reached
  through `frequency_response` (`src/filter/analysis.rs:305`).
- Off-grid (part 63c scratch scans, numpy `default_rng(63)`): 200 random stable filters,
  len(b) 1 to 12, len(a) 1 to 6, 4 frequencies each: 740 of 740 phases with unequal lengths
  are off by more than 1e-6 (worst pi), and every one is right after subtracting
  w (len(b) - len(a)); equal lengths worst 8.9e-16. 200 stable second-order filters with b and
  a both scaled by 10^U(-14, 0): 187 of 800 magnitudes are inf, all where |A| <= 9.4e-11; the
  finite ones are within 2.4e-15.
- Gap-map row `scipy.signal.freqz` (`docs/gap-map/spot-checks.csv`).
- Dataset (part 84): `reference/data/freqz.jsonl`, 16 filters at 7 frequencies each (complex
  h, array rule C with tolerance 1e-13 and the rounding size of the two sums as the scale;
  header). The crate fails 10: the 9 with len(b) != len(a) (phase) and the gain [1]/[1e-11]
  (inf); the 6 equal-length filters with |A| >= 1e-10 pass.
- Arbiter route (checklist step 2): the dataset sums B and A with exact phases (cospi, sinpi) at
  50 and 100 digits; `test_freqz_matches_polyval_and_closed_forms` compares it with
  mpmath.polyval at expjpi(-f) on every point (1e-40) and with two closed forms,
  `test_freqz_scale_bounds_perturbed_coefficients` tests the scale, and
  `test_filter_finding_values` checks the table above. Second opinion (step 3): SciPy is within
  0.42 2^-53 of max(|r|, s) at every point (`test_filter_design_scale_bounds_scipy`).
