# 095: sci-rs butter_dyn returns lowpass and highpass b, a with N extra trailing zeros

- **Crate / version:** sci-rs 0.4.1 (`signal::filter::design::butter_dyn`, `FilterOutputType::Ba`)
- **Severity:** low (the filter is equivalent; the coefficient arrays have the wrong length,
  2N + 1 instead of N + 1)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 84 added the `butter` dataset and its tested route; drafted in the part 63 spot check, 2026-12-11)
- **Affected inputs:** every design whose numerator has fewer than 2N + 1 coefficients: lowpass and highpass (digital and analog) and analog bandpass, 74 of the 112 `butter` points, all with `Ba` output. Digital bandpass and every bandstop design have 2N + 1 coefficients and pass; zpk output (`iirfilter_dyn`, 112 of 112 `iirfilter` points) passes.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add sci-rs@=0.4.1
use sci_rs::signal::filter::design::{butter_dyn, DigitalFilter, FilterBandType, FilterOutputType};
fn main() {
    if let DigitalFilter::Ba(f) = butter_dyn::<f64>(2, vec![0.2], Some(FilterBandType::Lowpass),
                                                    Some(false), Some(FilterOutputType::Ba), None) {
        println!("b = {:?}\na = {:?}", f.b, f.a);
    }
}
```

## Expected

| Design | Crate | True value (mpmath bilinear transform) | SciPy `butter` |
|---|---|---|---|
| butter(2, 0.2, lowpass) b | [0.0674552738890719, 0.1349105477781438, 0.0674552738890719, 0, 0] | [0.06745527388907192, 0.13491054777814385, 0.06745527388907192] | [0.0674552738890719, 0.1349105477781438, 0.0674552738890719] (within 1e-15) |
| butter(2, 0.2, lowpass) a | [1, -1.142980502539901, 0.4128015980961885, 0, 0] | [1, -1.142980502539901, 0.4128015980961886] | [1, -1.1429805025399011, 0.41280159809618877] (within 1e-15) |

## Fix

Milestone 12, part 111 (2026-12-24): [the sci-rs patch](../fixes/sci-rs/0001-Fix-resample-s-middle-bin-b-a-lengths-and-lfilter_zi.patch),
held, not submitted (rule 8). `iirfilter_dyn` asks `zpk2tf_dyn` for as many
coefficients as there are poles, plus one, and cuts b to the number of
zeros plus one. Fixed in full: checked as
`sci_rs_fix::signal::filter::design::butter_dyn`
([reports/sci-rs-fix-0.1.0.md](../reports/sci-rs-fix-0.1.0.md)), all 112 points
pass (74 failed), worst 4.2e-16. Zeros, poles, gain and sections are the release's bits.

Off-grid (scratch scan, numpy `default_rng(11102)`): 4,000 random designs
(orders 1 to 8, the four band types, half of them analog) compared with SciPy's
`butter`: the release has the wrong length at 2,526, the fix at none; the
coefficients are the release's bits at all 4,000, and within 2.6e-14 of
SciPy's, relative to the largest coefficient.

## Notes

- Root cause: `src/signal/filter/design/iirfilter.rs:209` passes `2 * order` to
  `zpk2tf_dyn` for every band type; only bandpass and bandstop have 2N poles, so lowpass and
  highpass arrays are padded (`zpk2tf.rs:87`, `:91`), and so is the numerator of an analog
  bandpass design, which has N zeros (part 84's dataset). Code that reads `len() - 1` as the
  filter order, or compares arrays with SciPy's, gets the wrong answer.
- Cases: orders 1 to 8, lowpass at 0.2 and 0.02 and highpass at 0.3, each with ba output
  (24 cases): every one has N trailing zeros; the leading N + 1 coefficients, and all 96
  bandpass, bandstop, zpk and sos cases, match to 7.6e-15. A wider off-grid scan was not
  needed: the padding comes from one line that runs for every lowpass and highpass call.
- Gap-map row `scipy.signal.butter` (wrong shape).
- Dataset (part 84): `reference/data/butter.jsonl`, orders 1 to 8 digital and 1 to 6 analog,
  every band type, judged by array rule C with tolerance 1e-13 and the rounding size of
  SciPy's formula sequence as the scale (header); the 74 points fail on shape (rule 1).
- Arbiter route (checklist step 2): the dataset follows SciPy's sequence (buttap, the band
  transform, bilinear_zpk, zpk2tf) in mpmath at 50 and 100 digits;
  `test_butter_has_the_butterworth_magnitude` checks every grid design against the closed form
  |H|^2 = 1/(1 + x^(2N)) at 5 frequencies (agreement to 1e-20), and
  `test_filter_finding_values` checks the table above. Second opinion (step 3): SciPy is within
  2.6 2^-53 of max(|r|, s) at every point (`test_filter_design_scale_bounds_scipy`).
