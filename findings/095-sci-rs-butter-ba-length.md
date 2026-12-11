# 095: sci-rs butter_dyn returns lowpass and highpass b, a with N extra trailing zeros

- **Crate / version:** sci-rs 0.4.1 (`signal::filter::design::butter_dyn`, `FilterOutputType::Ba`)
- **Severity:** low (the filter is equivalent; the coefficient arrays have the wrong length,
  2N + 1 instead of N + 1)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** lowpass and highpass designs with `Ba` output (24 of 24 checked);
  bandpass, bandstop, zpk and sos outputs are right (worst 7.6e-15).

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
| butter(2, 0.2, lowpass) b | [0.0674552738890719, 0.1349105477781438, 0.0674552738890719, 0, 0] | [0.0674552738890719, 0.1349105477781438, 0.0674552738890719] | agrees with mpmath |
| butter(2, 0.2, lowpass) a | [1, -1.142980502539901, 0.4128015980961885, 0, 0] | [1, -1.142980502539901, 0.4128015980961885] | agrees |

## Notes

- Root cause: `src/signal/filter/design/iirfilter.rs:209` passes `2 * order` to
  `zpk2tf_dyn` for every band type; only bandpass and bandstop have 2N poles, so lowpass and
  highpass arrays are padded (`zpk2tf.rs:87`, `:91`). Code that reads `len() - 1` as the
  filter order, or compares arrays with SciPy's, gets the wrong answer.
- Cases: orders 1 to 8, lowpass at 0.2 and 0.02 and highpass at 0.3, each with ba output
  (24 cases): every one has N trailing zeros; the leading N + 1 coefficients, and all 96
  bandpass, bandstop, zpk and sos cases, match to 7.6e-15. A wider off-grid scan was not
  needed: the padding comes from one line that runs for every lowpass and highpass call.
- Gap-map row `scipy.signal.butter` (wrong shape).
