# 262: scirs2-signal group_delay is off by millions of samples where the phase wraps

- **Crate / version:** scirs2-signal 0.6.6 (`filter::application::group_delay`; `filter::analysis::analyze_filter` calls it)
- **Severity:** high (silently wrong: -3,141,590.65 samples instead of 2)
- **Status:** approved (Claude, checklist complete, 2026-12-25; a lead of finding 114, checked in part 117). Fixed in the held patch.
- **Affected inputs:** every filter, at the frequencies within 1e-6 of one where the phase passes pi. For symmetric filters these are often round fractions of pi, so a regular
  grid hits them (185 of 8,000 frequencies below). Elsewhere digits are lost, up to 9.5e-5 samples where the response is small. (`frequency_response`'s
  own fault, finding 114, adds the difference of the two lengths on top; with lengths made equal by zeros it doesn't show.)

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::application::group_delay;
use std::f64::consts::PI;
fn main() {
    let w = [0.25 * PI, 0.5 * PI, 0.75 * PI];
    // A delay of 2 samples, at every frequency (a is as long as b because of finding 114)
    println!("{:?}", group_delay(&[0.0, 0.0, 1.0], &[1.0, 0.0, 0.0], &w).unwrap());
    // A symmetric filter of 7 coefficients: 3 samples
    let b = [1.0, 2.0, 3.0, 4.0, 3.0, 2.0, 1.0];
    println!("{:?}", group_delay(&b, &[1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], &[PI / 3.0, 1.0]).unwrap());
}
```

Output:

```text
[2.0, -3141590.653848242, 2.0]
[-3141589.653848241, 2.9999999998334665]
```

## Expected

| Filter | Frequency | Crate | mpmath (true value) | SciPy `group_delay` |
|---|---|---|---|---|
| 2 samples of delay | pi / 4 | 2 | 2 | 2 |
| | pi / 2 | -3141590.653848242 | 2 | 2 |
| 1, 2, 3, 4, 3, 2, 1 | pi / 3 | -3141589.653848241 | 3 | 3 |
| | 1 | 2.9999999998334665 | 3 | 3 |

## Fix

Milestone 12, part 117 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not submitted (rule 8). The delay
comes from the formula and not from a difference: for each polynomial the average of k with the weights c_k e^(-jwk), as in
the crate's own `parallel_group_delay`, which is right. The function has no copy in the fix crate, because no dataset covers it; unit tests in the patch do.

Off-grid (checklist step 4; scratch scan against the formula at 40 digits, splitmix64, seed 11705), wrong meaning more than 1e-6 off (relative above 1 sample):

| Filters | Frequencies | Release | Fix | SciPy |
|---|---|---|---|---|
| 500 symmetric FIR filters of 3 to 31 random coefficients, `a` filled up with zeros | 8,000 (multiples of pi / 16) | 185 | 0 | 0 |
| 500 Butterworth lowpass filters, orders 1 to 8, where the response is above 1e-6 of what its coefficients could give | 60,641 (multiples of pi / 127) | 709 | 0 | 61 |
| the same filters, the other frequencies, next to the zeros at pi | 3,358 | 3,208 | 1,354 | 1,616 |

The worst error of the fix in the first two rows is 2.0e-8. **What stays:** in the last row the coefficients themselves, rounded to double precision, no longer say where the zeros are, so no method that
starts from them is right everywhere. Exactly at a zero of the response there is no phase, and the fix gives NaN; SciPy gives a number and a warning.

## Notes

- Root cause (`src/filter/application.rs`, line 315): the phases at w - 1e-6 and w + 1e-6 are subtracted without looking at the jump of 2 pi between them, so the result is off by
  2 pi / 2e-6 = 3.14e6 samples.
- Arbiter route (checklist step 2): `test_scirs2_signal_finding_262` compares the formula with the derivative of the unwrapped phase at 50 digits, and gets the crate's numbers from a
  difference that is not unwrapped. Second opinion (step 3): SciPy, in the table and the test.
- No row in the gap map.
