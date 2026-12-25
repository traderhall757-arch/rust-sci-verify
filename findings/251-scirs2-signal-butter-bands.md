# 251: scirs2-signal Butterworth band filters are unstable or have the wrong band

- **Crate / version:** scirs2-signal 0.6.6 (`filter::butter_bandpass_bandstop`, also reached by
  `filter::butter` with "bandpass" or "bandstop", which makes a band of 0.05 to either side)
- **Severity:** high (silently wrong: the bandpass filter below has a pole at 1.96, so its output grows without
  limit)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 114 while fixing
  finding 123)
- **Affected inputs:** every design checked: the 32 digital band designs of the `butter` dataset and 400 random ones.
  Lowpass and highpass designs are right (48 of 48).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::{FilterType, butter_bandpass_bandstop};

// |H(e^{jw})| of b/a (b, a in powers of z^-1)
fn mag(b: &[f64], a: &[f64], w: f64) -> f64 {
    let (mut nr, mut ni, mut dr, mut di) = (0.0, 0.0, 0.0, 0.0);
    for (k, c) in b.iter().enumerate() { nr += c * (w * k as f64).cos(); ni -= c * (w * k as f64).sin(); }
    for (k, c) in a.iter().enumerate() { dr += c * (w * k as f64).cos(); di -= c * (w * k as f64).sin(); }
    ((nr * nr + ni * ni) / (dr * dr + di * di)).sqrt()
}

fn main() {
    let pi = std::f64::consts::PI;
    // 1st- and 2nd-order Butterworth filters with the band edges 0.2 and 0.5 (Nyquist = 1)
    for (order, kind, name) in [
        (1, FilterType::Bandpass, "bandpass"),
        (2, FilterType::Bandpass, "bandpass"),
        (2, FilterType::Bandstop, "bandstop"),
    ] {
        let (b, a) = butter_bandpass_bandstop(order, 0.2, 0.5, kind).unwrap();
        println!("order {order} {name}\n  b = {b:?}\n  a = {a:?}");
        println!("  |H| at 0, 0.2, 0.5, 1: {:?}", [0.0, 0.2, 0.5, 1.0].map(|f| mag(&b, &a, f * pi)));
        if order == 1 {
            let r = (a[1] * a[1] - 4.0 * a[2]).sqrt();
            println!("  poles {} and {}", (-a[1] - r) / 2.0, (-a[1] + r) / 2.0);
        }
    }
    println!("expected |H| at the two edges: 1 / sqrt(2) = 0.7071");
}
```

Output:

```text
order 1 bandpass
  b = [1.0, -1.0]
  a = [1.0, -1.9626105055051506, 1.0894676857915179e-16]
  |H| at 0, 0.2, 0.5, 1: [0.0, 0.47735386063918633, 0.6420395219202062, 0.6750803037670937]
  poles 0.00000000000000011102230246251565 and 1.9626105055051504
order 2 bandpass
  b = [1.0, -2.0, 1.0]
  a = [1.0, -3.9252210110103, 4.512711259505286, -0.6734614548657047, 0.17157287525380988]
  |H| at 0, 0.2, 0.5, 1: [0.0, 0.23712977465293603, 0.4289717922194624, 0.3889928028894843]
order 2 bandstop
  b = [1.0, -2.038101797977716, 3.03846473473, -2.038101797977716, 1.0]
  a = [1.0, -3.9252210110103, 4.512711259505286, -0.6734614548657047, 0.17157287525380988]
  |H| at 0, 0.2, 0.5, 1: [0.8863850953403367, 0.22273603920691804, 0.22273603920691823, 0.8863850953403358]
expected |H| at the two edges: 1 / sqrt(2) = 0.7071
```

## Expected

SciPy's definition (`buttap`, `lp2bp` or `lp2bs`, `bilinear_zpk`) in mpmath, equal at 50 and 100 digits:

| Order, type | b | a |
|---|---|---|
| 1, bandpass | [0.3375401518835468, 0, -0.3375401518835468] | [1, -0.6750803037670936, 0.32491969623290634] |
| 2, bandstop | [0.5050010290458776, -1.0292435052789997, 1.534427817758259, -1.0292435052789997, 0.5050010290458776] | [1, -1.400068516168091, 1.2722149379250072, -0.6584184943899082, 0.2722149379250072] |

SciPy 1.18.1 agrees with them to 9e-16. The gain at both edges is 1 / sqrt(2).

## Fix

Milestone 12, part 114 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-and-fi.patch), held, not submitted (rule 8). The band function uses
`design_from_prototype` (finding 250). The two poles that belong to one of the prototype are computed without
cancellation, so also bands of nearly all frequencies are right to the last digits (edges 1e-5 and 1 - 1e-5, where SciPy is
off by up to 2e-11). Fixed in full: checked as
`scirs2_signal_fix::filter::iir::butterworth::butter_bandpass_bandstop` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)), all 32 points
pass, worst 3.6e-17.

Off-grid (scratch scan against mpmath, `default_rng(25101)`, 400 band designs, tolerance 1e-13 by array rule C): the
release is wrong at all, the fix at none (worst 9.9e-17).

## Notes

- Root causes (`src/filter/iir/butterworth.rs`, `butter_bandpass_bandstop`, line 160): the two solutions of
  s^2 - 2 x s + c^2 = 0 are x +- sqrt(x^2 - c^2); the code has `+ center_freq.powi(2)`. The gain is 1 instead of
  the design's, and the zeros at z = -1 of a bandpass filter are missing.
- The release has no unit test of it, only an example that prints nothing and compares nothing.
- Dataset: the digital band designs of `reference/data/butter.jsonl` (part 81).
- Arbiter route (checklist step 2): the `butter` dataset's, tested against the closed form
  |H|^2 = 1 / (1 + x^(2N)); `test_filter_finding_values` checks the table above, and
  `test_filter_findings_fail_rule_c` that the crate's a fails. Second opinion (step 3): SciPy, above.
- Gap-map row `scipy.signal.butter` is matched to sci-rs, whose band designs are right.
