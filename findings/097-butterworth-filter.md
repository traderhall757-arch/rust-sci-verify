# 097: butterworth Filter negates even-order highpass and bandstop designs, and filtfilt panics when the data length equals the padding

- **Crate / version:** butterworth 0.1.0 (`Filter::new`, `Filter::forward`, `Filter::bidirectional`, `Filter::bidirectional_with_padding`)
- **Severity:** high (silently wrong: `forward` output has the wrong sign for every even-order highpass and bandstop filter); the panic alone would be medium
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 85 added the `filtfilt` and `lfilter_butter` datasets and their tested route; drafted in the part 63b spot check, 2026-12-11)
- **Affected inputs:** (1) every `HighPass` or `BandStop` design of even order: the numerator b is negated, so `forward` returns -y; the sign cancels in the two-pass `bidirectional` filters, whose values are right (worst 1.0e-7 normwise against SciPy's filtfilt definition, allowance 3.6e-7 = 4 x SciPy). (2) `bidirectional` and `bidirectional_with_padding` panic (index out of bounds) when the data length equals the padding length, where the crate's own check means to return `Err(InsufficientData)`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add butterworth@=0.1.0
use butterworth::{Cutoff, Filter};

fn main() {
    // 1) Numerator sign of an even-order high-pass design (SciPy: b[0] = +0.8140840...).
    let f = Filter::new(4, 100.0, Cutoff::HighPass(5.0)).unwrap();
    println!("{f:?}");
    // forward() on an alternating (Nyquist) signal: a high-pass should pass it with gain ~ +1
    let alt: Vec<f64> = (0..200).map(|i| if i % 2 == 0 { 1.0 } else { -1.0 }).collect();
    println!("forward(alt)[199] = {}", f.forward(&alt)[199]);

    // 2) data.len() == padding length: Err is documented, but it panics.
    let g = Filter::new(2, 100.0, Cutoff::LowPass(10.0)).unwrap(); // default padding 3*2 = 6
    let x = vec![0.0, 1.0, 4.0, 4.0, 1.0, 0.0];
    let r = std::panic::catch_unwind(|| g.bidirectional(&x));
    println!("len 6, padding 6: {}", match r { Ok(Ok(_)) => "Ok".to_string(), Ok(Err(e)) => format!("Err {e:?}"), Err(_) => "PANIC".to_string() });
    let r = g.bidirectional(&x[..5].to_vec());
    println!("len 5, padding 6: {:?}", r.map(|_| ()));
}
```

Output:

```text
Filter { numerator: [-0.6620158372026176, 2.6480633488104703, -3.9720950232157053, 2.6480633488104703, -0.6620158372026176], denominator: [1.0, -3.180638548874719, 3.8611943489942138, -2.112155355110969, 0.4382651422619799], ... }
forward(alt)[199] = 0.9999999999587577
thread 'main' panicked at .../butterworth-0.1.0/src/filter.rs:83:49: index out of bounds: the len is 6 but the index is 6
len 6, padding 6: PANIC
len 5, padding 6: Err(InsufficientData("Data length 5 must be larger than the padding length 6. ..."))
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| `butter(4, 5, 'high', fs=100)` b[0] | -0.6620158372026176 | 0.6620158372026176 | 0.6620158372026176 |
| `bidirectional` on 6 samples, padding 6 | panic | not defined (too short) | `filtfilt` raises ValueError |

mpmath: the analog Butterworth prototype, `lp2hp` and the bilinear transform at 50 digits
(same doubles at 100), agreeing with SciPy's `butter` to 3e-17. Filtering values: SciPy's
filtfilt definition (odd extension, `lfilter_zi` initial state, transposed direct form II)
evaluated in mpmath on the crate's own b, a.
Because b is negated, `forward` returns the output with the wrong sign: on the alternating
sequence above its last sample is +0.9999999999587577 where SciPy's `lfilter(b, a, alt)[199]` is
-0.999999999992469.

## Fix

Milestone 12, part 115 (2026-12-25): [the butterworth patch](../fixes/butterworth/0001-Fix-the-sign-of-even-order-high-pass-and-band-stop-f.patch),
held, not submitted (rule 8). The gain is 1 / prod(-p), as SciPy's `lp2hp_zpk` and `lp2bs_zpk` have it, and
data of the padding's own length are an `InsufficientData` error. Also fixed: `forward` panicked on no
data, where `lfilter` gives no output. Fixed in full: checked as `butterworth_fix::filter::Filter`
([reports/butterworth-fix-0.1.0.md](../reports/butterworth-fix-0.1.0.md)), all 40 points of `lfilter_butter` (12 failed) and
all 64 of `filtfilt` (1 failed) pass, worst 4.9e-17, and the coefficients of `Filter::new` pass at all 88 digital designs of
`butter`, worst 4.2e-16.

Off-grid (scratch scan, `default_rng(11503)`): 3,000 random designs (orders 1 to 8, all four types, sample rates 1, 2, 100 and
44,100) and signals: the release has the wrong sign at all 802 even-order highpass and bandstop designs, the fix at none
(coefficients within 2.5e-14 of the largest one of SciPy's). Everything else is the same bits as in the release: the
denominators, the other numerators, and `bidirectional` at every design. The release panics at all 212 signals exactly as long as
their padding; the fix returns an error there and at the 376 shorter ones, as the release does for those.

## Notes

- Root cause (sign): `src/butter.rs:41` (HighPass) and `:76` (BandStop) compute the gain as
  `k = -(1. / p...reduce(|a, b| -a * -b)).re()`, which is -1/prod(p) instead of SciPy's
  1/prod(-p); the two differ by (-1)^(n+1), so even orders are negated.
- Root cause (panic): `src/error.rs:41` tests `data.len() < padding_length` (should be `<=`);
  `src/filter.rs:83` then indexes `data[padding_length - i]` out of bounds.
- Off-grid (scratch scan, numpy `default_rng(20261211)`): 400 designs, order 1-8, all four
  types, fs in {100, 1000, 44100}, random cutoffs, length padlen + {-1, 0, +1}. The sign is
  flipped in 88 of 88 even-order highpass and bandstop designs and in 0 of the other 312;
  139 of 139 runs with length = padlen panic, length padlen - 1 gives `Err`, padlen + 1 works.
- Convention, not counted as an error: the default padding is 3 x order (MATLAB's rule), not
  SciPy's 3 x max(len(a), len(b)); against SciPy's default filtfilt the output differs by up
  to 0.53 normwise near the ends. The part 62 note in `rust-match.csv` says 3 x (order + 1);
  the crate's code says 3 x order.
- Gap-map row `scipy.signal.filtfilt` (wrong; values right, the verdict comes from the panic).
- Datasets (part 85): `reference/data/filtfilt.jsonl` (the crate's `bidirectional_with_padding`
  with padlen 3 N and 3 (N + 1); the two signals not longer than padlen are `pole` points
  with empty outputs, where an error is accepted: the 6-sample signal with padlen 6 panics,
  the 5-sample one returns `Err`) and `reference/data/lfilter_butter.jsonl` (`forward`, run on
  x with a 0 in front so it starts from rest as `lfilter` does; the 12 points of the
  even-order highpass and bandstop designs fail with the sign flipped, the other 28 pass).
  All 62 defined `filtfilt` points pass, so the bidirectional values are right to rule C.
- Arbiter route (checklist step 2): `lfilter`, `lfilter_zi` and `filtfilt` in exact
  rational arithmetic on SciPy's mpmath Butterworth design, at 50 and 100 digits;
  `test_lfilter_matches_the_difference_equation`, `test_lfilter_zi_gives_a_steady_step_response`,
  `test_filtfilt_engine_matches_a_rational_route` and
  `test_filtfilt_dataset_uses_the_butter_reference` check it against independent routes
  (superposition of impulse responses, the steady-state linear system, exact fractions), and
  `test_filtering_findings_fail_rule_c` checks that the negated output fails at the dataset's
  scale. Second opinion (step 3): SciPy is within 2^-48 of max(|r|, s) at every defined point
  (`test_filtering_scale_bounds_scipy`).
