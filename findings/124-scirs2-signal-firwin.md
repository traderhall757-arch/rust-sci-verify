# 124: scirs2-signal firwin has a wrong centre tap for odd lengths and flips highpass filters

- **Crate / version:** scirs2-signal 0.6.6 (`filter::firwin`)
- **Severity:** high (every odd-length design is wrong; highpass taps up to 18 times off)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 84 added the `firwin` dataset and its tested route; drafted in the part 63d spot check, 2026-12-11)
- **Affected inputs:** every odd numtaps (lowpass errors up to 0.67, highpass up to 18.7 normwise), 138 of the 204 `firwin` points; the exceptions are the 3-tap lowpass designs with the hann and blackman windows, whose end taps are 0 so that the wrong centre tap is normalized to 1 anyway. Even-length lowpass designs are right. Even-length highpass designs, which SciPy rejects, return asymmetric taps (not in the dataset).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::firwin;

fn main() {
    // SciPy: firwin(7, 0.3, window='boxcar') and firwin(7, 0.3, window='boxcar', pass_zero=False)
    let lp = firwin(7, 0.3, "boxcar", true).unwrap();
    let hp = firwin(7, 0.3, "boxcar", false).unwrap();
    println!("lowpass  = {:?}", lp);
    println!("highpass = {:?}", hp);
    let lp8 = firwin(8, 0.3, "boxcar", true).unwrap();
    println!("lowpass numtaps 8 = {:?}", lp8);
}
```

Output:

```text
lowpass  = [0.033496667860463986, 0.15463821483656606, 0.2630862449056827, 0.09755774479457446, 0.2630862449056827, 0.15463821483656606, 0.033496667860463986]
highpass = [0.027730086423488946, 0.12801664570502835, 0.21779492630299815, -0.7649832659570825, 0.21779492630299815, 0.12801664570502835, 0.027730086423488946]
lowpass numtaps 8 = [-0.012383875187022862, 0.0783677111549784, 0.18244032501242882, 0.2515758390196156, 0.2515758390196156, 0.18244032501242882, 0.0783677111549784, -0.012383875187022862]
```

## Expected

The windowed ideal filter in closed form at 50 digits (100 digits give the same doubles):

- lowpass, 7 taps: [0.02770772250333945, 0.12791340210172214, 0.21761927779377893, 0.25351919520231897, 0.21761927779377893, 0.12791340210172214, 0.02770772250333945]
- highpass, 7 taps: [-0.03352935844837585, -0.1547891317629215, -0.26334300011647915, 0.715833546396133, -0.26334300011647915, -0.1547891317629215, -0.03352935844837585]
- lowpass, 8 taps: the crate's values are right (error 6.4e-16).

SciPy 1.18.1 `firwin(7, 0.3, window="boxcar")` (and `pass_zero=False`) agree to 4e-17. The
ideal centre tap is (1/pi) times the integral of 1 over [0, 0.3 pi], which is 0.3 (checked by
`mpmath.quad`); the crate uses 0.3/pi.

## Fix

Milestone 12, part 114 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-and-fi.patch), held, not submitted (rule 8). The middle tap is wc for the lowpass and 1 - wc for the
highpass filter, and the signs of the highpass gain alternate from the middle, as in SciPy. The taps are always scaled to the gain
1 (at 0, or at the Nyquist frequency). A highpass filter of even length is now an error ("A highpass filter needs an odd number of
taps"), as in SciPy. Fixed in full: checked as `scirs2_signal_fix::filter::fir::firwin` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)), all 204
points pass (138 failed), worst 2.5e-16. Even-length lowpass filters keep their bits.

Off-grid (scratch scan against mpmath, `default_rng(11404)`, 600 filters of 3 to 151 taps): the release is wrong at
453, the fix at none (worst 2.6e-16).

A lead: the documentation names the window "kaiser", which `firwin` refuses, before and after the patch.

## Notes

- Root cause (`src/filter/fir.rs`): the lowpass centre tap is `wc / PI` (line 73) and the
  highpass one `1 - wc / PI` (line 75); the limit of the general term at line 79 is `wc`. The
  highpass gain at Nyquist is normalised with `(-1)^i` (line 110), which has the opposite sign
  to SciPy's cos(pi (i - (N - 1)/2)) when (N - 1)/2 is odd, so the whole filter flips sign. The
  delta at index `numtaps / 2` (line 84) is off centre for even numtaps, and nothing rejects
  an even-length highpass.
- Off-grid (part 63d scratch scan, numpy `default_rng(63)`, 300 designs, numtaps 3..101,
  cutoff 0.01..0.99, hamming, hann, blackman or boxcar): even lowpass 0 of 68 above 1e-6; odd
  lowpass 73 of 75 (the two exceptions are 3-tap hann, where only the centre tap is non-zero);
  odd highpass 157 of 157.
- Gap-map row `scipy.signal.firwin` (`docs/gap-map/spot-checks.csv`).
- Dataset (part 84): `reference/data/firwin.jsonl`, windows boxcar, hamming, hann and blackman,
  cutoffs 0.1, 0.3 and 0.77, lowpass lengths 3 to 9, 16, 17, 32, 33 and odd highpass lengths
  3 to 33, judged by array rule C with tolerance 1e-13 and the rounding size of SciPy's
  formula sequence as the scale (header).
- Arbiter route (checklist step 2): the dataset forms SciPy's windowed sinc in mpmath at 50 and
  100 digits; `test_firwin_is_the_windowed_ideal_filter_by_quadrature` compares it with the
  ideal taps by mpmath.quad times the windows from their definitions (agreement to 1e-25),
  `test_filter_finding_values` checks the taps above, and `test_filter_findings_fail_rule_c`
  checks that the crate's centre tap fails. Second opinion (step 3): SciPy is within
  1.5 2^-53 of max(|r|, s) at every point (`test_filter_design_scale_bounds_scipy`).
