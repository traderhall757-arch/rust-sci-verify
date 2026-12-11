# 124: scirs2-signal firwin has a wrong centre tap for odd lengths and flips highpass filters

- **Crate / version:** scirs2-signal 0.6.6 (`filter::firwin`)
- **Severity:** high (every odd-length design is wrong; highpass taps up to 18 times off)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every odd numtaps (lowpass errors up to 0.67, highpass up to 18.7 normwise); even-length lowpass designs are right. Even-length highpass designs, which SciPy rejects, return asymmetric taps.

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
