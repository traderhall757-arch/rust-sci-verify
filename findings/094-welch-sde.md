# 094: welch-sde divides by the requested segment count, not the number of segments it forms, and mislabels frequencies

- **Crate / version:** welch-sde 0.1.0 (`SpectralDensity::periodogram`, `Periodogram::frequency`)
- **Severity:** high (silently wrong spectral density: 25% low in the example; frequencies
  off by 2/(m - 2) of the spacing)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** the density whenever the overlap formula forms more or fewer segments
  than requested (about 8% of (n, k, overlap) combinations; 27,488 of 346,570 in a formula
  scan); the frequency vector always.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add welch-sde@=0.1.0
use welch_sde::{Build, SpectralDensity};
fn main() {
    let x: Vec<f64> = (0..200).map(|i| (0.3 * i as f64).sin() + (1.7 * i as f64).cos()).collect();
    let w: SpectralDensity<f64> = SpectralDensity::builder(&x, 1.0).n_segment(4).overlap(0.1).build();
    let p = w.periodogram();
    println!("psd[0..4] = {:?}", &p[0..4]);
    let f = p.frequency();
    println!("f[1] = {}, last = {}", f[1], f[f.len() - 1]);
}
```

## Expected

| Quantity (n = 200, k = 4, overlap 0.1) | Crate | Correct |
|---|---|---|
| segments averaged | 3 formed, divided by 4 | 3 |
| psd[0..4] | [0.007074037786517929, 0.04206316674309039, 2.3408606035308988, 6.607689472376946] | [0.009432050382023896, 0.056084222324120615, 3.1211474713745333, 8.81025262983593] |
| f[1], last f (dft size 64) | 1/62, 0.5 | 1/64, 31/64 |

Reference: SciPy `welch` with the crate's conventions matched (`get_window('hann', l,
fftbins=False)`, `nperseg=l`, `noverlap=l-d`, `nfft=m`, `detrend=False`,
`return_onesided=False`, `scaling='density'`) averages the same 3 segments; the crate's
values are exactly 3/4 of it. A direct mpmath DFT of the 3 windowed segments agrees with SciPy
to 1e-15.

## Notes

- Root cause: `src/welch.rs:86` forms segments with `windows(l).step_by(d)`, which gives
  k - 1, k or k + 1 segments, while `src/periodogram.rs:58` always divides by `n_segment`;
  `src/periodogram.rs:40` spaces frequencies by fs / (2 (m/2 - 1)) instead of fs / m.
- Off-grid (formula scan over n, k and overlap): 27,488 of 346,570 combinations (about 8%)
  form a segment count different from k; the worst, n = 55, k = 7, overlap 0.5, forms 8
  (density 14% high).
- Convention differences from SciPy's defaults (not counted as errors): no one-sided
  doubling (about 0.5 x SciPy's default), a symmetric window, and the Nyquist bin dropped.
- Gap-map row `scipy.signal.welch` (partial check).
