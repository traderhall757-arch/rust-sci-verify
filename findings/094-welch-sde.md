# 094: welch-sde divides by the requested segment count, not the number of segments it forms, and mislabels frequencies

- **Crate / version:** welch-sde 0.1.0 (`SpectralDensity::periodogram`, `Periodogram::frequency`)
- **Severity:** high (silently wrong spectral density: 25% low in the example; frequencies
  off by 2/(m - 2) of the spacing)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 83 added the `welch` dataset and its tested mpmath route; drafted in the part 63 spot check, 2026-12-11)
- **Affected inputs:** the density whenever the overlap formula forms more or fewer segments
  than requested (about 8% of (n, k, overlap) combinations; 27,488 of 346,570 in a formula
  scan); the frequency vector always. On the `welch` dataset (part 83) every one of the 24
  points fails, listed in `crates/check-welch-sde/src/expected.rs`: the frequencies at all 24,
  the density also at the 16 points whose builder forms another number of segments than
  requested (3 for 4, 8 for 7, k - 1, k + 1, k + 3 and k + 5); at the 8 points that form
  exactly k segments the density passes. Worst error 0.33 of max(|r|, s).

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

## Fix

Milestone 12, part 115 (2026-12-25): [the welch-sde patch](../fixes/welch-sde/0001-Fix-the-number-of-averaged-segments-and-the-frequenc.patch),
held, not submitted (rule 8). The builder counts the segments that fit into the signal and stores that number, so the density, the power
spectrum and `Display` all use it; the frequencies are i fs / m. Fixed in full: checked as `welch_sde_fix`
([reports/welch-sde-fix-0.1.0.md](../reports/welch-sde-fix-0.1.0.md)), all 24 points pass (all 24 failed), worst 7.0e-17.

Two more faults, found on the way and fixed with it: `PowerSpectrum` divides by the same wrong number, and an overlap that rounds to
the whole segment (0.95 with segments of 10 samples) panics with a step of 0; the segments now move by at least one sample.

Off-grid (scratch scan against SciPy's `welch`, `default_rng(11504)`): 3,000 normal signals of 8 to 399 samples with random
segment counts, overlaps, sampling frequencies and limits of the transform's size, for the density and the power spectrum: the release has wrong
frequencies at all 3,000 and wrong values at 449, the fix neither (worst 1.4e-15). Where the release counts right, the values are the
same bits.

## Notes

- Root cause: `src/welch.rs:86` forms segments with `windows(l).step_by(d)`, which gives
  k - 1, k or k + 1 segments, while `src/periodogram.rs:58` always divides by `n_segment`;
  `src/periodogram.rs:40` spaces frequencies by fs / (2 (m/2 - 1)) instead of fs / m.
- Off-grid (formula scan over n, k and overlap): 27,488 of 346,570 combinations (about 8%)
  form a segment count different from k; the worst, n = 55, k = 7, overlap 0.5, forms 8
  (density 14% high).
- Convention differences from SciPy's defaults (not counted as errors): no one-sided
  doubling (about 0.5 x SciPy's default), a symmetric window, and the Nyquist bin dropped.
- Gap-map row `scipy.signal.welch` (partial check; `scores.csv` basis `dataset here, crate
  wrong` since part 83).
- Dataset (part 83): `reference/data/welch.jsonl` fixes the crate's conventions (symmetric
  Hann, no detrending, two-sided density, Nyquist bin dropped) and takes the segment sizes
  the builder chooses for 12 (n, k, overlap) cases (`builder_reproduces_every_point` in
  `crates/check-welch-sde` checks that the builder picks exactly those sizes). Judged by
  array rule C with tolerance 1e-13 and the scale: the mean over the segments of
  (2 |X_k| + l 2^-53 A) A / sum w^2 (header).
- Arbiter route (checklist step 2): the dataset sums each zero-padded DFT bin directly at the
  working precision; `test_welch_matches_the_autocorrelation_route` compares it with the
  autocorrelation route on every grid point and on random segmentings (agreement to 1e-40 at
  50 digits), and `test_welch_finding_094_values` checks the true psd[0..4] of the
  Reproduction above against the table. Second opinion (step 3): SciPy agrees within the
  tolerance at every point (`test_welch_scipy_agrees_at_every_point`; worst 1.8 2^-53 of
  max(|r|, s) on the grid and on random signals and segment sizes).
