# 254: scirs2-signal periodogram, welch, spectrogram and stft have wrong densities, bins and times

- **Crate / version:** scirs2-signal 0.6.6 (`periodogram`, `welch`, `stft` and `spectrogram`, all in
  `spectral::legacy`, and `sysid::estimate_frequency_response`, which calls `welch`)
- **Severity:** high (silently wrong: a density is 2 n times too small, and power appears at the wrong frequency)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 143 while confirming that these
  functions keep the old `detrend` of finding 127)
- **Affected inputs:** every density and power spectrum; bins at wrong frequencies for every transform length that
  is not a power of two; the Nyquist bin of every even length; the times of `stft` and `spectrogram` with the
  default padding; a panic in `estimate_frequency_response` (methods Welch, H1, H2 and CoherenceWeighted) for every
  even segment length, its default among them.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_signal::sysid::{estimate_frequency_response, FreqResponseMethod, SysIdConfig};
use scirs2_signal::{periodogram, stft, welch};

fn main() {
    // A cosine with the period 3 has its power at the frequency 1/3; its density there is 3
    let x = [1.0, -0.5, -0.5, 1.0, -0.5, -0.5];
    println!("periodogram: {:?}", periodogram(&x, None, None, None, None, None).unwrap());
    let y = [1.0, 2.0, 0.0, -1.0, 1.0, 3.0, -2.0, 0.5];
    println!("welch: {:?}", welch(&y, None, None, Some(4), Some(2), None, None, None).unwrap());
    let (f, t, _) = stft(&y, None, None, Some(4), Some(2), None, None, None, None).unwrap();
    println!("stft: frequencies {f:?}, times {t:?}");
    let u = Array1::from_iter((0..64).map(|i| (i * i % 7) as f64));
    let config = SysIdConfig { nfft: Some(8), ..Default::default() };
    let h = std::panic::catch_unwind(|| {
        estimate_frequency_response(&u, &u, 1.0, FreqResponseMethod::Welch, &config)
    });
    println!("frequency response: {}", if h.is_err() { "PANIC" } else { "returned" });
}
```

Output (without the panic's message):

```text
periodogram: ([0.0, 0.16666666666666666, 0.3333333333333333], [0.0, 0.01865480209038361, 0.13888888888888887])
welch: ([0.0, 0.25], [0.13802083333333326, 0.7565104166666666])
stft: frequencies [0.0, 0.25, -0.5], times [2.0, 4.0, 6.0, 8.0, 10.0]
frequency response: PANIC
```

## Expected

| Input | Crate | mpmath | SciPy (symmetric window) |
|---|---|---|---|
| `periodogram`, frequencies | [0, 1/6, 1/3] | [0, 1/6, 1/3, 1/2] | agrees |
| `periodogram`, density | [0, 0.0187, 0.139] | [0, 0, 3, 0] | agrees |
| `welch`, density at [0, 1/4, 1/2] | [0.138, 0.757], no third bin | [0.55208333, 6.05208333, 5.5] | agrees |
| `stft`, frequencies | [0, 0.25, -0.5] | [0, 0.25, 0.5] | agrees |
| `stft`, times | [2, 4, 6, 8, 10] | [0, 2, 4, 6, 8] | agrees |

## Fix

Part 143 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held,
not submitted (rule 8). One helper detrends, windows and transforms a segment, with the
length that was asked for, for all four functions; one gives the scale (1 / (fs sum w^2) for "density",
1 / (sum w)^2 for "spectrum", twice for the bins with a negative frequency), and one the frequencies, the Nyquist
frequency included. Detrending is `detrend`, which finding 127 fixed. The times count from the signal's start. A signal
shorter than a segment is an error. `estimate_frequency_response` takes all its spectra from the same segments and
window, and H2 has the right phase. Checked as `scirs2_signal_fix::spectral::legacy::periodogram`, `stft` and
`spectrogram` on all 255 points of `periodogram` and `welch` on the 24 of `welch` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)):
all pass, worst 2.3e-16 (the release: 221 of the 221 with a window it knows, and 24 of 24).

Off-grid (scratch scans against SciPy, judged at 1e-13 of the largest value that the data allow): 3,000 random signals for
`periodogram` and `welch` (`default_rng(14302)`: windows, sizes, zero-padding, sampling frequencies, both scalings, all
kinds of detrending), 1,500 for `stft` and `spectrogram` (`default_rng(14303)`), and 300 pairs of signals for
`estimate_frequency_response` (`default_rng(14307)`, at 1e-10): the release is wrong at all 4,800 (158 of the last 300 are
panics), the fix at none (worst 1.8e-15, and 5e-15 for the last). 24 signals of up to 160,000
samples with an offset of up to 1e12 (`default_rng(14304)`), against exact fractions: the mean that is left is above 1e-13 of the
data's size at 5 in the release (up to 8.4e-13), at none in the fix (up to 1.8e-15).

**A choice made here:** the windows stay symmetric, where SciPy's are periodic by default, and `stft` stays unscaled:
both are conventions. The fix crate has no copy of `estimate_frequency_response`; the patch has a unit test for it.

## Notes

- Root causes (`src/spectral/legacy.rs`): the scale has a factor 1 / n too many (`x_f64.len()` at the periodogram's step 5,
  `nperseg_val` in `welch` and `spectrogram`) and no factor 2 for the one-sided spectrum. `scirs2_fft::fft(&padded, None)` pads to
  a power of two, the cause of finding 091 too, while the frequencies are those of `nfft`. `n_half` is
  `nfft / 2` for an even length, one bin short; `stft` keeps that bin, but `fftfreq` calls it -1/2. The center
  of segment i is counted from the start of the padding. `apply_detrend` is a copy of the `detrend` before finding 127's
  fix, with a left-to-right mean. `(len - noverlap) / step` underflows for a signal shorter than `noverlap`: a
  panic, or zeros where overflow is not checked.
- The crate contradicts itself: `compute_reference_periodogram` in `spectral_scipy_validation_v2` has the right scale
  and all bins ("SciPy normalization"), and is only compared by correlation, which a factor does not
  change. `src/sysid/frequency_response.rs` indexes `welch`'s result up to the Nyquist bin, hence the panic.
- Datasets: `periodogram` and `welch` (part 83). The latter has welch-sde's conventions (two-sided, no Nyquist bin); the check
  halves the bins from 1 on and leaves out the last (`two_sided_welch`).
- Arbiter route (checklist step 2): the datasets' (`test_periodogram_matches_the_autocorrelation_route`), and
  `test_scirs2_signal_findings_254_to_256_fail_rule_c` for the example. Second opinion (step 3): SciPy, in the table and the scans.
- The rows `welch` and `periodogram` of the gap map are scored by welch-sde (094) and scirs2-stats (128); scirs2-signal is a further
  match there ("partial"), so no score changes.
- The other files that call the FFT without a length: finding 091, "The other files".
- `spectral::legacy::get_window_simd_ultra` returned NaN for one sample of a Hann, Hamming, Blackman or Kaiser window (0 / 0). It is 1 in the
  patch since part 146. For the lengths 1 to 139 and 60 random ones up to 5,000 its single-precision values are within 1.7e-6 of NumPy's windows, before and after.
