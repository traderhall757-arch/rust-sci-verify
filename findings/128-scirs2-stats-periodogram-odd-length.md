# 128: scirs2-stats periodogram halves the last frequency bin for every odd length

- **Crate / version:** scirs2-stats 0.6.6 (`spectral_density::periodogram`)
- **Severity:** high (the last bin is exactly half its true value for every odd-length input)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 83 added the `periodogram` dataset and its tested mpmath route; drafted in the part 63d spot check, 2026-12-11)
- **Affected inputs:** every odd input length (161 of 161 random odd lengths); even lengths are right (within 3.5e-15).
  On the `periodogram` dataset (part 83): all 120 points of odd length (5, 7, 9, 11, 13, 15,
  17 and 33; every window, mean removed or kept, also at an offset of 1e6) fail at the last bin
  only, listed in `crates/check-scirs2-stats/src/expected.rs`; all 135 points of even length
  pass. Worst error 0.25 of max(|r|, s), at the impulse of length 5 (boxcar, mean kept).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features && cargo add scirs2-core@=0.6.6
use scirs2_core::ndarray::Array1;
use scirs2_stats::spectral_density::{periodogram, Window};
fn main() {
    // x = [1, 0, 0, 0, 0] (n = 5, odd), no window, mean removed.
    let x = Array1::from_vec(vec![1.0, 0.0, 0.0, 0.0, 0.0]);
    let r = periodogram(&x.view(), Window::Rectangular, true).unwrap();
    println!("freqs = {:?}", r.frequencies.to_vec());
    println!("psd   = {:?}", r.psd.to_vec());
    let x = Array1::from_vec(vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    let r = periodogram(&x.view(), Window::Rectangular, true).unwrap();
    println!("n=6 psd = {:?}", r.psd.to_vec());
}
```

Output:

```text
freqs = [0.0, 0.2, 0.4]
psd   = [6.162975822039155e-34, 0.4, 0.2000000000000001]
n=6 psd = [4.622231866529366e-33, 0.33333333333333326, 0.33333333333333315, 0.16666666666666666]
```

## Expected

x - mean = [0.8, -0.2, -0.2, -0.2, -0.2], so |X_k|^2 = 1 for every k != 0 and the one-sided
density is 2/5 at k = 1 and k = 2: exactly [0, 0.4, 0.4]. For odd n there is no Nyquist bin,
so every bin but DC is doubled. For n = 6 the true values are [0, 1/3, 1/3, 1/6] (the Nyquist
bin is not doubled), which the crate gets right. SciPy 1.18.1 gives [0, 0.4, 0.4] and
[3.1e-33, 1/3, 1/3, 1/6]; a direct DFT in mpmath at 50 digits agrees with SciPy within 3.0e-15
on all 74 cases checked.

## Fix

Milestone 12, part 115 (2026-12-25): [the scirs2-stats patch](../fixes/scirs2-stats/0001-Fix-the-last-bin-of-the-one-sided-densities-for-odd-.patch),
held, not submitted (rule 8). Every bin but 0 and, for an even length n, n / 2 is doubled. Parts 129 and 130 add their fixes to this
patch. Fixed in full: checked as `scirs2_stats_fix::spectral_density::periodogram`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 255 points pass (120 failed), worst 1.9e-15.

**The same fault in three more functions**, confirmed in part 115 and fixed by the same patch: `welch` and `bartlett` for segments of odd
length, and `cross_spectral_density`, which has its own copy of the condition (its two densities and the cross
density). `coherence` and `spectral_granger_causality` are ratios in which the factor cancels.

Off-grid (scratch scan against SciPy, `default_rng(11505)`): 1,500 random pairs of signals of 8 to 199 samples, all six windows, random
segments and overlaps, at 1e-11 of the largest value: the release is wrong at 759 for `periodogram` (every odd length), 709 for `welch` and
for `cross_spectral_density`, and 665 for `bartlett`, the fix at none (worst 4.1e-14). For even lengths the fix gives the same bits, and
`coherence` does not change at any.

## Notes

- Root cause: `src/spectral_density.rs:203` doubles bin k only when `k > 0 && k < n_out - 1`,
  which always skips the last bin. That is right only when n is even (the Nyquist bin). The same
  `dft_to_psd` serves `welch` (line 346), and `cross_spectral_density` repeats the condition, so odd segment
  lengths there have the same halved bin (checked in part 115, "Fix").
- Off-grid (part 63d scratch scan, Python `random.Random(64)`, n uniform in [4, 300], normal
  data, rectangular window, mean removed, 300 arrays): every odd n (161) has its last bin at
  0.5 times the true value, all other bins within 1e-13; 0 of 139 even n are beyond 1e-13.
- Gap-map row `scipy.signal.periodogram` (`docs/gap-map/spot-checks.csv`; `scores.csv` basis
  `dataset here, crate wrong` since part 83).
- Dataset (part 83): `reference/data/periodogram.jsonl`, judged by array rule C with
  tolerance 1e-13 and the scale s = c (2 |X_k| + n 2^-53 A) A / sum w^2 (header). The scale's
  second term is the rounding level of X_k, so a factor of 2 in a bin is exposed wherever the
  bin is above that level: `test_periodogram_scale_exposes_a_halved_bin` checks that every
  odd-length grid point would fail with a halved last bin.
- Arbiter route (checklist step 2): the dataset sums each DFT bin directly at the working
  precision, exactly where the window value and the exponential are rational, so exact zeros
  stay exact. `test_periodogram_matches_the_autocorrelation_route` compares it with an
  independent route, |X_k|^2 as the cosine transform of the windowed signal's
  autocorrelation, on every grid point and on random signals of lengths 4 to 33 with every
  window (agreement to 1e-40 of (1 + sum |x|)^2 at 50 digits); `test_periodogram_exact_zeros_and_values`
  checks this finding's example, [0, 2/5, 2/5], exactly at 50 and 100 digits. Second opinion
  (step 3): SciPy agrees within the tolerance at every point
  (`test_periodogram_scipy_agrees_at_every_point`; worst 2.8 2^-53 of max(|r|, s) on the grid
  and on random signals up to length 300).
