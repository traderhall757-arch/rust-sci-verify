# 091: scirs2-signal hilbert is wrong for every input length that is not a power of two

- **Crate / version:** scirs2-signal 0.6.6 (`hilbert::hilbert`), through scirs2-fft 0.6.6; since part 146 also
  `wiener::{wiener_filter, wiener_filter_freq, iterative_wiener_filter, spectral_subtraction, psd_wiener_filter}`,
  `time_frequency::{instantaneous_amplitude, instantaneous_frequency}` and the five distributions of `time_frequency`,
  which make the same call (see "The other files")
- **Severity:** high (silently wrong analytic signal: errors up to 0.67 of max(|r|, s) on the
  dataset, 0.63 at the impulse of length 3)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 82 added the `hilbert` dataset and its tested mpmath route; drafted in the part 63 spot check, 2026-12-11)
- **Affected inputs:** every length that is not a power of two; powers of two are correct
  (worst 1.1e-15).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// (scirs2-fft 0.6.6 with default-features = false, features = ["oxifft"] builds offline)
fn main() {
    println!("{:?}", scirs2_signal::hilbert::hilbert(&[1.0f64, 0.0, 0.0]).unwrap());
    println!("{:?}", scirs2_fft::fft(&[1.0f64, 0.0, 0.0], None).unwrap()); // 4 values, not 3
}
```

## Expected

| Input | Crate | True value (mpmath DFT) | SciPy `hilbert` |
|---|---|---|---|
| [1, 0, 0] | [0.75, 0.25+0.5i, -0.25] | [1, 0.5773502691896257i, -0.5773502691896257i] | agrees with mpmath |
| [1, 2, 3, 4, 5] | [1.2714-1.3107i, 1.6982-1.4874i, 2.9357-1.8536i, 4.6124-0.4268i, 3.9786+2.3107i] | [1+1.7013016167040798i, 2-1.3763819204711736i, 3-0.6498393924658127i, 4-1.3763819204711736i, 5+1.7013016167040798i] | agrees within the tolerance |

True values: the dataset's mpmath route (below), correctly rounded at 50 and 100 digits; they
equal the direct mpmath DFT (sum of x_k e^{-2 pi i jk/n}, spectrum doubled for positive
frequencies, inverse DFT). The draft's table had the last digits of elements 3 and 4 from a
double evaluation (-1.3763819204711734 and 1.70130161670408); the true values are symmetric,
as `test_hilbert_finding_091_values` checks. The real part of the analytic signal must equal
the input; the crate's does not.

## Fix

Milestone 12, part 112 (2026-12-24): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held,
not submitted (rule 8). `hilbert` gives `fft` and `ifft` the length of the signal
(`Some(n)`). The fault is fixed in scirs2-signal, the caller, and not in
scirs2-fft: other callers may rely on that crate's default length (the next power
of two), and with the length given the result does not depend on it. Fixed in full: checked as `scirs2_signal_fix::hilbert::hilbert` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)),
all 157 points pass (104 failed), worst 1.0e-15. `envelope`,
`instantaneous_frequency` and `instantaneous_phase` call `hilbert` and change with it.

Off-grid (scratch scan, numpy `default_rng(11201)`), compared with SciPy: 1,500
random signals, five of every length from 1 to 300: the release is wrong at
1,455 (every length that is not a power of two), the fix at none (worst 4.8e-16
of max(|r|, sum |x|)), with the release's bits at the other 45. Thirteen longer
signals up to 131,071 samples, primes among them: the fix is within 2.2e-15 of
the largest |r|; the release is right at 1,024 and 65,536 only.

## The other files (part 146)

15 other files of scirs2-signal 0.6.6 call a transform without a length, 32 calls in all. What `None` means depends on the
function: `fft` and `ifft` take the next power of two, `rfft` the length of its input (scirs2-fft `src/rfft.rs`; the same bits as
with the length for 600 random signals of the lengths 1 to 600).

| File | Reaches a user? | What was done |
|---|---|---|
| `wiener.rs` | **yes**, `fft` and `ifft` of the signal: every length that is not a power of two | fixed |
| `time_frequency.rs` | **yes**, its own analytic signal: every length that is not a power of two | fixed |
| `cqt.rs` | only `inverse_constant_q_transform` with a kernel made by hand; the crate's kernels are a power of two long | that call fixed, the other three left |
| `deep_filter.rs` | no: `ola_convolve_same` picks a power of two | left |
| `denoise_enhanced/algorithms.rs` | no: `denoise_wiener_1d` pads the signal to a power of two itself, on purpose ("for efficient FFT") | left |
| `higher_order.rs` | no: only the "indirect" estimate has the call, and no public function can select it | left |
| `filter/parallel/adaptive.rs`, `gpu/batched_stft.rs`, `gpu/batched_welch.rs`, `gpu/matched_filter_bank.rs`, `streaming/online_stft.rs`, `streaming/overlap_save.rs`, `streaming/stft.rs`, `streaming/ws78_block_filter.rs`, `streaming/ws78_online_stft.rs` | no: `rfft` only | left |

**What was wrong.** `spectral_subtraction` and `psd_wiener_filter` take the bins 0 to n / 2 and mirror them as if the transform had the
length n, so for 5 samples a filter that should change nothing (no noise) moves [-9, 6, 2, -2, -6] by up to 2.46. They also left the last bin without its mirror image for
odd lengths, which only shows with the right length. `wiener_filter_freq` filters the padded signal, which is another filter: up to 0.049 of sum |x_k| off.
`instantaneous_amplitude` of cos(2 pi k / 3) for 3 samples is 0.79 (true 1). It also squares the two parts, so
it is infinite above about 1e154 and 0 below about 1e-162, at every length.

**The fix**, in the same patch: the length is given, the mirror image is taken for every bin that has one, and the amplitude is the modulus without squares. Checked on two new datasets:

| Function | Dataset | Release wrong | Fix wrong |
|---|---|---|---|
| `time_frequency::instantaneous_amplitude` | `envelope` | 80 of 104 (8 of them only by the squares) | 0 |
| `wiener::wiener_filter_freq` | `wiener_spectrum` | 54 of 110 (since part 150 another 50 for finding 258) | 0 |
| `wiener::psd_wiener_filter` | `wiener_spectrum` | 72 of 110 | 0 |
| `wiener::spectral_subtraction` | `wiener_spectrum`, noise 0.25 | 36 of 55 | 0 |

`wiener_spectrum` is the Wiener filter by its definition, the gain |X_k|^2 / (|X_k|^2 + noise) in every bin. SciPy has no such function
(`scipy.signal.wiener` works on local means), so its column is the definition on NumPy's transforms. Arbiter routes: `test_envelope_matches_the_direct_dft_route` and
`test_wiener_spectrum_matches_the_direct_dft_route`.

Off-grid (scratch scans, `default_rng(14601)` and `default_rng(14602)`), against SciPy or the definition on NumPy's transforms, lengths 3 to 3,000,
judged at 1e-13 of sum |x_k| or, for the frequencies, of what the phase allows: the release is wrong at 1,642, 1,661 and 1,663 of 2,000 signals each for the three filters, 1,849 of 2,000
amplitudes (half of them scaled by 2^900 or 2^-900) and 832 of 1,000 `instantaneous_frequency`; the fix at none (worst 3.6e-16). At the powers of two the fix has the release's bits, but for the last digit of an amplitude.

The two streaming short-time transforms, the overlap-save filters and the others in the last row were read, not compared with a reference.

## Notes

- Root cause: scirs2-fft `src/fft/algorithms.rs:171` (`fft`) and `:284` (`ifft`) use
  `next_power_of_two()` as the default size, so `fft(x, None)` zero-pads x and `ifft`
  truncates the result (`:359`); scirs2-signal `src/hilbert.rs:98` and `:146` call them
  with `None`, so the spectrum has the wrong length and the wrong bins.
- Off-grid (scratch scan, `default_rng(7)`): random inputs of every length from 1 to 300:
  all 291 lengths that are not powers of two fail, the 9 powers of two pass.
- Gap-map row `scipy.signal.hilbert`.

## Dataset (part 82)

`reference/data/hilbert.jsonl`: 157 points, lengths 1 to 17, 32, 33 and 64, eight signals per
length (an impulse, the ramp 1..n, the alternating signal, a constant, whole numbers, decimals,
and the decimals times 2^996 and 2^-1000), judged under rule C with the complex modulus,
tolerance 1e-13 and the scale s = sum_k |x_k| for every element (header). The crate is wrong
at 104 points, every signal at every length that is not a power of two (3, 5, 6, 7, 9 to 15,
17 and 33), all listed in `crates/check-scirs2-signal/src/expected.rs`; it passes all 53
points at lengths 1, 2, 4, 8, 16, 32 and 64 (powers of two, where the padding does nothing).

Arbiter route (checklist step 2): the dataset computes the imaginary part as a circular
convolution with the closed-form discrete Hilbert kernel (Lagrange's sum of sines) on exact
differences of the inputs, so exact zeros stay exact. In `reference/tests/test_functions.py`,
`test_hilbert_matches_the_direct_dft_route` compares it with the direct DFT route above on
every grid signal and on random signals of every length from 1 to 40 and 63 to 65 (agreement
to 1e-40 of sum |x_k| at 50 digits), and `test_hilbert_kernel_matches_the_sum_of_sines`
checks the kernel against the plain sum for n up to 40. Second opinion (step 3): SciPy agrees
within the tolerance at every point (`test_hilbert_scipy_agrees_at_every_point`; worst 2.0
2^-53 of max(|r|, s)).
