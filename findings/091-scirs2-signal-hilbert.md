# 091: scirs2-signal hilbert is wrong for every input length that is not a power of two

- **Crate / version:** scirs2-signal 0.6.6 (`hilbert::hilbert`), through scirs2-fft 0.6.6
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

Milestone 12, part 112 (2026-12-24): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol_filter-and-resamp.patch), held,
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

The same calls without a length, `fft(.., None)` and `ifft(.., None)`, are in 16
other files of scirs2-signal (the Wiener filter, higher-order
spectra, the constant-Q transform, streaming filters, ...). They are not checked here;
where the length is already a power of two they do no harm.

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
