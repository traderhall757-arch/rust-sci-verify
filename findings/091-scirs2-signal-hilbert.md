# 091: scirs2-signal hilbert is wrong for every input length that is not a power of two

- **Crate / version:** scirs2-signal 0.6.6 (`hilbert::hilbert`), through scirs2-fft 0.6.6
- **Severity:** high (silently wrong analytic signal, error 0.675 relative at length 3)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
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
| [1, 2, 3, 4, 5] | [1.2714-1.3107i, 1.6982-1.4874i, 2.9357-1.8536i, 4.6124-0.4268i, 3.9786+2.3107i] | [1+1.7013016167040798i, 2-1.3763819204711736i, 3-0.6498393924658127i, 4-1.3763819204711734i, 5+1.70130161670408i] | agrees |

mpmath: the analytic signal from a direct DFT in `mpmath` (sum of x_k e^{-2 pi i jk/n},
spectrum doubled for positive frequencies, inverse DFT) at 50 and 100 digits. The real part
of the analytic signal must equal the input; the crate's does not.

## Notes

- Root cause: scirs2-fft `src/fft/algorithms.rs:171` (`fft`) and `:284` (`ifft`) use
  `next_power_of_two()` as the default size, so `fft(x, None)` zero-pads x and `ifft`
  truncates the result (`:359`); scirs2-signal `src/hilbert.rs:98` and `:146` call them
  with `None`, so the spectrum has the wrong length and the wrong bins.
- Off-grid (scratch scan, `default_rng(7)`): random inputs of every length from 1 to 300:
  all 291 lengths that are not powers of two fail, the 9 powers of two pass.
- Gap-map row `scipy.signal.hilbert`.
