# 128: scirs2-stats periodogram halves the last frequency bin for every odd length

- **Crate / version:** scirs2-stats 0.6.6 (`spectral_density::periodogram`)
- **Severity:** high (the last bin is exactly half its true value for every odd-length input)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every odd input length (161 of 161 random odd lengths); even lengths are right (within 3.5e-15).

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

## Notes

- Root cause: `src/spectral_density.rs:203` doubles bin k only when `k > 0 && k < n_out - 1`,
  which always skips the last bin. That is right only when n is even (the Nyquist bin). The same
  `dft_to_psd` serves `welch` (line 346), so odd segment lengths there probably have the same
  halved bin (not checked).
- Off-grid (part 63d scratch scan, Python `random.Random(64)`, n uniform in [4, 300], normal
  data, rectangular window, mean removed, 300 arrays): every odd n (161) has its last bin at
  0.5 times the true value, all other bins within 1e-13; 0 of 139 even n are beyond 1e-13.
- Gap-map row `scipy.signal.periodogram` (`docs/gap-map/spot-checks.csv`).
