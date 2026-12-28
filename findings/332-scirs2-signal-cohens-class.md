# 332: scirs2-signal's choi_williams and cohens_class do not follow their definitions

- **Crate / version:** scirs2-signal 0.6.6 (`time_frequency::choi_williams`; `time_frequency::cohens_class` with `kernel_wigner_ville`)
- **Severity:** high (silently wrong: the kernel of the Wigner-Ville distribution gives another distribution)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150). **Not fixed:** question 29.
- **Affected inputs:** every signal, and every sigma that was tried (0.1 to 1,000).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_signal::time_frequency::{choi_williams, cohens_class, kernel_wigner_ville, wigner_ville};
use std::f64::consts::PI;
fn main() {
    // Two tones, at 10 Hz and 22 Hz of 64 Hz; the cross term is at 16 Hz
    let x: Vec<f64> = (0..64).map(|k| (2.0 * PI * 10.0 * k as f64 / 64.0).cos() + (2.0 * PI * 22.0 * k as f64 / 64.0).cos()).collect();
    let w = wigner_ville(&x, None, Some(64.0)).unwrap();
    let c = cohens_class(&x, kernel_wigner_ville, None, Some(64.0)).unwrap();
    let bin = |hz: f64| w.freq_axis.iter().position(|f| (f - hz).abs() < 1e-9).unwrap();
    println!("t = 0.5 s, 10 Hz: {:.3} {:.3}", w.at(32, bin(10.0)).unwrap(), c.at(32, bin(10.0)).unwrap());
    // How large is the cross term against the tone, over the middle of the signal?
    let rms = |d: &scirs2_signal::time_frequency::TfDistribution, hz: f64| ((24..40).map(|t| d.at(t, bin(hz)).unwrap().powi(2)).sum::<f64>() / 16.0).sqrt();
    println!("cross / tone: Wigner-Ville {:.3}", rms(&w, 16.0) / rms(&w, 10.0));
    for sigma in [0.1, 1.0, 10.0, 1000.0] {
        let d = choi_williams(&x, sigma, None, Some(64.0)).unwrap();
        println!("sigma {sigma}: {:.3}, tone {:.3}", rms(&d, 16.0) / rms(&d, 10.0), rms(&d, 10.0));
    }
}
```

Output:

```text
t = 0.5 s, 10 Hz: -4.000 -15.211
cross / tone: Wigner-Ville 1.810
sigma 0.1: 1.067, tone 2.276
sigma 1: 1.422, tone 1.691
sigma 10: 1.554, tone 2.966
sigma 1000: 0.726, tone 383.635
```

## Expected

Two tones of 10 and 22 Hz for one second at 64 Hz. The cross term, halfway between them, is what the method of Choi and Williams is for.

| Quantity | Crate | By the definition |
|---|---|---|
| `cohens_class` with a kernel of 1, at 0.5 s and 10 Hz | -15.211 | -4.000, which `wigner_ville` gives (finding 257): with a kernel of 1, Cohen's class is the Wigner-Ville distribution |
| cross term / tone, sigma = 0.1 | 1.067 | smallest of all: a small sigma smooths most |
| cross term / tone, sigma = 1000 | 0.726 | near 1.810, that of `wigner_ville`: a large sigma does not smooth |

The kernel is exp(-xi^2 tau^2 / sigma) (H. I. Choi and W. J. Williams, IEEE Trans. ASSP 37 (1989), 862-871), which is exp(-mu^2 sigma / (4 tau^2)) / sqrt(4 pi tau^2 / sigma) as weights over the time shift mu. SciPy has neither function.

## Fix

None yet. The held patch leaves both as they are, because two choices are open (question 29 in `docs/status.md`):

1. In which units `cohens_class` passes (xi, tau) to the caller's kernel. The crate's Choi-Williams kernel is the paper's for radians and one lag convention, its Born-Jordan kernel for cycles and another. The documentation says "both in sample units", which doesn't fit a frequency.
2. Whether `choi_williams` uses the paper's sum over all shifts, or weights that add up to 1 over the shifts that the signal has room for. They differ for large sigma and near the ends.

## Notes

- Root cause (`src/time_frequency.rs`): the kernel in the frequency shift xi is applied as if xi were a time shift, without the Fourier transform between the two. The documentation of `choi_williams` also says that a larger sigma smooths more.
- No dataset yet: a reference needs the two choices. The check crate does not list the two functions as verified.
- Arbiter route (checklist step 2): for the row with a kernel of 1, that of the dataset for `wigner_ville` (finding 257). The other rows are limits of the paper's formula.
