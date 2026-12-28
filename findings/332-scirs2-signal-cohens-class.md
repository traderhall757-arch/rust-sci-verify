# 332: scirs2-signal's choi_williams and cohens_class do not follow their definitions

- **Crate / version:** scirs2-signal 0.6.6 (`time_frequency::choi_williams`; `time_frequency::cohens_class`, also with the crate's own `kernel_wigner_ville` and `kernel_born_jordan`)
- **Severity:** high (silently wrong: the kernel of the Wigner-Ville distribution gives another distribution, 18 times as large in the example)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found and fixed in part 150)
- **Affected inputs:** every signal of three or more samples, with every kernel and sigma; `cohens_class` also for two samples. 38 of the 42 points of
  the datasets `choi_williams` (20 of 24) and `cohens_class` (18 of 18). The other four have two samples, which leave no lag to smooth.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_signal::time_frequency::{choi_williams, cohens_class, kernel_wigner_ville, wigner_ville, TfDistribution};
use std::f64::consts::PI;
fn main() {
    // Two tones, at 10 Hz and 22 Hz of 64 Hz, for one second; their cross term is at 16 Hz
    let tone = |hz: f64, k: i32| (2.0 * PI * hz * f64::from(k) / 64.0).cos();
    let x: Vec<f64> = (0..64).map(|k| tone(10.0, k) + tone(22.0, k)).collect();
    // The bin 2 k of the 64 is at k Hz (the release says 2 k Hz, finding 257)
    let at = |d: &TfDistribution, hz: usize, t: usize| d.at(t, 2 * hz).unwrap();
    let w = wigner_ville(&x, None, Some(64.0)).unwrap();
    let c = cohens_class(&x, kernel_wigner_ville, None, Some(64.0)).unwrap();
    println!("t = 0.5 s, 10 Hz: {:.3} {:.3}", at(&w, 10, 32), at(&c, 10, 32));
    // The cross term and the tone, over the middle quarter of the second
    let rms = |d: &TfDistribution, hz| ((24..40).map(|t| at(d, hz, t).powi(2)).sum::<f64>() / 16.0).sqrt();
    println!("Wigner-Ville: {:.3} {:.3}", rms(&w, 16), rms(&w, 10));
    for sigma in [0.1, 1.0, 10.0, 1000.0] {
        let d = choi_williams(&x, sigma, None, Some(64.0)).unwrap();
        println!("sigma {sigma}: {:.3} {:.3}", rms(&d, 16), rms(&d, 10));
    }
}
```

Output:

```text
t = 0.5 s, 10 Hz: 60.000 1077.209
Wigner-Ville: 79.465 56.180
sigma 0.1: 3.100 2.935
sigma 1: 5.225 4.234
sigma 10: 10.895 12.890
sigma 1000: 137.831 880.626
```

## Expected

The cross term of two tones, halfway between them, is what the method of Choi and Williams is for: it takes the cross term out and leaves the tones. SciPy has neither function.

| Quantity | Crate | mpmath (true value) |
|---|---|---|
| `cohens_class` with a kernel of 1, at 0.5 s and 10 Hz | 1077.209 | 60, which is `wigner_ville`'s: with a kernel of 1, Cohen's class is the Wigner-Ville distribution |
| cross term and tone, sigma = 0.1 | 3.100, 2.935 | 3.136, 56.235 |
| cross term and tone, sigma = 1 | 5.225, 4.234 | 3.147, 56.221 |
| cross term and tone, sigma = 10 | 10.895, 12.890 | 4.658, 56.199 |
| cross term and tone, sigma = 1000 | 137.831, 880.626 | 35.432, 55.893 |

**The definition** (owner, 2026-12-28, question 29: "Radians"): the class of L. Cohen, Proc. IEEE 77 (1989), 941-981, whose kernel phi(xi, tau) multiplies the ambiguity
function of the analytic signal. The frequency shift xi is in radians per sample and the lag tau in samples, the distance of the two samples that are multiplied. Then the paper's
kernels are 1 (Wigner), sin(xi tau / 2) / (xi tau / 2) (Born and Jordan) and exp(-xi^2 tau^2 / sigma) (H. I. Choi and W. J. Williams, IEEE Trans. ASSP 37 (1989), 862-871).

- `cohens_class`: the integral over xi is a sum over a grid from -pi to pi, with 8 times as many steps as the signal has samples (rounded up to a power of two), and the signal is 0 beyond its ends. Compared with a much finer grid, the largest difference over
  the largest value, for random signals of 32, 64 and 128 samples: 2e-7 to 6e-6 for Born-Jordan, below 1e-6 for Choi-Williams with sigma from 1 to 100, and 4e-3 for sigma = 0.1, whose kernel is narrower than the grid at long lags.
- `choi_williams`: the same kernel as weights over time, exp(-mu^2 sigma / (4 tau^2)) for the shift mu, made to add up to 1 over the times at which the signal has both samples. So there is no grid, a
  steady tone has the values of the Wigner-Ville distribution up to the ends, and a large sigma gives the Wigner-Ville distribution. Next to the ends, and for long lags, the two functions differ for this reason.

**Rejected:** cycles per sample, the usual form in textbooks: the crate's Choi-Williams kernel would need a factor of 4 pi^2, so callers with their own sigma would get another distribution. The paper's sum without the factor that makes the weights add up to 1: for a
large sigma it grows with the square root of sigma at short lags, because the weights are then narrower than a sample.

## Fix

Part 150 (2026-12-28), in [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not submitted (rule 8). `cohens_class` goes through the
ambiguity function, `choi_williams` weights the products in time, and both share the last transform. `kernel_born_jordan` was sin(pi xi tau) / (pi xi tau), its form for cycles, and is sin(xi tau / 2) / (xi tau / 2) now. The Choi-Williams kernel stays as it was.
All 42 points pass in both functions (worst error below 1e-15 of the scale).

Off the grid (scratch scan, `default_rng(15102)`): 800 random signals of 2 to 40 samples with 2 to 80 bins, sigma from 0.01 to 1,000 and four kernels, compared with mpmath: the release is wrong at 787, the fix at none (worst 4.5e-15).

Speed (release build, before and after): `choi_williams` 0.07 and 0.09 ms for 64 samples, 1.0 and 3.3 for 256, 16 and 161 for 1,000; `cohens_class` with `kernel_wigner_ville` 0.1 and 0.3, 1.6 and 7.1, 28 and 235. The release adds up only a few shifts for each lag.

## Notes

- Root cause (`src/time_frequency.rs`): the kernel in the frequency shift xi is applied as if xi were a shift in time, without the Fourier transform between the two, and `cohens_class` stops after 20 shifts. The documentation of `choi_williams` also said that a larger sigma smooths more; it smooths less.
- Until part 150's third pull request this finding compared the bins that the release calls 10 and 16 Hz, which are at 5 and 8 Hz (finding 257). The verdict was right, the numbers were not those of the tones.
- `cohens_class` calls the kernel with tau of 0 or more only; a negative lag stands for kernel(-xi, tau), as it must for a real distribution. `kernel_choi_williams_factory` returns a closure, which `cohens_class` can't take (it wants a function pointer): write `|xi, tau| kernel_choi_williams_factory(1.0)(xi, tau)`.
- Arbiter route (checklist step 2): `test_cohens_class_with_the_kernel_1_is_the_wigner_ville_distribution` (the plain sum), `test_distributions_with_a_kernel_have_its_weights_over_time` (the closed forms of the integrals over xi) and
  `test_choi_williams_of_a_steady_tone_is_its_wigner_ville_distribution`; the table above is in `test_scirs2_signal_finding_332`.
