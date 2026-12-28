# 258: scirs2-signal Wiener filter and spectral subtraction leave the noise in

- **Crate / version:** scirs2-signal 0.6.6 (`wiener::{wiener_filter, wiener_filter_freq, iterative_wiener_filter,
  spectral_subtraction}`, and `denoise_enhanced::denoise_wiener_1d` with a constant noise power)
- **Severity:** high (silently wrong: the filter returns almost exactly its input)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 146 while fixing finding 091 in the same functions). **Fixed** in the held patch (part 150).
- **Affected inputs:** every signal; the longer it is, the less is filtered.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_signal::wiener::{spectral_subtraction, wiener_filter};
fn main() {
    // Every bin of [1, 1, 1, -1] has the power 4, as noise of variance 1 has on average for 4 samples
    let x = Array1::from(vec![1.0, 1.0, 1.0, -1.0]);
    println!("{:?}", wiener_filter(&x, Some(1.0), None).unwrap().to_vec());
    // 1,024 random signs: noise of variance 1 and nothing else
    let mut state = 1u32;
    let x: Array1<f64> = (0..1024)
        .map(|_| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            if state >> 31 == 1 { 1.0 } else { -1.0 }
        })
        .collect();
    let left = |y: Array1<f64>| y.mapv(|v| v * v).sum() / 1024.0;
    println!("wiener_filter leaves {:.4}", left(wiener_filter(&x, Some(1.0), None).unwrap()));
    println!("spectral_subtraction leaves {:.4}", left(spectral_subtraction(&x, None, None, None).unwrap()));
}
```

Output:

```text
[0.799999999984, 0.799999999984, 0.799999999984, -0.799999999984]
wiener_filter leaves 0.9981
spectral_subtraction leaves 1.0000
```

## Expected

`noise_power` is documented as "Estimated noise power (variance)" and the gain as |S|^2 / (|S|^2 + |N|^2). Noise of variance v has the power n v in each of the n bins on average
(Parseval), so |N|^2 = n v.

| Input | Crate | mpmath | SciPy |
|---|---|---|---|
| `wiener_filter([1, 1, 1, -1], Some(1.0), None)` | [0.8, 0.8, 0.8, -0.8] | [0.5, 0.5, 0.5, -0.5] | the definition on NumPy's transforms agrees |

Of the 1,024 random signs, which are noise and nothing else, `wiener_filter` keeps 99.8% of the power; told 1,024 times the variance, it keeps 37.9%.

## Fix

In `fixes/scirs2-signal/`, copied in `crates/scirs2-signal-fix` (part 150). One scale for all: noise of the variance v in each sample has
the power n v in a bin. **The definition** is the Wiener filter S / (S + N) in the iteration of J. S. Lim and A. V. Oppenheim, "Enhancement and
bandwidth compression of noisy speech", Proc. IEEE 67 (1979), 1586-1604, section III-B: every iteration filters the noisy signal, with S from the last estimate, and
the first S is |X|^2, which is the gain that the crate documents.

- `noise_power` is the variance, as documented. `prior_snr` is the ratio of the signal's power to the noise's, so v is the mean square of the noisy signal over
  1 + `prior_snr`; it counts where `noise_power` is not given. (The release multiplies the noise by it.)
- `iterative_wiener_filter` filters the noisy signal every time. (The release filters its own result again, which goes to 0 with more iterations.)
- `spectral_subtraction`: a given noise spectrum is |N_k|^2, on the scale of |X_k|^2, as before; the estimate from the first m samples is multiplied by n / m
  (the same paper, eq. 6).
- **Without a noise power** the noise is estimated from the median power of the bins over ln 2 (the median of an exponential distribution; B. Allen et al., Phys. Rev. D 85
  (2012), 122006). The release's estimate, the median absolute deviation of the samples, takes the signal for noise as soon as it is stronger; with the right
  scale it would have made strong signals worse than they were, and in `psd_wiener_filter`, which had the right scale already, it did.

Rejected: S = max(|X|^2 - N, 0), which takes out more noise but is not the gain that the crate documents; `prior_snr` as the same ratio in every bin
(P. Scalart and J. Filho 1996), a constant gain that filters nothing; the noise spectrum of `spectral_subtraction` as a density (|N_k|^2 / n), which
would have changed calls that are right.

| Function | Dataset | Release wrong | Fix wrong |
|---|---|---|---|
| `wiener::wiener_filter` | `wiener_filter`, one pass with a variance | 39 of 39 | 0 |
| `wiener::wiener_filter_freq` | `wiener_filter`, one pass | 75 of 78 | 0 |
| `wiener::wiener_filter_freq` | `wiener_spectrum`, beyond the 54 of finding 091 | 50 of 110 | 0 |
| `wiener::iterative_wiener_filter` | `wiener_filter` | 156 of 156 | 0 |
| `denoise_enhanced::denoise_wiener_1d` | `wiener_filter`, lengths that are powers of two | 16 of 19 | 0 |
| `wiener::spectral_subtraction` | `spectral_subtraction` | 24 of 24 | 0 |

Off-grid (scratch scans, splitmix64, seeds 14605, 15001 and 15010): 300 signals of pure noise, 256 to 4,096 samples, variance 0.01 to 100: `wiener_filter`, told the variance, leaves at least 99.1% of the power in the release and
35% to 42% with the fix; `spectral_subtraction` with its own estimate 49% to 99.99% and 34% to 66%. 500 random signals of up to 64 samples, sizes 1e-8 to 1e8, in up to four iterations and 83 of 80 to 200 samples through
`spectral_subtraction`, against mpmath: the release wrong at all, the fix at none (worst 2.2e-16 of the scale). The same 300 noises with a tone: the error after filtering, over the noise's power, by geometric
mean: `wiener_filter` told the variance 1.00 to 0.47, with its own estimate 0.91 to 0.44, `iterative_wiener_filter` with five iterations 0.85 to 0.22, `psd_wiener_filter` 6.5 to 0.33, `spectral_subtraction` 8.5 to 0.58.

**What stays:** `spectral_subtraction` without a noise spectrum takes the first 5% of the samples for noise; a signal that is there from the start is partly subtracted, more than
before. The estimate from the median is too high for a signal that fills more than half of the frequencies. `wiener_filter_time` and `wiener_filter_2d`, which work
on local windows, keep the median absolute deviation.

## Notes

- Root cause (`src/wiener.rs`): `wiener_filter_freq` adds `noise_power` to |X_k|^2, which grows with n. `spectral_subtraction` divides the power spectrum of its noise segment by n, but
  not the |X_k|^2 that it takes it from; the segment (5% of the signal, at most 100 samples) is shorter as well, which nothing accounts for. `psd_wiener_filter` divides both by n and is consistent.
- `denoise_enhanced::denoise_wiener_1d` has the same mix with `WienerNoiseEstimation::Constant`; its two other estimates are on the right scale (one of them from the wrong bins, finding 323).
- Arbiter route (checklist step 2): the dataset `wiener_spectrum` with the noise 4, compared with a direct DFT in `test_scirs2_signal_findings_257_to_260`; the new datasets by
  `test_wiener_filter_matches_the_convolution_route` and `test_spectral_subtraction_matches_the_convolution_route`.
- `wiener_spectrum` states the noise per bin. Until part 150 the check passed that number on as `noise_power`, so that the dataset judged the transforms alone (finding 091); it divides by the
  length now, as the documentation asks. No row in the gap map.
