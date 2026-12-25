# 258: scirs2-signal Wiener filter and spectral subtraction leave the noise in

- **Crate / version:** scirs2-signal 0.6.6 (`wiener::{wiener_filter, wiener_filter_freq, iterative_wiener_filter,
  spectral_subtraction}`)
- **Severity:** high (silently wrong: the filter returns almost exactly its input)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 146 while fixing finding 091 in the same functions). **Not fixed;** planned for part 150.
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

None yet. The factor n is one word in `wiener_filter_freq`, but it cannot be judged alone: `prior_snr` ("Prior ratio of signal power to noise power") multiplies the noise power, so a
cleaner signal is filtered more, and `iterative_wiener_filter` passes such a ratio on; and it is not said on which scale `spectral_subtraction` takes a noise spectrum. All three need one
consistent definition, which is a part of its own. The patch for finding 091 leaves these scales as they are, so the filters are now the ones that the code describes, for every length, and still
weak ones.

Off-grid (scratch scan, splitmix64, seed 14605): 300 signals of pure noise, 256 to 4,096 samples, variance 0.01 to 100: `wiener_filter`, told the variance, leaves at least 99.1% of the power, told n times
the variance at most 44%; `spectral_subtraction` with its own estimate leaves at least 99.96%.

## Notes

- Root cause (`src/wiener.rs`): `wiener_filter_freq` adds `noise_power` to |X_k|^2, which grows with n. `spectral_subtraction` divides the power spectrum of its noise segment by n, but
  not the |X_k|^2 that it takes it from; the segment (5% of the signal, at most 100 samples) is shorter as well, which nothing accounts for. `psd_wiener_filter` divides both by n and is consistent.
- `denoise_enhanced::denoise_wiener_1d` has the same mix with `WienerNoiseEstimation::Constant`; its two other estimates are on the right scale.
- Arbiter route (checklist step 2): the dataset `wiener_spectrum` with the noise 4, compared with a direct DFT in `test_scirs2_signal_findings_257_to_260`.
- That dataset states the noise per bin, so it judges the transforms (finding 091) and not this scale. No row in the gap map.
