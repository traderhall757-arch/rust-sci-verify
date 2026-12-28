# 322: scirs2-signal Wiener filters erase small signals

- **Crate / version:** scirs2-signal 0.6.6 (`wiener::{psd_wiener_filter, wiener_filter_2d, wiener_filter}`)
- **Severity:** high (silently wrong: zeros for a signal without any noise)
- **Status:** approved (Claude, checklist complete, 2026-12-28; found in part 150 while fixing finding 258 in the same file). **Fixed** in the held patch.
- **Affected inputs:** signals whose power is about 1e-10 or less, so of size 1e-5 and below, such as microvolts in volts.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_signal::wiener::{psd_wiener_filter, wiener_filter_2d};
fn main() {
    // No noise at all, so the filters have nothing to remove
    let shape = [3.0, -1.0, 2.0, 0.0, -2.0, 1.0, -3.0, 1.0];
    for size in [1.0, 1e-6] {
        let x = Array1::from(shape.to_vec()) * size;
        let y = psd_wiener_filter(&x, None, Some(&Array1::zeros(5))).unwrap();
        println!("{:?}", (y / size).mapv(|v| (v * 1e6).round() / 1e6).to_vec());
        let image = Array2::from_shape_fn((3, 3), |(i, j)| size * shape[(3 * i + j) % 8]);
        let y = wiener_filter_2d(&image, Some(0.0), Some([3, 3])).unwrap();
        println!("{:.4} for {:.4}", y[[1, 1]] / size, image[[1, 1]] / size);
    }
}
```

Output:

```text
[3.0, -1.0, 2.0, -0.0, -2.0, 1.0, -3.0, 1.0]
-2.0000 for -2.0000
[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
0.4444 for -2.0000
```

## Expected

A Wiener filter depends on the ratio of the signal's power to the noise's, so the same data in another unit give the same result in that unit; and without noise nothing changes.

| Input, times 1e-6 | Crate | mpmath | By hand |
|---|---|---|---|
| `psd_wiener_filter`, noise density 0 | zeros | the signal | the gain S / (S + 0) is 1 |
| `wiener_filter_2d`, noise 0, middle pixel | 0.4444 | -2 | the weight (v - 0) / v is 1; 0.4444 is the local mean, 4 / 9 |

`scipy.signal.wiener(image, 3, noise=0)` returns the image at every size.

## Fix

In `fixes/scirs2-signal/` (part 150): the guards against 0 / 0 compare with 0 instead of 1e-10. `wiener_filter`, which has no argument for it, adds no regularization any more: with the scale of finding 258 the default 1e-10 would be ten times the
noise's power in a bin for 1,000 samples of a noise of 1e-7. `WienerConfig::regularization` still does what it says for the functions that take a configuration.
`psd_wiener_filter` and `wiener_filter` have copies in `crates/scirs2-signal-fix`; `wiener_filter_2d` is checked by a unit test in the patch.

Off-grid (`noise_is_removed_and_a_tone_is_kept` in `crates/check-scirs2-signal/src/fix_spectra.rs`): with the fix, noise and tones of sizes 1e-9, 1 and 1e9 come out alike. The release returns zeros for every one of 100 random signals (splitmix64, seed 15022) of size 1e-6 and the signal itself for the same ones of size 1.

## Notes

- Root cause (`src/wiener.rs`): `if s_power + n_power > 1e-10 { .. } else { 0.0 }`, `if local_var > 1e-10 { max_var / (local_var + 1e-10) } else { 0.0 }`, and the default `regularization: 1e-10`.
- `wiener_filter_time` has the same comparison with `config.regularization`, which the caller can set.
- Arbiter route (checklist step 2): `test_scirs2_signal_findings_321_to_323`. No row in the gap map.
