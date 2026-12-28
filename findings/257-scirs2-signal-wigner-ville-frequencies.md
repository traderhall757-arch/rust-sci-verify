# 257: scirs2-signal Wigner-Ville distributions report twice the frequency

- **Crate / version:** scirs2-signal 0.6.6 (`time_frequency::{wigner_ville, pseudo_wigner_ville,
  smoothed_pseudo_wigner_ville, choi_williams, cohens_class}`)
- **Severity:** high (silently wrong: a tone of 8 Hz is reported at 16 Hz)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 146 while fixing finding 091 in the same file)
- **Affected inputs:** `freq_axis` of every result; the values themselves are at the right bins.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::time_frequency::*;
use std::f64::consts::TAU;
fn main() {
    // 64 samples of a tone of 8 Hz, taken 64 times a second
    let x: Vec<f64> = (0..64).map(|i| (TAU * 8.0 * i as f64 / 64.0).cos()).collect();
    let (h, g) = (hann_window(31), hann_window(5));
    let (nf, fs) = (Some(64), Some(64.0));
    for (name, tf) in [
        ("wigner_ville", wigner_ville(&x, nf, fs)),
        ("pseudo_wigner_ville", pseudo_wigner_ville(&x, &h, nf, fs)),
        ("smoothed_pseudo_wigner_ville", smoothed_pseudo_wigner_ville(&x, &g, &h, nf, fs)),
        ("choi_williams", choi_williams(&x, 1.0, nf, fs)),
        ("cohens_class", cohens_class(&x, kernel_wigner_ville, nf, fs)),
    ] {
        let tf = tf.unwrap();
        let row = &tf.data[32 * 64..33 * 64];
        let peak = (0..64).max_by(|&a, &b| row[a].total_cmp(&row[b])).unwrap();
        println!("{name}: peak at {} Hz", tf.freq_axis[peak]);
    }
}
```

Output:

```text
wigner_ville: peak at 16 Hz
pseudo_wigner_ville: peak at 16 Hz
smoothed_pseudo_wigner_ville: peak at 16 Hz
choi_williams: peak at 16 Hz
cohens_class: peak at 16 Hz
```

## Expected

| Wigner-Ville distribution of the tone, 32nd sample | Crate | mpmath | SciPy `periodogram` |
|---|---|---|---|
| frequency of the peak | 16 Hz | 8 Hz | 8 Hz |
| value at 8 Hz | about -1 | 63 | |
| value at 16 Hz | 63 | -1 | |

## Fix

Part 146 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not submitted (rule 8). The frequencies are
f fs / (2 n_freq), from 0 to fs / 2, for all five. A unit test in the patch has tones of 4, 8 and 20 Hz at the right place for three lengths; the fix crate has no copy
of these functions.

Off-grid (scratch scans): 300 random tones between 0.05 and 0.45 of the sampling frequency, 40 to 159 samples (splitmix64, seed 14604): the peak is more than 0.02 fs from
the tone at all 300 in the release and at none in the fix, for each of the five. 1,000 random signals (`default_rng(14602)`): all of `wigner_ville`'s frequencies and values against the
definition: the release is wrong at all, the fix at none (worst 1.9e-14 of sum |x| max |z|).

## Notes

- Root cause: each distribution transforms z(t + m) conj(z(t - m)) over the lag m. The factors are 2 m samples apart, so a tone f0 turns by 4 pi f0 m / fs, and bin k
  stands for k fs / (2 n_freq). `src/time_frequency.rs` labels it k fs / n_freq in all five. The crate's own test expects the tone where it is
  ("8 Hz at 64 Hz sampling with 64 bins = bin 8"), but only asks for a value that is not 0 there.
- Arbiter route (checklist step 2): `test_scirs2_signal_findings_257_to_260` computes the distribution from its definition with the lag 2 m written out. Second opinion (step 3): SciPy's
  periodogram, whose peak is at 8 Hz.
- `cohens_class` with `kernel_wigner_ville` adds up 20 shifts in time and so is not `wigner_ville`, though its documentation says that
  it is a special case; the kernel of `choi_williams` narrows in time as the lag grows, where the paper's widens (H. I. Choi and W. J. Williams 1989).
  Both are finding 332, fixed in part 150.
- No row in the gap map.
