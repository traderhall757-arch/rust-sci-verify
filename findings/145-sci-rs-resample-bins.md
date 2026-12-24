# 145: sci-rs resample drops or misweights the middle frequency bin

- **Crate / version:** sci-rs 0.4.1 (`signal::resample::resample`, `std` feature)
- **Severity:** high (silently wrong values for most input shapes; a one-sample signal resamples to all zeros)
- **Status:** approved (Claude, checklist complete, 2026-12-14; found and checked in part 86 with the `resample` dataset)
- **Affected inputs:** with m = min(len(x), num): every odd m (downsampling or upsampling, and num = len for an odd length), and every downsampling to an even num, unless the signal's DFT is zero in the bin concerned. Upsampling an even-length signal, and num = len for an even length, are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add sci-rs@=0.4.1 --features std
use sci_rs::signal::resample::resample;

fn main() {
    let x9: Vec<f64> = (1..=9).map(f64::from).collect();
    let x8: Vec<f64> = (1..=8).map(f64::from).collect();
    println!("[1] -> 3:    {:?}", resample(&[1.0], 3));
    println!("1..9 -> 5:   {:?}", resample(&x9, 5));
    println!("1..8 -> 6:   {:?}", resample(&x8, 6));
    println!("1..8 -> 12:  {:?}", &resample(&x8, 12)[..3]);
}
```

Output (`cargo run`):

```text
[1] -> 3:    [0.0, 0.0, 0.0]
1..9 -> 5:   [3.500000000000001, 2.132237606619692, 4.606294299052905, 6.702722695322039, 8.05874539900536]
1..8 -> 6:   [2.0, 2.043204321039534, 3.7752551286084106, 5.0, 6.224744871391589, 7.956795678960466]
1..8 -> 12:  [1.0, 0.8966288488714804, 2.793204321039534]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| x = [1], num = 3 (m = 1) | 0, 0, 0 | 1, 1, 1 | 1, 1, 1 |
| x = 1..9, num = 5 (m = 5) | y[0] = 3.500000000000001, y[1] = 2.132237606619692 | 3, 2.1864985107604396 | 3.0, 2.18649851076044 |
| x = 1..8, num = 6 (downsampling, even num) | y[0] = 2.0, y[1] = 2.043204321039534 | 1.5, 2.5432043210395337 | 1.5, 2.5432043210395343 |
| x = 1..8, num = 12 (upsampling, even length) | y[1] = 0.8966288488714804 | 0.89662884887148013 | 0.8966288488714806 (agrees) |

## Fix

Milestone 12, part 111 (2026-12-24): [the sci-rs patch](../fixes/sci-rs/0001-Fix-resample-s-middle-bin-b-a-lengths-and-lfilter_zi.patch),
held, not submitted (rule 8). `resample` keeps the bins 0 to m - m // 2 - 1, which
includes the middle one for an odd m, and adds the bins num/2 and -num/2
when it reduces to an even num. Fixed in full: checked as
`sci_rs_fix::signal::resample::resample`
([reports/sci-rs-fix-0.1.0.md](../reports/sci-rs-fix-0.1.0.md)), all 189 points
pass (110 failed), worst 1.7e-16.

Off-grid (scratch scan, numpy `default_rng(11101)`): 4,000 random signals
(length 1 to 199, standard normal times 10^u, u uniform in -3..3) to a random
num in 1..299, compared with SciPy at 1e-13 of max(max |y|, sum |x| / len): the
release is wrong at 2,659, the fix at none (worst 1.6e-15); at the 1,341 where
the release is right the fix gives the same bits.

## Notes

- Root cause: the crate (`src/signal/resample.rs`, steps 3 and 4 of its comment) copies the
  first `m / 2` bins of the FFT of x to the front of the output spectrum and the last `m / 2`
  to the back, then takes the real part of the inverse FFT. With an odd m, integer division
  leaves out the positive bin m // 2 (for m = 1 the zero-frequency bin, so the output is all
  zeros); SciPy keeps bins 0 to m // 2. When downsampling to an even num, the output's bin
  num/2 gets only the input's bin -num/2; SciPy (`scipy.signal.resample`, real path) doubles
  that bin's real part, uniting the pair +-num/2. Upsampling an even-length signal puts the
  input's Nyquist bin in the output's bin -len/2 alone, and taking the real part halves it,
  which is SciPy's split; so those points are right.
- Off-grid (scratch scan, numpy `default_rng(8686)`): 2,000 random signals (length 1-199,
  standard normal times 10^u with u uniform in -3..3) to a random num in 1..299, compared with
  SciPy at a relative 1e-9 of max(max |y|, sum |x| / len): wrong at all 935 with an odd m and
  all 339 that downsample to an even num; right (within 1.4e-15) at all 724 that upsample an
  even length and the 2 with num = len even.
- Dataset (part 86): `reference/data/resample.jsonl`, 189 points, 24 (len, num) pairs from
  1 -> 3 to 33 -> 20; 110 points fail, each where the bin concerned is not zero (a test model
  of the two defects predicts the failing set exactly).
- Arbiter route (checklist step 2): the dataset's values come from the real Dirichlet-kernel
  form of SciPy's definition, y_q = (1/n) sum_j x_j D(q/num - j/n), with the cosines at exact
  rational arguments in mpmath at 50 and 100 digits;
  `test_resample_matches_the_complex_dft_route` checks it against an independent route (the
  complex DFT of x, SciPy's bins and weights, the inverse DFT). Second opinion (step 3): SciPy
  is within 1.04 * 2^-53 of max(|r|, s) at every point
  (`test_resampling_scipy_within_the_tolerance_reason`).
- Gap-map row `scipy.signal.resample` (fail).
