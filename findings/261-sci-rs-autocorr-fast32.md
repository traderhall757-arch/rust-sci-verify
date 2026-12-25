# 261: sci-rs autocorr_fast32 loses up to three products at most lags

- **Crate / version:** sci-rs 0.4.1 (`stats::autocorr_fast32`)
- **Severity:** high (silently wrong on ordinary data: 6 instead of 10)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 117 while going through what finding 106 left open). Fixed in the held patch.
- **Affected inputs:** every lag h for which N - h, the number of products, is not a multiple of 4: three lags in four, for signals of every
  length and size. The variance that the function returns and the other lags are right (within single precision).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add sci-rs@=0.4.1
use sci_rs::stats::autocorr_fast32;
fn main() {
    // The mean is 0, so lag h is the sum of y[i] y[i + h].
    let mut x = [0f32; 5];
    let variance = autocorr_fast32::<5, 5, 0>(&mut [-2.0, -1.0, 0.0, 1.0, 2.0], &mut x);
    println!("lags 0 to 4: {x:?}, variance {variance}");
    // A sine of 10 samples per period, 38 samples
    let mut y: [f32; 38] = std::array::from_fn(|i| (std::f32::consts::TAU * i as f32 / 10.0).sin());
    let mut x = [0f32; 3];
    let variance = autocorr_fast32::<38, 3, 0>(&mut y, &mut x);
    println!("lags 0 to 2: {x:?}, 38 times the variance {}", 38.0 * variance);
}
```

Output:

```text
lags 0 to 4: [6.0, 4.0, -0.0, -0.0, -0.0], variance 2
lags 0 to 2: [17.30977, 13.991371, 5.3036876], 38 times the variance 18.687685
```

## Expected

| Signal | Lag | Products | Crate | mpmath (true value) | NumPy `correlate` |
|---|---|---|---|---|---|
| -2, -1, 0, 1, 2 | 0 | 5 | 6 | 10 | 10 |
| | 1 | 4 | 4 | 4 | 4 |
| | 2 | 3 | 0 | -1 | -1 |
| | 3 | 2 | 0 | -4 | -4 |
| | 4 | 1 | 0 | -4 | -4 |
| sine, 38 samples | 0 | 38 | 17.30977 | 18.687683316085529 | 18.68768332 |
| | 1 | 37 | 13.991371 | 14.614343970562139 | 14.61434397 |
| | 2 | 36 | 5.3036876 | 5.3036870634525995 | 5.30368706 |

Lag 0 divided by N must be the variance that the function itself returns; it is not (6 / 5 against 2).

## Fix

Milestone 12, part 117 (2026-12-25): [the sci-rs patch](../fixes/sci-rs/0001-Fix-resample-b-a-lengths-lfilter_zi-and-zscore.patch),
held, not submitted (rule 8). The sum of the tiles is added to the sum of the products beside them (`+=` instead of `=`). The function has no dataset and so no
copy in the fix crate; the unit test `autocorr_fast32_adds_up_every_product` in the patch covers lags that leave 0 to 3 products over, and fails without the fix.

Off-grid (checklist step 4; scratch scan against exact fractions, splitmix64, seed 11703): 1,200 random signals of 5, 16, 37, 64, 101 and 250 samples with
different sizes and distances from 0, 23,600 lags in all, judged wrong if more than 1e-5 of the value at lag 0 off. The release is wrong at 17,964 of the 18,000 lags where N - h is not a multiple of
4 (at the other 36 the lost products happen to be small) and at none of the 5,600 where it is. The fix is wrong at none (worst 4e-7), and right lags did not change.

## Notes

- Root cause (`src/stats.rs`, lines 265 and 271): the products of a lag are added up in tiles of 4. Line 265 stores the sum of the ones that are left over (`remainder`) in `*xi`, and
  line 271 stores the sum of the tiles there too, which overwrites it. `rms_fast32`, written in the same way, adds the two and is right.
- Arbiter route (checklist step 2): `test_sci_rs_finding_261` sums the products at 50 digits and compares them with the inverse transform of the
  power spectrum (Wiener-Khinchin). Second opinion (step 3): NumPy, in the table.
- No row in the gap map: `scipy.signal.correlate` is scored by other crates. Nothing was sent to the crate's authors.
