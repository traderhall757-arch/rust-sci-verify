# 278: apodize triangular windows lose digits next to the ends of long windows

- **Crate / version:** apodize 1.0.0 (`triangular_at`, `triangular_iter`)
- **Severity:** low (tiny inaccuracy: 1e-13 at 2,000 samples, 4.6e-12 at 100,000)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** the samples next to both ends, from lengths of about 1,900 (`triang`) and 3,800 (Bartlett) on; the relative error grows with the length, about 2^-53 times the length.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add apodize@=1.0.0
use apodize::triangular_at;

fn main() {
    // `triang` of even length n (l = n): the first weight is 1 / n, the second 3 / n.
    for n in [100, 2_000, 100_000, 10_000_000] {
        println!("n = {n}: {:?}, {:?}", triangular_at(n, n, 0), triangular_at(n, n, 1));
    }
}
```

Output:

```text
n = 100: 0.010000000000000009, 0.030000000000000027
n = 2000: 0.0004999999999999449, 0.0014999999999999458
n = 100000: 9.99999999995449e-6, 2.999999999997449e-5
n = 10000000: 9.999999994736442e-8, 2.9999999995311555e-7
```

## Expected

| Length, first weight | Crate | mpmath (true value) | SciPy `windows.triang` |
|---|---|---|---|
| 2,000 | 0.0004999999999999449 | 0.0005 | 0.0005 |
| 100,000 | 9.99999999995449e-6 | 1e-5 | 1e-05 |
| 10,000,000 | 9.999999994736442e-8 | 1e-7 | 1e-07 |

For an even length n the weights are (2 i + 1) / n up to the middle.

## Notes

- Root cause: `src/lib.rs:211` takes `1. - |...|`, whose second term is next to 1 at the ends. Counting from the nearer end, as SciPy does, loses nothing.
- Checklist steps 2 and 3: the weights are plain fractions, and SciPy agrees.
- No point of `get_window` is long enough (64 samples at most), so none fails this way; found off the grid.
- Off-grid (scratch scan, not committed, rule 6): lengths 2 to 259 and seven lengths from 997 to 100,000: beyond the tolerance of `get_window`, 1e-13, from 1,884 samples on for `triang` and from 3,769 for Bartlett (worst 1.04e-13 there), up to 4.6e-12 at 100,000.
- Gap-map row `scipy.signal.get_window`. No patch is written here; nothing was sent to the crate's authors.
