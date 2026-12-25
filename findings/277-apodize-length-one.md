# 277: apodize windows of one sample panic or are NaN

- **Crate / version:** apodize 1.0.0 (`cosine_iter`, `hanning_iter`, `hamming_iter`, `blackman_iter`, `nuttall_iter`; `triangular_at` with `l = size - 1`)
- **Severity:** medium (a panic, or NaN, where the window is [1])
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** length 1 only. The documentation of the cosine windows says that they panic there; `triangular_at` says nothing. `triangular_iter(1)` is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add apodize@=1.0.0
use apodize::{hanning_iter, triangular_at, triangular_iter};

fn main() {
    // A window of one sample is [1].
    println!("hann: {:?}", std::panic::catch_unwind(|| hanning_iter(1).collect::<Vec<_>>()).ok());
    println!("bartlett: {:?}", triangular_at(0, 1, 0));
    println!("triangular_iter: {:?}", std::panic::catch_unwind(|| triangular_iter(1).collect::<Vec<_>>()).ok());
}
```

Output:

```text
thread 'main' panicked at apodize-1.0.0/src/lib.rs:148:5:
assertion failed: 1 < size
hann: None
bartlett: NaN
triangular_iter: Some([1.0])
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `get_window(..., 1, fftbins=False)` |
|---|---|---|---|
| Hann, length 1 | panic | 1 | 1.0 |
| Bartlett, length 1 | NaN | 1 | 1.0 |

## Notes

- Root cause: every angle is index / (size - 1), which is 0 / 0 for one sample. `cosine_iter` asserts against it (`src/lib.rs:148`), and `triangular_at` divides by l / 2 = 0 (`211`).
  A window of one sample is [1] in SciPy, as in [finding 129](129-windowfunctions-hann-short.md).
- Checklist step 2 (part 81): `get_window`'s route, tested in `reference/tests/test_functions.py`.
- On `get_window` the 5 points of length 1 fail out of 135 for the cosine windows, and 1 (Bartlett) out of 54 for the triangular ones; lists `COSINE` and `TRIANGULAR` in `crates/check-apodize/src/expected.rs`. Everything else is right, worst 6e-16 off the grid.
- Off-grid (scratch scan, not committed, rule 6): lengths 2 to 259 and seven lengths from 997 to 100,000, symmetric and periodic: the cosine windows are right at all; the triangular ones lose digits at the ends of long windows, [finding 278](278-apodize-triangular-ends.md).
- Gap-map row `scipy.signal.get_window`. No patch is written here; nothing was sent to the crate's authors.
