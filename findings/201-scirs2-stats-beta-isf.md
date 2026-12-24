# 201: scirs2-stats Beta isf loses small q and small answers

- **Crate / version:** scirs2-stats 0.6.6 (`Beta`, `ContinuousCDF::isf`; without default features)
- **Severity:** high (silently wrong: 1 instead of 0.39 at q = 1e-20, 0.5 instead of 0.28 at q = 1e-13)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** small q: q is met only to within 1e-12, so the error grows as q falls, to 2e-4 at 1e-10 and more than 1% below about 2e-12; the answer is 1 for q below about 5e-17. Small answers lose their digits too, and none is below 4.6e-13. At ordinary q (0.001 to 0.5) the median error is 3e-12.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::Beta;
use scirs2_stats::traits::ContinuousCDF;
fn main() {
    for (a, b, q) in [(2.0, 10.0, 0.05), (2.0, 100.0, 1e-10), (2.0, 100.0, 1e-13), (2.0, 100.0, 1e-20), (0.5, 100.0, 0.999), (0.1, 100.0, 0.9), (0.1, 100.0, 0.99)] {
        let d = Beta::new(a, b, 0.0, 1.0).unwrap();
        println!("({a}, {b}, {q:e}) -> {:?}", d.isf(q).unwrap());
    }
}
```

Output:

```text
(2, 10, 5e-2) -> 0.36435948924736317
(2, 100, 1e-10) -> 0.23046875000000056
(2, 100, 1e-13) -> 0.5
(2, 100, 1e-20) -> 1.0
(0.5, 100, 9.99e-1) -> 7.87395138059911e-9
(0.1, 100, 9e-1) -> 4.557473508864632e-13
(0.1, 100, 9.9e-1) -> 4.557473508864632e-13
```

## Expected

| Input (a, b, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (2, 10, 0.05) | 0.36435948924736317 | 0.3643594892472425 | 0.3643594892472425 |
| (2, 100, 1e-10) | 0.23046875000000056 | 0.23053619523431243 | 0.23053619523431243 |
| (2, 100, 1e-13) | 0.5 | 0.283317803998624 | 0.283317803998624 |
| (2, 100, 1e-20) | 1 | 0.39192300781083944 | 0.39192300781083944 |
| (0.5, 100, 0.999) | 7.87395138059911e-9 | 7.87364516182481e-9 | 7.873645161824808e-9 |
| (0.1, 100, 0.9) | 4.557473508864632e-13 | 6.100475223426313e-13 | 6.100475223426337e-13 |

## Notes

- Root cause: `isf` is the trait's default (`src/traits.rs`), `ppf(1 - q)`, which rounds q away; and `Beta::ppf` (`src/distributions/beta.rs:265`) bisects on [1e-15, 1 - 1e-15] until the cdf is within 1e-12 of p or the interval is shorter than 1e-12, both absolute. A tail probability below 1e-12 is therefore met by any x far enough out. The comment "then polish with Newton-Raphson" has no code behind it.
- Checklist step 2 (part 99): `_mp_beta_isf` in `reference/rsv_reference/functions.py` (Newton's method on the logarithm of I_{1-x}(b, a), with q itself), tested in `reference/tests/test_functions.py` against the closed forms for a = 1, b = 1 and a = b = 1/2 and against the positive-term series.
- On `beta_isf` 680 of 1,127 points fail; list `BETA_ISF` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9904, 500 points, a, b = 10^U(-1, 5), q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): 416 fail, 171 by more than 1% (114 with q < 1/2, the largest 1.6e-12; 57 with q >= 1/2, from 0.997 on). Seed 9903, 300 points with a subnormal q: 184 fail; the other answers round to 1.
- Gap-map row `scipy.stats.beta.isf`; not listed there as a match, checked because the crate is already in the build.
- No patch is written here; nothing was sent to the crate's authors.
