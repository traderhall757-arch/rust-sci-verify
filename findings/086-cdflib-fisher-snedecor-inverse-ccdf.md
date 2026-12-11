# 086: cdflib FisherSnedecor::inverse_ccdf (F isf) is accurate to about 1e-8, returns 0 for q near 1 and wrong values at tiny q

- **Crate / version:** cdflib 0.4.4 (`FisherSnedecor::new(d1, d2).inverse_ccdf(q)`)
- **Severity:** high (silently wrong: 0 instead of 2.5e-20 at q = 1 - 1e-10; 1957.5 instead
  of 466.0 at q = 1e-300)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every q: relative errors 1e-11 to 5e-7 in the bulk (by design, the
  search tolerance is 1e-8); 0 once 1 - q is below the absolute tolerance 1e-10; errors of
  2% to 300% for q below about 1e-100. `Err(AnswerAboveUpperBound)` where the true value
  exceeds 1e300 is acceptable (overflow).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::FisherSnedecor;
fn main() {
    for (d1, d2, q) in [(1.0, 1.0, 0.5), (30.0, 50.0, 0.05), (1.0, 1.0, 1.0 - 1e-10),
                        (0.5, 4.0, 0.999), (3.0, 1e5, 1e-300), (1e5, 1e5, 1e-300)] {
        println!("({d1}, {d2}, {q:e}) -> {:?}", FisherSnedecor::new(d1, d2).inverse_ccdf(q));
    }
}
```

## Expected

| Input (d1, d2, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 1, 0.5) | 1.0000000000297071 | 1 | 1 |
| (30, 50, 0.05) | 1.6871569338026466 | 1.6871569308783345 | agrees with mpmath |
| (1, 1, 1 - 1e-10) | 0 | 2.4674015085797216e-20 | agrees |
| (0.5, 4, 0.999) | 0 | 3.2768e-12 | agrees |
| (3, 1e5, 1e-300) | 1957.4999902125 | 466.0039644612328 | inf (also wrong) |
| (1e5, 1e5, 1e-300) | 2.4999999749999997 | 1.2644 | inf (also wrong) |

mpmath: x = (d2/d1) e^-s with s = `_mp_betaincinv_logit(d2/2, d1/2, q)` (the route of the
`betaincinv` and `f_ppf` datasets), forward-checked: sf(466.0039644612328; 3, 1e5) =
1.00000000000001e-300, while sf(1957.4999902125) = 4.1e-1238.

## Notes

- Root cause: `src/dist/fisher_snedecor.rs:9-11` (ATOL = 1e-10, TOL = 1e-8) and the
  `dstinv`/`dinvr` search at `:347-351`: a relative tolerance of 1e-8 on x and an absolute
  tolerance on cum - p, which accepts x = 0 once p = 1 - q < ATOL and accepts badly wrong x
  at tiny q. This is CDFLIB's design, faithfully translated.
- Off-grid (scratch scan, `default_rng(63)`): d1, d2 = 10^U(-1, 6), q = 10^U(-300, 0) or
  1 - 10^U(-15, -0.3), 80 points: 64 errors above 1e-13, 30 above 1e-6 (5 of them the
  acceptable overflow error); median 6.9e-10.
- Gap-map row `scipy.stats.f.isf`.
