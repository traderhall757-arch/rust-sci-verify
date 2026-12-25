# 135: xsf betainccinv (beta.isf) is up to 6.2e-4 off at subnormal q

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`betainccinv`, through `cephes::incbi`)
- **Severity:** low (tiny inaccuracy: at most 6.2e-4 relative, and only for subnormal q; the crate documents it)
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft from part 63d, 2026-12-11; part 99 found errors up to 6.2e-4 and for q up to 1.7e-315)
- **Affected inputs:** subnormal q only: errors above 2e-13 for q up to about 1.7e-315, above 1e-9 up to 1.3e-318 and above 1e-6 up to 7.5e-322. The largest found is 6.2e-4, at a = 1, b = 1e5, q = 5e-324. Every normal q is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0
// isf of Beta(a, b) at the smallest subnormal q = 2^-1074
fn main() {
    for (a, b) in [(0.5, 1e5), (2.0, 100.0), (100.0, 100.0), (1e5, 1e5)] {
        println!("betainccinv({a:e}, {b:e}, 5e-324) = {:?}", xsf::betainccinv(a, b, 5e-324));
    }
}
```

Output:

```text
betainccinv(5e-1, 1e5, 5e-324) = 0.007375339710215756
betainccinv(2e0, 1e2, 5e-324) = 0.9994452069648176
betainccinv(1e2, 1e2, 5e-324) = 0.9998487848732494
betainccinv(1e5, 1e5, 5e-324) = 0.5429284793984377
```

## Expected

| (a, b), q = 2^-1074 | Crate | mpmath (true value) | SciPy 1.18.1 `beta.isf` | sf(crate) / q |
|---|---|---|---|---|
| (0.5, 1e5) | 0.007375339710215756 | 0.0073782975043966215 | 0.25 | 1.347 |
| (2, 100) | 0.9994452069648176 | 0.9994416621957295 | 0.9994193324569794 | 0.529 |
| (100, 100) | 0.9998487848732494 | 0.9998484891148648 | 0.9998480468753539 | 0.823 |
| (1e5, 1e5) | 0.5429284793984377 | 0.5429284922056238 | 0.5429284922056237 | rounds to q |

mpmath: the repository's tested route `_mp_betaincinv_logit(b, a, q)` at 50 and 100 digits;
`mpmath.findroot` on log I_{1-x}(b, a) = log q at 60 digits gives the same doubles. SciPy is
worse than the crate on 8 of the 10 grid cases beyond the allowance.

## Notes

- The crate documents the limit (`src/xsf/cephes/incbi.rs:381-382`): "Where 1 - I_x(a, b)
  rounds to y over a range of x, e.g. for a subnormal y, the result can be anywhere in that
  range." For all 35 bad points (grid and scan), sf(x_crate) rounds to the same q. Under this
  repository's metric (relative error in x against the exact inverse of the exact input) the
  points still count as wrong, as in finding 116.
- Lead: `incbi.rs:395-420` (`betainccinv`) calls `incbi(b, a, y)`, whose Newton and halving
  loop (lines 128-300) works with (y - y0) / y0 in doubles, which keeps few significant bits
  when y0 is subnormal. Same pattern as finding 116 (`igami.rs`), different code.
- Off-grid, part 63d (scratch scan, numpy `default_rng(63)`, a, b = 10^U(-3, 5)): 150 points
  with q = 2^-U(1022, 1074): q below 1e-320 11 of 28 above 1e-13 and 8 above 1e-6 (worst 2.5e-4);
  q from 1e-320 to 2.2e-308 worst 3.4e-9. 150 points with normal q: worst 1.9e-14.
- Gap-map row `scipy.stats.beta.isf` (`docs/gap-map/spot-checks.csv`).
- Documenting the limit does not make it a convention: `docs/conventions.md` accepts only NaN, an infinity or an error, and only at tagged
  points. A plain double evaluation of the logarithm of the tail, in the tests, meets the tolerance at every subnormal q.
- Checklist step 2 (part 99): `_mp_beta_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`
  against the closed forms for a = 1, b = 1 and a = b = 1/2 and against the positive-term series.
- On `beta_isf` 19 of 1,127 points fail, 14 at q = 5e-324 and 5 at 1e-315; list `BETAINCCINV` in
  `crates/check-xsf/src/expected.rs`.
- Off-grid, part 99 (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9903, 300 points, a, b = 10^U(-1, 5), q subnormal: 68 fail, 14 by more than 1e-6.
  Seed 9904, 500 points, q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): none.
- No patch is written here; nothing was sent to the crate's authors.
- **xsf 0.8.0** (part 147, 2026-12-25): not fixed. The program above prints the same digits, and the same points of the datasets fail with the same values. File and line numbers above are those of 0.7.0.
