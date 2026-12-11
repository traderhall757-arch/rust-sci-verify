# 116: xsf gammainccinv is off by up to 1.6e-4 at subnormal q

- **Crate / version:** xsf 0.7.0 (`gammainccinv`, the gamma distribution's isf)
- **Severity:** high (silently wrong by up to 1.6e-4 relative, but only for subnormal q; SciPy 1.18.1 gives the same values)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** q subnormal (below 2.2e-308): 9 of 12 shapes from 1e-10 to 1e10 fail at q = 5e-324, and the scan below reaches 1.3e-5 at q = 2.2e-312. Every normal q is within the allowance (worst 5.8e-14).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
// isf of the gamma distribution (scale 1) at the smallest subnormal q = 2^-1074
fn main() {
    for a in [0.5, 100.0, 1e4] {
        println!("gammainccinv({a:e}, 5e-324) = {:?}", xsf::gammainccinv(a, 5e-324));
    }
}
```

Output:

```text
gammainccinv(5e-1, 5e-324) = 740.4426275781653
gammainccinv(1e2, 5e-324) = 1076.5500545077361
gammainccinv(1e4, 5e-324) = 14354.77956029844
```

## Expected

| Input (a, q = 2^-1074) | Crate | mpmath (true value) | SciPy `gamma.isf` |
|---|---|---|---|
| (0.5, 5e-324) | 740.4426275781653 | 740.5633273776781 | 740.4426275781653 |
| (100, 5e-324) | 1076.5500545077361 | 1076.5746549423422 | 1076.5500545077361 |
| (1e4, 5e-324) | 14354.77956029844 | 14354.600345250454 | 14354.77956029844 |

SciPy is wrong in the same way, so the second opinion is a second mpmath route: at each true
value, `mpmath.gammainc(a, x, inf, regularized=True)` equals q (ratio 1.0 at 60 digits), while
at the crate's values the ratio is 1.128, 1.023 and 0.947. The repository's `gamma_ppf` route
agrees with the reference.

## Notes

- Root cause (lead, `src/xsf/cephes/igami.rs:261-273`, `igamci`): it starts from
  `find_inverse_gamma(a, 1 - q, q)` and takes 3 Halley steps with `igamc(a, x) - q` and
  `igam_fac(a, x)` in doubles, which have few significant bits at subnormal size; lines 264-265
  return the unrefined start when `fac` underflows. The code is a translation of SciPy's, which
  is why SciPy gives the same values.
- Off-grid (part 63c scratch scan): Python `random.Random(63)`, 60 points, a log-uniform in
  [1e-5, 1e6], q = 2^(k - 1074) (1 + u), k a random integer in 0..101: subnormal q at least
  1e-320 worst 1.26e-5 (a = 51.3, q = 2.2e-312); q below 1e-320 worst 2.2e-6; normal q (27
  points) worst 1.5e-16.
- Gap-map row `scipy.stats.gamma.isf` (`docs/gap-map/spot-checks.csv`).
