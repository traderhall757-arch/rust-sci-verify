# 147: xsf bessel_k0 is inf or wrong in the fourth digit at subnormal x

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`bessel_k0`, the modified Bessel function K_0(x))
- **Severity:** low (a silently wrong value, but only for subnormal arguments x below about 5.6e-314; SciPy 1.18.1 gives the same values)
- **Status:** approved (Claude, checklist complete, 2026-12-15)
- **Affected inputs:** subnormal x = k * 2^-1074 with k odd and k below about 1.1e10 (x below about 5.6e-314): K_0(x) is off by up to 3.9e-4 relative (x = 1.5e-323), and x = 5e-324 (k = 1) gives inf instead of 744.556. Every normal x and every subnormal x with k even is within 1e-13.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0
fn main() {
    for x in [5e-324, 1e-323, 1.5e-323, 2.5e-323, 1e-310, 1e-300] {
        println!("bessel_k0({x:e}) = {:e}", xsf::bessel_k0(x));
    }
}
```

Output:

```text
bessel_k0(5e-324) = inf
bessel_k0(1e-323) = 7.438628562564796e2
bessel_k0(1.5e-323) = 7.431697090759197e2
bessel_k0(2.5e-323) = 7.431697090759197e2
bessel_k0(1e-310) = 7.139173103438125e2
bessel_k0(1e-300) = 6.908914594138721e2
```

## Expected

| Input x | Crate | mpmath (true value) | SciPy `k0` |
|---|---|---|---|
| 5e-324 | inf | 744.5560034370396 | inf |
| 1e-323 | 743.8628562564796 | 743.8628562564797 | 743.8628562564796 |
| 1.5e-323 | 743.1697090759197 | 743.4573911483716 | 743.1697090759197 |
| 2.5e-323 | 743.1697090759197 | 742.9465655246056 | 743.1697090759197 |

The 1e-323 row (k = 2, even) is right, for comparison. 1.5e-323 and 2.5e-323 get the same value from the crate, although their true values differ by 0.51.

SciPy is wrong in the same way, so the second opinion is a second mpmath route: for x <= 1e-20, K_0(x) = -(ln(x/2) + gamma) to better than 1e-38 (DLMF 10.31.2), which agrees with `mpmath.besselk` to all printed digits at the points above
(`test_k0_matches_small_x_expansion` in `reference/tests/test_functions.py`, at 5e-324, 1e-300 and 1e-20).

## Notes

- Root cause (`src/xsf/cephes/k0.rs:98`, in `k0`, the branch x <= 2): the result is `chbevl(y, &K0_A) - (0.5 * x).ln() * i0(x)`. For a subnormal x, `0.5 * x` is not exact when x is an odd multiple of 2^-1074: it rounds to an even multiple (ties to even), which changes ln(x/2) by up to ln(4/3) = 0.29 (k = 3) and, at k = 1, rounds to 0, so the logarithm is -inf and the result inf. The relative error is about 1/(k * 744), above the 1e-13 tolerance for k below about 1.3e10. Computing ln(x) - ln 2 instead would be exact enough. The code is a translation of Cephes' `k0`, which SciPy uses too; no patch is written here (rule 7: not ported from Cephes).
- Severity is low: only subnormal arguments are affected, the grading of findings 012 and 140 (subnormal results flushed to 0), here for subnormal inputs.
- Checklist step 2: the repository's K_0 route (`mpmath.besselk(0, x)`) is tested against the integral K_0(x) = integral of exp(-x cosh t) dt (DLMF 10.32.9) and the small-x expansion in `reference/tests/test_functions.py`.
- Off-grid (scratch scan, not committed, rule 6): the 64 multiples k * 2^-1074 for k = 1 to 64, plus numpy `default_rng(147)`: 1,000 x log-uniform over the subnormal doubles, 500 log-uniform in [2^-1022, 2] and 500 in [2, 745]; mpmath at 50 and 100 digits. 372 of the 2,064 points fail: the 32 odd k up to 63, and 281 of the 1,000 random subnormals (every one an odd multiple of 2^-1074; the largest failing x is 5.58e-314). The worst error at a normal x is 7.2e-16.
- On the repository's `k0` dataset (172 points), the 2 failures are x = 5e-324 and x = 1.5e-323, both also SciPy's (both wrong).
- Gap-map row `scipy.special.k0` (`docs/gap-map/spot-checks.csv`): part 71's scan started at x = 1e-300 and so did not reach these inputs.
- **xsf 0.8.0** (part 147, 2026-12-25): not fixed. The program above prints the same digits, and the same points of the datasets fail with the same values. File and line numbers above are those of 0.7.0.
