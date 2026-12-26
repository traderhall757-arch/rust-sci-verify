# 139: statrs beta returns 1, NaN or a few correct digits when a and b differ greatly

- **Crate / version:** statrs 0.19.1 (`function::beta::beta`, also `checked_beta`)
- **Severity:** high (silently wrong: `beta(1.5, 1e300)` is 1 instead of 8.9e-451, and `beta(1e-300, 1e10)` is off by 1.5e-5)
- **Status:** approved (Claude, checklist complete, 2026-12-15); checklist steps 1 to 5 were done in part 71 (2026-12-12), and part 90 added the `beta` check to `check-statrs`, so the expected failures now cite it. Fixed in `crates/statrs-fix` by patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 121, 2026-12-25; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** the ratio of the larger to the smaller parameter, or the size of both. Up to about 1e5 for both parameters the error is at most 2.5e-10 (SciPy is off by up to 2.4e-10 there too). Beyond that, in a scan of a and b from 1e-300 to 1e300, 79% of points are beyond the allowance and 71% return a completely wrong value (1, 0, inf or NaN where the true value is something else). NaN whenever a or b is above about 2.5e305, where `ln_gamma` overflows (for example `beta(1, 1e306)`, true value 1e-306).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::function::beta::beta;
fn main() {
    for (a, b) in [(1.5, 1e300), (10.0, 1e50), (5e-324, 1e20), (1e-300, 1e10), (1e-20, f64::MAX), (2.0, 1e5), (2.5, 1000.0)] {
        println!("beta({a:e}, {b:e}) = {:e}", beta(a, b));
    }
}
```

Output:

```text
beta(1.5e0, 1e300) = 1e0
beta(1e1, 1e50) = 1e0
beta(5e-324, 1e20) = 1e0
beta(1e-300, 1e10) = 9.999847972143583e299
beta(1e-20, 1.7976931348623157e308) = NaN
beta(2e0, 1e5) = 9.999900003616194e-11
beta(2.5e0, 1e3) = 4.1958740181074205e-8
```

## Expected

| Input (a, b) | Crate | mpmath (true value) | SciPy `beta` |
|---|---|---|---|
| (1.5, 1e300) | 1 | 8.8622692545275794e-451 (0 in double) | 0 |
| (10, 1e50) | 1 | 3.6288e-495 (0 in double) | 0 |
| (5e-324, 1e20) | 1 | 2.024e323 (overflows: inf) | inf |
| (1e-300, 1e10) | 9.999847972143583e299 | 9.999999999999999e299 | 9.999999999999763e299 |
| (1e-20, `f64::MAX`) | NaN | 1e20 | 1.0000000000000008e20 |
| (2, 1e5) | 9.999900003616194e-11 | 9.99990000099999e-11 | 9.999900001287911e-11 |
| (2.5, 1000) | 4.1958740181074205e-8 | 4.195874018104478e-8 | 4.195874018103605e-8 |

The relative errors of the crate in the last three rows are 1.5e-5, 2.6e-10 and 7.0e-13.

Second opinion: SciPy is within the allowance at the first five rows. At (2, 1e5) SciPy is off by 2.9e-11, so there the check is the closed form B(2, b) = 1/(b (b + 1)) = 9.99990000099999e-11 (exact rational arithmetic). At (2.5, 1000) the closed form B(a, b) = Gamma(a) Gamma(b) / Gamma(a + b) in mpmath at 50 and 100 digits gives the same 4.1958740181044779e-8.

## Fix

Part 121 (2026-12-25), patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): `beta` is computed as (a / c)^a (b / c)^b / (R(a) R(b) / R(c)), c = a + b, R(z) = z^z e^-z / Gamma(z): the prefactor
of the incomplete beta function at x = a / c (DiDonato and Morris, ACM TOMS 18 (1992) 360-373), whose parts the first patch has. No large terms cancel. The
rounding errors of a / c and of c, which the powers magnify, are put back as exp(a - (a / c) c), formed with a fused multiply-add. An infinite argument gives
0, the limit (it gave NaN).

- **Dataset** ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): all 353 failing points of `beta` pass. Worst error 2.1e-15.
- **Off the grid:** the 19,000 random pairs of finding 115: none beyond 1e-13, worst 7.1e-15 at (9.48, 0.031); statrs is beyond it at 7,841.
- **`beta_inc`**, which multiplies by `beta`: 1,500 random (a, b, x) with a and b from 0.01 to 1,000 (`default_rng(12112)`), worst 1.6e-13, before 4.8e-12.
- **Speed:** 126 ns a call instead of 64 (arguments from 1e-3 to 1e3).

## Notes

- Root cause (`src/function/beta.rs:93-95`, `checked_beta`): the result is `checked_ln_beta(a, b).exp()`, and `checked_ln_beta` (lines 63-71) is `ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b)` in doubles. When one parameter is much larger, the two large logarithms cancel and take every digit of the small one with them (finding 115). For example, at (1.5, 1e300), `ln_gamma(1.5) + ln_gamma(1e300)` rounds to `ln_gamma(1e300)` (about 6.9e302), so the difference is 0 and the result is exp(0) = 1. Where the difference keeps some digits, `exp` multiplies its absolute error into a relative error of the same size: an absolute error of 1e-14 in a logarithm of size 1e3 gives 1e-14 relative. `ln_gamma(b)` overflows to inf for b above about 2.5e305 (`ln_gamma(3e305)` is inf, `ln_gamma(2e305)` is 1.4e308), so `ln_gamma(b) - ln_gamma(a + b)` is inf - inf = NaN. `ln_gamma`'s own errors (finding 030) add to this.
- `beta_inc` (the unregularized incomplete beta) multiplies by `checked_beta`, so it inherits this error. It was not checked here.
- Checklist step 2: the repository's `beta` route (`_mp_beta`, `reference/rsv_reference/functions.py`) is tested in `reference/tests/test_functions.py` against closed forms, mpmath's own `beta` where a + b is exact, the integral, and the asymptotics at the grid's ends.
- Off-grid (part 71 scratch scan): numpy `default_rng(7139)`.
  - 1,000 points with a and b log-uniform in [1e-5, 1e5]: 448 beyond the allowance max(1e-13, 2 kappa 2^-53), with kappa = |a (psi(a) - psi(a+b))| + |b (psi(b) - psi(a+b))|. None is above 1e-6, and the worst is 2.5e-10 at (2.6e-5, 7.6e4). SciPy is beyond the allowance at 362 of the same points (worst 2.4e-10).
  - 500 points with a and b log-uniform in [1e-300, 1e300]: 395 beyond the allowance, 367 above 1e-6, and 355 completely wrong (1, 0, inf or NaN where the true value is something else).
- On the repository's `beta` dataset (666 points, tolerance 1e-13), 353 points fail, 223 by more than 1e-6. 35 of them return NaN. All 353 are this finding (list `BETA` in `crates/check-statrs/src/expected.rs`); 32 of them (errors 1e-13 to 8e-13, for example (1, 1000) at 8.2e-13) would pass with correctly rounded `ln_gamma` values, so there `ln_gamma`'s own errors (finding 030) are what `exp` amplifies. SciPy is also wrong at 104 of them, where the tested routes above are the second opinion. The points at a = 5e-324 overflow (true value above the largest double), are tagged `overflow` by rule and are not counted.
- Gap-map row `scipy.special.beta` (`docs/gap-map/spot-checks.csv`).
