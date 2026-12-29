# 161: scirs2-special beta and betaln panic or return NaN when a + b overflows

- **Crate / version:** scirs2-special 0.6.6 (`beta`, `betaln`; without default features)
- **Severity:** medium (a panic in debug builds and NaN in release builds, only where a + b is above the largest double)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** every positive a, b whose sum overflows to infinity, for example a = 1e300 with b = 1.7976931348623157e308, or a = b = 1e308. There B(a, b) is 0 to double precision and ln B is finite unless both arguments are near the largest double. Correct for every other positive pair tested.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
use scirs2_special::{beta, betaln};
fn main() {
    println!("betaln(1e300, 1.7e308) = {:e}", betaln(1e300, 1.7e308));
    println!("beta(1e300, MAX) = {:e}", beta(1e300, f64::MAX));
    println!("betaln(1e300, MAX) = {:e}", betaln(1e300, f64::MAX));
    println!("betaln(1e308, 1e308) = {:e}", betaln(1e308, 1e308));
}
```

Output of `cargo run --release` (with `cargo run` the second line panics instead: "attempt to add with overflow", `src/gamma/real_kernels.rs:530`):

```text
betaln(1e300, 1.7e308) = -1.9951308997955714e301
beta(1e300, MAX) = NaN
betaln(1e300, MAX) = NaN
betaln(1e308, 1e308) = NaN
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| ln B(1e300, 1.7e308) (right) | -1.9951308997955714e301 | -1.9951308997955714e301 | NaN |
| B(1e300, 1.7976931348623157e308) | panic / NaN | 0 | NaN |
| ln B(1e300, 1.7976931348623157e308) | panic / NaN | -2.0007184997951635e301 | NaN |
| ln B(1e308, 1e308) | panic / NaN | -1.3862943611198907e308 | NaN |

SciPy 1.18.1 is NaN here, so the second opinion is a second mpmath route: ln Gamma from Stirling's series (DLMF 5.11.1) with 330 extra digits, ln B = ln Gamma(a) + ln Gamma(b) - ln Gamma(a + b), rounds to the same doubles as the dataset's route.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). Where a + b overflows, ln B is -a ln(1 + b/a) - b ln(1 + a/b); the terms left out are far below its last digit. All 666 points of `beta` and of `betaln` pass (2 failed in each), worst error 1.1e-14 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 1,000 pairs, 600 of them with a + b next to or above the largest double, against mpmath with 360 digits. The release panics or gives NaN at 8, the fix at none (worst 3.1e-15).

What changes for users: nothing else. The binomial functions, which use the same code, stay far from these arguments.

## Notes

- Root cause (`src/gamma/real_kernels.rs`): `beta_parts` forms c = a + b in double-double, which is infinite here, and calls `ln_dd(c)`. Its first line, `x.hi.log2().round() as i32`, turns the infinite exponent into `i32::MAX`, and the next `k += 1` (line 530) overflows: a panic with overflow checks, a wrapped exponent and then NaN without.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9409)`): 4,000 pairs, half with a and b uniform in [1e307, DBL_MAX], half with b within 1e-3 of DBL_MAX (relative) and a = 10^U(280, 308.2). In 1,827 a + b overflows, and all 3,654 calls there panic (debug build) or give NaN (release build); none of the other 4,346 calls does. A second scan of 3,000 pairs with a + b finite (`random.Random(9409)`, a from 1e-5, b up to 1.79e308) agrees with mpmath within the datasets' tolerances at every point.
- On the `beta` and `betaln` datasets (666 points each) the same 2 points fail in each: (1e300, DBL_MAX) and (DBL_MAX, DBL_MAX) (list `BETA` in `crates/check-scirs2-special/src/expected.rs`). Everywhere else the crate is right, including the 109 and 101 points where SciPy is wrong and the points where statrs is (findings 115 and 139).
- Nothing was sent to the crate's authors.
