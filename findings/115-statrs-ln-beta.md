# 115: statrs ln_beta loses every digit when a is much larger than b

- **Crate / version:** statrs 0.19.1 (`function::beta::ln_beta`)
- **Severity:** high (silently wrong: 0 instead of 690.78; error above 1e-6 once a/b exceeds about 1e10)
- **Status:** approved (Claude, checklist complete, 2026-12-15); draft from the part 63c spot check (2026-12-11) until part 90 added the `betaln` dataset
- **Affected inputs:** a/b from about 1e5 (errors above 1e-13, up to 9.5e-8) to 1e10 (above 1e-6) and beyond (relative error 1 from about 1e15); also a small error where ln B is near 0, e.g. (1, 1) gives -8.9e-16 instead of 0 and (1, 1.0000000001) is off by 2.8e-5 relative.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::function::beta::ln_beta;
fn main() {
    for (a, b) in [(1e10, 1.0), (1e15, 2.0), (1e100, 1e-300), (1e300, 0.5), (1.0, 1.0)] {
        println!("ln_beta({a:e}, {b:e}) = {:e}", ln_beta(a, b));
    }
}
```

Output:

```text
ln_beta(1e10, 1e0) = -2.302587890625e1
ln_beta(1e15, 2e0) = -6.8e1
ln_beta(1e100, 1e-300) = 0e0
ln_beta(1e300, 5e-1) = 0e0
ln_beta(1e0, 1e0) = -8.881784197001252e-16
```

## Expected

| Input (a, b) | Crate | mpmath (true value) | SciPy `betaln` |
|---|---|---|---|
| (1e10, 1) | -23.02587890625 | -23.025850929940457 | -23.025850929940457 |
| (1e15, 2) | -68 | -69.07755278982137 | -69.07755278982137 |
| (1e100, 1e-300) | 0 | 690.7755278982137 | 690.7755278982137 |
| (1e300, 0.5) | 0 | -344.81539900618213 | -344.81539900618213 |
| (1, 1) | -8.881784197001252e-16 | 0 | 0 |

mpmath: log(beta(a, b)) with working precision raised by log10(max(a, b)) digits, checked at
100 digits and against loggamma(a) + loggamma(b) - loggamma(a + b); closed forms B(a, 1) = 1/a
and B(a, 2) = 1/(a (a + 1)) agree.

## Notes

- Root cause: `src/function/beta.rs:69` computes
  `gamma::ln_gamma(a) + gamma::ln_gamma(b) - gamma::ln_gamma(a + b)`, the difference of two
  numbers of size a ln a whose difference is of size b ln a, and lgamma(b) is absorbed once
  a >> b. SciPy stays accurate there (at most 8e-16 in the scan below).
- Off-grid (part 63c scratch scan): a = 10^U(0, 300), b = 10^U(-3, 3), numpy
  `default_rng(64)`, 400 pairs: a/b < 1e5 at most 1.5e-13; a/b in 1e5 to 1e10, 7 of 7 above
  1e-13 (worst 9.5e-8, SciPy 2.4e-10); a/b in 1e10 to 1e15 every case above 1e-6 (worst
  5e-3); a/b >= 1e15 every case relative error 1 (SciPy at most 8e-16).
- SciPy has its own defect: `betaln(1e300, 1e100)` is NaN (true -4.615e102).
- Checklist step 2 (part 90): the repository's `betaln` route (`_mp_betaln`, loggamma(a) + loggamma(b) - loggamma(a + b) with extra digits, `reference/rsv_reference/functions.py`) is tested in `reference/tests/test_functions.py` against closed forms (including (1, 1) = 0 exactly), the log of mpmath's own `beta` where a + b is exact, and asymptotics at the grid's ends. Where SciPy is also wrong (101 of the failing dataset points, mostly b from 171.5 up, and inf at a = 5e-324), those routes are the second opinion.
- On the repository's `betaln` dataset (666 points, tolerance 2e-13), 340 points fail, 256 by more than 1e-6 (35 of them NaN, where `ln_gamma` overflows for a or b above about 2.5e305, and 157 off by 99% or more). 313 are this finding (list `LN_BETA` in `crates/check-statrs/src/expected.rs`): 305 fail even with correctly rounded `ln_gamma` values (the cancellation itself), 7 more (for example (0.25, 100) and (171.5, 1e5), errors 2.3e-13 to 1.3e-12) fail because the cancellation amplifies `ln_gamma`'s own last-digit errors, and (1, 1) gives -8.9e-16. The other 27, at a = 5e-324, fail because `ln_gamma` itself is wrong at subnormal arguments (finding 150).
- The Milestone 7 fix crate (`crates/statrs-fix`) does not cover this: it patches `beta_reg` and the distributions, not `ln_beta`.
- Gap-map row `scipy.special.betaln` (`docs/gap-map/spot-checks.csv`).

- Part 63d (2026-12-11) checked `Beta::pdf` (gap-map row `scipy.stats.beta.pdf`): for a or b
  above 80 it uses `ln_pdf(x).exp()` (`src/distribution/beta.rs:369-370`), and `ln_pdf` repeats
  the same `ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)` cancellation inline (lines 396-398),
  without calling `ln_beta`, so fixing `ln_beta` alone would not fix it (since part 95 a finding
  of its own, 164). Relative errors are
  2e-10 to 8e-10, for example `Beta::new(1e5, 1e5).pdf(0.5)` = 356.8243769266114 (true
  356.82437719980396, error 7.7e-10) and `Beta::new(1.0, 1e5).pdf(0.0)` = 99999.99996897009
  (true 1e5). SciPy stays within 2e-15. Scan: numpy `default_rng(63)`, 200 points with
  a, b = 10^U(-3, 5): 83 of 147 with max(a, b) > 80 beyond 7.2e-13 (worst 2.7e-10), 0 of 53
  otherwise; none above 1e-6, so the row is `inaccurate`.
