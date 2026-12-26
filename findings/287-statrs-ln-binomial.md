# 287: statrs ln_binomial loses digits as n grows, and all of them at n = 1e18

- **Crate / version:** statrs 0.19.1 (`statrs::function::factorial::ln_binomial`, integer n and k)
- **Severity:** high (silently wrong answers at ordinary arguments: ln C(1e15, 1) = 36 instead of 34.5, and 0 at n = 1e18)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 90 of 397 points of `reference/data/log_binom.jsonl` (tolerance 1e-13), n from 1,000 up, mostly with k or n - k small. The list is `LN_BINOMIAL` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). The error grows like n ln n 2^-53 divided by the answer: 1.2e-13 at n = 1,000, 1e-11 at 1e6, 1e-6 at 1e10, 4% at 1e15 for k = 1.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::function::factorial::ln_binomial;
fn main() {
    for (n, k) in [
        (1_000, 1),
        (1_000_000, 10),
        (10_000_000_000, 1),
        (1_000_000_000_000_000, 1),
        (1_000_000_000_000_000_000, 1),
        (1_000_000_000_000_000_000, 100),
    ] {
        println!("ln_binomial({n}, {k}) = {:?}", ln_binomial(n, k));
    }
}
```

Output:

```text
ln_binomial(1000, 1) = 6.907755278981313
ln_binomial(1000000, 10) = 123.0506480075419
ln_binomial(10000000000, 1) = 23.02587890625
ln_binomial(1000000000000000, 1) = 36.0
ln_binomial(1000000000000000000, 1) = 0.0
ln_binomial(1000000000000000000, 100) = 8192.0
```

## Expected

| Input (n, k) | Crate | mpmath (true value) | SciPy, `-betaln(k + 1, n - k + 1) - log1p(n)` |
|---|---|---|---|
| 1000, 1 | 6.907755278981313 | 6.907755278982137 | 6.907755278983043 |
| 1e6, 10 | 123.0506480075419 | 123.05064800642472 | 123.05064800592037 |
| 1e10, 1 | 23.02587890625 | 23.025850929940457 | 23.02585092994046 |
| 1e15, 1 | 36.0 | 34.538776394910684 | 34.538776394910684 |
| 1e18, 1 | 0.0 | 41.44653167389282 | 41.44653167389282 |
| 1e18, 100 | 8192.0 | 3780.9137918337187 | 3780.9137918337183 |

ln C(n, 1) is ln n, which settles four of the rows by hand. SciPy has the same weakness in a milder form (65 of the 332 points with a finite value), so the second opinion is the logarithm of the exact integer (`math.comb`, 318 points) and Stirling's series (27), in `reference/tests/test_functions.py`.

## Notes

- Root cause: `src/function/factorial.rs`, `ln_factorial(n) - ln_factorial(k) - ln_factorial(n - k)`. The terms are about n ln n and are rounded separately: [finding 153](153-statrs-binomial.md) without the exponential.
- Checklist step 2: `_mp_log_binom`, tested against the two routes above; a careful double evaluation is within 1e-15 at every point.
- Off-grid (scratch scan, not committed, rule 6; `random.Random(12706)` and `(12707)`): 40,000 inputs with n = 10^U(0, 19.3) and small, middle and large k, against mpmath at 60 digits: 14,825 are beyond 1e-13.
- `k = 0` and `k = n` give 0, and k > n gives -inf, as they should.

## Fix

Part 127 (2026-12-26), part 14 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Where C(n, k) is a finite double, which the patched `binomial` gives to 4e-15, `ln_binomial` is its logarithm: C is 1 or at least 2, so nothing is lost. Beyond that it is ln(n / (k (n - k))) - ln B(k, n - k) (DLMF 1.2.1, 5.12.1) with the patched `ln_beta`. No signature changes.

- **On the data:** all 90 points pass, worst 2.9e-16.
- **Off the grid:** none of the 40,000 inputs above is beyond the limit, worst 5.3e-16.
- **Speed:** 14 to 243 ns a call instead of 26 to 92: the same at (20, 7), 14 instead of 69 at (1000, 3), 145 instead of 26 at (170, 85), where statrs has a table, and 243 instead of 89 at (5000, 1234).
