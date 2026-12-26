# 288: statrs multinomial and checked_multinomial are silently wrong for large counts

- **Crate / version:** statrs 0.19.1 (`statrs::function::factorial::multinomial` and `checked_multinomial`, integer counts, `f64` result)
- **Severity:** high (silently wrong answers at ordinary arguments: 1.0018e12 for the counts (1e12, 1), where the coefficient is 1e12 + 1)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 22 of 64 points of `reference/data/multinomial_coefficient.jsonl` (tolerance 1e-13): sums of counts from 120 up. The list is `MULTINOMIAL_COEFFICIENT` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Besides, counts that add up to 2^64 or more panic in a debug build and wrap around in a release build: `checked_multinomial(0, &[1 << 63, 1 << 63])` is `Some(0.0)` there and should be `None`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::function::factorial::multinomial;
fn main() {
    println!("{:?}", multinomial(500, &[250, 250]));
    println!("{:?}", multinomial(1_000_001, &[1_000_000, 1])); // fine
    println!("{:?}", multinomial(1_000_000_000_001, &[1_000_000_000_000, 1]));
    println!("{:?}", multinomial(1_000_000_000_000_002, &[1_000_000_000_000_000, 1, 1]));
    println!("{:?}", multinomial(1_000_000_000_000_000_001, &[1_000_000_000_000_000_000, 1]));
}
```

Output:

```text
1.167443157882626e149
1000001.0
1001792989558.0
3.404276049931741e29
1.0
```

## Expected

| Counts | Crate | mpmath (true value) | SciPy, product of `binom` |
|---|---|---|---|
| 250, 250 | 1.167443157882626e149 | 1.1674431578827768e149 | 1.1674431578825912e149 |
| 1e6, 1 | 1000001 | 1000001 | 1000001 |
| 1e12, 1 | 1001792989558 | 1000000000001 | 1000000000001 |
| 1e15, 1, 1 | 3.404276049931741e29 | 1.000000000000003e30 | 1.000000000000003e30 |
| 1e18, 1 | 1 | 1e18 | 1e18 |

By hand: with one large count n and a single 1 the coefficient is n + 1. The dataset's values equal the exact integers of Python's `math.comb` and `math.factorial` (`reference/tests/test_functions.py`).

## Notes

- Root cause: `src/function/factorial.rs`, `(0.5 + (ln_factorial(n) - ln_factorial(n1) - ...).exp()).floor()`, the formula of [finding 153](153-statrs-binomial.md), and `acc.0 + x` on `u64` for the sum of the counts.
- Off-grid (scratch scan, not committed, rule 6; `random.Random(12706)` and `(12707)`): 40,000 vectors of 1 to 150 counts up to 1e19, against mpmath at 60 digits: 16,074 are beyond 1e-13.
- The distribution `Multinomial` does not call these functions (finding [081](081-statrs-multinomial.md)).

## Fix

Part 127 (2026-12-26), part 14 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The coefficient is the product of the binomial coefficients C(n1 + ... + ni, ni) with the patched `binomial`. Every factor is at least 1, so no step overflows unless the result does. Counts whose sum passes 2^64 give `None`. No signature changes.

- **On the data:** all 22 points pass, worst 2.2e-15.
- **Off the grid:** none of the 40,000 vectors above is beyond the limit, worst 3.6e-15; every coefficient below 2^53 is exact.
- **Speed:** 7 ns a call instead of 43 for (3, 2), 24 instead of 53 for (5, 5, 5), 48 instead of 131 for twenty ones, and slower for large results: 331 instead of 49 for (50, 30, 20), 272 instead of 93 for (1e6, 5, 5).
