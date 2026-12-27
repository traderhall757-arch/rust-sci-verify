# 298: statrs Hypergeometric mode overflows for counts above 4e9: a wrong count, or a panic with overflow checks

- **Crate / version:** statrs 0.19.1 (`distribution::Hypergeometric::mode`)
- **Severity:** high (silently wrong in release mode: 1110651186 where the mode is 4800000000; a panic in debug mode)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** `(draws + 1) * (successes + 1)` of 2^64 or more, as for draws and successes of 4.3e9 each, and a population of 2^64 - 2 or more. 7 of 15 points of `reference/data/hypergeom_mode.jsonl`; the list is `HYPERGEOM_MODE` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::Hypergeometric;
use statrs::statistics::Mode;

fn main() {
    let mode = |n, k, d| Hypergeometric::new(n, k, d).unwrap().mode();
    println!("{:?}", mode(4_000_000_000, 3_000_000_000, 2_000_000_000));
    println!("{:?}", mode(u64::MAX, 5, 5));
    println!("{:?}", mode(10_000_000_000, 8_000_000_000, 6_000_000_000));
}
```

Output in release mode:

```text
Some(1500000000)
Some(36)
Some(1110651186)
```

In debug mode the second call panics ("attempt to add with overflow"), and so does the third if it is run alone ("attempt to multiply with overflow").

## Expected

| N, K, n | statrs, release | True value | Plain formula in doubles |
|---|---|---|---|
| 4e9, 3e9, 2e9 | 1500000000 | 1500000000 | 1500000000 |
| 2^64 - 1, 5, 5 | 36 | 0 | 0 |
| 1e10, 8e9, 6e9 | 1110651186 | 4800000000 | 4800000000 |

SciPy has no such function.

## Notes

- **Root cause:** `((self.draws + 1) * (self.successes + 1)) / (self.population + 2)` in `src/distribution/hypergeometric.rs`, in 64 bits.
- **Arbiter** (checklist step 2): whole-number arithmetic of any size. `reference/tests/test_functions.py` checks at every point of the grid that the probability of the next count is lower, and that of the count before not higher, from the exact ratio of neighbouring probabilities.
- **Off the grid** (step 4): 3,000 random distributions with populations up to 2^32 (seed 12835): none fails. 3,000 up to 2^64: 1,447.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The product is formed in 128 bits, by the function that the cdf already uses. No signature changes.

- **On the data:** every point passes, exactly.
- **Off the grid:** on the same random points none fails.
- **Speed:** 3.3 ns instead of 2.0.
