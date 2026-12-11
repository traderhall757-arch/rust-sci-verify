# 104: lsap solve rejects every cost matrix that contains +inf

- **Crate / version:** lsap 1.0.2 (`lsap::solve`)
- **Severity:** medium (an error where an optimal assignment exists)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every cost matrix with a +inf entry (or -inf with maximize = true), which SciPy treats as a forbidden pairing: `Err(Invalid)` instead of the optimum. Infeasible matrices also give `Invalid` rather than `Infeasible`. Finite matrices are solved exactly (43 cases, square, rectangular, maximize, ties, entries from 1e-15 to 1e15).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add lsap@=1.0.2
fn main() {
    let inf = f64::INFINITY;
    // 2x2, +inf marks a forbidden pair; optimal assignment (0->1, 1->0) costs 5.
    let cost = vec![inf, 2.0, 3.0, 4.0];
    println!("{:?}", lsap::solve(2, 2, &cost, false));
    // same matrix with inf replaced by a large finite value
    let cost = vec![1e300, 2.0, 3.0, 4.0];
    println!("{:?}", lsap::solve(2, 2, &cost, false));
}
```

Output:

```text
Err(Invalid)
Ok(([0, 1], [1, 0]))
```

## Expected

| Input | Crate | Exact optimum | SciPy `linear_sum_assignment` |
|---|---|---|---|
| [[inf, 2], [3, 4]] | Err(Invalid) | rows [0, 1], cols [1, 0], cost 5 | [0, 1], [1, 0], cost 5 |

Exact: brute force over every injective assignment with exact rational costs. Second route:
the same matrix with inf replaced by 1e300 gives the same assignment from the crate.

## Notes

- Root cause: `src/lib.rs:88` returns `Err(LSAPError::Invalid)` when an entry
  `is_nan() || is_infinite()`. The comment above it says "test for NaN and -inf
  entries" (line 86), as in SciPy's `rectangular_lsap.cpp`, which rejects only NaN and -inf;
  `is_infinite()` also rejects +inf, so the `Infeasible` path (line 124) is unreachable.
- Off-grid (scratch scan, an LCG with multiplier 6364136223846793005, increment
  1442695040888963407, seed 7): 200 matrices 2..6 x 2..6, random direction, each entry the
  forbidden infinity with probability 0.3: SciPy finds 197 feasible; lsap rejects 192 of them
  (every one with an infinite entry) and gives `Invalid` for the 3 infeasible ones.
- Gap-map row `scipy.optimize.linear_sum_assignment` (wrong).
