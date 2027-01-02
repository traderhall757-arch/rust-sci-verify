# 104: lsap solve rejects every cost matrix that contains +inf

- **Crate / version:** lsap 1.0.2 (`lsap::solve`)
- **Severity:** medium (an error where an optimal assignment exists)
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft since part 63b, 2026-12-11)
- **Affected inputs:** every cost matrix with a +inf entry (or -inf with maximize = true), which SciPy treats as a forbidden pairing: `Err(Invalid)` instead of the optimum. Matrices without any assignment also give
  `Invalid` rather than `Infeasible`; that is an error as it should be. Finite matrices are solved exactly, apart from finding 236 (costs near the largest double, and differences in the last digit of a large cost).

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
- Gap-map row `scipy.optimize.linear_sum_assignment`.
- Checklist step 2 (part 109): `_assignment_pairs` in `reference/rsv_reference/functions.py` (shortest augmenting paths in exact
  fractions), tested in `reference/tests/test_functions.py` against trying every assignment (up to 7 columns) and, at every size up to
  30 x 30, against a proof that no exchange of columns is as good. On `linear_sum_assignment` the crate fails 11 of the 76 points
  through this finding, every one with a forbidden pair that has an assignment, and 2 of the 21 of `linear_sum_assignment_cost` (matrices with several
  best assignments); lists `FORBIDDEN` and `COST_FORBIDDEN` in `crates/check-lsap/src/expected.rs`. All other matrices up to costs of 1e307 pass, 30 x 30 included.
- Off-grid (part 109, scratch scans, not committed, rule 6; numpy `default_rng(seed)`, judged by the exact route): seed 10901, 1,500 finite matrices
  of 1 to 12 rows and columns, both directions: all right. Seed 10902, 600 matrices of 2 to 7 rows and columns with
  each pair forbidden with probability 0.3: `Invalid` for 571 of the 586 that have an assignment, the other 15 had no infinite entry.
- **Way round it:** a finite cost above the sum of all others for a forbidden pair, then check that no such pair was chosen. The dataset has such
  matrices with 1e4, 1e9, 1e15 and 1e300; all right.
- scirs2-optimize 0.6.6 `hungarian_algorithm`, the other full match, takes infinite costs: the same 586 all right. It has faults of its own
  (scratch runs, no dataset check): it takes differences below 1e-10 for 0, so with costs of about 1e-11 only half of 200 matrices of 8 x 8 come right and with
  1e-12 none; and without an assignment it returns the column number 18446744073709551615 instead of an error. It was not added to the
  build: lsap is right on ordinary data (question 8, answered 2026-12-24).

## Fix

Milestone 14, part 134 (2027-01-02): [the lsap patch](../fixes/lsap/0001-Accept-infinite-costs-and-keep-small-costs-beside-la.patch), held, not submitted (rule 8).
Only NaN and minus infinity are invalid, as the comment above the test says; an infinite cost forbids its pair (minus infinity when maximizing), and a matrix without an assignment gives `LSAPError::Infeasible`. Fixed in full: checked as `lsap_fix::solve` and `get_assigned_cost`
([reports/lsap-fix-0.1.0.md](../reports/lsap-fix-0.1.0.md)), all 13 points pass. Off the grid: finding 236, "Fix".
