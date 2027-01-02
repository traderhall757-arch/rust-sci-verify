# 236: lsap adds small costs to large ones, and overflows near the largest double

- **Crate / version:** lsap 1.0.2 (`lsap::solve`)
- **Severity:** medium (silently wrong: another assignment than the best), but only for costs whose sums pass the largest double, 1.8e308; low for the rounding beside a large cost (the total is then off by less than the last digit of the largest cost)
  Was high until part 124 (2026-12-26): another assignment that costs more needs costs above 1e308, and the rounding beside a large cost is low by itself. 20,000 matrices of 3 x 3 costs up to 1e150, half of them of very different sizes (part 124), give no total worse than the best by more than the rounding of the largest cost (rule in [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Costs above about 1e308, where a sum of two or three of them overflows: another assignment, up to 27% too expensive in the example below, or `Err(Infeasible)`. (2) A row, a column or a whole matrix of large
  costs whose differences are about as small as their last digit (0.1 beside 1e15, 1e-8 beside 1e8): the second-best assignment. SciPy has the same fault, since lsap is a translation of its code.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add lsap@=1.0.2
fn main() {
    // Best: 0 -> 1 and 1 -> 0, in total 1e15 + 0.1. The other choice costs 1e15 + 0.125.
    println!("{:?}", lsap::solve(2, 2, &vec![0.0, 0.1, 1e15, 1e15 + 0.125], false));
    // The same with 1e15 taken off the second row, which changes no choice.
    println!("{:?}", lsap::solve(2, 2, &vec![0.0, 0.1, 0.0, 0.125], false));
    // Costs near the largest double. Best: 0 -> 0, 1 -> 1 (0.7 + 0.4 against 0.6 + 0.8).
    for scale in [1e300, 1.7e308] {
        let cost = [0.7, 0.6, 0.8, 0.4].map(|c| c * scale).to_vec();
        println!("{scale:e}: {:?}", lsap::solve(2, 2, &cost, false));
    }
    // Best: 0 -> 1, 1 -> 0 (-0.5 - 0.8 against -0.7 + 0.6).
    for scale in [1e300, 1.7e308] {
        let cost = [-0.7, -0.5, -0.8, 0.6].map(|c| c * scale).to_vec();
        println!("{scale:e}: {:?}", lsap::solve(2, 2, &cost, false));
    }
}
```

Output:

```text
Ok(([0, 1], [0, 1]))
Ok(([0, 1], [1, 0]))
1e300: Ok(([0, 1], [0, 1]))
1.7e308: Ok(([0, 1], [1, 0]))
1e300: Ok(([0, 1], [1, 0]))
1.7e308: Err(Infeasible)
```

## Expected

| Input | Crate | Exact optimum | SciPy `linear_sum_assignment` |
|---|---|---|---|
| [[0, 0.1], [1e15, 1e15 + 0.125]] | columns [0, 1] | [1, 0], total 1e15 + 0.1 | [0, 1] |
| the same without 1e15 | [1, 0] | [1, 0], total 0.1 | [1, 0] |
| 1.7e308 x [[0.7, 0.6], [0.8, 0.4]] | [1, 0], total 1.4 x 1.7e308 | [0, 1], total 1.1 x 1.7e308 | [1, 0] |
| 1.7e308 x [[-0.7, -0.5], [-0.8, 0.6]] | Err(Infeasible) | [1, 0] | [1, 0] |

The exact optimum is the smaller of two sums of two numbers. SciPy is right only at the second and fourth, so the second opinion for the others is the brute-force route of the dataset's tests.

## Notes

- Root cause: `src/lib.rs:210`, `min_val + cost[i * nc + j] - u[i] - v[j]`, taken from left to right. `min_val` is the length of the path so far; next to a cost of 1e15 its
  digits below 0.125 are gone before `u[i]`, which is as large as the cost, is taken off. `min_val + ((cost - u[i]) - v[j])` keeps them. With costs near 1.8e308 the
  first sum is infinite, and `min_val.is_infinite()` (line 228) then reads it as "no assignment" or the comparison picks another column.
- Strictly judged (owner, 2026-12-24, question 7): an amount added to a whole row changes no choice, so its size allows nothing. In practice (2) hardly matters: the assignment returned
  costs at most about one unit in the last place of the largest cost more.
- The first two rows of the table were confirmed as the cause by hand: 1e15 + 0.1 is rounded to 1e15 + 0.125, which is not below the direct way's 1e15 + 0.125.
- Checklist step 2: the route and its tests are those of finding 104. On `linear_sum_assignment` 4 points fail through (2) and 1 through (1), both also in SciPy;
  lists `BESIDE` and `LARGE` in `crates/check-lsap/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; numpy `default_rng(seed)`, judged in exact fractions): seed 10903, 6 x 6 matrices of costs up to 8 with an amount added to one row, one column or all, 200 each: none wrong with 1e4, 1e8, 1e12 and
  1e14, 6 of 600 with 1e15, by at most 8.3e-17 of the total. Seed 10904, 6 x 6 matrices, 100 each: none wrong with costs up to 8e307; up to 1.7e308 5 of 100 positive ones wrong (up to 9% too expensive) and 87 of 100 with both signs `Infeasible`.
- Gap-map row `scipy.optimize.linear_sum_assignment`.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the lsap patch](../fixes/lsap/0001-Accept-infinite-costs-and-keep-small-costs-beside-la.patch), held, not submitted (rule 8).
The path lengths and the dual variables have twice the digits of a double (T. J. Dekker, Numer. Math. 18 (1971) 224-242), unless every cost is a whole number and every sum of them is exact in a double. Costs near the largest double are scaled down by a power of two. Fixed in full: checked as `lsap_fix::solve`
([reports/lsap-fix-0.1.0.md](../reports/lsap-fix-0.1.0.md)), all 5 points pass.

Off-grid (scratch scan, seed 13401, reference the best of all assignments in exact arithmetic): 3,200 matrices, 400 each of eight kinds. Wrong in the release: 3 with an offset on rows, 2 with offsets on both, 360 and 368 with forbidden pairs (smallest and largest total), 42 with huge costs, 3 with small costs beside
large ones. The patched crate finds the best assignment every time. `crates/check-lsap/src/fix.rs` tries every assignment of 1,200 more small matrices, and compares ties with the release. **Speed:** 1.7 to 2.1 times as long for costs that are fractions, 1.2 to 1.7 times for whole numbers.
**What stays:** costs whose sizes differ by more than about 1e31 times.
