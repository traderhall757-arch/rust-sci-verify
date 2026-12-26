# 153: statrs binomial is silently wrong for large n and off by whole units from n = 48

- **Crate / version:** statrs 0.19.1 (`statrs::function::factorial::binomial`, integer n and k, `f64` result)
- **Severity:** high (silently wrong answers at ordinary arguments: C(1e15, 1) = 4.3e15)
- **Status:** approved (Claude, checklist complete, 2026-12-23). Fixed in `crates/statrs-fix` by patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 121, 2026-12-25; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** n from about 160 up, for every size of k. In the scan below the error passes 1e-12 from n of about 800, 1e-9 from about 4e5, 1e-6 from about 3e8 and 100% from about 2e14. Up to n = 170 the relative error is at most 1.4e-13 (all k tried), but from C(48, 25) on (the first such case) the result can be a whole number off by one or more units, although the exact value fits in a double there.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::function::factorial::binomial;
fn main() {
    for (n, k) in [
        (1000, 5),
        (100_000, 3),
        (10_000_000_000, 1),
        (1_000_000_000_000_000, 1),
        (1_000_000_000_000_000, 3),
    ] {
        println!("binomial({n}, {k}) = {:e}", binomial(n, k));
    }
}
```

Output:

```text
binomial(1000, 5) = 8.250291250208e12
binomial(100000, 3) = 1.66661666650613e14
binomial(10000000000, 1) = 1.0000279767e10
binomial(1000000000000000, 1) = 4.311231547115195e15
binomial(1000000000000000, 3) = 8.013164264000591e46
```

## Expected

| Input (n, k) | Crate | mpmath (true value) | SciPy `binom` |
|---|---|---|---|
| 1000, 5 | 8250291250208 | 8250291250200 | 8250291250200 |
| 1e5, 3 | 166661666650613 | 166661666700000 | 166661666700000 |
| 1e10, 1 | 10000279767 | 10000000000 | 10000000000 |
| 1e15, 1 | 4.311231547115195e15 | 1e15 | 1e15 |
| 1e15, 3 | 8.013164264000591e46 | 1.6666666666666617e44 | 1.6666666666666619e44 |

SciPy 1.18.1 agrees with mpmath within 1e-13 at every row, and so does the exact product n (n - 1) ... (n - k + 1) / k!.

## Fix

Part 121 (2026-12-25), patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): the product of (n - k + i) / i in integers, exact while it fits in 64 bits, which covers every coefficient below 2^53. Above that
C(n, k) = n / (k (n - k) B(k, n - k)) (DLMF 1.2.1, 5.12.1), with the factors of finding 139's `beta` divided out one by one, since B itself can underflow. An
overflow gives +inf, as before.

- **Dataset** ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): all 26 failing points of `binom` pass (132 with whole arguments). Worst error 6.0e-16.
- **Off the grid**, against exact integers (Python's `math.comb`): 5,000 points with n = 10^U(0.5, 19.2) and k up to 2,000 (`default_rng(12107)`) and 5,000 with n to 1,100 and any k (`(12108)`). None beyond 1e-13, worst 2.3e-15;
  statrs is beyond it at 5,078. Every coefficient below 2^53 up to n = 100 is exact.
- **Speed:** faster at n = 20 (10 ns instead of 20), slower above: 35 instead of 20 ns at n = 50, 99 instead of 19 at n = 170 (where statrs has a table), 96 instead of 56 at n = 1,000.
- `Hypergeometric::pmf` divides three such coefficients: 28 more points pass (finding 052, "Notes"). `ln_binomial` and `multinomial` kept the old formula then; they are findings [287](287-statrs-ln-binomial.md) and [288](288-statrs-multinomial-coefficient.md), fixed in part 127.

## Notes

- Root cause: `src/function/factorial.rs:48`, `(0.5 + (ln_factorial(n) - ln_factorial(k) - ln_factorial(n - k)).exp()).floor()`. The three logarithms are about n ln n (3.4e16 at n = 1e15) and are rounded separately, so their difference carries an absolute error of about n ln n 2^-53, which `exp` turns into the relative error of the result. Up to n = 170 the factorials come from a table, which keeps the error small. The final `floor` hides it: the answer always looks like a whole number.
- xsf `comb` and num-integer `binomial` (exact) and scirs2-special `binomial` (`f64`, a product or a double-double beta function) are right.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9401)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 4,000 points, n = 10^U(0.5, 15.9), k = 10^U(0, min(log10 n, 3.3)), 2,288 of them with a result below the largest double. 1,609 fail, 778 by more than 1e-6; the worst is C(5509407519537251, 17), too large by a factor of 8.0e24. scirs2-special `binomial` (1,591 of the points have n below 2^32) fails none.
- On the `binom` dataset, restricted to whole n and k from 0 to 1e18 (132 of 836 points; tolerance 1e-13), 26 points fail, 15 of them by more than 1e-6 (n = 1000, 1e5, 1e10 and 1e15; list `BINOMIAL_COEFFICIENT` in `crates/check-statrs/src/expected.rs`). The `comb` dataset asks for the exact integer, which an `f64` cannot hold above 2^53, so it is not used for this function; the whole units lost from n = 48 were seen on its points in scratch.
- Nothing was sent to the crate's authors.
