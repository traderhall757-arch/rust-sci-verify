# 087: xsf binom loses accuracy for small |n|, and for whole n with large non-integer k (and was NaN at negative whole n until 0.8.0)

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`xsf::binom(n, k)`, real arguments); the NaN at negative whole n is fixed upstream (0.8.0)
- **Severity:** low (tiny inaccuracy: worst 3.6e-8 relative on the dataset, 1.1e-7 in the scan; no NaN or infinity where the answer is finite, except the NaN of 0.7.0 at negative whole n, see "Negative whole n")
- **Status:** approved (Claude, checklist complete, 2026-12-15); draft from the part 63 spot check (2026-12-11) until part 90 added the `binom` dataset
- **Affected inputs:** three groups, each from its own branch of the code (see Notes):
  1. Small |n| with k above 1e8 |n| and k of order 1 to 100: any such k, whole or not, when |n| <= 1e-8, and non-integer k when |n| is a little above 1e-8 (to about 5e-8 in the scan). Errors up to 8.4e-10 on the dataset (allowance 1e-13).
  2. |n| from 1e-8 to about 0.01 with whole k from 1 to 19: errors up to 3.6e-8 on the dataset (n = 3e-8, k = 19) and 1.1e-7 in the scan, roughly 19 * 2^-52 / |n| at worst.
  3. Whole n from about 76 to 200 with half-integer k well above n (k - n of 160 or more): errors up to 4.5e-13 where the result is a normal double, and results below the smallest normal double (about 2.2e-308) returned as 0 or with only a few correct digits.
  Integer n with integer k, negative non-integer n, ordinary n and huge n (to 1e300) pass.
  On the repository's `binom` dataset (836 points, tolerance 1e-13) 71 points fail: 42 in group 1, 28 in group 2 and 1 in group 3. The list is `BINOM` in `crates/check-xsf/src/expected.rs`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0
fn main() {
    for (n, k) in [(1e-9, 0.5), (1e-9, 2.0), (3e-8, 19.0), (1e-4, 1.0), (0.01, 19.0), (100.0, 1000.5)] {
        println!("binom({n:e}, {k}) = {:?}", xsf::binom(n, k));
    }
}
```

Output:

```text
binom(1e-9, 0.5) = 0.6366197730780055
binom(1e-9, 2) = -4.999999994898186e-10
binom(3e-8, 19) = 1.578947146521078e-9
binom(1e-4, 1) = 9.999999999998899e-5
binom(1e-2, 19) = 0.0005081976081919191
binom(1e2, 1000.5) = 5.252201315676315e-144
```

## Expected

| Input (n, k) | Group | Crate | mpmath (true value) | SciPy `binom` |
|---|---|---|---|---|
| (1e-9, 0.5) | 1 | 0.6366197730780055 | 0.6366197732501238 | 0.6366197730780055 |
| (1e-9, 2) | 1 | -4.999999994898186e-10 | -4.999999995000001e-10 | -4.999999994898187e-10 |
| (3e-8, 19) | 2 | 1.578947146521078e-9 | 1.578947202863309e-9 | 1.578947146521078e-9 |
| (1e-4, 1) | 2 | 9.999999999998899e-5 | 1e-4 | 9.999999999998899e-5 |
| (0.01, 19) | 2 | 5.081976081919191e-4 | 5.08197608191841e-4 | 5.081976081919191e-4 |
| (100, 1000.5) | 3 | 5.252201315676315e-144 | 5.252201315676952e-144 | 5.252201315681093e-144 |

SciPy 1.18.1 is wrong at every one of the 71 dataset points too (it shares groups 1 and 2, and is off by 7.9e-13 at (100, 1000.5)), so the second opinion is a second mpmath route, each tested in `reference/tests/test_functions.py`:

- whole k: the exact product n (n - 1) ... (n - k + 1) / k! in rational arithmetic (`test_binom_matches_the_exact_product_for_integer_k`), which gives (1e-4, 1) = 1e-4 exactly;
- tiny n with non-integer k: the reflection formula sin(pi (n - k)) / (sin(pi n) (k - n) B(k + 1, -n)) (`test_binom_matches_the_reflection_formula`, at (1e-9, 0.5), (-1e-9, 0.5), (1e-12, 0.5) and others);
- whole n with half-integer k > n: n! sin(pi (k - n)) / (pi poch(k - n, n + 1)), an exact rational over pi (`test_binom_matches_the_exact_form_for_whole_n_and_half_integer_k`, 28 grid points including (100, 1000.5)).

## Notes

- Root causes in `src/xsf/binom.rs` (a translation of SciPy's `binom.h`, with some changes of its own):
  1. Lines 116-126: the branch for k > 1e8 |n| applies a two-term large-k expansion (DLMF 5.11.13) even when k is of order 1, where the neglected terms are of size n^2 / k^2 relative, not small enough. Whole k reaches this branch too when |n| <= 1e-8, because the product branch is skipped there.
  2. Lines 75-86: for whole k below 20 the product forms each factor as `f64::from(i) + n - kx`, which rounds n to the precision of i before subtracting kx. The factor with i = kx should be exactly n but carries an absolute error up to kx * 2^-53, a relative error of about kx 2^-53 / |n|.
  3. Line 149: for whole n with 1 + n - k < 0 the result is `1.0 / (n + 1.0) / beta(a, 1.0 + k)` with a = 1 + n - k; cephes `beta` at a large negative non-integer a and large b goes through logarithms of gamma functions and `exp` amplifies their rounding (|ln B| is about 330 at (100, 1000.5)), and it underflows to 0 or loses digits when B is beyond the double range though binom is not.
- Negative whole n with whole k of 0 or more has a value and is not a pole (question 17, owner, 2026-12-25): see "Negative whole n". At any other k it is a pole, where xsf returns NaN (convention).
- Line numbers are those of 0.7.0.
- Off-grid (scratch scan, not committed, rule 6): mpmath `binomial` with 40 extra digits.
  - numpy `default_rng(90)`: 300 points n = +-10^U(-15, -1) with whole k from 1 to 19, and 300 with non-integer k = U(0, 5). Whole k: 46 of 141 beyond 1e-13 for |n| < 1e-8 (worst 5.7e-10), 111 of 114 for |n| from 1e-8 to 1e-3 (worst 1.1e-7 at n = 1.25e-8, k = 19), 10 of 45 for |n| from 1e-3 to 0.1 (worst 8.0e-13). Non-integer k: 68 of 158 for |n| < 1e-8 (worst 3.9e-10), 5 of 88 for |n| from 1e-8 to 1e-3 (worst 8.5e-11), none above that.
  - numpy `default_rng(91)`: 200 points with whole n from 2 to 199 and k a whole number from 300 to 4999 plus 0.5. Of the 189 with a normal result, 64 are beyond 1e-13 (worst 4.5e-13 at (172, 2891.5); the smallest failing n is 76 and the smallest failing k - n is 159.5); of the 11 with a subnormal result, 6 fail (worst 2.6e-4 by the repository's error measure, which is relative to 2.2e-308 there).
  - The part 63 scan (`default_rng(63)`, n = 10^U(-15, -2), non-integer k U(0, 5), 300 points) found 83 beyond the allowance, worst 1.0e-9.
- Gap-map row `scipy.special.binom` (verdict "inaccurate").
- **xsf 0.8.0** (part 147, 2026-12-25): groups 1 to 3 are not fixed; the program above prints the same digits, and the same 71 points fail with the same values.

## Negative whole n (fixed in 0.8.0)

For whole k of 0 or more, binom(n, k) = n (n - 1) ... (n - k + 1) / k! is a polynomial in n and has a value at every n (DLMF 1.2.6), also at a negative whole n: binom(-5, 3) = -35. Until part 147 the dataset tagged these points `pole`, so NaN counted as a convention. By the owner's answer to question 17 (2026-12-25) the value is what counts, and the 22 points of the `binom` dataset (n = -1 and -5, k in {0, 1, 2, 3, 5, 10, 19, 20, 25, 100, 1e5}) are ordinary points.

| Input (n, k) | xsf 0.7.0 | xsf 0.8.0 | mpmath (true value) | SciPy `binom` |
|---|---|---|---|---|
| (-1, 5) | NaN | -1 | -1 | NaN |
| (-5, 3) | NaN | -35 | -35 | NaN |
| (-5, 100) | NaN | 4598126 | 4598126 | NaN |
| (-5, 1e5) | NaN | 4167083347916875000 | 4167083347916875000 | NaN |

- xsf 0.7.0 is wrong at all 22 (NaN, which would be medium on its own), and so is SciPy 1.18.1 (NaN too). xsf 0.8.0 is right at all 22, so no point is listed for it in `expected.rs`.
- Second opinion (SciPy has none): (-1)^k C(k - n - 1, k), an ordinary binomial coefficient, exact in whole numbers (`test_binom_at_negative_whole_n_matches_the_exact_integer`), and the exact product (`test_binom_matches_the_exact_product_for_integer_k`), both in `reference/tests/test_functions.py`.
- Cause in 0.7.0: `src/xsf/binom.rs` returned NaN for every negative whole n before anything else, as SciPy does. 0.8.0 uses the identity above.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(14715)`, 4,000 points with n = -10^U(0, 9) and k up to 1e5, both whole, against the exact integer): 0.7.0 is NaN at every point (at 2,176 of them the true value is below the largest double), 0.8.0 is right at all, worst error 6.5e-16.
- No other crate checked on `binom` takes a negative n: statrs, scirs2-special and num-integer's checks here use unsigned whole numbers.
