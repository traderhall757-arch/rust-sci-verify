# 081: statrs Multinomial pmf and ln_pmf lose digits, return 0 or -inf, or panic

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Multinomial`,
  methods `pmf` and `ln_pmf`, and `Multinomial::new`, which normalises the
  weights)
- **Severity:** high (silently wrong answers: pmf 0 and ln_pmf -inf where
  the probability is 1/2, ln_pmf 0 or -inf where it is finite and not 0,
  up to 7 digits lost from 1,000 trials on, and a panic for counts that add
  up past the largest u64)
- **Status:** approved (Claude, checklist complete, 2026-12-06). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 251 of 910 points of
  `reference/data/multinomial_pmf.jsonl` (tolerance 2e-13) and 272 of 910
  of `reference/data/multinomial_logpmf.jsonl` (tolerance 1e-13). The
  exact lists are `MULTINOMIAL_PMF` and `MULTINOMIAL_LOGPMF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Five causes,
  by weight vector w on the grid:
  - **Cancellation** (153 pmf, 130 ln_pmf points, every ordinary w): from
    n = 1,000 trials on. log n! and the log x_i! reach 1.7e9 at n = 1e8
    and cancel to about -20, so their rounding errors stay. Worst errors
    by n (pmf, ln_pmf): 1.5e-12 and 2.5e-13 at n = 1,000, 2.1e-11 and
    3.0e-12 at 1e4, 2.9e-9 and 2.5e-10 at 1e6, 2.9e-7 and 1.2e-8 at 1e8.
    Off the grid (below) from n = 180 (pmf) and n = 550 (ln_pmf).
  - **A ratio next to 1** (1 pmf, 22 ln_pmf points, w = (1, 1e-20) and
    (1e-300, 1)): w_i / S rounds to 1, so ln p_i = 0 and ln_pmf is 0 where
    it is -n 1e-20 or -n 1e-300 (all trials in that category), from n = 1;
    at n = 1e8 pmf is 1 instead of 1 - 1e-12. More generally ln p_i has an
    absolute error of about 1e-16, which is large next to a small log pmf
    (any w with a ratio within about 1e-3 of 1, off the grid).
  - **A ratio below the smallest double** (11 ln_pmf points,
    w = (1e-200, 1e200), all n >= 1 trials in the first category):
    1e-200 / 1e200 = 1e-400 rounds to 0, so ln_pmf is -inf where it is
    -921.03 n. pmf passes: the true value is below the smallest double.
  - **The weights' sum overflows** (96 pmf, 108 ln_pmf points,
    w = (1e308, 1e308) and (M, 1, M), M the largest double): the sum is
    inf, every p_i = w_i / inf is 0, so pmf is 0 and ln_pmf -inf at every
    point with n >= 1 trials, where the true probabilities are about 1/2
    per trial (pmf 1/2 at n = 1).
  - **Counts adding up past the largest u64** (1 pmf, 1 ln_pmf point,
    w = (1, 1), n = 0, x = (2^63, 2^63)): the sum `x.iter().sum::<u64>()`
    overflows, so a debug build panics ("attempt to add with overflow"),
    as in the check (test profile). A release build wraps to 0 = n and
    returns pmf 0 (right) and ln_pmf -8.0e20 (true value -inf).

  Off the support (counts not adding up to n, or a count in a category of
  weight 0) statrs returns exactly 0 and -inf, as it should (192 ln_pmf
  points tagged pole, all pass).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 081: statrs 0.19.1 Multinomial::pmf and ln_pmf lose digits or fail.
use statrs::distribution::{Discrete, Multinomial};

fn show(label: &str, w: &[f64], n: u64, x: &[u64]) {
    let d = Multinomial::new(w.to_vec(), n).unwrap();
    let x: Vec<u64> = x.to_vec();
    let r = std::panic::catch_unwind(|| (d.pmf(&x.clone().into()), d.ln_pmf(&x.clone().into())));
    match r {
        Ok((p, l)) => println!("{label}: pmf {p:e}, ln_pmf {l:e}"),
        Err(_) => println!("{label}: panicked"),
    }
}

fn main() {
    std::panic::set_hook(Box::new(|i| eprintln!("panic: {}", i.payload().downcast_ref::<&str>().unwrap_or(&"?"))));
    let m = f64::MAX;
    show("A (0.3, 0.7), n 1e3, x (314, 686)  ", &[0.3, 0.7], 1000, &[314, 686]);
    show("B (0.3, 0.7), n 1e8, x (3e7, 7e7)  ", &[0.3, 0.7], 100_000_000, &[30_000_000, 70_000_000]);
    show("C (1, 1e-20), n 1e8, x (1e8, 0)    ", &[1.0, 1e-20], 100_000_000, &[100_000_000, 0]);
    show("D (1e-300, 1), n 10, x (0, 10)     ", &[1e-300, 1.0], 10, &[0, 10]);
    show("E (1e-200, 1e200), n 1, x (1, 0)   ", &[1e-200, 1e200], 1, &[1, 0]);
    show("F (1e308, 1e308), n 1, x (1, 0)    ", &[1e308, 1e308], 1, &[1, 0]);
    show("G (M, 1, M), n 2, x (1, 0, 1)      ", &[m, 1.0, m], 2, &[1, 0, 1]);
    show("H (1, 1), n 0, x (2^63, 2^63)      ", &[1.0, 1.0], 0, &[1 << 63, 1 << 63]);
}
```

Output, `cargo run` (debug build):

```
A (0.3, 0.7), n 1e3, x (314, 686)  : pmf 1.710912981960322e-2, ln_pmf -4.068143050372328e0
B (0.3, 0.7), n 1e8, x (3e7, 7e7)  : pmf 8.705633525806022e-5, ln_pmf -9.348955117166042e0
C (1, 1e-20), n 1e8, x (1e8, 0)    : pmf 1e0, ln_pmf 0e0
D (1e-300, 1), n 10, x (0, 10)     : pmf 1e0, ln_pmf 0e0
E (1e-200, 1e200), n 1, x (1, 0)   : pmf 0e0, ln_pmf -inf
F (1e308, 1e308), n 1, x (1, 0)    : pmf 0e0, ln_pmf -inf
G (M, 1, M), n 2, x (1, 0, 1)      : pmf 0e0, ln_pmf -inf
panic: attempt to add with overflow
H (1, 1), n 0, x (2^63, 2^63)      : panicked
```

`cargo run --release` prints the same lines A to G, and for H
`pmf 0e0, ln_pmf -7.998770092192604e20` (the sum wraps to 0).

## Expected

| w, n, x | Crate pmf / ln_pmf | mpmath (true value) pmf / ln_pmf | SciPy pmf / logpmf | Rel. error |
|---|---|---|---|---|
| (0.3, 0.7), 1000, (314, 686) | 0.01710912981960322 / -4.068143050372328 | 0.017109129819617686 / -4.0681430503714821 | 0.01710912981962656 / -4.0681430503709635 | 8.5e-13 / 2.1e-13 |
| (0.3, 0.7), 1e8, (3e7, 7e7) | 8.705633525806022e-5 / -9.348955117166042 | 8.7056342482221606e-5 / -9.3489550341834419 | 8.705633201495908e-5 / -9.348955154418945 | 8.3e-8 / 8.9e-9 |
| (1, 1e-20), 1e8, (1e8, 0) | 1 / 0 | 0.999999999999 / -1.0e-12 | 1 / 0 | 1.0e-12 / 1 |
| (1e-300, 1), 10, (0, 10) | 1 / 0 | 1.0 (rounded) / -1.0e-299 | 1 / 0 | 0 / 1 |
| (1e-200, 1e200), 1, (1, 0) | 0 / -inf | 1e-400 (0 as a double) / -921.03403719761827 | 0 / -inf | 0 / inf |
| (1e308, 1e308), 1, (1, 0) | 0 / -inf | 0.5 / -0.69314718055994531 | NaN / NaN | 1 / inf |
| (M, 1, M), 2, (1, 0, 1) | 0 / -inf | 0.5 / -0.69314718055994531 | NaN / NaN | 1 / inf |
| (1, 1), 0, (2^63, 2^63) | panic (debug) | 0 / -inf (counts add up to 2^64, not 0) | 0 / -inf | none (no result) |

M is the largest double, 1.7976931348623157e308. Relative errors of
results below the smallest normal double are measured relative to it
(`docs/conventions.md`).

The true value: pmf(x) = n! / (x_1! ... x_k!) prod (w_i / S)^x_i with
S = sum w_i (exact, from the double weights), where the counts add up to
n, and 0 elsewhere (log 0 = -inf, tagged pole). The route
(`_mp_multinomial_logpmf`) sums log-gamma terms at 100 extra bits and
takes log(w_i / S) from the exact ratio, through log1p of the exact
complement where the ratio is above 1/2 (so (1, 1e-20) keeps its digits).
It is tested in `reference/tests/test_functions.py` against the exact
product in fractions for n <= 171 (538 points), against the binomial route
(`_mp_binom_pmf`, independent) for k = 2, and against a chain of binomials
for k > 2 at every grid point; and the pmf sums to 1 over all count
vectors for small n. mpmath agrees at 50 and 100 digits (the generator
enforces this).

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, debug and release builds, output above).
2. **Arbiter checked**: mpmath at 50 and 100 digits (enforced by the
   generator); the route is tested against the exact product, the
   binomial route and a chain of binomials (above).
3. **Second opinion**: SciPy uses the same naive sum and is within
   tolerance at only 25 of the 523 failing points (it is wrong with
   statrs at the cancellation points, gives 0 and -inf at the ratio
   below the smallest double, and NaN where the sum overflows), so the
   second opinion is the second mpmath route: the binomial and the chain
   of binomials agree with the route to 45 digits or more at every grid
   point on the support
   (test above). A careful double method (Loader's saddle-point form for
   k categories, in the test file) is within 2 ulps of the true log pmf at
   every grid point.
4. **Off-grid**: 3,000 random (w, n, x) (Python `random.Random(20261238)`):
   k uniform in 2..6; w uniform in [0, 1) (45%), 10^u with u uniform in
   [-300, 300] (20%), whole numbers 0..10 (10%), one weight 1 and the
   others 10^-u times a uniform number, u in [15, 300] (10%), or each one
   of 1e308, M, 5e-324, 1, 0.5, 1e300 (15%); n uniform in 0..20 (20%) or
   10^u rounded, u uniform in [0, 9]; x the rounded mean moved by up to 3
   standard deviations between two random categories (85%) or a random
   composition of n (15%), with one extra trial (off the support) 5% of
   the time. Release build of a fresh project. The 185 points off the
   support are right (0 and -inf). Of the 2,815 on it:
   - the weights' sum overflows (211): pmf wrong at 152, ln_pmf at 208
     (0 and -inf; the others have a true pmf below the smallest double);
   - a ratio w_i / S rounds to 0 where x_i > 0 (97): ln_pmf -inf at all
     97 (pmf right: the true value is below the smallest double);
   - the largest ratio within 1e-3 of 1 (893): ln_pmf wrong at 637, from
     n = 1, errors up to 100%; pmf wrong at 27, from n = 1,428, up to
     4.5e-7;
   - the rest (1,614): pmf wrong at 766, from n = 180, worst 3.4e-6;
     ln_pmf wrong at 659, from n = 550, worst 3.3e-7.

   The careful method above is within tolerance at all 2,815 (worst pmf
   7.5e-14, ln_pmf 4.3e-16) and -inf at the 185 off the support, so the
   tolerances do not cause the failures. Also 500 random count vectors
   adding up past 2^64 (`random.Random(20261239)`, k in 2..5, equal
   weights, half with n the wrapped sum): a debug build panics at all
   500; a release build returns ln_pmf -inf at the 250 whose wrapped sum
   is not n (right by accident) and a finite ln_pmf near -1.6e21 at the
   250 whose wrapped sum is n (true value -inf).
5. **Root cause** (from the source, `src/distribution/multinomial.rs`):
   - `new_from_nalgebra` accepts any weights with a positive sum, including
     an infinite one, and divides them by their sum
     (`p.unscale_mut(p.lp_norm(1))`), so an overflowing sum makes every
     p_i 0, a ratio below the smallest double becomes 0, and a ratio within
     half an ulp of 1 becomes 1;
   - `ln_pmf` is ln_factorial(n) - sum ln_factorial(x_i) +
     sum over x_i > 0 of x_i ln(p_i): the log-factorials are large and
     cancel (their errors of about 2^-53 of their size stay), x_i ln p_i
     carries the rounding of p_i times x_i, and ln(p_i) of a rounded p_i
     near 1 has an absolute error of about 1e-16;
   - `pmf` is `ln_pmf(x).exp()`, which carries the log's absolute error
     as a relative error;
   - `x.iter().sum::<u64>()` is unchecked, so it panics in debug builds
     and wraps in release builds.

   Loader's form (the careful method above: deviances bd0 >= 0 that do
   not cancel, n p_i in double-double from the exact weights scaled by a
   power of 2, logs of tiny ratios from their exponents) and a checked
   sum of the counts give results within tolerance at every grid and
   random point (tested for the grid in `reference/tests/test_functions.py`).

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 17 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Multinomial` | the pmf sums to 1 | 17 | `PROPERTIES_MULTINOMIAL` |

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). `ln_pmf` is Loader's form for each category: Stirling remainders and the deviance of the count from n p, with the rounding error of p kept from the constructor. Ratios next to 1, below the smallest normal number (their square root is kept) and weights whose sum overflows are handled as in finding [077](077-statrs-categorical.md), and the counts are added up in 128 bits. `new` refuses an infinite weight. No signature changes.

- **On the data:** all 251 `pmf` and 272 `ln_pmf` points pass, worst 4.4e-14 and 3.8e-16. The property checks pass too.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it), with 2 to 9 categories and up to 1e17 trials: none of 32,000 `pmf` and as many `ln_pmf` values is beyond the limits, worst 7.3e-14 and 1.7e-15; the release misses them at 6,174 and 20,402.
- **Speed:** `pmf` 142 ns instead of 38 for 2 categories, 568 instead of 144 for 10.
