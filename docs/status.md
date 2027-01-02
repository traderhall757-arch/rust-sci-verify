# Status

_Updated at the end of every session. Start here._

## Done

- **Milestone 1a** ([PR #1](https://github.com/traderhall757-arch/rust-sci-verify/pull/1), merged):
  workspace, `harness` crate, `reference/` generator (mpmath 1.4.1 at 50+100
  digits, SciPy 1.18.1, NumPy 2.5.4, Python 3.13, uv lockfile), data format
  schema 1, dataset `erfcx`, `check-puruspe`, CI jobs fmt / clippy / test /
  reference-fresh.
- **Milestone 1b** ([PR #2](https://github.com/traderhall757-arch/rust-sci-verify/pull/2), merged):
  CI jobs `coverage` (minimum 90% of lines), `guardrails`, `mutants` (PR diff: no
  surviving mutants unless excluded with a reason; weekly: at least 95%); weekly
  workflow; SessionStart hook. See `docs/guardrails.md`.
- **Milestone 2** (reproduce the pilot findings), one PR per function family:
  1. **erfc** ([PR #3](https://github.com/traderhall757-arch/rust-sci-verify/pull/3)): statrs `erfc`, finding 004 (low: about 10 digits; 111 of 281 points); new `check-statrs` crate; harness `Expected` lists all points of a finding.
  2. **gamma** ([PR #4](https://github.com/traderhall757-arch/rust-sci-verify/pull/4)): statrs `gamma`, finding 003 (high: finite at poles, early overflow; 187 of 901 points).
  3. **gammainc** ([PR #5](https://github.com/traderhall757-arch/rust-sci-verify/pull/5)): puruspe `gammp`, finding 002 (medium: NaN for a >= 100; 78 of 192 points); tolerance 1e-12. Also the CI fix: the `mutants` job passes when changed code has nothing to mutate.
  4. **betainc** ([PR #6](https://github.com/traderhall757-arch/rust-sci-verify/pull/6)): puruspe `betai`, finding 001 (high: 0 instead of 0.5 at a = b = 1e4; 336 of 639 points); tolerance 1e-12.
  5. **kv** (last PR): puruspe `Kn` is right where SciPy is wrong: K_100(0.0631) = inf in SciPy, 5.875e305 in mpmath and puruspe (the pilot quoted 5.92e305 at x = 0.063096); 8 "SciPy wrong" points, no finding.

  All four findings are **approved by owner** (2026-10-14); none is reported
  upstream (that needs a separate approval per report).
- **Milestone 2 complete** ([PR #7](https://github.com/traderhall757-arch/rust-sci-verify/pull/7), merged).
- **Milestone 3** (diagnose `puruspe::betai`; [PR #8](https://github.com/traderhall757-arch/rust-sci-verify/pull/8), merged): root cause in
  [finding 001](../findings/001-puruspe-betai.md). Three bugs cause the wrong
  answers: missing parentheses in the quadrature integrand (every input with
  a, b > 3000 gives 0 or -0), a branch chosen by the sign of an underflowed
  value (-0 instead of 1), and a mistyped continued-fraction switch point
  (3% error at (1e4, 1e3, 0.9)). A fourth issue, the prefactor built from
  puruspe's 7-term `ln_gamma`, causes the 1e-11 to 6e-10 accuracy loss and is
  not fixed. New:
  - `fixes/puruspe/0001-Fix-betai-for-large-a-and-b.patch`: three-line fix plus a
    regression test, against puruspe 0.4.4 (= upstream `main`). **Not submitted.**
  - `crates/puruspe-fix`: verbatim copy of the patched code, checked as
    `puruspe_fix::betai`: no wrong answers left; worst error 5.15e-10 (CI bound
    6e-10). Report `reports/puruspe-fix-0.1.0.md`.
  - Dataset `betainc_large` (144 points, a, b in 3001..1e5): puruspe 0.4.4 is
    wrong at all of them.
  - Guardrail 9, `scripts/check_fixes.py`: the fix crate must equal the patch,
    and the patched crate's own tests must pass (CI `guardrails` job).
  - Mutation testing now runs the whole workspace's tests per mutant
    (`test_workspace = true`); 22 equivalent mutants in the copied upstream
    code are excluded with reasons in `.cargo/mutants.toml`.

- **Milestone 3 follow-up** (revise fix 3;
  [PR #10](https://github.com/traderhall757-arch/rust-sci-verify/pull/10), merged): a 20,000-point random check (SciPy, then mpmath for every
  difference above 1e-9) showed that puruspe 0.4.4's switch between its two
  continued fractions also gives **wrong answers at ordinary parameters**
  (a or b <= 3000): up to a factor of 1e37 when 1/a + 1/b < 1, up to 80% for
  b < 2 with x near 1 (e.g. `betai(1, 0.5, 0.9999999999)` = 0.197, true
  0.99999). The first fix 3 lost accuracy for small b (up to 1.1e-8).
  - Fix 3 now switches at the mean a / (a + b) (as Boost.Math does for
    a, b >= 1): no wrong answers left; worst 1.1e-9 on the random check
    where a or b <= 3000 (first fix 1.1e-8). Up to 4.8e-6 on results below
    1e-115 with a, b > 3000: the known prefactor floor (bug 4).
  - New dataset `betainc_switch` (186 points: small b with x = 1 - y, and
    points between the old and Numerical Recipes switch points). puruspe
    0.4.4 fails 170 (66 wrong answers); the fix fails 144, worst 3.0e-9.
  - Patch regenerated; its regression test now also fails with the first
    fix. The fix crate has per-dataset error bounds (2.5e-10 `betainc`,
    tightened from 6e-10; 5e-10 `betainc_large`; 3.5e-9 `betainc_switch`).
  - Draft upstream PR text with the disclosure line "submitted by me on the
    project's behalf" in `fixes/README.md`.

- **Milestone 4, part 1: `yv`** (Bessel Y; [PR #12](https://github.com/traderhall757-arch/rust-sci-verify/pull/12), merged):
  - Datasets `yv` (120 points, x <= 20, tolerance 1e-13) and `yv_large`
    (80 points, x from 50 to 1e6, tolerance 5e-10), integer orders 0..500.
    Tolerances come from the condition number |x Y'/Y| (tested); SciPy's
    worst is 5.0e-14 and 2.6e-11.
  - `puruspe::Yn` passes both (worst 3.4e-14 and 5.5e-11).
  - `puruspe::Jnu_Ynu` fails 29 points: **finding 005**, approved by owner (2026-10-14). It panics
    for x above about nu + 9832 (Numerical Recipes' continued fraction hits its
    10,000-iteration cap) and loses accuracy as x grows (1.4e-9 at
    Y_500(1e4); up to 4e-7 off the grid).

- **Milestone 4, part 2: `jv`** (Bessel J; [PR #14](https://github.com/traderhall757-arch/rust-sci-verify/pull/14), merged):
  - Datasets `jv` and `jv_large`: the `yv` grids and tolerances (1e-13 and
    5e-10, from the condition number |x J'/J|, tested). SciPy returns 0 for
    J_200(5) = 4.8e-296 ("SciPy wrong"); its worst on `jv_large` is 2.0e-10.
  - `puruspe::Jn` fails 27 points: **finding 006** (high), approved by
    Claude after the checklist. Wherever the true J_n(x) underflows (x well
    below n) it returns inf or an arbitrary number (J_500(1) = 0.0046,
    J_500(20) = 1.8e90). Root cause: puruspe's `ldexp` returns infinity
    instead of 0 on underflow; confirmed by swapping in a correct `ldexp`.
    Accurate where J is a normal double.
  - `puruspe::Jnu_Ynu`'s J result fails 55 points: finding 005 extended
    (approved by Claude after the checklist): the same panics, NaN where J
    underflows (19 points), accuracy loss up to 8.9e-13 on `jv`, 1.9e-8 at
    J_200(1e4), 1.3e-9 off the grid for non-integer orders at small x.
  - Correction to finding 005: the panic boundary is not exactly
    x = nu + 9845; panics start near nu + 9832 and alternate with values up
    to about nu + 9851.

- **Milestone 4, part 3: `iv`** (modified Bessel I; [PR #15](https://github.com/traderhall757-arch/rust-sci-verify/pull/15), merged):
  - Datasets `iv` (the `yv` grid, 1e-13), `iv_large` (integer orders,
    x = 50..1000 across the overflow edge, 17 `overflow` tags, 2e-13) and
    `iv_nonint` (orders 0.25..200.75, x = 1e-5..700, 2e-13); tolerances from
    |x I'/I| (tested). SciPy returns inf for I_100(720) = 7.1e307.
  - `puruspe::In` fails 48 points: **finding 007** (high), approved by
    Claude after the checklist. Three bugs: inf or arbitrary numbers where
    I_n(x) is tiny (finding 006's `ldexp`, plus `ans` underflowing before
    normalisation), inf for every x > 709.78 (`exp(x)` overflows in `i0`),
    errors up to 1.2e-3 for x >> n (Miller start order too low).
  - `puruspe::Inu_Knu`'s I result fails 49 points: **finding 008** (high),
    approved by Claude after the checklist. NaN where I underflows; inf for
    x above about 714 (subnormal K in the Wronskian); accuracy loss from the
    accumulated recurrence factor `fact` (confirmed; finding 005's J loss
    has the same code) and from cancellation at small x for negative
    fractional order.

- **Milestone 4, part 4: standard normal distribution** (statrs `Normal`;
  [PR #16](https://github.com/traderhall757-arch/rust-sci-verify/pull/16), merged):
  - Datasets `norm_cdf` and `norm_sf` (441 points each: x = -40..40 step 0.25
    plus decades, tolerance 4e-13 from the condition number |x phi/Phi|,
    which reaches 1408 at x = -37.5; tested) and `norm_ppf` (138 points, both
    tails, the bulk, 1/2 +- 10^-k; p = 0 and 1 tagged `pole`; 1e-13). The
    quantile reference is Newton's method on log Phi, tested against
    `sqrt(2) erfinv(2p - 1)` and Phi(ppf(p)) = p. SciPy flushes subnormal
    cdf values at x = -37.75 and -38 to 0 ("SciPy wrong").
  - `Normal::inverse_cdf` passes every point (worst 2.6e-16).
  - `Normal::cdf` and `Normal::sf` fail 155 points each (up to 1.03e-10):
    **finding 009** (low), approved by Claude after the checklist. Root cause
    is statrs's `erfc` (finding 004), now **confirmed**: rounding its 13
    interval constants to float, as Boost does, makes `erfc`, `cdf` and `sf`
    pass every grid point and a 20,000-point random scan.
  - Only mean 0, sd 1 is checked; other parameters use the same `erfc` call.

- **Milestone 4, part 5: Student's t distribution** (statrs `StudentsT`;
  [PR #17](https://github.com/traderhall757-arch/rust-sci-verify/pull/17), merged):
  - Datasets `t_cdf` and `t_sf` (1007 points each: 19 df from 0.1 to 1e8 x
    53 x from -1e300 to 1e300) and `t_ppf` (513 points: the same df x 27 p
    from 5e-324 to 1 - 1e-15; p = 0, 1 tagged `pole`, 7 `overflow`). All
    tolerances 2e-13: cdf/sf from the condition number |x f/F| (worst 901 at
    df = 1e8, x = -30), ppf from |log|x|| (worst 689.6); both tested. The
    reference is a new continued fraction for I_x(a, 1/2) (`_mp_betainc_cf`,
    DLMF 8.17.22), because `mpmath.betainc` fails to converge for df >= 1e5;
    tested against the series, `mpmath.betainc`, closed forms for df = 1, 2,
    3, and the 2F1 form at 300 digits. SciPy is wrong at 5 cdf, 5 sf and 36
    ppf points (e.g. it returns 0 at p = 1/2 +- 1e-10 for df = 4).
  - `StudentsT::cdf` and `sf` fail 144 points each: **finding 010** (high),
    approved by Claude after the checklist. 0 for |x| > 1.34e154 (x^2
    overflows), exactly 0.5 for x^2/df below about 1e-15 (1 - h formed from a
    rounded h, and a 1e-15 cut-off in `beta_reg`), and errors growing with df
    (8.9e-8 at df = 1e8 on the grid, 4.3e-4 off it). All causes confirmed
    with a switchable copy of `beta_reg`.
  - `StudentsT::inverse_cdf` fails 219 points: **finding 011** (high),
    approved by Claude after the checklist. It **never returns** at 23 points
    (every p for df = 1e8: the Newton step's density overflows to inf and
    AS 109's step-shrinking loop has no limit), panics for p < 7.4e-163,
    cuts tails off near 1e8 (-9.2e7 for -3.2e19), returns sqrt(df 2^-53)
    near p = 1/2, and is off by up to 67% for large df (AS R83's absolute
    stopping rule).
  - Harness: new `Check::run_with_time_limit` and `Outcome::Timeout` ("no
    result within N s", always crate wrong; `docs/conventions.md`), so an
    endless loop in a crate cannot hang CI. `t_ppf` uses a 5 s limit.

- **Milestone 4, part 6: gamma and chi-squared distributions** (statrs
  `Gamma`, `ChiSquared`;
  [PR #18](https://github.com/traderhall757-arch/rust-sci-verify/pull/18), merged):
  - Datasets `gamma_cdf` and `gamma_sf` (538 points each: 16 shapes from 0.01
    to 1e6 x x from 0 to 1e300 plus a + k sqrt(a); tolerance 1e-12, the
    `gammainc` tolerance, since with rate 1 this is P(a, x)) and `gamma_ppf`
    (432 points: same shapes x 27 p; p = 1 tagged `pole`, p = 0 untagged
    because the quantile is 0; 2e-13 from the largest |log x| 691.3, tested).
    `mpmath.gammainc` does not converge at a = 1e6, so the reference is the
    series DLMF 8.7.1 / continued fraction DLMF 8.9.2, tested against
    `mpmath.gammainc`, the finite sum DLMF 8.4.10 up to a = 1e6, and closed
    forms. SciPy is wrong at 3 cdf/sf points (2.1e-10 at a = 1e6) and 6 ppf
    points (p = 5e-324 for a >= 100).
  - `ChiSquared(k)` is statrs's `Gamma(k/2, 1/2)`, so it is checked on the
    same data (df = 2a, at 2x, half its quantile): cdf/sf bit-identical to
    `Gamma`, quantile failing at partly different points.
  - `cdf`/`sf` fail 22 and 21 points: **finding 012** (low), approved by
    Claude after the checklist. Digits lost for shape >= about 750 (1.2e-9 on
    the grid, 3.4e-9 off it): the log prefactor a ln x - x - ln Gamma(a)
    cancels between terms near 1.3e7 (statrs's `ln_gamma` itself is within
    about 1 ulp); subnormal results are flushed to 0 by an `ax < -709.78`
    shortcut.
  - `inverse_cdf` fails 170 points for each distribution: **finding 013**
    (high), approved by Claude after the checklist. About 9.3e-10 for every
    quantile below 1e-9 (the convergence test is effectively absolute 1e-9),
    0.2% off at p = 1 - 1e-15 (solves cdf = p instead of sf = 1 - p), up to
    8% off in the far lower tail for large shape (100-step cap returns an
    unconverged iterate), plus finding 012's errors. No hangs; the checks
    still use `run_with_time_limit` and run before `t_ppf`.

- **Milestone 4, part 7: the `special` crate, incomplete beta** (special
  0.14.2 `Beta::inc_beta`, `Beta::inv_inc_beta`;
  [PR #19](https://github.com/traderhall757-arch/rust-sci-verify/pull/19), merged):
  - special is MIT OR Apache-2.0. It exports `Beta` (inc_beta, inv_inc_beta,
    ln_beta), `Gamma` (gamma, digamma, trigamma, inc_gamma, ln_gamma), and
    with default features `Elliptic` and `LambertW`. Its default build is
    `no_std`: `ln`, `exp`, `lgamma`, `tgamma` come from the libm crate. New
    crate `check-special` pins `special = "=0.14.2"` with default features.
  - New dataset `betaincinv` (1620 points: the betainc a, b x 20 p from 0 to
    1, including 5e-324 and the doubles nearest 1 - 1e-15; 2e-13 from the
    largest |log x| 700.0, tested). Reference: Newton on log I in
    s = log(x / (1 - x)) with the continued fraction, tested against the
    series and closed forms for b = 1, a = 1, a = b = 1/2. p = 0 and 1 give
    the support's ends (untagged). One point (a = 1, b = 2, p = 5e-324) is an
    exact rounding tie and is `unstable-reference`. SciPy fails 105 points
    (NaN, 2.2e-308 for underflowing quantiles, up to 911x off at
    p = 5e-324).
  - `inc_beta` on the three betainc datasets fails 182 of 969 points (worst
    4.0e-9): **finding 014** (low), approved by Claude after the checklist.
    Prefactor from separately rounded logs up to 2.2e6 (139 points), series
    cut-off too early when terms shrink slowly (12; up to 14.8 million terms,
    0.13 s per call), rounding over long series (lead, 31). Off the grid:
    2,362 of 10,000, all with max(a, b) >= 283.8, worst 6.0e-10.
  - `inv_inc_beta` fails 462 of 1620: **finding 015** (high), approved by
    Claude after the checklist. p < 1.5e-162: NaN start (p * p underflows),
    then a `debug_assert!` panic in debug builds (CI) and an **endless
    loop** in release builds (161 points). 7 more endless loops in the far
    tails of large parameters (Newton step -inf, no iteration limit).
    Quantiles below about 4.6e-14 wrong (109 points, up to a factor of
    1e188: absolute stopping rule, start clamped to 1e-4, Newton in x),
    16 more off by up to 1.9e-4, 169 small (mostly finding 014's error).
    Off the grid 1,520 of 3,000 fail, 809 never return. It is the original
    of statrs's `inv_beta_reg` (finding 011: same causes).

- **Milestone 4, part 8: the `special` crate, gamma family** (special
  0.14.2 `Gamma::gamma`, `ln_gamma`, `inc_gamma`;
  [PR #20](https://github.com/traderhall757-arch/rust-sci-verify/pull/20), merged):
  - New datasets `gammaln` (956 points: the `gamma` grid, decades to 1e300,
    the overflow edge near 2.55e305, 1 +- d and 2 +- d for d = 1e-5..1e-15,
    large negative non-integers; 2e-13 from the reflection formula's
    cancellation, 664x at x = -2.75; tested), `gammasgn` (its sign, the
    `gammaln` grid without poles, tolerance 0) and `gammainc_large` (P(a, x)
    for a = 1e8..1e20, 51 points, 1e-12; tested against numerical
    integration). SciPy is wrong next to 1 and 2 for `gammaln` (up to 29%)
    and in the lower tail of `gammainc_large` (up to 53%).
  - `gamma` (libm `tgamma`), `ln_gamma` and its sign (libm `lgamma_r`)
    pass every point.
  - `inc_gamma` fails 46 of 781 points: **finding 016** (high), approved by
    Claude after the checklist. It returns exactly 1 for every x > 1e8
    (AS 239's shortcut, kept after special removed the p > 1000 branch that
    preceded it), so it is wrong for every shape above about 1e8; digits
    lost for large shape (log prefix from rounded terms; from a = 800 off
    the grid, 1.2e-9 at 1e6, 2.0e-7 at 1e8); subnormal results flushed to 0.
    All three causes confirmed with a switchable copy.

- **Milestone 4, part 9: the `special` crate, digamma and trigamma** (special
  0.14.2 `Gamma::digamma`, `Gamma::trigamma`;
  [PR #21](https://github.com/traderhall757-arch/rust-sci-verify/pull/21), merged):
  - Harness: new `Check::run_isolated` and `Outcome::Crash` ("crash: stack
    overflow", always crate wrong; `docs/conventions.md`, "Calls that end the
    process"). A stack overflow aborts the process and cannot be caught, so
    such a check evaluates its points in child processes (the same test
    executable running only that check); a dead child's point is recorded and
    a new child continues at the next point. The check goes first in its test.
  - New datasets `digamma` (949 points: the `gammaln` grid's ranges plus the
    double nearest the zero x0 = 1.4616 and x0 +- 1e-5, 1e-10; tolerance
    4e-13 from the reflection formula's cancellation, 1313x at x = -22.75,
    where SciPy's error is 2.8e-13; tested) and `trigamma` (943 points, 1e-13;
    reference uses the reflection formula with `sinpi` for x < 0 because
    `mpmath.psi(1, x)` recurs one unit at a time from negative x; x =
    -999999999999999.5 left out because SciPy's `polygamma(1, x)` never
    returns there). SciPy passes every point of both.
  - `digamma` fails 7 points: **finding 017** (high), approved by Claude after
    the checklist. It recurses once per unit below 8, so it overflows the stack
    and aborts the process for large negative x (from about -1e5 in debug,
    -2e5 in release, on an 8 MiB stack; always below -2^53 and at -inf); and it
    loses all digits next to its zero (wrong sign at the nearest double, up to
    2.1e-3 away off the grid): plain cancellation, no expansion around x0 as
    in Boost and SciPy.
  - `trigamma` fails 31 points: **finding 018** (high), approved by Claude
    after the checklist. Finite at every negative-integer pole, and an error
    growing with |x| for negative x (4.8e-13 at -1000.25, 90x near -1e15):
    `sin(pi x)` of a rounded `pi x`. Confirmed: a `sinpi` removes every
    failure (0 of 5,111) and gives +inf at the poles.

- **Milestone 4, part 10: statrs Beta distribution** (statrs `Beta::cdf`,
  `sf`, `inverse_cdf`; [PR #22](https://github.com/traderhall757-arch/rust-sci-verify/pull/22), merged):
  - New datasets `beta_cdf` and `beta_sf` (1895 points each: the betainc
    a, b x 19 values of x from 0 to 1, including 1e-300 and the doubles
    nearest 1 - 1e-15 and 1, plus mean + k sd; tolerance 1e-12, betainc's;
    the largest prefactor logarithm at a normal result, ln Gamma(2e4) =
    1.78e5, would cost 2.0e-11 if rounded separately; tested). Reference: the
    continued fraction on the converging side with 1 - x exact, tested
    against `mpmath.betainc`, the series in both tails and closed forms.
    SciPy is wrong at a = b = 1/2 next to 0 (sf) and 1 (cdf). The quantile
    uses the existing `betaincinv` data.
  - `cdf` and `sf` fail 156 and 129 points: **finding 019** (high), approved
    by Claude after the checklist. `cdf` returns exactly 1 when x is within
    1e-15 of 1 (`beta_reg` sets its prefactor to 0 there; 9.1% off at
    a = 1e4, b = 0.1); both lose digits for max(a, b) >= 100 (prefactor from
    separately rounded logs; up to 5.0e-10 on the grid, 1.5e-9 off it).
    Confirmed: a bit-exact copy without the cut-off and with an exact
    prefactor fails no grid point.
  - `inverse_cdf` fails 479 of 1620: **finding 020** (high), approved by
    Claude after the checklist. It is special's `inv_inc_beta` (finding 015)
    with the same counts: 161 panics (p < 1.5e-162: NaN start, then
    `beta_reg` unwraps an out-of-range error, in release builds too),
    7 endless loops, 125 wrong small quantiles, 186 small errors.

- **Milestone 4, part 11: statrs F distribution** (statrs
  `FisherSnedecor::cdf`, `sf`, `inverse_cdf`;
  [PR #23](https://github.com/traderhall757-arch/rust-sci-verify/pull/23), merged):
  - New datasets `f_cdf` and `f_sf` (1999 points each: d1, d2 in {0.5, 1, 2,
    5, 10, 30, 100, 1000, 1e5}, every pair, x 21 values of x from 0 to 1e300
    plus 1 + k s around the bulk; tolerance 1e-12, betainc's; condition
    number at most 1648 and prefix logarithm 1.05e6, both tested) and
    `f_ppf` (1620 points: the same pairs x the betaincinv probabilities;
    p = 1 tagged `pole`; 2e-13 from the largest |log x| 690.8, tested).
    Reference: the continued fraction with z = d1 x / (d1 x + d2) and
    y = d2 / (d1 x + d2) formed separately; the quantile is (d2/d1) e^s with
    s = log(z / (1 - z)) from the betaincinv Newton iteration, factored out
    as `_mp_betaincinv_logit` (betaincinv data unchanged). Tested against
    `mpmath.betainc`, the series on the smaller tail, closed forms for
    d1 = d2 = 1, d1 = 2, d2 = 2, and F(ppf(p)) = p. SciPy fails 6 cdf,
    11 sf (up to 6.4e-11) and 101 ppf points (all with p <= 1e-100).
  - `cdf` and `sf` fail 194 and 440 points: **finding 021** (high), approved
    by Claude after the checklist. `sf` forms 1 - z from the rounded z, so it
    is 0 once d1 x / d2 exceeds about 2^53 (117 points) and loses digits as x
    grows (2.6% off at d1 = 1e5, d2 = 0.5, x = 1e10; 138% off the grid);
    `beta_reg`'s 1e-15 cut-off gives exactly 1 next to the ends (20 points
    each); finding 019's prefactor and the 140-iteration cap (which matters
    for shapes near 5e4) cost up to 1.3e-9. All four causes confirmed with a
    bit-exact switchable copy.
  - `inverse_cdf` fails 724 of 1620: **finding 022** (high), approved by
    Claude after the checklist. `inv_beta_reg`'s problems (finding 020):
    162 panics, 7 endless loops, 345 errors in z; plus 210 upper quantiles
    lost in `d2 / (d1 (1/z - 1))` even with the correctly rounded z (+inf,
    values capped near 2^52 d2 / d1, 0.32% off at the median for d1 = 1e5,
    d2 = 0.5).

- **Faster `reference-fresh`** ([PR #24](https://github.com/traderhall757-arch/rust-sci-verify/pull/24), merged):
  - `python -m rsv_reference` runs each dataset in its own fresh process, in
    parallel (driver in `rsv_reference/cli.py`): a full run takes 4 m 42 s
    locally instead of 14 m 46 s, with byte-identical data.
  - On pull requests, `scripts/select_datasets.py` regenerates only the
    datasets whose `Spec` reaches changed definitions in `functions.py`
    (syntax trees), whose data file changed, or that are new. It regenerates
    everything when the generator, environment, workflow or shared code
    changed, or when it cannot follow the code. It prints one line per
    dataset (demo: one Spec changed, 3 s). Guardrail 10 in `docs/guardrails.md`.
  - `main` (runs no longer cancelled) and a new weekly `reference-fresh` job
    (opens a `reference-stale` issue) still regenerate everything; the check
    also fails on untracked data files now.
- **Milestone 4, part 12: statrs Exponential and Erlang distributions**
  (statrs `Exp::cdf`, `sf`, `inverse_cdf`; `Erlang::cdf`, `sf`,
  `inverse_cdf`;
  [PR #25](https://github.com/traderhall757-arch/rust-sci-verify/pull/25), merged):
  - New datasets `expon_cdf` and `expon_sf` (325 points each: x = 10^-k for
    k = 1..20, 0..40 step 0.25, the underflow edge 700..750, decades from
    1e-300 to 1e300, negative x) and `expon_ppf` (138 points, the `norm_ppf`
    probabilities; p = 1 tagged `pole`). Tolerance 1e-13 for all three: the
    inputs are exact and expm1, exp and log1p of an exact argument are within
    an ulp. Reference: `-expm1(-x)`, `exp(-x)`, `-log1p(-p)`, tested against
    the gamma routes with shape 1, `mpmath.gammainc`, the Taylor series and
    `-log(1 - p)` at 1200 bits. SciPy passes every point (worst 2.2e-16).
  - `Exp::sf` is exact at every point; `Exp::inverse_cdf` passes (worst
    2.1e-16).
  - `Exp::cdf` fails 45 of 325: **finding 023** (high), approved by Claude
    after the checklist. It computes `1 - exp(-x)`, so it returns 0 for every
    x below 2^-54 = 5.6e-17 (1e-20 gives 0) and loses digits up to about
    x = 5e-4 (8.3e-8 at 1e-10, 5.7e-13 at 1e-5). Off the grid 9,805 of 20,000
    random x fail. Confirmed: `-expm1(-x)` passes every grid and random
    point.
  - `Erlang` calls `Gamma` for `cdf`, `sf` and `inverse_cdf`, so it is checked
    on the gamma datasets' whole-number shapes (409, 409 and 324 points; the
    report's grid line says so) and fails exactly where `Gamma` does:
    findings 012 and 013 now name it. `GAMMA_PPF` in `expected.rs` is split
    into `GAMMA_PPF_WHOLE` (111, shared with `Erlang`) and
    `GAMMA_PPF_FRACTIONAL` (59); the `Gamma` check lists both, unchanged.
  - Correction to the earlier plan: no statrs continuous distribution except
    `Dirac` uses the generic bisection `inverse_cdf` default (every other one,
    `Erlang` included, has its own), so there is nothing more to check there.
  - Reference generator fix found by this PR's CI: NumPy's AVX-512 `exp`
    differs from the C library's in the last bit, so `expon_sf`'s SciPy column
    depended on the CPU (9 points). `rsv_reference` now disables NumPy's
    `X86_V4` targets before NumPy is imported and refuses to run otherwise;
    regenerating every dataset changes only those 9 values.

- **Milestone 4, part 13: statrs InverseGamma distribution** (statrs
  `InverseGamma::cdf`, `sf`, `inverse_cdf`;
  [PR #26](https://github.com/traderhall757-arch/rust-sci-verify/pull/26), merged):
  - New datasets `invgamma_cdf` and `invgamma_sf` (531 points each: 15 shapes
    0.01 to 1e4 x x = 1/t for the gamma_cdf grid's t, plus 0, 5e-324 and
    1e-310; tolerance 1e-12, gamma's, since F(x) = Q(a, 1/x)) and
    `invgamma_ppf` (405 points: the gamma_ppf probabilities; p = 1 tagged
    `pole`, 3 `overflow`; 2e-13 from the largest |log x| 691.3, tested).
    Shapes stop at 1e4 so that rounding 1/x (which SciPy, Boost and statrs
    all do) costs at most 3.4e-13 (tested). a = 150 was added to the grid
    after the off-grid scan found the quantile's overflow window. The
    reference reuses the gamma routes at 1/x (60 extra bits); the gamma
    quantile was factored into `_mp_gamma_quantile` (either tail), with
    `gamma_ppf` byte-identical. Tested against `mpmath.gammainc` at 1/x and
    closed forms for a = 1 and 1/2. SciPy fails 1 cdf, 1 sf (flushed
    subnormals) and 11 ppf points (p = 5e-324).
  - `cdf` and `sf` **panic** for every x below 5.56e-309 (30 points each):
    **finding 024** (medium), approved by Claude after the checklist.
    `rate / x` overflows to inf and `gamma_ur` / `gamma_lr` unwrap an
    `XInvalid` error. Their other 8 and 10 failures (a >= 1000, worst
    2.5e-11, and two flushed subnormals) are finding 012's, now naming
    `InverseGamma`.
  - `inverse_cdf` fails 38 of 405: **finding 025** (high), approved by Claude
    after the checklist. For shapes from about 108 to 170 the density
    `x^(-a-1) e^(-1/x) / Gamma(a)` overflows to inf, the Newton step becomes
    zero and the search returns its first guess (median of
    `InverseGamma(150, 1)` 12% off; up to 46% off the grid); in the upper tail
    for small shapes the bracket comes from the rounded `cdf` and misses the
    root (up to 77% off the grid); and at subnormal p (up to 3.8%). Causes 1
    and 2 confirmed with a bit-exact copy of `newton_raphson_quantile`.
    `Chi::inverse_cdf` uses the same search.

- **Milestone 4, part 14: statrs one-sample t-test** (statrs
  `stats_tests::ttest_onesample`;
  [PR #27](https://github.com/traderhall757-arch/rust-sci-verify/pull/27), merged):
  - The generator now takes vector inputs (a sample) and several outputs
    (`docs/data-format.md`); every existing data file regenerates
    byte-identical.
  - New dataset `ttest_1samp` (324 points: deterministic samples of n = 2 to
    100 around 0 and 10, nine hypothesised means, three alternatives; outputs
    statistic and p-value; |t| from 0.017 to 3410, p down to 4.3e-253;
    tolerance 5e-12 from the rounding bound max(kappa_p, 1) (kappa_t + n)
    2^-53, largest 4.5e-12, tested). Reference: exact mean and variance, the
    `t_cdf` / `t_sf` routes; tested against exact rational arithmetic and the
    closed forms for 1 and 2 degrees of freedom. SciPy passes every point.
  - `ttest_onesample` fails 60 points: **finding 026** (high), approved by
    Claude after the checklist. Two-sided and "greater" p-values are
    `1 - cdf`: 0 below about 1e-16, digits lost below about 4e-5 (2.9% off
    at 1.8e-15). Off the grid also up to 2.3e-11 in t when the mean nearly
    equals mu (plain summation). Both confirmed: `sf` and a compensated sum
    leave 0 of 2,589 random samples failing.

- **Milestone 4, part 15: statrs chi-squared test and one-way ANOVA** (statrs
  `stats_tests::chisquare`, `stats_tests::f_oneway`;
  [PR #28](https://github.com/traderhall757-arch/rust-sci-verify/pull/28), merged):
  - New datasets `chisquare` (175 points: 2 to 30 categories, equal or
    sloping expected frequencies, totals 100 to 1e6, ddof 0 and 1) and
    `f_oneway` (48 points: 2 to 5 groups of 2 to 30 values around 0 and 100,
    group shifts 0.001 to 30); outputs statistic and p-value; tolerance 5e-12
    from the same rounding bound as `ttest_1samp` (largest 4.2e-12 in both,
    tested). Tested against exact rational arithmetic, closed forms,
    `mpmath.gammainc` / `mpmath.betainc` and, for two groups, the two-sample
    t-test. SciPy is off at 4 `f_oneway` points.
  - `chisquare` fails 29 points (14 of the equal-frequency points with
    `f_exp = None`): **finding 027** (high), approved by Claude after the
    checklist. The p-value is `1 - cdf`, as in finding 026.
  - `f_oneway` fails 34 of 48: **finding 028** (high), approved by Claude
    after the checklist. Textbook one-pass sums of squares lose digits when
    the values are large compared with their spread (F 1.7e-4 off for two
    groups of three values near 1e5), plus the `1 - cdf` p-value.
  - Reference generator fix found by this PR's CI: OpenBLAS picks its kernels
    by CPU, so SciPy's `f_oneway` differed in the last bit between a machine
    with AVX-512 (SkylakeX kernels) and the CI runners (Haswell). The
    generator now pins `OPENBLAS_CORETYPE=Haswell` before NumPy and SciPy are
    imported and refuses to run otherwise; regenerating every dataset changes
    only 15 SciPy values of `f_oneway`.

- **Milestone 4, part 16: statrs skewness test** (statrs
  `stats_tests::skewtest`;
  [PR #29](https://github.com/traderhall757-arch/rust-sci-verify/pull/29), merged):
  - New dataset `skewtest` (210 points: samples of 8 to 100 values with
    quadratic skew, an outlier, or exact symmetry, around 0 and 10; three
    alternatives; outputs z and p-value; tolerance 2e-12 from the rounding
    bound, largest 1.6e-12, tested). Reference: D'Agostino's transform from
    the exact sample skewness; tested against exact rational arithmetic and
    the published SciPy example.
  - `skewtest` fails 149 points. **Finding 029** (high), approved by Claude
    after the checklist, covers 49: it replaces a skewness of exactly 0 by
    1 (as SciPy does), so symmetric data such as 1..8 get z = 1.01 and a
    two-sided p of 0.31 instead of 1; `1 - cdf` p-values; plain summation.
    The other 100 fail only through `Normal::cdf`'s `erfc` (finding 009,
    now naming `skewtest`).

- **Milestone 4, part 17: statrs ln_gamma and digamma** (follow-up; statrs
  `function::gamma::ln_gamma`, `digamma`, on the existing `gammaln` and
  `digamma` data;
  [PR #30](https://github.com/traderhall757-arch/rust-sci-verify/pull/30), merged):
  - `ln_gamma` is documented as the logarithm of Gamma, so it runs on the
    877 `gammaln` points where Gamma(x) > 0 or x is a pole (its NaN where
    Gamma < 0 is its documented answer). It fails 32: **finding 030**
    (high), approved by Claude after the checklist. Finite values at 19
    negative-integer poles (`ln_gamma(-2)` = 36.4), and all digits lost next
    to 1 and 2 (`ln_gamma(1)` = -4.4e-16, `ln_gamma(1 - 1e-15)` = 0): a sum of
    rounded logarithms that cancel, and a sine of a rounded pi x.
  - `digamma` fails 9 of 949: **finding 031** (high), approved by Claude after
    the checklist. Next to its zero (14x off at the nearest double) and at
    large negative x (1.5% off at -1e15 - 0.5, from tan of a rounded pi x;
    confirmed with an exactly reduced argument). No stack overflow, unlike
    special's (finding 017).

- **Milestone 4, part 18: statrs gamma_lr and beta_reg** (follow-up; statrs
  `function::gamma::gamma_lr` on `gammainc` and `gammainc_large`,
  `function::beta::beta_reg` on the three betainc datasets;
  [PR #31](https://github.com/traderhall757-arch/rust-sci-verify/pull/31), merged):
  - `gamma_lr` panics at x = 0 for every shape (12 grid points; `gamma_ur`
    too): **finding 032** (medium), approved by Claude after the checklist.
    Its other 15 failures are finding 012's (now naming it): up to 4.1e-6 at
    a = 1e9, the spacing of doubles near a ln a, and one flushed subnormal.
  - `beta_reg` fails 195 of 969 points: finding 019's prefactor (now naming
    it), plus statrs's 140-step cap at a = b = 1e5; a bit-exact copy with
    the exact prefactor and no cap passes all 969.

- **Milestone 4, part 19: puruspe ln_gamma and gammp for large shapes**
  (follow-up; `puruspe::ln_gamma` on `gammaln`, `puruspe::gammp` on
  `gammainc_large`;
  [PR #32](https://github.com/traderhall757-arch/rust-sci-verify/pull/32), merged):
  - `ln_gamma` runs on the 877 `gammaln` points where Gamma(x) > 0 or x is
    a pole (as for statrs) and fails 666: **finding 033** (high), approved
    by Claude after the checklist. No reflection formula (NaN below -4.5,
    up to 1.8e-4 off on (-4, -3) and (-2, -1)); +inf for x below 2^-54
    (x - 1 rounds to -1); `ln_gamma(1)` = -5.2e-12, so all digits are lost
    next to 1 and 2; and an absolute error up to 1.3e-10 everywhere (its
    7-term Lanczos set), above the tolerance up to x = 156.
  - `gammp` fails 25 of 51 `gammainc_large` points: finding 002, extended
    and now root-caused. NaN at all 19 grid points with 0.2a <= x <= a - 1:
    puruspe's log-sum-exp rewrite of Numerical Recipes' `gammpapprox` takes
    the logarithm of the negative `xu - x` (the same cause as the original
    NaN at a >= 100; `gammq` too). Up to 1.5e-6 near the mean (1.3e-5 off
    the grid at a = 1e10): the a ln a cancellation in the scale and the
    18-point quadrature, of equal size (shown with a copy of the function).

- **Milestone 4, part 20: puruspe gamma, gammq, and gammp on the
  distribution data** (follow-up; `puruspe::gamma` on `gamma`,
  `puruspe::gammq` on `gamma_sf`, `puruspe::gammp` on `gamma_cdf`;
  [PR #33](https://github.com/traderhall757-arch/rust-sci-verify/pull/33), merged):
  - `gamma` (the Fukushima port) passes all 901 points (worst 1.5e-15).
  - `gammq` fails 223 of 538. **Finding 034** (high), approved by Claude after
    the checklist, covers 180: it returns 0 for every x > a + 20 (sqrt(a) + 1)
    (63 points; `gammq(1, 50)` = 0 instead of e^-50 = 1.9e-22), 1 for every
    x < a 2^-52 (6 points; `gammq(0.01, 1e-20)` = 1 instead of 0.365), and
    loses digits through `ln_gamma` (finding 033) in its prefactor (111
    points, up to 8.1e-9 where Q = 1 - P is small). The other 43 are the
    shared quadrature (finding 002: 23 NaN, 20 up to 1.2e-9).
  - `gammp` on `gamma_cdf` fails 175 of 538: 20 from the same small-x
    shortcut (returns 0; `gammp(0.01, 1e-20)` = 0 instead of 0.635; finding
    034), which the `gammainc` grid (x >= 0.001) never reached; 155 are
    finding 002's (extended).
  - Finding 002's accuracy loss (group 2) and flushed subnormal (group 3)
    are now confirmed: a bit-exact switchable copy with libm's `lgamma` and
    without the `log_result < -700` shortcut leaves only the quadrature
    region failing on `gammainc`, `gamma_cdf` and `gamma_sf`.

- **Milestone 4, part 21: statrs Chi distribution** (statrs `Chi::cdf`,
  `sf`, `inverse_cdf`;
  [PR #35](https://github.com/traderhall757-arch/rust-sci-verify/pull/35), merged):
  - New datasets `chi_cdf` and `chi_sf` (514 points each: 13 degrees of
    freedom k from 1 to 1e4, including 160 and 161 around statrs's switch of
    density formula, x x = sqrt(2 t) for the gamma_cdf grid's t at shape
    k/2, plus x where x * x / 2 underflows or x * x overflows; tolerance
    1e-12, gamma's, since F(x) = P(k/2, x^2/2); rounding x * x costs at most
    2.4e-13, tested) and `chi_ppf` (351 points: the gamma_ppf probabilities;
    p = 1 tagged `pole`; 2e-13 from the largest |log(x / sqrt 2)| 690.9,
    tested). The reference reuses the gamma routes at x^2/2 (60 extra bits)
    and the gamma quantile; tested against `mpmath.gammainc`, closed forms
    for k = 1, 2 and 3, and the finite sum at k = 1e4. SciPy fails 5 cdf, 4
    sf and 4 ppf points.
  - `cdf` and `sf` **panic** wherever `x * x / 2` rounds to 0 (x below
    2.72e-162) or `x * x` overflows (from 1.34e154), at every k (52 points
    each), and for k = 1 `cdf` is 0 for x up to 7.2e-162 (`gamma_lr` treats
    the five smallest subnormals as 0) and up to 3.7e-4 off up to about
    x = 2e-156 (a subnormal square): **finding 035** (high), approved by
    Claude after the checklist. Their other 6 and 7 failures (k = 1e4, worst
    8.6e-12, and flushed subnormals) are finding 012's, now naming `Chi`.
  - `inverse_cdf` fails 14 of 351: **finding 036** (high), approved by
    Claude after the checklist. For k = 1 every p below about 6e-162 gives
    6.67e-162 or 7.20e-162 (`inverse_cdf(1e-300)` instead of 1.25e-300),
    because the cdf is 0 there; at p = 5e-324 every k is wrong (a factor of
    3e7 at k = 2, 10% at k = 300), because the cdf flushes values below
    1e-308 to 0 (finding 012) and then finding 025's cause 3. Unlike
    `InverseGamma`, no density overflow and no bracket miss (5,000 + 3,000
    point off-grid scan, seed 20261016). Confirmed with a bit-exact copy of
    the search.

- **Milestone 4, part 22: statrs Weibull distribution** (statrs
  `Weibull::cdf`, `sf`, `inverse_cdf`;
  [PR #36](https://github.com/traderhall757-arch/rust-sci-verify/pull/36), merged):
  - New datasets `weibull_cdf` and `weibull_sf` (1139 points each: shapes
    0.1 to 100 x scales 2^-500, 2^-10, 1, 2^10, 2^500, x = u * scale with
    u^k from 1e-300 to 1e300, plus x = 0 and -scale) and `weibull_ppf`
    (1215 points, the gamma_ppf probabilities; p = 1 tagged `pole`).
    Tolerance 1e-13. Scales are powers of two so x / scale is exact (the
    sf's condition number in x is k t, up to about 70,000, so otherwise no
    method could meet 1e-13); this leaves non-power-of-two scales
    unchecked. Reference `-expm1(-t)`, `exp(-t)` with t = (x/scale)^k, and
    scale (-log1p(-p))^(1/k), tested against the exponential (shape 1),
    quadrature of the density and cdf(ppf(p)) = p. SciPy passes every point.
  - All three fail where statrs's stored `scale.powf(-shape)` (or
    `x.powf(shape)`, or `-ln_1p(-p) / scale.powf(-shape)`) overflows,
    underflows or is subnormal although the answer is moderate: NaN, 0, 1
    or inf. `cdf` 177 and `sf` 180 of 1139: **finding 037** (high);
    `inverse_cdf` 214 of 1215: **finding 038** (high); both approved by
    Claude after the checklist. Ordinary parameters are hit too (shape 100,
    scale 1/1024: `cdf` wrong for every x below 7.8e-4). Random scans (seed
    20261017): every failure but one sf rounding case has an out-of-range
    intermediate; computing t = (x / scale)^shape first (and multiplying the
    quantile by scale last) fixes every grid point.
  - `pdf` and `ln_pdf` use the same stored power; not checked.

- **Milestone 4, part 23: statrs log-normal distribution** (statrs
  `LogNormal::cdf`, `sf`, `inverse_cdf`;
  [PR #37](https://github.com/traderhall757-arch/rust-sci-verify/pull/37), merged):
  - New datasets `lognorm_cdf` and `lognorm_sf` (652 points each: (mu,
    sigma) in {(0, 0.25), (-3, 0.5), (0, 1), (2, 4)} x x = exp(mu + sigma w)
    for w = -40..40 step 0.5, plus x = 0 and -1; tolerance 8e-13, because
    rounding ln x and w costs up to 3.4e-13 in the tails) and `lognorm_ppf`
    (552 points, the norm_ppf probabilities; p = 1 tagged `pole`; tolerance
    1e-13). Reference Phi((ln x - mu) / sigma) and exp(mu + sigma
    Phi^-1(p)), tested against direct quadrature of the density in both
    tails (out to |w| = 37.5, no erfc involved), erfinv and cdf(ppf(p)) = p;
    a comparison with `mpmath.ncdf` checks only the wiring (it uses the
    same erfc for w < 0). SciPy passes
    every point except the subnormal results at w = -38 and 38 (flushed to
    0, as for the normal).
  - `cdf` and `sf` fail 308 of 652 each (about 10 digits, up to 8.6e-11,
    for 1 <= |w| <= 37.5 on the error-carrying side): **finding 039** (low),
    approved by Claude after the checklist; root cause statrs's `erfc`
    (finding 004), exactly as for `Normal` (finding 009). A copy with
    finding 004's fix passes every grid point and 40,000 random points
    (seed 20261018). `inverse_cdf` passes all points (worst 3.3e-14).
  - `scripts/tests/test_select_datasets.py`: the datasets that depend on
    `_mp_erfcx` now include the three log-normal ones (a guardrail test's
    expected list, listed under "Checks changed").

- **Milestone 4, part 24: statrs Pareto distribution** (statrs
  `Pareto::cdf`, `sf`, `inverse_cdf`;
  [PR #38](https://github.com/traderhall757-arch/rust-sci-verify/pull/38), merged):
  - New datasets `pareto_cdf` and `pareto_sf` (1062 points each: shapes
    2^-5, 0.1 to 100 x scales 2^-500, 2^-10, 1, 2^10, 2^500, x = u x_m with
    u from 1 + 2^-52 to 1e300 plus 1.1 2^1030, 1.1 2^1060, 2^1100 and
    2^1500 where x is finite, plus four points below the support) and
    `pareto_ppf` (1215 points, the gamma_ppf probabilities; p = 1 tagged
    `pole`, 10 results tagged `overflow`). Tolerance 1e-13. Scales are
    powers of two, so x / x_m is exact; shape 2^-5 makes 1/alpha = 32
    exact. Reference -expm1(-t), exp(-t) with t = alpha log(x / x_m), and
    x_m exp(-log1p(-p) / alpha), tested against the binomial series near
    the scale, quadrature of the density, the exact far tail and
    cdf(ppf(p)) = p (no log or expm1 in these); the exponential test checks
    the log only. SciPy is also wrong at 119 cdf, 18 sf and 1 ppf points
    (the same two causes as statrs).
  - `cdf` fails 121 and `sf` 9 of 1062: **finding 040** (high), approved by
    Claude after the checklist. Cause 1 (cdf): 1 - (x_m/x)^alpha cancels
    just above the scale (0 instead of 6.9e-18; about 10 digits at shape 1,
    scale 1, x = 1 + 1e-10). Cause 2: x_m / x is subnormal or 0 although the
    answer is moderate for shapes below 1 (sf 0 instead of 4.5e-11).
  - `inverse_cdf` fails 1 of 1215: **finding 041** (high, narrow range),
    approved by Claude after the checklist: (1 - p)^(-1/alpha) overflows
    for shapes below about 0.05 although x_m times it is finite.
  - Random scan (seed 20261019, 40,000 points, scales not powers of two):
    cdf 7,937, sf 989, inverse_cdf 44 failures, all from these causes; a
    copy with remedies (log1p of the exact x - x_m, scaling x_m by 2^1000,
    half the power applied twice) passes every grid and random point.
  - `pdf` and `ln_pdf` not checked.

- **Milestone 4, part 25: statrs Gumbel distribution** (statrs
  `Gumbel::cdf`, `sf`, `inverse_cdf`;
  [PR #39](https://github.com/traderhall757-arch/rust-sci-verify/pull/39), merged):
  - New datasets `gumbel_cdf` and `gumbel_sf` (1092 points each: (mu,
    beta) in (0, 1), (0, 2^-500), (0, 2^500), (-10, 1/4), (100, 8),
    (-2^1023, 2^1023); x = mu + beta z for z = -7..40 step 1/4 plus far
    tails and +-2^-30, kept where x is exact, so z is exact) and
    `gumbel_ppf` (204 points, the gamma_ppf probabilities plus the doubles
    nearest 1/e and 1/e +- 10^-k, k = 5, 10, 15; p = 0 and 1 tagged
    `pole`, 15 results tagged `overflow`). Tolerance 1e-13. Reference
    exp(-w), -expm1(-w) with w = exp(-z), and mu - beta log(-log p),
    tested against quadrature of the density, the upper-tail series and
    the root of cdf(x) = p at 1200 bits. SciPy is wrong at the same points
    as statrs.
  - `cdf` and `sf` fail 4 of 1092 each: **finding 042** (high, narrow
    range), approved by Claude after the checklist: x - mu overflows when
    both are near the largest double (cdf 1 instead of 0.87). Off the grid
    `cdf` also loses up to 3.2e-13 in the far lower tail from rounding z
    once (noted in the finding, not counted as a bug).
  - `inverse_cdf` fails 20 of 204: **finding 043** (high), approved by
    Claude after the checklist: log(-log p) cancels next to p = 1/e (0
    instead of 3.4e-17; 3.8e-13 off at scale 10, p = 0.3679), and beta
    log(-log p) overflows although the quantile is finite.
  - Random scans (seeds 20261020 and 20261021): all failures from these
    causes, except 2 quantile points where mu - beta L itself cancels
    (any method that rounds L loses there); a copy with remedies passes
    every grid and random point otherwise.
  - `pdf` and `ln_pdf` not checked.

- **Milestone 4, part 26: statrs Laplace distribution** (statrs
  `Laplace::cdf`, `sf`, `inverse_cdf`;
  [PR #40](https://github.com/traderhall757-arch/rust-sci-verify/pull/40), merged):
  - New datasets `laplace_cdf` and `laplace_sf` (1828 points each: the
    Gumbel (mu, b) pairs x x = mu + b z for z = -40..40 step 1/4, both far
    tails to +-1e300 and +-2^-30, +-2^-60, kept where x is exact) and
    `laplace_ppf` (174 points, the gamma_ppf probabilities plus the doubles
    next to 1/2; p = 0 and 1 tagged `pole`, 16 `overflow`). Tolerance
    1e-13. Reference e^z / 2 and 1 - e^-z / 2, and mu + b log(2p) /
    mu - b log(2 - 2p), tested against quadrature of the density, half the
    exponential tail and the root of cdf(x) = p at 1200 bits. SciPy is
    wrong at the same overflow points as statrs.
  - `cdf` and `sf` fail 4 of 1828 each: **finding 044** (high, narrow
    range), approved by Claude after the checklist: x - mu overflows
    (finding 042's cause), giving exactly 1 and 0 (or 0 and 1).
  - `inverse_cdf` fails 13 of 174: **finding 045** (high), approved by
    Claude after the checklist: it **panics** at p = 0 and p = 1 for every
    parameter (12 points), and b log(2 - 2p) overflows although the
    quantile is finite (1 point).
  - Random scans (seeds 20261022 to 20261024): all failures from these
    causes; a copy with remedies passes every grid and random point.
  - `pdf` and `ln_pdf` not checked.

- **Milestone 4, part 27: statrs Cauchy distribution** (statrs
  `Cauchy::cdf`, `sf`, `inverse_cdf`;
  [PR #41](https://github.com/traderhall757-arch/rust-sci-verify/pull/41), merged):
  - New datasets `cauchy_cdf` and `cauchy_sf` (1762 points each: the
    Gumbel (mu, b) pairs x x = mu + b z for z = -40..40 step 1/4, both
    heavy tails to +-1e308 (subnormal results) and +-2^-30, +-2^-60, kept
    where x is exact) and `cauchy_ppf` (186 points, the gamma_ppf
    probabilities plus the doubles next to 1/2 and p = 1/8, 7/8; p = 0 and
    1 tagged `pole`, 25 `overflow`). Tolerance 1e-13. Reference acot(-z) /
    pi and 1 - acot(z) / pi, and mu - b cospi(p) / sinpi(p), tested
    against quadrature of the density, the acot series and the root of
    cdf(x) = p at 1200 bits. SciPy is right in the tails, wrong at the
    overflow points.
  - `cdf` and `sf` fail 56 of 1762 each: **finding 046** (high), approved
    by Claude after the checklist: atan(z) / pi + 0.5 cancels in the tail
    (0 instead of 3.2e-17 at z = -1e16; 2e-7 off at z = -1e10), and
    x - mu overflows (finding 044's cause).
  - `inverse_cdf` fails 62 of 186: **finding 047** (high), approved by
    Claude after the checklist: finite at p = 0 and 1 (-1.6e16 b), rounding
    of pi (p - 1/2) next to 0 and 1 (every p below 2^-54 gives the p = 0
    value; 5e-7 off at p = 1e-10), tan(pi / 4) != 1 (nonzero where the
    quantile is 0), and b tan overflowing although the quantile is finite.
  - Random scans (seeds 20261025 to 20261027): all failures from these
    causes; a copy with remedies passes every grid and random point.
  - `pdf` and `ln_pdf` not checked.

- **Milestone 4, part 28: statrs Levy distribution** (statrs
  `Levy::cdf`, `sf`, `inverse_cdf`;
  [PR #42](https://github.com/traderhall757-arch/rust-sci-verify/pull/42), merged):
  - New datasets `levy_cdf` and `levy_sf` (1776 points each: the Gumbel
    (mu, c) pairs x x = mu + c t for t from -1 to 160/4 in steps of 1/65536
    to 1/4 next to the support, decades to 1e308, and 3 2^1030 to 2^1523,
    which only scale 2^-500 reaches; kept where x is exact) and `levy_ppf`
    (180 points, the gamma_ppf probabilities plus the doubles next to 1/2
    and 1; p = 1 tagged `pole`, 10 `overflow`; p = 0 gives mu). Tolerance
    1e-13. Reference erfc(s), erf(s) with s = sqrt(c / (2 (x - mu))), and
    mu + c / Phi^-1(p / 2)^2, tested against quadrature of the density, the
    erf series in the far tail and the root of cdf(x) = p at 1200 bits.
  - `cdf` fails 873 and `sf` 381 of 1776: **finding 048** (high), approved
    by Claude after the checklist: finding 004's erfc constants (erf is
    1 - erfc inside statrs, so both carry about 1e-10), erfc of a rounded
    square root next to the support (up to 1.5e-13 even with 004 fixed),
    x - mu overflow (exactly 1 and 0), and c / (2 (x - mu)) underflowing in
    the far upper tail (`sf` 0 instead of 4.7e-230).
  - `inverse_cdf` fails 5 of 180: **finding 049** (high, narrow range),
    approved by Claude after the checklist: c / (2 y^2) overflows although
    the quantile is finite (location -2^1023, p near 1/2).
  - Random scans (seeds 20261028 to 20261032): all failures from these
    causes, apart from one quantile point where mu and the tail term cancel
    (1815x, unavoidable); a copy with remedies passes every grid point and
    every other random point.
  - `pdf` and `ln_pdf` not checked.

- **Milestone 4, part 29: statrs Mann-Whitney U test** (statrs
  `stats_tests::mannwhitneyu`;
  [PR #43](https://github.com/traderhall757-arch/rust-sci-verify/pull/43), merged):
  - New dataset `mannwhitneyu` (690 points: two samples from the distinct
    integers (7919 i) mod 1000, x shifted by d; sizes 3 + 6 to 20 + 8 with
    all four methods (automatic, exact, asymptotic with and without
    continuity correction), 9 + 9 to 25 + 10 asymptotic only, and tied
    samples; three alternatives; outputs U1 and p-value; tolerance 1e-13 from
    the rounding bound, largest 8.6e-14, tested). Reference: exact average
    ranks in integer arithmetic, the exact null distribution from the Mann
    and Whitney recurrence, the tie-corrected normal tail from erfc; tested
    against enumeration of every split, pair counting, the exact variance
    with ties, `mpmath.ncdf` and SciPy's published example. SciPy passes
    every point (worst 2.1e-15).
  - `mannwhitneyu` fails 448 points. **Finding 050** (high), approved by
    Claude after the checklist, covers 180: the exact p-value is
    1 - P(U >= u) whenever x is not longer than y (SciPy's own example gives
    0.944 instead of 0.0556; every such exact point fails), and the
    asymptotic p-value is `1 - cdf` (0 below about 1e-16). The other 268
    fail only through `Normal::cdf`'s `erfc` (finding 009, now naming
    `mannwhitneyu`).
  - Random scan (seed 20261029, 3,000 points): all failures from these
    causes; a copy with both remedies and an accurate erfc passes every
    grid and random point. Also measured: the exact method enumerates every
    split (2.5 s for samples of 8 and 40), and `Automatic` picks it whenever
    one sample has at most 8 values (in the finding's notes, no listed
    points).

- **Milestone 4, part 30: statrs Fisher's exact test** (statrs
  `stats_tests::fisher::fishers_exact_with_odds_ratio`;
  [PR #44](https://github.com/traderhall757-arch/rust-sci-verify/pull/44), merged):
  - New dataset `fisher_exact` (411 points: published tables (SciPy's
    documentation, Fisher's tea tasting, statrs's fisher test cases), the first 12
    tables with another table at most 1e-4 more probable, and tables by their
    margins from 8 to 1900 values with the first cell from end to end of its
    support; three alternatives; outputs odds ratio and p-value; tolerance
    1e-13 from the rounding bound, largest 7.8e-14, tested). Reference:
    exact table counts C(n1, x) C(n2, n - x) in integer arithmetic, tested
    against enumeration of labellings, `mpmath.binomial` at 60 digits and
    the published values. SciPy passes every point (worst 2.0e-15). Tables
    with b c = 0 (odds ratio +inf) are left out: the generator would tag
    them `overflow`, and a finite p-value there is judged crate wrong
    (statrs's p-value is wrong on them too; in finding 051's notes).
  - `fishers_exact_with_odds_ratio` fails 165 points. **Finding 051** (high),
    approved by Claude after the checklist, covers 51 two-sided points: the
    upper tail is `1 - cdf` (2.2e-14 instead of 2.2e-59, and a negative
    p-value for a table of statrs's own tests), and a 1e-4 tie window adds
    more probable tables (0.529 instead of 0.368). **Finding 052** (high),
    approved likewise, covers the other 114: `Hypergeometric::pmf` is NaN
    once a binomial coefficient exceeds the largest double (populations
    from about 1030; a two-sided p of 0.493 instead of 0.051), and
    `Hypergeometric::cdf` sums exp of large log terms (one-sided p-values up
    to 1.5e-12 off on the grid, 6.1e-12 off it).
  - Random scan (seed 20261030, 3,000 tables) and a search for near ties:
    all failures from these causes; a bit-exact copy with all four remedies
    passes every grid, random and near-tie point.

- **Milestone 4, part 31: statrs one-sample Kolmogorov-Smirnov test** (statrs
  `stats_tests::ks_test::ks_onesample` against `Uniform(0, 1)`;
  [PR #45](https://github.com/traderhall757-arch/rust-sci-verify/pull/45), merged):
  - New dataset `ks_1samp` (544 points: scrambled samples z_i =
    ((7919 (i + 1)) mod 2048 + 1/2) / 2048 pushed towards 0 or 1 by c in
    {31/32 .. 1/2}, and evenly spread samples (2 i - 1) / (2 n), for n from
    1 to 150 with all five methods; n = 1100 without the exact one; outputs
    statistic and p-value; tolerance 5e-12 from the rounding bound,
    largest 3.3e-12, tested). Reference: the statistic exactly in rationals;
    the one-sided p-value from the Birnbaum and Tingey sum in exact integer
    arithmetic; two-sided exact from 2 P(D+ >= d) for d >= 1/2 and the
    Marsaglia, Tsang and Wang matrix below; the limit distribution from its
    two series. Tested (to 38 digits) against Steck's determinant in exact rationals (n up
    to 150), the published K(10, 0.274), closed forms, `mpmath.jtheta` and
    counting. SciPy is wrong at 4 exact points at n = 150 (up to 2.6e-6; it
    approximates above n = 140).
  - `ks_onesample` fails 30 points: **finding 053** (high), approved by
    Claude after the checklist. Four causes: the exact two-sided p-value is
    `1 - cdf` (2.7e-15 instead of 6.6e-27); `n.powi(n)` overflows from
    n = 144, so the exact method gives NaN (or a spurious 1) for 144 to 169
    values; the
    one-sided and approximate p-values overflow C(n, j) from n = 1030 (1 or
    NaN; 1 instead of 0.117) and underflow factors from about n = 700 when
    p < 1e-89; the asymptotic series stops at a term below 1e-10 (up to
    6.8e-11 off where p = 1).
  - Random scans (seeds 20261031, 3,000 samples, and 20261101, 1,000 nearly
    even samples): all failures from these causes; a copy with remedies for
    causes 2 to 4 passes everything except cause 1 below d = 1/2 (no simple
    remedy; absolute error at most 4e-15) and 2 points below 1e-303.
  - Guardrail change: `scripts/select_datasets.py` allows the standard
    library's `fractions` import in `functions.py` (exact rationals, no state).

- **Milestone 4, part 32: statrs two-sample Kolmogorov-Smirnov test** (statrs
  `stats_tests::ks_test::ks_twosample`;
  [PR #46](https://github.com/traderhall757-arch/rust-sci-verify/pull/46), merged):
  - New dataset `ks_2samp` (363 points: the Mann-Whitney samples with
    half-integer shifts and an interleaved pair, sizes (1, 1) to (100, 100)
    with all four methods and (101, 100) without the exact one; tied samples
    and y = x repeated (D = 0) with methods 0, 1 and 3; outputs statistic
    and p-value; tolerance 5e-12 from the rounding bound, largest 4.6e-12,
    tested). Reference: the statistic exactly in rationals; the exact
    p-value by counting lattice paths in exact integers (tested against
    enumeration and the Gnedenko and Korolyuk sum); Hodges's eq. 5.3 and
    the limit distribution as published formulas. SciPy agrees everywhere
    except a statistic of 1.1e-16 instead of 0 at 3 tied points.
  - `ks_twosample` fails 30 points: **finding 054** (high), approved by
    Claude after the checklist. Four causes: the empirical cdfs are summed
    1/n at a time, so a statistic that should be 0 is 5.6e-17 to
    3.3e-16 (and statistics above 0 lose up to 4.0e-11 at sizes near 1e5);
    the two-sided asymptotic method **never returns** when the statistic is
    0 or that rounding noise (samples with equal empirical cdfs, which need
    ties); the exact p-value is `1 - cdf` (-6.0e-15 instead of 2.2e-59);
    the asymptotic series stops at 1e-10 (finding 053's cause 4).
  - Random scan (seed 20261102, 3,000 pairs): all 330 failures from these
    causes (102 never return); a copy with remedies for all four passes
    everything.
  - The check runs first in the statrs test, in child processes
    (`run_isolated`), so the 4 endless calls are killed instead of left
    spinning; this adds about 20 s (4 x the 5 s limit) to the test.

- **Milestone 4, part 33: statrs Anderson-Darling test** (statrs
  `stats_tests::anderson_darling::anderson_darling`;
  [PR #47](https://github.com/traderhall757-arch/rust-sci-verify/pull/47), merged):
  - New dataset `anderson` (128 points: the KS one-sample patterns against
    the uniform distribution, n = 1 to 100, plus 4 samples far from uniform;
    exponential samples 1/2 + w z, n = 5, 20, 100, with the largest value
    moved to 10 ... 800; outputs statistic and p-value; tolerance 3e-12 from
    the rounding bound, largest 2.9e-12, tested). Reference: A^2 with log F
    and log S formed separately (tested against the defining integral in
    closed form and by quadrature); the p-value is D'Agostino and Stephens's
    published formula evaluated exactly at the true A^2 (it is an empirical
    fit, so only the computation is checked; no grid point lies within 0.024
    of a branch boundary, tested). SciPy (`goodness_of_fit` statistic, the
    formula in doubles for the p-value) is within 2.1e-13 everywhere.
  - `anderson_darling` fails 48 points: **finding 055** (high), approved by
    Claude after the checklist. It forms the upper tail as `1 - cdf`:
    statistic errors from 3.5e-12 (x = 20) to 1.1e-3 (x = 36) and p-value
    errors up to 5.6e-2; inf and NaN from x = 37.43, where the true A^2 is
    an ordinary number. Every uniform sample passes.
  - Random scan (seed 20261103, 3,000 samples): 570 exponential failures,
    all with a value of 9.07 or more; none of 1,500 uniform samples. A copy
    using `sf` passes all of them below x = 709; beyond that e^-x itself
    leaves the double range, and only a log-tail method (which statrs's
    trait lacks) would work.
  - Not counted, in the finding's notes: the p-value formula is for normal
    samples with estimated parameters, and statrs applies it to any
    distribution; it rises again above z = 153.47 (a worse fit gets a
    larger p-value) and exceeds 1 above z = 306.71.

- **Milestone 4, part 34: puruspe invgammp** (follow-up; `puruspe::invgammp`
  on `gamma_ppf`;
  [PR #48](https://github.com/traderhall757-arch/rust-sci-verify/pull/48), merged):
  - No new data: the existing `gamma_ppf` dataset (432 points, tolerance
    2e-13). `invgammp` takes (p, a).
  - It fails 397 of 432 points: **finding 056** (high), approved by Claude
    after the checklist. Its own code (107 points): +inf is never returned
    at p = 1 (it gives a + 100 sqrt(a) or 100); an absolute stopping test
    stops after one step for a < 1 (relative errors up to 453); for a > 1
    the start (usually clamped to 1e-3) is far from a tiny quantile and 12
    steps cannot reach it
    (`invgammp(1e-50, 2)` = 1.9e-9, true 1.4e-25); the upper tail solves
    P = p instead of Q = 1 - p (up to 8.7% off). Where `gammp`'s errors
    show first (290 points; 5 would fail even with an exact P and
    log-gamma): panics
    "Bad args in gammp" after its NaN (finding 002) for a >= 100, and its
    accuracy (findings 033, 002), up to 2.3e-9, and its small-x shortcut
    (finding 034: 4 points at a = 1 come out 2.59 times too large).
  - Random scan (seed 20261104, 3,000 points): 2,717 failures, all in these
    groups (666 panics). A copy of the iteration with exact P and Q, a
    remedy per cause and a start at or above (p Gamma(a + 1))^(1/a)
    passes all 3,000; on the grid only the 6 points at p = 5e-324 with
    a >= 50 are left (they need a step on log P).

- **Milestone 4, part 35: puruspe invbetai** (follow-up; `puruspe::invbetai`
  on `betaincinv`;
  [PR #49](https://github.com/traderhall757-arch/rust-sci-verify/pull/49), merged):
  - No new data: the existing `betaincinv` dataset (1620 points, tolerance
    2e-13). `invbetai` takes (p, a, b).
  - It fails 1035 of 1620 points: **finding 057** (high), approved by
    Claude after the checklist. Its own code (244 points): a panic "Bad x
    in routine betai" where the density underflows to 0 at the start
    (42; `invbetai(1e-20, 1000, 1)`); a start far from tail quantiles
    with only 10 steps (66; `invbetai(1e-100, 10, 1)` = 4.9e-22, true 1e-10);
    the upper tail solved through P instead of 1 - P (105, up to 17x);
    p = 5e-324, where P cannot resolve x (31). Where `betai`'s errors show
    first (791): finding 001's bugs 1 and 3 (93, 12 panics, e.g.
    `invbetai(0.5, 1e4, 1e4)` panics) and its accuracy (698, up to
    2.3e-10; mostly bug 4, the `ln_gamma` prefactor).
  - Random scan (seed 20261105, 3,000 points): 2,158 failures, all in these
    groups (111 panics). A copy with exact P and a remedy per cause passes
    every grid point and all but 2 random points (quantiles below the
    smallest normal double).

- **Milestone 4, part 36: puruspe erf, erfc and inverfc** (follow-up;
  `puruspe::erf` on a new `erf` dataset, `puruspe::erfc` on `erfc`,
  `puruspe::inverfc` on `norm_ppf`;
  [PR #50](https://github.com/traderhall757-arch/rust-sci-verify/pull/50), merged):
  - New data: `erf` (211 points, tolerance 1e-13; x = 0..6 step 0.25,
    10^-k for k = 1..20, decades and subnormals, each with its negative),
    `mpmath.erf` tested against the lower incomplete gamma function, odd
    symmetry and the Maclaurin series. `inverfc` is checked on `norm_ppf`
    through Phi^-1(p) = -sqrt(2) inverfc(2p) (2p is exact).
  - `erfc` passes all 281 points (worst 7.7e-14 at x = 26.5, the x^2
    rounding loss the tolerance documents).
  - `erf` fails 94 of 211 points and `inverfc` 10 of 138: **finding 058**
    (high), approved by Claude after the checklist. `erf` is 1 - erfc,
    which cancels for small |x|: 0 for |x| below about 1e-16, 3.9e-7 off
    at 1e-10, failing every grid |x| up to 1e-4 (8.6e-4 off the grid).
    `inverfc` returns +-100 at q = 0 and 2 (true +-inf); near q = 1 its
    Halley residual erfc(x) - q is absolute, so small quantiles lose
    accuracy (13% at q = 1 - 2e-15; `inverfc(1)` = -2e-16, not 0); in the
    subnormal tail it is up to 5.8e-5 off, and `inverfc(5e-324)` panics
    ("erfccheb requires nonnegative argument").
  - Random scan (seed 20261201, 6,000 points): 1,465 `erf` and 845
    `inverfc` failures, all in these groups (2 panics). A copy with the
    Maclaurin series near 0 and a remedy per `inverfc` cause passes all
    of them and every grid point.

- **Milestone 4, part 37: puruspe inverf** (follow-up; `puruspe::inverf`
  on a new `erfinv` dataset;
  [PR #51](https://github.com/traderhall757-arch/rust-sci-verify/pull/51), merged):
  - New data: `erfinv` (263 points, tolerance 1e-13; p = i/64, 10^-k for
    k = 1..20 and 30..300 step 10, the doubles nearest 1 - 10^-k for
    k = 1..16, 5e-324, 1e-310, 2^-1022, each with its negative; p = +-1
    tagged pole), `mpmath.erfinv` tested against the normal quantile
    route, odd symmetry and the Maclaurin series.
  - It fails 109 of 263 points: **finding 059** (high), approved by Claude
    after the checklist. `inverf(p)` is `inverfc(1 - p)`, and rounding
    1 - p is its own cause (104 points): for small |p| the answer keeps
    only about 1e-16 / |p| relative accuracy, and below about 1e-16 every
    p gives the same -2.02e-16 (wrong sign); near p = -1, 1 - p lies in
    (1, 2) and is rounded (up to 1.8e-3 off on the grid, and
    `inverf(-(1 - 2^-53))` = -100, true -5.86). Positive p near 1 passes
    (1 - p is exact there). Where `inverfc`'s errors show first (finding
    058; 5 points): +-100 at the poles p = +-1, and -2.02e-16 at p = 0
    and +-5e-324.
  - Random scan (seed 20261202, 3,000 points): 1,181 failures, all in
    these groups (no panics). A copy using inverfc(1 - |p|) with the odd
    symmetry for |p| >= 1/2 and Newton's method on the Maclaurin series
    of erf for |p| < 1/2 passes all of them and every grid point.

- **Milestone 4, part 38: puruspe beta** (follow-up; `puruspe::beta` on a
  new `beta` dataset;
  [PR #52](https://github.com/traderhall757-arch/rust-sci-verify/pull/52), merged):
  - New data: `beta` (666 points, tolerance 1e-13; every unordered pair
    a <= b from 36 values: 5e-324, decades 1e-300 to 1e-5, 0.001 to 1000
    with integers and half-integers, 1e4 to 1e300 and the largest double;
    a = 5e-324 tagged overflow by the rule). Its own route,
    exp(ln Gamma(a) + ln Gamma(b) - ln Gamma(a + b)) with up to about 330
    extra digits, because `mpmath.beta` forms a + b at the working
    precision (`mpmath.beta(1e300, 1)` = 1 at 50 and 100 digits); tested
    against B(1, b) = 1/b, factorials, the reflection formula,
    `mpmath.beta` where a + b is exact, the integral and the asymptotics at
    the grid's ends. SciPy is wrong at 111 points (up to 2.2e-9, and NaN
    where B is 0 for a >= 1e100).
  - It fails 582 of 666: **every** point where B is a nonzero double.
    **Finding 060** (high), approved by Claude after the checklist: `beta`
    is exp(ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b)), so the absolute
    error of the logarithms becomes the relative error of B (356 points,
    list `BETA`): 1.0 at 135 points with b >= 1e20 (B(1, 1e300) is 1e-300),
    NaN at b = the largest double, 144x off at B(4.5, 1e15), 3e-11 at
    B(10, 10). The other 226 (list `BETA_LN_GAMMA`, cited to
    finding 033) pass once `ln_gamma`'s own errors are corrected: +inf or
    NaN for tiny a, up to 8.3e-8 elsewhere.
  - Random scan (seed 20261203, 4,000 pairs): 3,191 of the 3,192 with a
    normal B fail (1,784 this finding's, the rest 033's by the same rule);
    only points where B underflows pass reliably.

- **Milestone 4, part 39: puruspe dawson** (follow-up; `puruspe::dawson`
  on a new `dawson` dataset;
  [PR #53](https://github.com/traderhall757-arch/rust-sci-verify/pull/53), merged):
  - New data: `dawson` (357 points, tolerance 1e-13; x = 0..3 step 1/16,
    3..15 step 1/4, 10^-k for k = 1..20, decades, 5e-324, 1e-310, 2^-1022
    and the largest double, each with its negative). Route
    sqrt(pi)/2 exp(-x^2) erfi(x), tested against Kummer's function
    x M(1, 3/2, -x^2), F' = 1 - 2x F, the Maclaurin and the asymptotic
    series. SciPy's `dawsn` is within 1.3e-15 everywhere.
  - It fails 256 of 357: **finding 061** (high), approved by Claude after
    the checklist. The loop advances before adding each term, so every
    coefficient multiplies the wrong term: wrong answers for every grid
    |x| from 0.25 to 15 (186 points, 0.66% to 398%; `dawson(0.5)` = -1.0,
    true 0.424). Also: Numerical Recipes' step h = 0.4 limits accuracy to
    about 4e-7 (x = +-1e10), the Maclaurin series stops at x^7 (8 points
    below 0.2, up to 2.6e-8), and `2 * (... as u64)` overflows for
    |x| >= about 7.38e18 (60 points: a panic in debug builds, NaN in
    release).
  - Random scan (seed 20261204, 3,000 points): 2,187 failures, every |x|
    from 0.2 up (952 panics). A copy with the loop fixed, h = 0.2 with 16
    terms, the full Maclaurin series and the asymptotic series above 1e4
    passes all of them and every grid point.

- **Milestone 4, part 40: puruspe faddeeva** (follow-up;
  `puruspe::faddeeva` on a new `faddeeva` dataset;
  [PR #54](https://github.com/traderhall757-arch/rust-sci-verify/pull/54), merged):
  - New data: `faddeeva` (1,755 points, tolerance 1e-13 on each part). The
    complex value is two outputs, `re` and `im`, of two inputs `x` and `y`,
    so the data format and harness are unchanged. Grid: every pair of 65 x
    values (0 and +-{5e-324 ... the largest double}) and 27 y values
    (0 ... the largest double), the closed upper half plane only: there
    Re w > 0 and Im w has the sign of x, so judging each part by its
    relative error is fair; below the real axis both parts pass through
    zeros (left out, see "Next"). Route exp(-z^2) erfc(-iz) with extra
    digits for the smaller part, the asymptotic series for |z| >= 1e6
    (mpmath's complex erfc is wrong around |z| = 1e100), and the real
    and imaginary axes through Dawson's integral and erfcx; tested
    against Kummer's function, the Voigt integrals, the Maclaurin series,
    the first-order expansion off the real axis and the mirror symmetry.
    SciPy's `wofz` is within 5.8e-14 except at x = +-y = the largest
    double (0 instead of 1.6e-309).
  - It fails 688 of 1,755. **Finding 062** (high), approved by Claude after
    the checklist (434 points, list `FADDEEVA`): two shortcuts near the
    axes subtract nearly equal numbers, so the small part of w loses its
    digits: the real part for |y| < 1e-8 |x| from |x| = 26 up (wrong sign
    at `faddeeva(1e6, 1e-5)`), the imaginary part for |x| < 1e-8 |y| from
    y = 100 up (0, or -4.4e284 at (1e300, the largest double)); and both
    parts are 0 at x = +-y = the largest double (SciPy too). The other
    254 (list `FADDEEVA_DAWSON`, cited to finding 061) pass with the true
    Dawson integral in place of puruspe's `dawson`, which the real-axis
    shortcut calls (including its panic for |x| >= 7.38e18).
  - Random scan (seed 20261205, 3,949 points, a quarter in each axis
    wedge): 2,299 failures, all inside the two wedges; none of the 1,029
    other points fails.

- **Milestone 4, part 41: puruspe Lambert W** (follow-up; puruspe's
  `lambert_w0`, `sp_lambert_w0`, `lambert_wm1`, `sp_lambert_wm1` and
  `lambert_w`, re-exported from the `lambert_w` crate 1.2.34, on three new
  datasets; [PR #55](https://github.com/traderhall757-arch/rust-sci-verify/pull/55), merged):
  - New data, tolerance 1e-13: `lambertw0` (300 points: the branch point
    region, the doubles nearest -1/e + 10^-k, small, decade and subnormal
    x of both signs, 0..15, up to the largest double; 6 points below -1/e
    tagged pole, including the double nearest -1/e, which is 1.2e-17 below
    it), `lambertwm1` (106 points in -1/e <= x < 0; 8 tagged pole) and
    `lambertw` (1,821 points: branches k = -1, 0, 1, real and imaginary
    parts as two outputs of k, x and y, like `faddeeva`). The complex grid
    keeps to the region where both parts keep one sign (k = 0: x >= 0 or
    |z| > pi/2; k = +-1: |z| > 3 pi; never the branch cut), so judging each
    part by its relative error is fair. `mpmath.lambertw`, with extra digits
    for the smaller part off the axes, tested against the defining equation
    with the branch, the branch point series, the Maclaurin series, the
    first-order expansion near the real axis and `mpmath.findroot`. SciPy
    is wrong near -1/e (up to 7.4e-5 for W-1), at W-1(-5e-324) (-inf) and
    in Im W0 just off the real axis for large x (40 points).
  - **Finding 063** (high), approved by Claude after the checklist:
    `lambert_w0` works with x + 1/e, so for |x| below about 1e-4 x's own
    digits are lost (relative error about 1e-17 / |x|; for |x| below about
    3e-17 every input gives -1.04e-17, the wrong sign for positive x; 95
    points); `lambert_w0` and `lambert_wm1` form x + 1/e with a rounded
    -1/e and lose up to 2.1e-9 within about 2e-8 of -1/e (17 points each),
    and return -1 at the double nearest -1/e, which is below -1/e (no real
    value). `sp_lambert_w0` and `sp_lambert_wm1` keep only their documented
    24 bits (up to 6.2e-8; every point but x = 0).
  - **Finding 064** (high), approved by Claude after the checklist:
    `lambert_w` returns NaN, or just above the threshold its rough
    starting guess (4.9e-5 off), for |z| above about 2e151 on every branch:
    the Halley step's complex division (num-complex 0.4.6) squares the
    divisor's modulus, which overflows (642 points, every one with a part
    of z >= 1e300). Everything else on the complex grid passes (worst
    4.2e-16), including the tiny parts near the axes.
  - Random scans: seed 20261206 (3,990 real x) and 20261208 (2,000 small
    x) for 063, seed 20261207 (3,000 complex z) for 064: failures only in
    the groups above.

- **Milestone 4, part 42: statrs Poisson** (statrs's `Poisson` `pmf`,
  `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on five new datasets; PR #56):
  - New data on 20 rates lambda from 1e-300 to 1e8: `poisson_pmf`
    (tolerance 2e-13), `poisson_logpmf` (1e-13), `poisson_cdf` and
    `poisson_sf` (1e-12, the gammainc tolerance), 525 points each (counts
    0 to 1e18 and floor(lambda + j sqrt(lambda))), and `poisson_ppf`
    (520 points: the `gamma_ppf` probabilities without p = 1, tolerance 0,
    every p at least 1e-9 from a step of the cdf). No tags. pmf from
    k log(lambda) - lambda - loggamma(k + 1) with 100 extra bits; cdf and sf
    are the gamma routes Q(k + 1, lambda) and P(k + 1, lambda); the quantile
    adds pmf terms from a count on the far side. Tested against the product
    formula, cdf differences from `mpmath.gammainc`, the finite sum DLMF
    8.4.10, and the cdf and sf routes on both sides of each quantile (38
    tests). SciPy's `pmf` and `logpmf` are the same naive sum (50 and 36
    points wrong), its `ppf` returns -1 at p = 0 (20 points) and is off in
    the far tails (9 points).
  - **Finding 065** (high), approved by Claude after the checklist: `pmf`
    and `ln_pmf` sum -lambda + k ln(lambda) - ln(k!), whose terms
    (1.8e9 at lambda = 1e8) cancel near the mean, so the error grows with
    lambda: 2.5e-7 at lambda = 1e8, 3.8% at 1e14, 53 times too large near
    6.5e14 (50 and 33 points, from lambda = 500 on the grid, from 44 for
    `pmf` off it).
  - **Finding 012 extended**: `cdf` and `sf` are `gamma_ur` / `gamma_lr` at
    shape k + 1, so they have its large-shape loss (k + 1 >= 1171, up to
    3.4e-7 at lambda = 1e8) and flush results below about 1e-308 to 0
    (`sf` at lambda = 1, k = 171); 24 and 28 points.
  - **Finding 066** (high), approved by Claude after the checklist: the
    default `DiscreteCDF::inverse_cdf` searches with the cdf only, so for p
    within about 1e-13 of 1 it is off by a few (1, 2 and 65 on the grid,
    from lambda = 3 off it), and at p below 1e-308 the flushed cdf makes it
    too large (82 instead of 71 at lambda = 1000, p = 5e-324; from
    lambda = 917); 8 points.
  - Random scans: seed 20261209 (3,000 points) for 065, 20261210 (2,000)
    for the 012 extension, 20261211 (1,500) for 066: failures only in the
    groups above.

- **Milestone 4, part 43: statrs Binomial** (statrs's `Binomial` `pmf`,
  `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on five new datasets; PR #58):
  - New data on 11 trial counts n from 1 to 1e8 and 11 success
    probabilities p from 0 to 1: `binom_pmf` (tolerance 2e-13),
    `binom_logpmf` (1e-13), `binom_cdf` and `binom_sf` (1e-12, the betainc
    tolerance), 1222 points each (counts from a fixed list, n - 1, n and
    floor(n p + j sqrt(n p (1 - p)))), and `binom_ppf` (1713 points: 8 n x
    8 p x the 27 `gamma_ppf` probabilities including 1, tolerance 0, 15
    points within 1e-9 of a step left out). New tag rule: `binom_logpmf` is
    tagged `pole` where p is 0 or 1 and the pmf is 0 (log 0 = -inf; 166
    points), like `erfinv` at +-1. pmf from log-gamma terms with 1 - p
    exact and 100 extra bits; cdf and sf are the incomplete beta routes of
    `beta_cdf` (A&S 26.5.24); the quantile walks pmf terms from a
    Cornish-Fisher start. Tested against the product formula, betainc
    differences, the finite sum and the cdf and sf routes on both sides of
    each quantile (13 tests, 67 cases). SciPy's `logpmf` is a naive sum
    (176 points wrong) and its `ppf` is off in the far tails (95).
  - **Finding 067** (high), approved by Claude after the checklist: `pmf`
    and `ln_pmf` take ln(1 - p) of a rounded 1 - p, so for p < 1.1e-16
    `ln_pmf(0)` is 0 and `pmf(0)` is 1 at every n (1 instead of 0.37 at
    n = 1e17, p = 1e-17), and they sum large log terms that cancel (3.1e-7
    off at n = 1e8, 4.9e-6 near 1e9); `cdf` passes the same rounded 1 - p
    to `beta_reg` (7 points). 197, 213 and 7 points.
  - **Finding 019 extended**: `cdf` and `sf` are `beta_reg` with shapes up
    to n; its 140-step cap gives non-probabilities near the mean at
    n = 1e8 (`cdf` -0.54, `sf` 1.54 where 0.5 is right) and its prefactor
    loses up to 3.4e-7; 92 and 134 points.
  - **Finding 066 extended**: `Binomial` uses the same default
    `inverse_cdf`: off in both tails (8 points at q = 1 - 1e-15, 10 at
    q = 5e-324), off by 1 to 8 in the middle at n = 1e6 and 1e8 (7), and
    it **panics** at n = 1e8 near the median, where the cdf is not
    monotone (13); 38 points.
  - Random scans: seed 20261212 (3,000 points) for 067, 20261213 (2,000)
    for the 019 extension (and 067's cdf part), 20261214 (1,500) for 066:
    failures only in the groups above.
  - Owner's decision (2026-12-01): `entropy` and `median` are skipped for
    now; a finite `inverse_cdf(1)` where the true quantile is +inf is crate
    wrong with a finding (the existing rule), not a convention.
- **Milestone 4, part 44: statrs Geometric, and Poisson at level 1**
  (statrs's `Geometric` `pmf`, `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on
  five new datasets, plus Poisson's `inverse_cdf(1)`; PR #59):
  - New data on 16 success probabilities p from 1e-300 to 1: `geom_pmf`
    (tolerance 2e-13), `geom_logpmf` (1e-13), `geom_cdf` (1e-13) and
    `geom_sf` (2e-13), 436 points each (counts from a fixed list up to 1e18,
    around 2^31 and 2^32, and ceil(c / p)), and `geom_ppf` (311 points:
    the `gamma_ppf` probabilities including 0, 5e-324 and 1, tolerance 0,
    points within 1e-9 of a step left out). New tag rules: `geom_logpmf` is
    `pole` at k = 0 and at p = 1 with k != 1 (log 0; 40 points), `geom_ppf`
    is `pole` at q = 1 with p < 1 (15 points). Routes use log1p(-p) with
    log2(1 / p) extra bits, so 1 - p is never rounded; tested against the
    product formula, the binomial series, tail differences and the cdf on
    both sides of each quantile.
  - `poisson_ppf` gains p = 1 at each of its 20 rates (540 points), tagged
    `pole` (the quantile is +inf), as the owner settled on 2026-12-01.
  - **Finding 068** (high), approved by Claude after the checklist: `pmf`
    converts the count to i32, so from k = 2^31 it is the pmf at a wrapped
    count (1.0 at p = 0.5, k = 2^32; inf at 2^31 + 1) and **panics** in
    debug builds at k = 2^31; `pmf` and `ln_pmf` raise a rounded 1 - p to
    the power k - 1 (`ln_pmf` 20% off at p = 1e-17; `pmf` 5.1e-10 off at
    p = 1e-5, k = 1e7); `inverse_cdf` returns 0, below the support, for
    q = 5e-324 and p > 0.86. 128, 59 and 3 points. `cdf` and `sf` pass.
  - **Finding 069** (high): `inverse_cdf(1)` returns `u64::MAX` (Poisson
    at 18 rates, Geometric at all 15 p < 1) or 0 (Poisson at rates up to
    about 5.55e-17, where cdf(0) rounds to 1: 2 points) where the quantile
    is +inf. 35 points. Finding 066 now points to it.
  - Random scans: seed 20261215 (4,000 points) and 20261216 (1,000) for
    068, a xorshift seeded 20261217 (2,000) for 069: failures only in the
    groups above.
- **Milestone 4, part 45: statrs NegativeBinomial** (statrs's
  `NegativeBinomial` `pmf`, `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on
  five new datasets; PR #60):
  - New data on 10 shapes r from 0.01 to 1e8 and 10 success probabilities p
    from 1e-300 to 1: `nbinom_pmf` (tolerance 2e-13), `nbinom_logpmf`
    (1e-13), `nbinom_cdf` and `nbinom_sf` (1e-12, the betainc tolerance),
    1772 points each (counts from a fixed list up to 1e18 and
    floor(mean + j sd)), and `nbinom_ppf` (1166 points: 6 r x 8 p x the 27
    `gamma_ppf` probabilities including 1, tolerance 0, 130 points within
    the margin of a step left out; every quantile is an exact double, the
    largest 454748627). New tag rules: `nbinom_logpmf` is `pole` at p = 1
    with k != 0 (log 0; 140 points), `nbinom_ppf` at q = 1 with p < 1
    (+inf; 42 points). pmf from log-gamma terms with log1p(-p) of the exact
    p and extra bits for small p; cdf and sf are the incomplete beta routes
    I_p(r, k + 1) and I_(1-p)(k + 1, r); the quantile walks from a
    Cornish-Fisher start with the cdf and sf routes. Tested against the
    product formula, the ratio product for fractional r, the finite sum,
    the shifted geometric distribution at r = 1 and the routes on both
    sides of each quantile. SciPy's `pmf` and `logpmf` fail 59 and 399
    points, its `ppf` 74.
  - **Finding 070** (high), approved by Claude after the checklist:
    `ln_pmf` adds and subtracts three `ln_gamma` terms that cancel, so for
    large r or k it loses digits (371 `pmf` and 412 `ln_pmf` points; 14
    `pmf` values above 1 or inf; on ordinary inputs up to 1.3e-11 and
    2.6e-8); it returns NaN at p = 1, k = 0 where the pmf is 1 (10 and 10);
    `sf` passes a rounded 1 - p to `beta_reg`, so it is 1 for every
    p <= 1e-17 (89 points).
  - **Finding 019 extended**: `cdf` and `sf` are `beta_reg` with shapes up
    to r and k + 1; its prefactor and 140-step cap give 17 `cdf` and 8 `sf`
    values that are not probabilities (2.27 and -1.27 at r = 1e8 where both
    are 0.5) and digits lost elsewhere (9.1% off at r = 1e4, p = 1e-10;
    up to 2.6e-9 for r <= 1000, p >= 0.001); 258 and 213 points (89 more
    `sf` points are finding 070's).
  - **Finding 066 extended**: the same default `inverse_cdf` is off in the
    upper tail (16 points, off by 1 to 2,001), at q = 5e-324 (4 points, by
    3 to 1,394), in the middle at r = 1e5, p = 0.001 (4), and **panics** at
    p = 1e-10 (4); 28 points.
  - **Finding 069 extended**: `inverse_cdf(1)` returns `u64::MAX` at all
    42 points with p < 1 (and 0 off the grid when p is within 1e-15 of 1
    or p^r rounds to 1).
  - Random scans: seed 20261218 (finding 070 and the 019 extension),
    20261219 (066) and 20261220 (1,000 points, 069): failures only in the
    groups above.
- **Milestone 4, part 46: statrs Hypergeometric** (statrs's
  `Hypergeometric` `pmf`, `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on five
  new datasets; PR #61):
  - New data on 25 (population N, successes K, draws n) from (2, 1, 1) to
    (1e18, 5e17, 50): `hypergeom_pmf` (tolerance 2e-13),
    `hypergeom_logpmf` (1e-13), `hypergeom_cdf` and `hypergeom_sf` (1e-12),
    382 points each (counts from a fixed list, the ends of the support and
    floor(mean + j sd)), and `hypergeom_ppf` (667 points: the 25 (N, K, n)
    x the 27 `gamma_ppf` probabilities including 0 and 1, tolerance 0, 8
    points within the margin of a step left out; q = 1 is the last value of
    the support, which is finite). New tag rule: `hypergeom_logpmf` is
    `pole` outside the support (log 0; 80 points). pmf from log-gamma terms
    with 100 extra bits; cdf and sf sum the pmf outward from the far end of
    the shorter tail by the exact ratio of neighbouring terms, with a
    stopping bound (the pmf is log-concave), the other tail as 1 minus that
    sum; the quantile bisects whole numbers with the cdf route below 1/2 and
    the sf route above. Tested against exact integer binomial coefficients
    (pmf at every point except N = 1e12, cdf and sf as exact sums where the
    support is at most 1001 points, quantiles for N <= 1000), the K <-> n
    symmetry, full unstopped sums, and the error bounds the tolerances
    quote. SciPy does not return at N = 1e18 (recorded as NaN without a
    call) and fails 63 `pmf`, 149 `logpmf`, 44 `cdf`, 39 `sf` and 28
    `ppf` points where it is called, mostly at N >= 1e6.
  - **Finding 052 extended** (now also `ln_pmf`, `sf` and `inverse_cdf`):
    every method builds on `ln_factorial` terms of size N ln N that cancel,
    so errors grow with N (1e-13 at N = 1000, 1e-9 at 1e6, 3e-6 at 1e9,
    4e-3 at 1e12, no correct digits at 1e18: `cdf` 638 where the truth is
    1), and `pmf` is NaN from N = 1900 where a binomial coefficient
    overflows. 216 `pmf`, 163 `ln_pmf`, 142 `cdf`, 173 `sf` points, and 59
    `inverse_cdf` points that pass with an accurate cdf (18 **panics**, where
    the cdf goes above 1 before the end of the support).
  - **Finding 071** (medium), approved by Claude after the checklist:
    `ln_pmf` subtracts the count from the number of draws in `u64` without
    the guard `pmf` has, so every k above the draws **panics** in a debug
    build ("attempt to subtract with overflow"); a release build wraps and
    happens to return the right -inf. 25 pole points (k = n + 1).
  - **Finding 066 extended**: 2 quantiles at q = 1 - 1e-15 stay wrong even
    with an accurate cdf (the cdf-only comparison next to 1).
  - Random scans: seed 20261221 (1,000 points, 052), 20261222 (1,000
    points, 071) and 20261223 (600 quantiles, 052 and 066): failures only
    in the groups above.
- **Milestone 4, part 47: statrs DiscreteUniform** (statrs's
  `DiscreteUniform` `pmf`, `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on five
  new datasets, SciPy's `randint`; PR #62):
  - New data on 20 supports a..=b from (0, 0) to (-2^63, 2^63 - 1024) (small
    ones, ones far from 0 at 1e18 and +-2^62, and four with more than
    i64::MAX points): `randint_pmf`, `randint_logpmf`, `randint_cdf` and
    `randint_sf` (tolerance 1e-13 each), 209 points each (the ends, their
    neighbours, 0 and a + floor(f (b - a)), each a whole-number double in
    i64), and `randint_ppf` (323 points: the 27 `gamma_ppf` levels
    including 0 and 1, tolerance 0, 217 points within the margin of a step
    left out, most of them on wide supports; q = 1 is b, finite). New tag
    rule: `randint_logpmf` is `pole` outside the support (log 0; 39
    points). Every value is an exact fraction rounded once; tested against
    Python fractions at every point, the running sum of the pmf, an
    independent logarithm and exact quantiles. Quantiles beyond 2^53 are
    compared as doubles (the output format), which hides errors below half
    their spacing (tolerance reason). SciPy fails 49 `pmf`, 49 `logpmf`, 41
    `cdf`, 38 `sf` and 16 `ppf` points (int64 overflow on wide supports,
    a - 1 at q = 0).
  - **Finding 072** (high), approved by Claude after the checklist: `pmf`
    and `ln_pmf` form b - a + 1 in `i64`, so on a support of more than
    i64::MAX points they **panic** in a debug build and return a negative
    probability, NaN or inf in a release build (45 and 45 points); `cdf` and
    `sf` round each count to a double before subtracting, so beyond 2^53
    they are off by up to the spacing of doubles over n (2/1025 becomes
    1/1025 at (1e18, 1e18 + 1024); up to 170 times off the grid), which
    shows on the grid through `inverse_cdf` (4 points, off by up to 64
    counts; the grid's doubles cannot show it in `cdf` and `sf`
    themselves).
  - **Finding 066 extended**: the default search's own `i64` arithmetic
    overflows beyond +-2^62 (doubling bracket 18 points, midpoint sum 18,
    each a **panic** in debug and an endless loop in release), and the
    cdf-only comparison is off by 1 at (0, 1e15), q = 1 - 1e-15; 37 points.
  - Random scans: seed 20261224 (2,000 points, four methods) and 20261225
    (1,000 quantiles): failures only in the groups above; an `i128` copy of
    `pmf`, `ln_pmf`, `cdf` and `sf` passes every scan point.

- **Milestone 4, part 48: statrs Bernoulli** (statrs's `Bernoulli` `pmf`,
  `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on five new datasets, SciPy's
  `bernoulli`):
  - New data on 27 success probabilities p from 0 to 1 (0, 5e-324, 1e-300,
    ..., 2^-54 and the double after it, where 1 - p stops rounding to 1,
    2^-53, ..., 1 - 2^-53, 1): `bernoulli_pmf`, `bernoulli_logpmf`,
    `bernoulli_cdf` and `bernoulli_sf` (tolerance 1e-13 each), 189 points
    each (k = 0, 1, 2, 3, 10, 1e6, 1e18), and `bernoulli_ppf` (718 points:
    the 27 `gamma_ppf` levels including 0 and 1, tolerance 0, 11 points
    within the margin of a step left out; q = 1 is 1, or 0 at p = 0). New
    tag rule: `bernoulli_logpmf` is `pole` where the pmf is 0 (k >= 2, k = 0
    at p = 1, k = 1 at p = 0; 137 points). Every value is p, 1 - p (exact in
    mpmath), 0 or 1, or their logarithms; tested against exact fractions at
    every point, a series and a mantissa-exponent route for the logarithms,
    the `binom` routes at n = 1 and exact quantiles. SciPy fails 29 `ppf`
    points (-1 at q = 0 for every p; 1 instead of 0 at p = 0, q = 1; 0
    instead of 1 at p = 1e-15, q = 1 - 1e-15, as statrs) and nothing else.
  - statrs's `Bernoulli` is `Binomial(p, 1)` for `pmf`, `ln_pmf` and `sf`,
    has its own `cdf` (1 - p) and the default `inverse_cdf`. `pmf`, `cdf`
    and `sf` pass every point (worst 2.4e-14). No new finding:
  - **Finding 067 extended**: `ln_pmf(0)` is ln of the rounded 1 - p: 0
    instead of -p for p <= 2^-54, and about 1.1e-16 / p off above (8.3e-8 at
    p = 1e-10, 4.6e-12 at 1e-5); 10 points, off the grid up to p = 8.1e-5.
  - **Finding 066 extended**: the default search returns 0 whenever q is at
    most the rounded cdf(0) = 1 - p, before it tests q = 1, so
    `inverse_cdf(1)` is 0 instead of 1 for every p <= 2^-54 (6 points), and
    at p = 1e-15, q = 1 - 1e-15 it is 0 instead of 1 (the rounded 1 - p
    equals q); 7 points.
  - Random scans: seed 20261226 (3,000 points, four methods) and 20261227
    (2,000 quantiles): failures only in the groups above.

- **Milestone 4, part 49: statrs Triangular** (statrs's `Triangular`
  `cdf`, `sf` and `inverse_cdf`, on three new datasets, SciPy's `triang`;
  `pdf` is not checked):
  - New data on 13 parameter sets (a, b, c) from (0, 1, 1/2) and the mode
    at either end or 2^-30 from it, to widths 2^-1000, 2^-500, 2^500,
    2^1000 and (-2^1023, 2^1023), where b - a itself overflows:
    `triang_cdf` and `triang_sf` (1115 points each: x on a grid of
    positions across the support, near both ends and the mode, outside it,
    and +-1e308, kept where x - a and b - x are exact) and `triang_ppf`
    (377 points: the 27 `gamma_ppf` levels plus 2^-30 and 1 - 2^-30;
    q = 0 and 1 are a and b, finite). Tolerance 1e-13 each; no tags. The
    routes use positive terms only (no "1 - ratio", and the quantile forms
    both Q - a and b - Q without subtracting), tested against exact
    fractions at every point, quadrature of the density at six points, the
    naive quantile formulas at 2400 bits and the cdf at the result. SciPy
    fails 84 `cdf`, 121 `sf` and 44 `ppf` points (its width overflows at
    a = -2^1023, `sf` is 1 - `cdf`, and its quantile has statrs's
    cancellation and underflow).
  - **Finding 073** (high), approved by Claude after the checklist: `cdf`
    and `sf` form (x - a)^2 / ((b - a)(c - a)) and its mirror as written,
    so beyond widths of about 2^+-511 the products overflow or underflow
    and the result is NaN, inf or 0 (236 points of each), and "1 - ratio"
    cancels where the result is small, with the mode near an end (3 points
    of each, up to 4.7e-10 off on the grid; `cdf(1e-17)` is 0 at (0, 1, 0)
    off the grid). 239 points of each.
  - **Finding 074** (high), approved by Claude after the checklist:
    `inverse_cdf` takes the square root of the product as written, so it
    returns inf or -inf at the huge widths, a or b instead of the mode at
    width 2^-1000, and 0 where a small p underflows the product (89
    points); and b - sqrt(..) cancels where the quantile is near a (the
    mode at or near a, small p): 0 instead of 5e-21 at (0, 1, 0),
    p = 1e-20, 8.3e-8 off at p = 1e-10 (8 points). 97 points.
  - Random scans: seed 20261228 (3,000 points, `cdf` and `sf`) and 20261229
    (2,000 quantiles): failures only in the groups above; a copy with
    products of ratios and positive terms passes every scan and grid point.
- **Harness coverage follow-up** (after part 49, owner's ask 2026-12-02):
  `harness/src/lib.rs` was at 84% of lines alone: the three lines that build
  `finish`'s failure message ran only when a check crate failed. A new unit
  test calls `finish` twice for the `harness` package (no committed report):
  once with nothing wrong (report written, returns) and once with two
  unexpected failures (report written, panics with "2 problem(s)" and both
  problems). It deletes the transient `reports/harness-0.1.0.md` itself.
  `lib.rs` is now at 100% of lines; no library code changed.

- **Milestone 4, part 50: statrs Uniform** (statrs's `Uniform` `cdf`, `sf`
  and `inverse_cdf`, on three new datasets, SciPy's `uniform`; `pdf` is not
  checked; the owner resumed the run on 2026-12-05):
  - New data on 14 supports (a, b): (0, 1), supports across 0 where the
    quantile passes through 0 at a probability that is not a power of two
    ((-1, 2) at 1/3, (-1, 9) at 0.1, (-1e10, 1) near 1 - 1e-10), shifted
    supports, a width of 2^-40 next to 1, widths 2^-1000 and 2^1000,
    (1e308, the largest double), and (-1e308, 1e308) and (-2^1023, 2^1023),
    whose width b - a is above the largest double: `uniform_cdf` and
    `uniform_sf` (1122 points each: x = a + (b - a) t on a grid of
    positions across and outside the support, rounded, plus -1e308, 0 and
    1e308) and `uniform_ppf` (406 points: the 27 `gamma_ppf` levels plus
    1/3 and 2/3; q = 0 and 1 are a and b, finite). Tolerance 1e-13 each; no
    tags. The routes form the differences and the product exactly and round
    once, tested against exact fractions at every point, quadrature of the
    density at six points and F(Q) = p in exact rationals. The quantile's
    tolerance reason names a careful method (exact two-sum for b - a, then a
    fused multiply-add), tested to stay within 1 ulp at every grid point.
    SciPy fails 151 `cdf`, 161 `sf` and 62 `ppf` points (the same overflow
    and cancellation; `sf` is 1 - `cdf`).
  - **Finding 075** (high), approved by Claude after the checklist: `cdf`
    and `sf` divide by b - a as written, and `Uniform::new` accepts any
    finite a < b, so where the width is above the largest double it is inf
    and every point strictly inside the support is 0 (135 points of each)
    or NaN where x - a or b - x overflows too (11 of each); 146 points of
    each. Every other point passes (worst 1.1e-16).
  - **Finding 076** (high), approved by Claude after the checklist:
    `inverse_cdf` is (b - a) p + a, so it is inf for every p strictly
    between 0 and 1 where the width overflows (54 points, also at p = 1/2,
    where the answer is 0), and the sum cancels where the quantile is much
    smaller than |a|: 0 instead of 5.6e-17 on (-1, 9) at p = 0.1 and
    instead of -8.3e-8 on (-1e10, 1) at p = 1 - 1e-10, 4.6e-7 off at
    1 - 1e-15 (4 points). 58 points.
  - Random scans: seed 20261230 (3,000 points, `cdf` and `sf`) and 20261231
    (2,000 quantiles): failures only in the groups above; a copy that halves
    the inputs when the width overflows and forms the quantile with a
    two-sum and a fused multiply-add passes every scan and grid point.

- **Milestone 4, part 51: statrs Categorical** (statrs's `Categorical`
  `pmf`, `ln_pmf`, `cdf`, `sf` and `inverse_cdf`, on five new datasets,
  SciPy's `rv_discrete` on the normalised weights; the categories are
  0..n-1 with probabilities w_k / sum(w), statrs takes unnormalised
  weights):
  - New data on 24 weight vectors w (a vector input, 1 to 10 weights):
    small exact ones, decimals and thirds, zero weights before, between and
    after the others, the smallest subnormal, weights 1e600 apart, small
    tails next to 1 (1e-20, 1e-10, 2^-53, three 1s absorbed into 1e16, and
    (1, 1.000000085e-10), whose tail is 2.2e-9 above 1 - q at
    q = 1 - 1e-10 while F(0) rounds to q), and large weights whose sum is
    just below and above the largest double: `categorical_pmf`,
    `categorical_logpmf`, `categorical_cdf` and `categorical_sf` (tolerance
    1e-13 each), 168 points each (every category, the first count past the
    last, 10, 1e6 and 1e18), and `categorical_ppf` (625 points: the 27
    `gamma_ppf` levels including 0 and 1, tolerance 0, 23 points within the
    margin of a step left out; q = 1 is the last category with a positive
    weight, finite). New tag rule: `categorical_logpmf` is `pole` where the
    pmf is 0 (k >= n or a zero weight; 101 points). Every value is a ratio
    of sums of exact doubles, computed in exact fractions and rounded once
    (the log by log1p of the exact tail above 1/2), tested against exact
    identities at every point, mpmath's floating sums at 60 digits and
    2200 bits, the definition of the quantile, and a careful double method
    (scaled weights, tail sums, log forms) that stays within 2.5e-16 of
    every grid value. SciPy fails where statrs does (overflow, 1 - cdf,
    log of the rounded pmf, the rounded cdf in the upper tail) and at q = 0
    (-1).
  - **Finding 077** (high), approved by Claude after the checklist: `new`
    divides by the double sum of the weights, so where it overflows `pmf`
    is 0, `ln_pmf` -inf, `cdf` 0 or NaN and `sf` 1 or NaN (5 points of
    each); `sf` is the default 1 - `cdf`, which loses a small tail (0
    instead of 1e-20 at (1, 1e-20); 9 more points); `ln_pmf` is the log of
    the rounded pmf (0 instead of -1e-20 near 1, -inf where the pmf
    underflows; 7 more points). 5 `pmf`, 12 `ln_pmf`, 5 `cdf`, 14 `sf`
    points.
  - **Finding 078** (high), approved by Claude after the checklist:
    `inverse_cdf` panics at q = 0 and q = 1 for every vector (48 points;
    documented, though the quantile is defined there), panics at every q
    where the sum overflows (NaN in its binary search; 44 points), and
    compares q with the rounded cdf in the upper tail (0 instead of 1 at
    (1, 1.000000085e-10), q = 1 - 1e-10; 1 point; off the grid off by up to
    5 categories). Off the grid it can also return a category with weight 0
    where q is exactly a cdf value repeated by zero weights
    (`inverse_cdf(0.5)` is 2 for (1, 0, 0, 1)). 93 points.
  - Random scans: seed 20261232 (3,000 points, four methods) and 20261233
    (2,000 quantiles): failures only in the groups above; a copy that
    scales the weights by the largest one, sums the tail for `sf`, uses the
    log forms for `ln_pmf` and handles q = 0, 1 and the upper tail passes
    every grid point and every scan point, except 4 quantiles at a
    subnormal q (see "Known problems").

- **Milestone 4, part 52: statrs Dirac** (statrs's `Dirac` `cdf`, `sf` and
  `inverse_cdf`, on three new datasets; a point mass at v, with a cdf but no
  density; SciPy has no point mass, so its second opinion is `rv_discrete`
  with all probability at 0, shifted by `loc = v`):
  - New data on 19 values v: 0, +-1, 0.1, 3, -5, +-1e-300, +-5e-324,
    2^-1022, +-1e10, +-1e308, +-the largest double and +-inf (`Dirac::new`
    rejects only NaN; statrs's own tests construct `Dirac(inf)`, so the
    infinities are accepted parameters; these are the first infinite inputs
    in any dataset): `dirac_cdf` and `dirac_sf` (219 points each: x = v, the
    doubles next to v, v -+ 1 rounded, and fixed x from minus to plus the
    largest double, kept where x is finite) and `dirac_ppf` (513 points: the
    27 `gamma_ppf` levels including 0 and 1; the quantile is v at every p).
    Tolerance 0 for all three: every value is exactly 0, 1 or v. New tag
    rule: `dirac_ppf` is `pole` where v is infinite (the quantile is
    infinite, as `gamma_ppf` at p = 1; 54 points). The routes are tested
    against the definitions (exact rationals; the smallest x with
    F(x) >= p), as the limit of the uniform cdf and quantile on (v - h, v)
    with h = 2^-1200, and against SciPy, which agrees everywhere except
    `ppf` at q = 0 (v - 1, its discrete convention; 13 "SciPy wrong"
    points).
  - `cdf` and `sf` pass every point exactly (also at v = +-inf and x = v).
    `inverse_cdf` returns exactly v at every point but 25:
  - **Finding 079** (high), approved by Claude after the checklist:
    `inverse_cdf` **never returns** for v = -inf and any 0 < p < 1 (25
    points; it returns -inf at p = 0 and 1, and is right for v = +inf).
    `Dirac` uses the default bisection `inverse_cdf`, which brackets the
    root by doubling `low` from -2 while `cdf(low) > p`; at v = -inf the cdf
    is 1 everywhere, so `low` reaches -inf and the loop never ends. The
    check runs with the time limit, next to the other looping quantiles.
  - Random scans: seed 20261234 (3,000 points, `cdf` and `sf`: all exact)
    and 20261235 (2,000 quantiles: all 215 with v = -inf and 0 < p < 1
    loop, every other point is exactly v); a copy of the default that
    returns `min()` when `min() == max()` passes every scan and grid point.

- **Milestone 4, part 53: statrs Empirical** (statrs's `Empirical` `cdf`,
  `sf` and `inverse_cdf`, on three new datasets; the empirical distribution
  of a fixed sample s of n values, built with `Empirical::from_iter`, each
  value with probability 1/n; SciPy's `ecdf` and NumPy's inverted-cdf
  `quantile` as second opinions. `mean` and `variance` are not checked, as
  for every distribution; for `Empirical` they are a streaming sample mean
  and variance, see "Next"):
  - New data on 21 samples (a vector input, n = 1 to 20): statrs's own test
    and example samples, ties, decimals, -0 with 0, the `ttest_1samp`
    pattern of 20 values, subnormal and tiny values, values 1e600 apart, a
    few ulps apart, next to the largest double, and samples with -inf or
    +inf (`add` drops only NaN): `empirical_cdf` and `empirical_sf` (451
    points each: every finite value, its neighbouring doubles, halfway
    between neighbours and fixed x from minus to plus the largest double;
    tolerance 1e-13 as for `categorical_cdf`) and `empirical_ppf` (503
    points: the 27 `gamma_ppf` levels, leaving out p within 1e-9 of a step
    j / n as for `categorical_ppf`; tolerance 0, the quantile is a sample
    value). New tag rule: `empirical_ppf` is `pole` where the quantile is an
    infinite value (20 points). The routes count with exact double
    comparisons and fractions, tested against sorted ranks, the definition
    of the quantile over a dense set, the rank formula s_(ceil(n p)), and
    careful double methods. SciPy's `ecdf` refuses infinite values (NaN at
    55 points of each); otherwise it agrees (its `sf` is 1 - `cdf`, within
    8.3e-16). NumPy agrees at every quantile point.
  - `cdf` and `sf` pass every point exactly.
  - **Finding 080** (high), approved by Claude after the checklist:
    `inverse_cdf` is wrong at every point with 0 < p < 1 (453 points; only
    p = 0, p = 1 and the +inf quantiles pass). `Empirical` keeps its own copy
    of an older default bisection: from [-2, 2], doubling, then exactly 16
    halvings, returning the midpoint. So the answer is never a sample value
    (377 points, 5.1e-7 to 1.4e303 relative; 215 below the quantile, where
    the cdf is still below p), it is +-inf where values pass 2^1023 (66
    points), and it never returns where -inf values carry more than p
    (10 points; the check runs each point in a child process, like
    `ks_twosample`'s, so a looping call is killed and leaves no thread
    spinning).
  - Random scans: seed 20261236 (2,000 quantiles: wrong at every point with
    0 < p < 1 and a finite quantile, the smallest error 1.1e-8; 45 loops)
    and 20261237 (3,000 points, `cdf` and `sf`: all exact); a copy that
    returns the first sorted value whose count over n reaches p passes every
    scan and grid point.

- **Milestone 4, part 54: statrs Multinomial** (statrs's `Multinomial` `pmf`
  and `ln_pmf`, on two new datasets; the probability of a count vector x
  for n trials over k categories with weights w, which `Multinomial::new`
  divides by their sum; SciPy's `multinomial` with p = w / sum(w) as second
  opinion. statrs has no cdf for it; `mean` and `variance` are closed forms,
  not checked, as for every distribution):
  - New data on 15 weight vectors (statrs's own tests and examples, equal
    weights, a zero weight, ten categories, 1e-20 next to 1, 1e-300 next to
    1, 1e-200 next to 1e200 (a ratio below the smallest double), subnormal
    and huge weights, and two whose sum overflows) x 12 trial counts n from
    0 to 1e8 x count vectors (the rounded mean, 1, 3 and 10 standard
    deviations away, all trials in the first or last category, and one
    extra trial, off the support), plus counts adding up to 2^64:
    `multinomial_pmf` (910 points; tolerance 2e-13 as for `binom_pmf`) and
    `multinomial_logpmf` (910 points; 1e-13). New tag rule:
    `multinomial_logpmf` is `pole` off the support (log 0; 192 points). The
    route sums log-gamma terms at 100 extra bits with log(w_i / S) from the
    exact ratio (log1p of the exact complement above 1/2), tested against
    the exact product in fractions (n <= 171), the binomial route (k = 2), a
    chain of binomials (k > 2) and the sum over all count vectors (n <= 5).
    A careful double method (Loader's saddle-point form for k categories,
    in the test file) is within 2 ulps of log pmf at every grid point.
    SciPy uses the same naive sum as statrs and is wrong with it at most
    failing points (NaN where the sum overflows).
  - Off the support both methods return exactly 0 and -inf.
  - **Finding 081** (high), approved by Claude after the checklist: 251
    `pmf` and 272 `ln_pmf` points fail, from five causes: the log-factorial
    terms cancel from n = 1,000 on (up to 2.9e-7 at n = 1e8); a ratio that
    rounds to 1 makes ln_pmf 0 where it is -n 1e-20 or -n 1e-300; a ratio
    below the smallest double makes ln_pmf -inf where it is -921 n; a sum of
    weights that overflows makes every p_i 0 (pmf 0 where it is 1/2); and
    counts adding up past the largest u64 panic in a debug build (wrap in a
    release build).
  - Random scans: seed 20261238 (3,000 points: the same causes; off the
    grid the cancellation starts at n = 180 for `pmf`, and any ratio within
    about 1e-3 of 1 costs `ln_pmf` digits; the careful method passes every
    point) and 20261239 (500 count vectors adding up past 2^64: all panic in
    a debug build).

- **Milestone 4, part 55: property checks over the statrs distributions**
  (the last part of Milestone 4; `crates/check-statrs/src/verify/properties.rs`,
  conventions section "Property checks"). Identities between statrs's own
  functions over the existing reference points, no new data: `cdf + sf = 1`
  and "the cdf never decreases" for all 29 univariate distributions; "the
  cdf equals the running sum of the pmf" for the 8 discrete ones with a pmf
  and cdf; "the pmf sums to 1" for those and `Multinomial`; and the
  `inverse_cdf(cdf(x))` round trip for all 29. 104 checks, 78,415 points.
  - Tolerances from the mathematics (the largest error functions within
    their own tolerances could produce, plus the property's own rounding),
    so a correct statrs cannot fail one. The round trip judges statrs's
    quantile against the exact quantile of every value within the cdf's
    tolerance of the cdf value it was given (statrs searches its own cdf),
    with bounds from the reference data alone; a finite answer where that
    quantile is infinite is crate wrong (owner's rule, 2026-12-01).
  - Panics in `cdf`, `sf` or `pmf` are crate wrong at that point and NaN in
    sums. The round trips of `StudentsT`, `Dirac`, `Empirical`, `Beta` and
    `FisherSnedecor` (whose `inverse_cdf` loops) run in child processes with
    a time limit per point.
  - 4,276 points fail (4,213 crate wrong, 63 both wrong), every one through
    a cause an existing finding already describes; 28 findings got a
    "Property checks" section with their counts. **No new finding** (next
    number stays 082). Largest groups: `inverse_cdf(1)` finite where the
    quantile is +inf (finding 069, 757 points), Hypergeometric (052, 494),
    Triangular cdf (073, 471), NegativeBinomial/Binomial cdf through
    `beta_reg` (019, 411), Weibull cdf (037, 302). The sums also show pmf
    digit loss that the grid points alone miss (Binomial near n = 1e4,
    067; Poisson from lambda = 500, 065).
  - 182 points are SciPy wrong (SciPy's own cdf and sf, properties 1 and 2)
    and 2,863 are conventions (round trips at q = 0 or 1 where the quantile
    is infinite and statrs returns an infinity, NaN or an error).

- **Milestone 5, part 56: an accurate `ln_gamma` in the puruspe fix**
  (owner's go-ahead for Milestones 5 and 6, 2026-12-10: nine parts, 56 to
  64, one at a time). `fixes/puruspe/0002-Make-ln_gamma-accurate-for-all-real-arguments.patch`
  (on top of 0001; not submitted) and its copy in `crates/puruspe-fix`.
  - Method, written from the DLMF (no code copied): the series DLMF 5.7.3
    for ln Gamma(2 + t), |t| <= 1/2 (28 coefficients from mpmath), used in
    x - 1 or x - 2 formed exactly next to the zeros; exact downward shifts
    up to x = 10; Stirling's series DLMF 5.11.1 (8 terms) above, its leading
    product compensated with a fused multiply-add so that `betai`'s
    differences of large values do not get worse; the reflection formula
    DLMF 5.5.3 with the sine's argument reduced exactly for x < 0. NaN where
    Gamma(x) < 0 (puruspe's documented contract), +inf at the poles and on
    overflow.
  - Result on `gammaln` (885 points where Gamma > 0 or a pole): 0 fail
    (puruspe 0.4.4: 674), within 2 ulps of the correctly rounded value
    (1 ulp outside [0.5, 1.5)), worst 3.4e-16. CI asserts the ulp limits,
    1e-15, and +inf at poles and overflow. Off the grid (seed 20261210,
    16,871 points): 4.6e-16 for x > 0, 2.5e-15 for x < 0.
  - `puruspe_fix::betai` with it: 26, 97 and 50 failing points on
    `betainc`, `betainc_large` and `betainc_switch` (were 321, 112, 144),
    worst 3.5e-11, 3.4e-10, 2.7e-10 (were 1.8e-10, 4.1e-10, 3.0e-9); no new
    failure. Bounds tightened to 5e-11, 4e-10, 3.5e-10. What is left is the
    prefactor's rounding (part 57).
  - New grid points: x = -n +- 1e-5 and -n +- 1e-10 for n = 1 to 4 in
    `gammaln` and `gammasgn` (the old grid had nothing within 0.25 of a
    negative pole). They add 8 failing points to finding 033 (puruspe's
    `ln_gamma`, group 1) and 7 to finding 030 (statrs's `ln_gamma`, a new
    group 3: `(PI * x).sin()` rounds next to a pole; scan seed 20261211,
    1,443 of 2,000 near-pole points fail, worst 4.4e-3). `special` passes
    them all. No new finding (next number stays 082).
  - `scripts/check_fixes.py` takes a list of patches, applied in order.
- **Milestone 5, part 57: the `betai` prefactor in the puruspe fix**.
  `fixes/puruspe/0003-Form-the-betai-prefactor-without-large-logarithms.patch`
  (on top of 0002; not submitted) and its copy in `crates/puruspe-fix`.
  - Method, from DiDonato and Morris (ACM TOMS 18, 1992, BRCOMP and RLOG1)
    and Temme (Special Functions, 1996, section 11.3), with the idea of
    Boost.Math's `ibeta_power_terms`; no code copied: x^a (1 - x)^b / B(a, b)
    = R(a) R(b) / R(c) exp(-(a g(d / a) + b g(-d / b))), c = a + b,
    d = c x - a (fused multiply-add plus the rounding error of a + b),
    R(z) = z^z e^-z / Gamma(z) (Stirling's series from 10 on),
    g(t) = t - ln(1 + t) (a series near 0). Every term is of the size of the
    result's logarithm. The quadrature's integrand and scale factor are
    written the same way.
  - The quadrature's 18 fixed nodes miss the integrand far from the mean
    (new bug 5 in finding 001: 9.1e-4 off at 30 standard deviations even
    with an exact prefactor), so for a, b > 3000 it is now used only within
    5 standard deviations; the continued fraction does the rest.
  - `betainc_large` now reaches 20 and 30 standard deviations (208 points,
    was 144; results down to 7e-316). Its tolerance reason now quotes
    SciPy's worst there, 9.1e-13 at 30 standard deviations.
  - `puruspe_fix::betai`: 1, 0 and 12 failing points on `betainc`,
    `betainc_large` and `betainc_switch` (were 26, 129 and 50), worst 2.1e-12,
    3.0e-13 and 5.0e-11 (were 3.5e-11, 2.4e-3 and 2.7e-10). Bounds
    tightened to 3e-12, 4e-13 and 6e-11. The prefactor is within 2.7e-16 at
    every failing point; what is left is rounding in the continued fraction
    for one very small parameter close to the mean (2 points newly fail at
    1.3e-12, where the old prefactor's error had offset it). 6000 random
    points: worst 1.3e-11 (was 1.4e-5).
  - On the new points puruspe 0.4.4 fails all 64 (finding 001), `special`
    31 (finding 014, worst 1.6e-10) and statrs's `beta_reg` 29 (finding 019,
    worst 7.8e-10). No new finding (next number stays 082).
  - Not covered by the grid: a, b above 1e5 or non-integer above 3000. A
    one-off check at a = 1e9 + 0.1, b = 3001.3 found up to 4.5e-10 within 3
    standard deviations (the quadrature's nodes next to x = 1), and the
    rounding correction of a + b in the quadrature matters only there, so
    its mutant is excluded with that reason. A later part can extend the
    grid.
  - Mutation exclusions added for method boundaries (`rgamma_scaled`,
    `rlog1_scaled`), the quadrature window's width and edge in `betai`, and
    that correction.
- **Milestone 5, part 58: `gammp` and `gammq` in the puruspe fix**.
  `fixes/puruspe/0004-Form-the-incomplete-gamma-prefactor-without-large-logarithms.patch`
  (on top of 0003; not submitted) and its copy in `crates/puruspe-fix`,
  which now also verifies `gammp`, `gammq` and (unchanged, because the new
  code calls it) `erfc`.
  - Prefactor x^a e^-x / Gamma(a) = R(a) exp(-a g((x - a) / a)) with part
    57's R and g (DiDonato and Morris, ACM TOMS 12, 1986; no code copied),
    in place of exp(a ln x - x - ln_gamma(a)).
  - For a >= 20 and |x - a| <= 0.4 a, Temme's uniform expansion (SIAM J.
    Math. Anal. 10, 1979; DLMF 8.12.3-8.12.10), 12 coefficient functions
    computed as exact rationals. It replaces the quadrature `gammpapprox`
    (the NaN of finding 002).
  - The shortcuts of finding 034 (x < a 2^-52, x > a + 20 (sqrt(a) + 1),
    results below e^-700) are gone; each function computes the smaller of
    P and Q directly.
  - Results, failing points and worst error (puruspe 0.4.4 before):
    `gammainc` 0, 7.7e-14 (78, NaN); `gammainc_large` 0, 8.9e-14 (25,
    NaN); `gamma_cdf` 0, 1.7e-13 (175, NaN); `gamma_sf` 0, 2.3e-13 (223,
    NaN). CI bounds 8e-14, 1e-13, 2e-13, 3e-13; `erfc` 8e-14. 6,300 random
    points (seeds 20261212 and 20261213, a from 0.01 to 1e8): worst 2.8e-13
    for P, 3.4e-13 for Q (0.4.4 fails 2,557 and 4,135).
  - Findings 002 and 034 marked fixed in the fix crate (puruspe 0.4.4
    itself still fails as listed). No new finding (next number stays 082).
  - Not covered by the grid: a below 0.01 (Q = 1 - P for x < a + 1 loses
    about 2^-53 / Q; Boost has a small-a formula) and x below about
    2.2e-308 a (x / a subnormal, rounded).
  - Mutation exclusions added, each tried by hand on a copy: the series and
    continued fraction boundary x < a + 1, Temme's region boundaries, the
    convergence tests and Lentz guards in `gser` and `gcf`, and two in
    `erfc`.

- **Milestone 5, part 59: `invbetai` and `invgammp` in the puruspe fix**.
  `fixes/puruspe/0005-Solve-invgammp-and-invbetai-on-the-smaller-tail-s-logarithm.patch`
  (on top of 0004; not submitted) and its copy in `crates/puruspe-fix`,
  which now also verifies `invgammp` and `invbetai`.
  - Rerun first: with 0001 to 0004 alone, puruspe's own inverse code still
    fails `gamma_ppf` at 113 of 432 points (6 panics, worst 1.2e204) and
    `betaincinv` at 253 of 1,620 (42 panics, worst 1.5e9); 0.4.4 fails 397
    and 1,035.
  - New solver (DiDonato and Morris, ACM TOMS 12, 1986 and 18, 1992; no
    code copied): Newton's method on the logarithm of the smaller tail
    (ln P = ln p below the median, ln Q = ln(1 - p) above it; likewise
    I and 1 - I), in ln x for the gamma ratio and in ln(x / (1 - x)) for
    the beta ratio, with bounded steps, a bracket and bisection, and a
    stopping test on an ulp-sized or no longer shrinking step. Logarithms
    of underflowing tails come from the series or continued fraction and
    the prefactor's logarithm (p down to 5e-324). Upstream's starting
    guesses (Numerical Recipes'), raised to lower bounds of the root in the
    far tails; the start only sets the number of steps. `invgammp(1, a)`
    is now +inf; `invbetai` panics for a <= 0 or b <= 0 like `betai`.
  - Results, failing points and worst error: `gamma_ppf` 0, 6.6e-14;
    `betaincinv` 4, 3.5e-12. CI bounds 7e-14 and 4e-12. 3,000 random
    points each (seeds 20261104, 20261105): `invgammp` none failing, worst
    1.1e-13 (0.4.4 fails 2,717); `invbetai` 5 failing, worst 1.3e-12 (0.4.4
    fails 2,158).
  - The 4 grid points (and 5 random ones) are upper-tail quantiles with
    a < 3 and b above 3000, where `betai`'s continued fraction is itself off
    (up to 8.2e-12; finding 001's remainder, for part 60). They are
    expected failures citing finding 057.
  - Findings 056 and 057 marked fixed in the fix crate (057 except those 4
    points); puruspe 0.4.4 itself still fails as listed. No new finding
    (next number stays 082).
  - New tests in `crates/check-puruspe/src/inverses.rs`: two quantiles no
    grid point reaches (p = 1/2, a, b > 3000, a < b) and the argument
    panics. Mutation exclusions added for the two start functions (they
    only set the number of steps), the solvers' comparison boundaries and
    stopping tests (bracket and bisection make them change only the step
    count), the choice between two equal forms of the tail's logarithm,
    and `betai_pair`'s unused 1 - x at x = 0 and 1; each was tried on the
    grid and on the 6,000 random points.
  - `fixes/README.md` lists 0004 and 0005.

- **Milestone 5, part 60: one revised puruspe patch**. The five patches
  are now one,
  `fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch`
  (the series of five is in git history, commit `ab6e5b7`; not submitted),
  and `crates/puruspe-fix` copies it. It also fixes what parts 57 to 59
  left:
  - `betai` for one parameter at least 15 and the other at most 3000, x
    on the larger one's side of 1/2: the smaller of I and 1 - I is a sum
    of positive terms (DLMF 8.17.8 above the mean; below it DLMF 8.17.21,
    DiDonato and Morris's BUP, on top of their asymptotic expansion BGRAT;
    no code copied), instead of the continued fraction, which lost up to
    5.0e-11 on the grid there. The quadrature (a, b > 3000) places its
    nodes in e = (a + b) t - a, so they are no longer rounded next to
    t = 1 (a = 1e9 + 0.1, b = 3001.3: was 4.5e-10, now 5.7e-14).
  - `gammq` for a < 1/2 and x < a + 1 is formed from the series of P
    (DLMF 8.7.1 with 8.2.1) rather than as 1 - P; 3,000 random points,
    worst 2.4e-15 (was 7.0e-7).
  - Every point of every dataset now passes for the fix: `betainc` 1.1e-13,
    `betainc_large` 3.0e-13, `betainc_switch` 1.7e-14, `gamma_sf` 1.6e-13,
    `betaincinv` 1.4e-13 (the others unchanged). `FIX_BETAI`,
    `FIX_BETAI_SWITCH` and `FIX_INVBETAI` are gone; CI now bounds the worst
    errors at 2e-13, 4e-13, 2e-14, 2e-13 and 2e-13 (were 3e-12, 4e-13,
    6e-11, 3e-13 and 4e-12).
  - Random `betai` check redone (20,000 points, seed 2, a and b from 0.01
    to 1e5): worst 3.0e-13 where a or b <= 3000 (five patches 1.1e-10,
    206 points above 1e-12; 0.4.4 914 above 1e-9) and 9.5e-14 where both
    exceed 3000. Also 5,000 points with a, b up to 1e8 (1.2e-13), 9,348
    with b from 1e-4 to 1 (2.7e-13), 340 non-integer next to the mean up
    to 2e9 (5.8e-14) and 1,894 random `invbetai` quantiles (2.7e-14).
  - The patch adds 10 small-parameter `betai` inputs, 4 `invbetai` inputs
    and 2 small-a `gammq` inputs to puruspe's tests, and tightens the
    earlier `betai` table's tolerance from 1e-11 to 1e-12. The commit
    message and the draft pull request text in `fixes/README.md` describe
    the whole patch.
  - Findings 001 (all bugs), 002, 033, 034, 056 and 057 marked fixed in the
    fix crate (puruspe 0.4.4 itself still fails as listed). No new finding
    (next number stays 082).
  - **Tolerance proposal for the owner**: `docs/tolerance-proposal.md`.
    Recommends 5e-13 (from 1e-12) for `betainc`, `betainc_switch`,
    `gammainc`, `gammainc_large`, `gamma_cdf` and `gamma_sf`; keeping 1e-12
    for `betainc_large` (SciPy is 9.1e-13 at 30 standard deviations) and
    2e-13 for the inverses. Cost: 25 new expected failures for `special`
    and 44 for statrs, added to their existing findings. Nothing is changed
    until the owner decides.
  - Mutation exclusions updated for the moved columns in `betaiapprox`;
    the `betai_pair` switch exclusions narrowed (`==` at the switch is now
    caught: 4.4e-13 against the 4e-13 bound).
  - The first CI mutation run left 22 survivors (all timeouts). Three, in
    the guard that takes the BUP sum alone when `bgrat` gives up, change
    results; two random points that catch them are now tests
    (`crates/check-puruspe/src/betai_paths.rs`). The other 19 are excluded
    with reasons, each tried by hand: dead arms of the quadrature limits,
    stopping tests that stop at another term below rounding, two boundary
    values, and four mutants that make the BUP loop endless. Mutation
    score 100% (264 of 264).
- **Milestone 5, part 60 follow-up: tolerances tightened** (owner's
  decision, 2026-12-11: "Tighten to 5e-13"). `betainc`, `betainc_switch`,
  `gammainc`, `gammainc_large`, `gamma_cdf` and `gamma_sf` go from 1e-12
  to 5e-13; `betainc_large` keeps 1e-12 and the inverses 2e-13; thirteen
  datasets whose reasons borrowed the old tolerance keep 1e-12 and say so.
  88 new expected failures, each under its existing finding: `special`
  25 (finding 014: 23, 016: 2), statrs 44 (019: 30, 012: 14 across
  `gamma_lr` and the `Gamma`, `ChiSquared` and `Erlang` checks) and
  puruspe 0.4.4 19 (001: 8, 002: 5, 034: 6); errors 5.0e-13 to 9.9e-13.
  The puruspe fix passes every point unchanged. Details and the full
  table: `docs/tolerance-proposal.md`, "Applied". No new finding (next
  number stays 082).

- **Milestone 6, part 61: the SciPy list** (gap map, desk research):
  `docs/gap-map.md` starts the gap map. "Commonly used" means used by at
  least 5 of 85 open-source PyPI packages that declare SciPy at run time
  (picked by hand across seven fields; the download-ranking sites were not
  reachable), counted by a static `ast` scan of each package's non-test code
  and resolved against SciPy 1.18.1. List A (commonly used): 73 names, 13
  `special`, 17 `stats`, 14 `signal`, 5 `integrate`, 14 `optimize`, 10
  `interpolate`; list B (3 or 4 packages): 68 candidates. The corpus (files
  and SHA-256) and every count are in `docs/gap-map/corpus.csv` and
  `docs/gap-map/scipy-usage.csv`; the scan scripts were scratch work (rule
  6), described in the method section. No code, data or check changed; no
  finding (next number stays 082).

- **Milestone 6, part 62: the Rust counterparts** (gap map, desk research):
  `docs/gap-map.md` section "Part 62" and `docs/gap-map/rust-match.csv`
  (181 rows: each list A and B name, and each distribution method the
  corpus calls) with `docs/gap-map/rust-crates.csv` (the 100 crates read,
  each archive's SHA-256 matching crates.io's checksum; nothing built or
  run). 140 of 141 names have a Rust counterpart (149 rows full, 29
  partial, 3 none: `cumulative_trapezoid` and the `expect` of `norm` and
  `chi2`); 38 crates are matched, most often statrs, xsf,
  scirs2-interpolate, basin and scirs2-signal. This repository already
  checks the matched crate on 29 rows (15 names: five `special`
  functions, seven distributions' `cdf`/`sf`/`ppf`/`pmf`, three tests),
  another crate's version only on 11 (`special`), part of it on 4; 134
  rows have a counterpart nobody here has tested, listed by crate for part
  63, with leads read in the source (not run). No code, data or check
  changed; no finding (next number stays 082).

- **Milestone 6, part 63, batch 1: spot checks** (gap map):
  `docs/gap-map.md` section "Part 63" and `docs/gap-map/spot-checks.csv`
  (one row per untested row of part 62, keyed by `name`). The 41 most-used
  untested rows (list A, used by at least 7 of 85 packages) were checked
  with small scratch programs against mpmath at 50 and 100 digits, SciPy
  as second opinion: **25 pass, 2 inaccurate, 14 wrong**. Wrong: statrs
  `ChiSquared::pdf`, `StudentsT::pdf`/`ln_pdf`, `logistic`, `ranks`; xsf
  `chdtri` (subnormal q only); cdflib F `inverse_ccdf`; anofox-statistics
  `pearson` p-value; quadrature `integrate`; scirs2-signal `hilbert` and
  `get_window`; find_peaks; welch-sde; sci-rs `butter_dyn` (padded b, a).
  Inaccurate: xsf `binom` (tiny n), anofox-statistics `spearman` p-value.
  **14 draft findings, 082 to 095** (checklist steps 1, 3, 4, 5 done; step
  2, the committed mpmath route test, waits for a dataset), so no expected
  failure cites them and nothing went to any other project. Entropy was
  skipped in the `moment` rows (owner, 2026-12-01). The other 93 rows are
  marked `not checked`, with a proposed split into three more batches
  (63b: list A with 5 or 6 packages, 36 rows; 63c: list B with 4, 23
  rows; 63d: list B with 3, 34 rows), for the owner to decide. No code,
  data or check changed; next finding number 096.

- **Milestone 6, part 63, batch 63b: spot checks** (gap map; the owner
  chose on 2026-12-11 to check the remaining rows before part 64):
  `docs/gap-map.md` section "Part 63, batch 63b". The 36 list A rows used
  by 5 or 6 packages, same method: `scipy.stats.entropy` skipped (owner,
  2026-12-01); of the other 35, **21 pass, 3 inaccurate, 11 wrong**.
  Wrong: ndarray-interp `CubicSpline` not-a-knot; butterworth `Filter`
  (negated even-order highpass, panic in `filtfilt`); rubato `Fft`
  (fractional delay; `resample_poly`, `resample`); scirs2-signal
  `savgol_filter`; linregress p-values; statrs skewness at extreme scales;
  rusty-fitpack smoothing `splrep`; lsap with +inf; sci-rs `zscore`;
  scirs2-integrate LSODA. Inaccurate: anofox-statistics `kendall` and
  `t_test` p-values (statrs), gauss-quad `Simpson` summation. **13 draft
  findings, 096 to 108** (step 2 waits for a dataset); nothing went to any
  other project. No code, data or check changed; next finding number 109.

- **Milestone 6, part 63, batch 63c: spot checks** (gap map):
  `docs/gap-map.md` section "Part 63, batch 63c". The 23 list B rows used
  by 4 packages, same method: **9 pass, 3 inaccurate, 10 wrong, 1 not
  comparable** (splinify `splprep` needs gfortran to build; part 66 compared
  it: wrong). Wrong:
  scirs2-integrate `nquad` (fixed rule, always converged) and `solve_ivp`
  Radau and BDF; argmin `BrentOpt` on huge intervals and
  `HagerZhangLineSearch` (error, endless loop); scirs2-signal
  `frequency_response` phase and inf; statrs `ln_beta`, `Gamma::pdf`
  (added to draft finding 082) and the default `inverse_cdf`; xsf
  `gammainccinv` at subnormal q (as SciPy); sci-rs `iirfilter_dyn`
  (draft finding 095's padding). Inaccurate: scirs2-interpolate PCHIP
  polynomial extrapolation, statrs `geometric_mean`, anofox-statistics
  `wilcoxon_signed_rank` (statrs `erfc`). **11 draft findings, 109 to
  119** (step 2 waits for a dataset); nothing went to any other project.
  No code, data or check changed; next finding number 120.

- **Milestone 6, part 63, batch 63d: spot checks** (gap map):
  `docs/gap-map.md` section "Part 63, batch 63d". The 34 list B rows used
  by 3 packages, same method: **10 pass, 3 inaccurate, 21 wrong**. Wrong:
  anofox-statistics `chisq_test` (Yates clamp) and `ptukey`/`qtukey`;
  scirs2-stats `iqr` "nearest" and `periodogram` (odd n); scirs2-signal
  `cheby2`, `firwin`, `tf_to_zpk` and `detrend` "constant"; sci-rs
  `lfilter_zi_dyn` (out-of-bounds write for length 1); windowfunctions
  Hann (length 1 and 0); scirs2-interpolate Clough-Tocher far from the
  origin; peroxide bisection; argmin `NonlinearConjugateGradient` and
  `BrentOpt` (finding 112); scirs2-optimize Powell; xsf `inv_boxcox` and
  `betainccinv` at subnormal inputs; statrs `Beta::sample` (NaN) and
  `MultivariateNormal::ln_pdf` (inf); find_peaks with non-finite values
  (added to draft finding 093). Inaccurate: scirs2-interpolate
  `HermiteSpline` and `make_lsq_bspline` (just over 1e-13), statrs
  `Beta::pdf` (added to draft finding 115). `logit` passes under the
  condition-number allowance and `boxcox` passes as a judgment call, both
  noted in the gap map. **18 draft findings, 120 to 137** (step 2 waits for
  a dataset); nothing went to any other project. Part 63 is done: 133 of
  the 134 untested rows checked, `entropy` skipped. No code, data or check
  changed; next finding number 138.

- **Milestone 6, part 64: scores and the order of the work** (gap map):
  `docs/gap-map.md` section "Part 64" and `docs/gap-map/scores.csv` (one
  row per row of `rust-match.csv`). Score = use x gap / effort: use is the
  packages using the name (for a distribution method, those calling that
  method); gap 0 to 3 from the finding's recorded severity or part 63's
  verdict (3: no crate or high; 2: medium; 1: low, inaccurate, untested or
  partial); effort 1 to 3 by the kind of answer (scalar; array or function;
  search or random), plus one for a row with no crate. **125 of 181 rows
  are gaps** (scores total 793.6; 797.6 after part 66). The scalar statistics rows hold 52% of
  the score and statrs alone 46%; 26 statrs rows (33%) are already verified wrong
  with approved findings and need only a fix. Top: `pearsonr` 39.0,
  `t.ppf` 33.0, `t.sf` 21.0, then `quad`, `digamma`, `chi2.ppf`,
  `linregress`, `skew`, `t.cdf` at 18.0. The order, now in
  `docs/roadmap.md`: (1) statistics and distributions, (2) special
  functions in use (Phase C, first half), (3) signal processing with the
  spectral build (Phase B), (4) other array outputs, (5) solvers and random
  draws, (6) the missing special functions (Fresnel, Struve, ...; unused in
  the corpus). Milestone 6 is done. No code, data or check changed; no
  finding (next number stays 138).

- **Milestone 6, part 65: the related datasets to 5e-13** (owner,
  2026-12-11: "Add the tightening to 5e-13 after milestone 6";
  `docs/tolerance-proposal.md`, section "Related datasets"). Fourteen
  datasets took the old 1e-12 from `betainc` or `gammainc` (the twelve
  named before, plus `beta_sf` and `f_sf`, which take `beta_cdf`'s and
  `f_cdf`'s). **Eight now use 5e-13**: `beta_cdf`, `beta_sf`,
  `poisson_cdf`, `poisson_sf`, `chi_cdf`, `chi_sf`, `invgamma_cdf` and
  `invgamma_sf` (the patched puruspe stays within 2.9e-13 on them, and the
  input rounding of chi and inverse gamma stays inside). **Six keep
  1e-12**, with the reason in their headers: `f_cdf` and `f_sf` (forming z
  can cost about 5.4e-13 by itself; SciPy needs 9.9e-13), `binom_cdf`,
  `binom_sf`, `nbinom_cdf` and `nbinom_sf` (parameters up to 5e7 and
  beyond, the `betainc_large` regime: SciPy needs up to 9.6e-13 at 17
  points and the patched puruspe up to 9.7e-13). 138 new statrs expected
  failures, all under existing findings: 012 (`InverseGamma` 4, `Poisson`
  5 and 1 running-sum point), 019 (`Beta::cdf` 59, `Beta::sf` 55, `cdf +
  sf = 1` 10) and 020 (4 round-trip points). Errors 5.2e-13 to 1.0e-12;
  statrs `Chi` passes. Three SciPy points become "SciPy wrong" or "both
  wrong" (`invgamma_cdf` 7.5e-13, `poisson_sf` 7.3e-13 and 8.8e-13).
  No new finding (next number stays 138); no other project contacted.

- **Part 66: `splprep` compared with gfortran installed** (gap map,
  section "Part 66"). gfortran 13.3.0 was installed on the checking machine
  so splinify 0.2.2 (a binding to the Fortran Dierckx library) could build.
  44 cases, 6,370 values, against mpmath at 50 digits (100 agree) and SciPy
  1.18.1. Interpolating, smoothing and closed-curve fits pass: knots equal
  SciPy's bit for bit, curves within 1e-15 of SciPy's, worst 3.4e-12 as
  SciPy. `cardinal_spline` (least squares on knots dt apart) is **wrong**:
  an error when u starts or ends at 0 or a negative multiple of dt (u in
  [0, 1] included), an error for a single knot, and in a scan of 20,000 fits
  11% silently one knot short (up to 4.6e-4 off). **Draft finding 138**
  (high; step 2 waits for a dataset). The row's score goes from 2.0 to 6.0
  (rank 46, step 4); the total is now 797.6. No code, data or check changed;
  nothing went to any other project; next finding number 139.
- **Part 67: false time-limit failures on busy machines** (harness).
  Local runs in parts 53, 56, 59, 63, 64 and 66 saw 5 to 54 correct
  `StudentsT::inverse_cdf` points reported as "no result within 5 s"; CI
  passed each time. Cause: `run_with_time_limit` starts all 513 threads at
  once and counted the limit from the start of the check, so on a busy
  machine (other jobs, the coverage build, and the 39 endless threads left
  by `betaincinv`, `f_ppf` and `dirac_ppf`) late threads ran out of time
  before their call even began. Each correct point takes under 5 ms alone,
  unoptimized; only the 24 known endless points are slow. Reproduced with
  6 copies of those four checks at once: 36 to 219 false timeouts. Now each
  point's limit counts from the start of its own call (still 5 s); with 10
  copies at once every run has exactly the known timeouts (7, 7, 25, 23).
  Plain `cargo test` and the coverage run, started together, both pass
  (coverage 98.58%); reports unchanged. Convention text updated
  (`docs/conventions.md`, "Calls that never return").
- **Part 68: a proposal for a statrs patch** (desk work, no code):
  `docs/statrs-patch-proposal.md`. The 26 statrs rows already verified
  wrong (score 261.0) fall into seven fixable groups by the code that has
  to change: `erfc`'s constants (004, 009), the incomplete beta and its
  callers (019, 010, 021, 067), the incomplete gamma (012, 032), the
  quantile solvers (011, 013, 020, 022, 066), the test p-values (026, 027,
  050), `digamma` (031) and the binomial pmf (067); finding 069 needs an
  API change and is left out. Sources: papers and the DLMF, mostly the
  methods Milestone 5 already wrote for puruspe (not its Numerical Recipes
  parts); new are a large-a-and-b beta method and Loader's pmf. About 7
  parts, clearing about 6,976 of the 17,853 listed statrs points.
  Recommendation: yes, as step 1 of the next milestone; the owner chose
  it on 2026-12-12 ("Yes, patch first").
  Also corrected: the gap map cited findings 067 and 069 for `binom.ppf`;
  its failures are listed under 066 (score unchanged). No code, data or
  check changed; nothing went to any other project; next finding number
  139.
- **Part 69: a proposal for judging array results** (desk work and
  scratch tests, no code): `docs/array-rule-proposal.md`. Three options:
  (A) each element as a scalar, (B) the whole array at once (normwise),
  (C) each element against max(|r_i|, s_i), with a scale s_i from the
  function's definition (for a linear map, the same map on absolute
  values). Plus rules any option needs: lengths must match, complex values
  by modulus, tags per element, exact index outputs with a proposed
  `near-threshold` tag, no "4 x SciPy" allowances. Tested on 13 calls (17
  outputs) from part 63's `convolve`, `sosfilt`, `hilbert`, `detrend` and
  `periodogram` rows at T = 1e-13: A fails SciPy on 6 outputs (zeros,
  cancellation); B misses draft finding 128 on a Gaussian pulse (the
  halved bin is 2.9e-17 of the peak); C judges all 17 as known, and under
  it draft finding 127's large-offset `detrend` is within the allowance.
  Recommendation: C; the owner chose C on 2026-12-12 (see decisions).
  `docs/conventions.md` changes with the first array dataset. No code, data or check changed;
  nothing went to any other project; next finding number 139.
- **Part 70: a proposal for where Fresnel goes** (desk work and a scratch
  spot check, no code): `docs/fresnel-placement-proposal.md`. Part 64 put
  Fresnel last (0 packages in the corpus); puruspe issue #20 asks for it.
  Rust already has five Fresnel crates (puruspe, statrs and special lack
  one). Spot check of four against mpmath (4,200 random points, seed 70,
  and a 15,151-point scan): xsf 0.7.0 right (one marginal scan point,
  S(6.6e8)); spec_math 0.1.6 and fresnel 0.1.0 (both Cephes) NaN for
  |x| above about 1.34e154; scirs2-special 0.6.6 silently wrong from x
  near 2.75 (S(5.95) = -4.5e14). Options: (A) keep it last, (B) one part
  in step 2 with datasets and checks of the existing crates, building
  stays in step 6, (C) build Fresnel for puruspe early, about three parts.
  Recommendation: B (nothing reaches puruspe before the end of the
  project anyway). Waiting for the owner's pick; the roadmap order is
  unchanged until then. No code, data or check changed; no finding
  written; nothing went to any other project; next finding number 139.
  The owner chose B on 2026-12-12 (see decisions).
- **Part 71: the 15 rows whose matched crate was untested** (gap map,
  section "Part 71"; spot checks in scratch, no code). Part 62's `other
  crate` and `partly` rows, against mpmath through the existing datasets
  (13 rows) and seeded scans. **Right:** libm `erf`, `erfc`, `j0`, `j1`;
  statrs `erf_inv`; xsf `bessel_j`, `bessel_i`, `bessel_k0`, `loggamma`
  (worst 5.4e-14, half the allowance); `norm.interval` (two statrs
  `Normal::inverse_cdf` calls; a partial match). **Wrong:** xsf `polygamma`
  (inf or NaN for n of 171 or more, 0 in a window of x for n from about 10
  to 170; SciPy the same; **draft finding 141**, high), statrs `beta` (1, 0,
  inf or NaN when a and b differ greatly, from `exp(ln_beta)`; **draft
  finding 139**, high), xsf `wofz` (0 instead of a subnormal value for
  |z| above 1.27e308; SciPy the same; **draft finding 140**, low), statrs
  `gamma_ur` for `gammaincc` (approved finding 012) and `t.interval` (two
  `StudentsT::inverse_cdf` calls, approved finding 011). The gap total goes
  from 797.6 to 770.6; step 2 (special functions in use) from 122.0 to
  91.0, now below step 3 (signal processing, 122.5), which by the rule of
  "The order" would come first (left for the owner). No code, data or
  check changed; nothing went to any other project; next finding number
  142.

- **Part 72: part 63's three judgment calls** (desk work and scratch
  checks, no code): `docs/judgment-calls-review.md`. Rerun against the
  pinned crates: **`logit`** (statrs) passes only under the condition-number
  allowance (about 2 at p near 1/2); its error reaches 0.5 relative within
  2.6e-11 of 1/2 and is beyond 1e-13 within 2.6e-4, where SciPy is exact.
  **`boxcox`** (u-numflow): the documented ln y shortcut for |lambda| <
  1e-10 is up to 3.55e-8 off where SciPy is exact; the lambda estimate
  stays inside its documented 1e-6 step (part 63's "double precision
  cannot tell" reason holds only on flat, clustered data). **`detrend`**
  "constant" (scirs2-signal, draft 127): under array rule C every case part
  63 tested passes, but long arrays on a large offset still fail C (1.7 to
  330 times the allowance from n = 1e5 at offset 1e12). Suggested:
  overrule all three (`logit` wrong, low, draft 142; `boxcox` inaccurate
  for the transform, low, draft 143; `detrend` inaccurate, 127 kept and
  rescoped). **The owner answered "Overrule all three"** (2026-12-12),
  applied in a follow-up PR: `logit` wrong (draft finding 142, low),
  `boxcox` inaccurate (draft finding 143, low; the lambda estimate keeps
  its pass), `detrend` inaccurate (draft finding 127 rewritten to the
  long-array numbers under rule C). Reproductions rerun in fresh
  projects. Gap total 770.6 to 775.1 (step 2 94.0, step 4 109.5;
  `docs/gap-map.md`, section "Part 72"). No dataset, tolerance or expected
  failure changed; nothing went to any other project; next finding number
  144.

- **Milestone 7, part 73: the `statrs-fix` crate and the small statrs
  fixes** (owner's go-ahead "Start Milestone 7", 2026-12-12; part 1 of
  `docs/statrs-patch-proposal.md`). New `crates/statrs-fix`, a verbatim copy
  of the items changed or called by
  `fixes/statrs/0001-Fix-erfc-digamma-near-its-root-test-p-values-and-Man.patch`
  (against the statrs 0.19.1 crates.io source; statrs's own 792 tests pass
  with it). Group 1: `erf_impl`'s 13 interval constants are Boost's floats
  (findings 004, 009, 039). Group 5: `ttest_onesample`, `chisquare` and
  `mannwhitneyu` take p-values from `sf` in place of `1 - cdf`, and the
  Mann-Whitney exact p-value counts the right tail whichever sample is
  shorter (findings 026, 027, 050). Group 6: `digamma` has a Taylor series
  about its positive root (DLMF 5.15.1, coefficients checked against the
  Hurwitz zeta in `crates/check-statrs-fix/src/coefficients.rs`) and evaluates
  the reflection cotangent at the exact distance from the nearest integer
  (DLMF 5.5.4) (finding 031). `crates/check-statrs-fix` (a new check crate) runs
  the 14 statrs datasets of these functions against the fix crate
  (`reports/statrs-fix-0.1.0.md`) and checks it equals statrs where the
  patch changes nothing. **1,697 points cleared**: 004 111, 009 678, 039
  616, 026 60, 027 43, 050 180, 031 9; no point of these datasets is
  crate wrong except `skewtest`'s 49 of finding 029 (not in this patch). Worst
  errors from 2.2e-16 (`erf`) to 1.7e-12 (`ttest_onesample`). Guardrail 9
  now also compares `struct` items and impl methods (`impl <header> fn
  <method>`). The pull-request mutation job now runs, for each mutant,
  only the tests of the changed packages and their dependents
  (`scripts/mutant_test_packages.py`), never `check-statrs`: its one test
  takes about 7 minutes, past the 20 s each mutant gets, so it could catch
  no mutant; that is why the fix checks are a crate of their own. The job
  builds statrs and `statrs-fix` at opt-level 1 (fix checks 3 s, not 15 s).
  A watchdog in `check-statrs-fix` fails a call over 5 s, or a test over the
  job's 12 s, so mutants that loop forever fail instead of timing out; 49
  mutants that give the same results got reasoned exclusions in
  `.cargo/mutants.toml` (erf for z >= 38, where exp(-z^2) is exactly 0;
  interval boundaries; equivalent forms).
  The findings carry a "Fix" section; the statrs report and
  the expected failures of `check-statrs` are unchanged (statrs itself is
  still wrong). No new finding; nothing went to any other project; next
  finding number 144.

- **Milestone 7, part 74: the statrs incomplete gamma** (group 3 of
  `docs/statrs-patch-proposal.md`). New patch
  `fixes/statrs/0002-Fix-incomplete-gamma-accuracy-for-large-shape-and-ac.patch`
  on top of 0001 (statrs's own 796 tests pass with both): `gamma_lr` and
  `gamma_ur` (and `checked_`) use the method of the puruspe fix from part
  58, written here from the papers: the DiDonato-Morris prefactor
  R(a) exp(-a g((x - a) / a)), Temme's uniform expansion for a >= 20 and
  |x - a| <= 0.4 a (coefficients checked against DLMF 8.12 in
  `crates/check-statrs-fix/src/coefficients.rs`, with the ln Gamma tables),
  the series or continued fraction for the smaller tail elsewhere, and
  P(a, 0) = 0, Q(a, 0) = 1 and the reverse at x = +inf. `crates/statrs-fix`
  copies them and the `Gamma`, `ChiSquared`, `Erlang`, `InverseGamma`,
  `Chi` and `Poisson` cdf and sf that call them (`chisquare` now uses the
  copied `ChiSquared`); `check-statrs-fix` runs the same 14 datasets as
  `check-statrs` for them plus `checked_` forms and `Chi::freedom` (28 to
  33 checks) and compares parameter errors and untouched branches with
  statrs. **331 points cleared**: 012 156, 032 12, and through 032's limits
  024 60 and 035 103 of 106; the 3 left are `Chi::cdf` at k = 1 where
  `x * x / 2` underflows (finding 035, `CHI_CDF_SQUARE` in
  `crates/check-statrs-fix/src/expected.rs`; `Chi` is not in this patch).
  Worst errors 7.7e-14 (`gamma_lr`) to 2.7e-13 (`InverseGamma`, where
  rounding 1/x alone costs up to 3.4e-13). The patch also changes six of
  statrs's own test assertions (one `Poisson` sf value that was 1.2e-15
  off, five `gamma_li`/`gamma_ui` tolerances below the error of statrs's
  `gamma` at 2.5 and 5.5) and turns four "x = +inf is rejected" tests into
  limit tests; the commit message gives each reason. The 13 Poisson points
  of finding 012 in the property checks (and the property points of 024
  and 035) run on statrs only, so they were not rerun on the fix; part 77
  (discrete quantiles) is the natural place to add fix property checks.
  The statrs report and `check-statrs`'s expected failures are unchanged.
  No new finding; nothing went to any other project; next finding number
  144.

- **Milestone 7, part 75: the core of statrs's incomplete beta** (group 2
  core of `docs/statrs-patch-proposal.md`). New patch
  `fixes/statrs/0003-Fix-incomplete-beta-prefactor-the-1e-15-cut-off-and-.patch`
  on top of 0001 and 0002 (statrs's own tests pass, 797 with the new
  one): `beta_reg` (and `checked_`) uses the method of the puruspe fix
  from parts 57 and 60, written here from the papers: the DiDonato-Morris
  prefactor (BRCOMP) built from part 74's `rgamma_scaled` and
  `rlog1_scaled` (now `pub(crate)`), BGRAT after BUP or the series
  DLMF 8.17.8 for one shape at most 3000 and the other at least 15, and
  elsewhere the continued fraction DLMF 8.17.22 run to convergence
  (modified Lentz, at most 1,000,000 steps); no cut-off next to x = 1.
  `crates/statrs-fix` copies it and the `Beta`, `StudentsT`,
  `FisherSnedecor`, `Binomial` and `NegativeBinomial` cdf and sf that call
  it unchanged (`ttest_onesample` now uses the copied `StudentsT`);
  `check-statrs-fix` runs the 13 beta datasets of `check-statrs` for them
  (45 checks), compares errors, NaN results and untouched branches with
  statrs, and tests the end next to x = 1 and closed forms at shapes of
  2e16 (`beta_reg_limits`). **1,475 points cleared**: 019 1,227 (all of
  `BETA_REG`, `BETA_REG_LARGE`, `BETA_REG_SWITCH` and `BETA_CDF`, 182 of
  184 `BETA_SF`, most of the `Binomial` and `NegativeBinomial` lists),
  021 191, 010 56 and 067 1. Worst errors on `betainc` 1.2e-13, on
  `betainc_large` 4.9e-13, `Beta` cdf 1.2e-13 and sf 3.9e-13. What still
  fails is listed exactly in `crates/check-statrs-fix/src/expected.rs`
  and is part 76's: the callers' own arithmetic (`StudentsT`'s rounded h
  and overflowing x^2, finding 010, 118 + 118 points; `FisherSnedecor`'s
  rounded argument, 021, 78 + 368; the rounded 1 - p, 067 5 and 070 141;
  `Beta::sf`'s `1 - cdf`, 019, 2) and both shapes large (`Binomial` at
  n = 1e8 and `NegativeBinomial` with r from 1e4 to 1e8, 019, 70 points).
  7 caller points that statrs passed by luck now fail (4 `StudentsT`,
  3 `FisherSnedecor` sf); mpmath shows the fixed `beta_reg` is accurate at
  the rounded argument the caller passes, so they are listed under 010 and
  021. The patch also corrects one `Binomial` sf test value of statrs that
  was 1 ulp off with a tolerance below an ulp; the commit message gives
  the reason. Shapes above 1e5 are not verified yet (no dataset; the
  large-shape method is part 76). The statrs report and `check-statrs`'s
  expected failures are unchanged. No new finding; nothing went to any
  other project; next finding number 144.
- **Milestone 7, part 76: statrs's beta callers and large shapes** (group 2
  callers of `docs/statrs-patch-proposal.md`). New patch
  `fixes/statrs/0004-Fix-the-beta_reg-callers-rounded-arguments-and-add-B.patch` on top of 0001 to 0003 (statrs's own tests pass, 803
  with six new ones; no existing test changed). A crate-private
  `beta_reg_xy(a, b, x, y)` takes x and 1 - x separately and returns both
  tails; `StudentsT` passes df / (df + x^2) and x^2 / (df + x^2) (from
  ratios where x^2 overflows, and the first term of DLMF 8.17.8 from
  sqrt(df) and |x| where h is below 1e-17), `FisherSnedecor` the same for
  d1 x / (d1 x + d2) and d2 / (d1 x + d2), `Beta::sf` takes the upper tail,
  `Binomial` and `NegativeBinomial` pass p and 1 - p, and `NegativeBinomial`
  moves the pair from the f64 nearest k + 1 to the exact k + 1 (DLMF
  8.17.21; above 2^53 the + 1 is lost, 1e-12 off at r = 1e6, p = 1e-10).
  For both shapes above 3000 near the mean, Temme's uniform expansion
  (BASYM, Temme 1996 11.3.3, DLMF 8.18(ii), 30 terms). **900 points
  cleared**: 021 446, 010 236, 070 141, 019 72 and 067 5; the fix crate's
  caller lists are gone and only `SKEWTEST` (029) and `CHI_CDF_SQUARE`
  (035) remain. Worst errors: `beta_reg` on `betainc_large` 3.0e-13 (was
  4.9e-13), `Beta` cdf and sf 1.1e-13, `StudentsT` 6.6e-14,
  `FisherSnedecor` 1.2e-13 and 3.7e-13, `Binomial` 2.7e-13 and 1.1e-13,
  `NegativeBinomial` 2.3e-13; the accuracy bounds in
  `crates/check-statrs-fix/src/verify.rs` are tightened to match, and a new
  test there (`negative_binomial_counts_above_2_53`) checks the k + 1 step
  for steps of -128 to 128 at p = 1/2 and p = 1. `.cargo/mutants.toml`:
  the beta_reg_pair entry went (both tails are read now) and the line
  numbers of the other statrs-fix beta entries moved. CI's mutants job
  found 46 surviving mutants in the new code; a second new test
  (`beta_callers_far_tails_and_rounding`: the first-term form far in the t
  and F tails, the overflowing df + x^2 and d1 x + d2, and the rounding
  error of a + b in d) catches 20 of them, and the other 26 are excluded
  with reasons (they cannot change a result: the BASYM switch at exactly
  3000, `delta >= 0` where delta is not 0, the k + 1 step's term ratio,
  which moves the result by less than 1e-15, and the overflow branches,
  whose tails are exactly 0 and 1). Found on the way, not in any dataset:
  `beta_reg` returns NaN for one shape above about 1.3e154 with the other
  small, away from x = 0 and 1, in statrs and in the fix alike (so do the
  t and F distributions there; the fix no longer does since part 78); and mpmath at 50 or 60 digits cannot form
  a + b for b = 1e140 and a = 1/2 (B(1/2, 1e140) came out as Gamma(1/2)),
  so the new test's values use 250 digits. Off the
  grid against mpmath: 400 random `Beta` points with shapes 3000 to 3.2e6
  within 25 standard deviations (seed 76001) are within 1.9e-13, and 493
  `NegativeBinomial` points with k from 2^53 to 2^64 (seed 76002) within
  2.9e-14. Draft finding 139 (statrs's complete `beta` with a and b far
  apart) is not part of this group and is not covered. No new finding;
  nothing went to any other project; next finding number 144.
- **Milestone 7, part 77: statrs's gamma and discrete quantiles** (group 4
  gamma side of `docs/statrs-patch-proposal.md`). New patch
  `fixes/statrs/0005-Solve-gamma-and-discrete-quantiles-to-full-accuracy.patch`
  on top of 0001 to 0004 (statrs's own tests pass, 808 with six new ones;
  `test_integer_bisection` is replaced by `test_integral_search` with its
  function). `Gamma`, `ChiSquared` and `Erlang` get `gamma_lr_inv`, the
  quantile solver of the puruspe fix (part 59) written again for statrs:
  Wilson-Hilferty or series-term start (DiDonato and Morris 1986, A&S
  26.2.22, DLMF 8.7.1), then Newton on ln P or ln Q in ln x inside a
  bisection bracket, to a few ulps, down to p = 5e-324. The default
  discrete `inverse_cdf` (`Poisson`, `Binomial`, `NegativeBinomial`,
  `Hypergeometric`, `DiscreteUniform`, `Bernoulli`) brackets without
  overflow, bisects without panicking on a non-monotone rounded cdf,
  checks its answer above the median with sf against 1 - p (searching
  again on sf when wrong) and returns `min` at p = 1 where sf(min) is 0.
  **Cleared:** all 451 points of 013 (worst 6.6e-14 on `gamma_ppf`,
  `Erlang` 5.3e-14; 400 random off-grid points, seed 77001, within
  6.2e-14), 92 of the 120 of 066, and 38 of the 59 `hypergeom_ppf` points
  of 052. **Not cleared, reported in the findings:** 19 discrete points at
  q = 5e-324 stay 066 (17 old, 2 new `NegativeBinomial` ones; a correctly
  rounded cdf reaches 5e-324 a count early, so no search on it can tell);
  10 `randint_ppf` points at +-2^62 that the overflow hid now fail through
  072 (14 in all); and comparing sf above the median makes
  `Hypergeometric` use statrs's wrong sf at N = 1e18, so 19 points there
  fail through 052 (18 passed by luck before, 1 was 066's). The proposal
  expected all 120 points of 066 to clear; these are the exceptions. The
  fix crate copies `Hypergeometric`, `DiscreteUniform` and `Bernoulli`
  (they use the default search) and `Binomial::p` (for a check); their
  unchanged cdf and sf are checked for agreement with statrs instead of
  against the data, because statrs's Hypergeometric sf sums every term
  (0.1 s a call at n = 1e6). For the same reason the 27 `hypergeom_ppf`
  points with n = 1e6 are left out of the fix check; they were run once in
  this part and all pass. Guardrail 9 (`scripts/check_fixes.py`) now also
  compares trait default methods ("trait DiscreteCDF fn inverse_cdf").
  **Property rerun** (part 74 left it): with statrs patched by 0001 to
  0005, all 75 property points of 024 and all 117 of 035 pass, 11 of the
  13 of 012 pass and the other 2 now fail only through the pmf (065); the
  79 of 013 and the 100 of 066 pass too, and no new gamma-family property
  point fails. **Mutation testing** (CI's first run: 84 of 330 mutants
  survived) found a real gap off the grid: for p below 1e-290 at shapes
  1e10 to 1e20 the tail's logarithm came from the series capped at 10,000
  terms (it needs about sqrt(a)), so quantiles were off by up to 1.8e-8.
  The patch now takes that logarithm from Temme's expansion in its region
  (`gamma_temme_lower_ln`, with erfcx from DLMF 7.12.1): shapes 1e8 to
  1e20 are within 2.5e-16 of mpmath for p from 5e-324 to 0.5, and shapes
  1e40 and above give the shape itself, as they should. New tests in
  `verify.rs`: `gamma_quantile_beyond_the_grid` (mpmath values at shapes
  1e8, 1e10, 1e-3 and 9.6e-4, subnormal and underflowing quantiles, huge
  shapes) and `default_discrete_methods` (made-up distributions for the
  default sf, the search's end at `max`, a dip in a rounded cdf and an
  answer the sf confirms). The 46 remaining survivors were each run over
  4,680 quantiles and judged against mpmath at the 37 points of largest
  change; they are excluded in `.cargo/mutants.toml` with reasons: 12
  differ only at an equality no input reaches or cannot change any result
  (5 discrete, 7 gamma), 12 only change the solver's path (step clamp,
  bisection fallback) and 22 only its starting value (largest change
  1.2e-13, at shapes below 1e-3 where one ulp of p moves the quantile by
  more). Off the grid at shape 1e-3 near p = 1/2 the error reaches 1.9e-13
  (inside the 2e-13 tolerance; there one ulp of p is 1.1e-13 of the
  quantile). The line numbers of eight older gamma exclusions, stale since
  patches 0001 to 0005 moved them, were updated. Coverage 98.81% of lines.
  No new finding; nothing went to any other project; next finding number
  144.
- **Milestone 7, part 78: statrs's beta, t and F quantiles** (group 4 beta
  side of `docs/statrs-patch-proposal.md`). New patch
  `fixes/statrs/0006-Solve-the-beta-t-and-F-quantiles-to-full-accuracy.patch`
  on top of 0001 to 0005 (statrs's own tests pass, 812 with four new
  ones). `inv_beta_reg` becomes the beta quantile solver of the puruspe
  fix (part 59) written again for statrs: the crate-private
  `inv_beta_reg_odds` returns x, 1 - x and ln(x / (1 - x)) to full
  relative accuracy, matching the smaller tail (DiDonato and Morris 1992),
  in closed form where (a + b) x <= 1e-17, elsewhere by at most 200
  bounded Newton steps on ln I in the log-odds inside a bisection bracket,
  from upstream's AS 64 / AS 109 start (no longer underflowing).
  `StudentsT::inverse_cdf` builds t from z and 1 - z (or the log-odds
  where z underflows) and gives the normal quantile at infinite freedom
  (statrs looped there); `FisherSnedecor::inverse_cdf` builds the ratio
  z / (1 - z) the same way. **Cleared:** all 479 points of 020 (worst
  7.9e-14 on `betaincinv`), all 219 of 011 (7.5e-14 on `t_ppf`) and all
  724 of 022 (5.8e-14 on `f_ppf`), 1,422 in all; 1,200 random off-grid
  points (seed 78001) within 1.3e-13. **Property rerun** (statrs patched
  by 0001 to 0006): every `Beta`, `FisherSnedecor` and `StudentsT`
  `inverse_cdf(cdf(x))` round trip passes or is a convention point (the
  135, 149 and 87 points of 020, 022 and 011, and the 41 + 20 + 1 round
  trips and 7 direct quantiles that part 77's rerun showed failing); the
  only property points that fail with the patch and not without it are
  still part 77's `Binomial` and `NegativeBinomial` running sums of the
  pmf (part 79's). New test
  `beta_t_f_quantiles_beyond_the_grid` in `verify.rs` (mpmath values at
  shapes to 1e6 and down to 1e-3, infinite freedom, location and scale,
  `try_inverse_cdf`). At the median of a = b = 1e-3 the quantile moves
  1000 times the relative change of the cdf, so there it is within 8 ulps
  of p (2.3e-13), not 2e-13. Mutation testing led to 30,000 more off-grid
  quantiles (seed 78002, 3,736 judged by mpmath), which found a bug in the
  first version: a small side of the root in the small-x region with p the
  larger tail (t below 0.01 degrees of freedom gave -inf; F lost digits at
  shapes near 1e-3). Fixed in the patch (closed form for either side,
  ln(a B(a, b)) for a <= 1/2 from ln Gamma(1 + a) and Stirling's formula);
  4 of the 3,736 points are over 2e-13 (worst 3.1e-13, all within 2.3 ulps
  of p at shapes near 1e-3). A second CI mutation run (180 survivors)
  led to extreme shapes and three more fixes: a root that rounds to 1
  sent `beta_reg` to the wrong tail (now chosen from the sign of the
  exponent, not from x < a / (a + b)); the stall stop fired far out in a
  tail (now only with the tail within a factor e of p); and below 1e-290
  an unconverged continued fraction misled Newton (now a bisection). One
  shape above 1e290 takes the gamma limit (`gamma_tail_inv`, split out of
  `gamma_lr_inv`), and `beta_cf` no longer overflows to NaN above 1e154.
  Verified: within 2e-13 of mpmath (or an ulp of p's effect) for shapes
  1e-3 to 1e8 at every p; for p >= 1e-10, roots bracket p for shapes
  1e-75 to 1e285. Limit: a shape above about 1e9 with p below about
  1e-200 can be wrong (1e-12 at 1e10, far more above 1e19; no dataset
  has such points). Mutation: 14 real survivors now caught by new test
  points; the rest excluded with reasons in `.cargo/mutants.toml`
  (equalities, path-only, the start); the t and F overflow exclusions of
  part 76 narrowed with two new tests (`F(1.7e308, 1.7e308)` at 1 and
  `t(1.7e308)` near 1e154), and part 77's gamma exclusions moved with
  the split. A third CI run (51 survivors, all in the new extreme-shape
  code): 4 caught by new tests (shapes and freedoms near 1.7e308, where
  one of them found `beta_reg` NaN because 2 b overflowed in the
  prefactor's exponent, `rlog1_near_zero`; fixed), 47 excluded with
  reasons (equalities, the stall rule's early stop, values no caller
  reads, and `beta_cf`'s two-ratio form, which only keeps the fraction
  finite where the prefactor underflows). Not fixed: at exactly x = 1 with unequal freedoms above
  1e154 the F cdf gives 0 or 1 where the true value is near 1/2, because
  the rounding of z dwarfs the spread there (outside every dataset). No
  new finding; nothing went to any other project; next finding number
  144.

- **Milestone 7, part 79: the binomial pmf and the combined statrs patch**
  (group 7 of `docs/statrs-patch-proposal.md`, and the end of Milestone 7).
  The series 0001 to 0006 is replaced in place by one patch,
  `fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch`,
  whose commit message has one section per part (parts 1 to 6 are the old
  patches, in git history at `07120f4`; findings, `fixes/README.md` and
  `crates/statrs-fix` now link the combined patch, as part 60 did for
  puruspe). Part 7 is new: `Binomial::pmf` and `ln_pmf` in Loader's
  saddle-point form (C. Loader, "Fast and Accurate Computation of Binomial
  Probabilities", 2000; written from the paper and the DLMF, not from R),
  with the Stirling remainder from an mpmath table to 15 and DLMF 5.11.1
  above, the deviance from the series of DLMF 4.6.4 where x and n p are
  close, n p formed exactly as two doubles (so 1 - p is never rounded),
  ln_1p(-p) at k = 0, and the sums carried in two doubles (Knuth's
  two-sum), because a log pmf near -700 otherwise costs its ulp, 1.1e-13
  of the pmf (3.4e-13 seen off the grid with plain doubles). `Bernoulli`'s
  pmf calls it. statrs's own tests pass (814 in the library): six exact
  expected values at p = 0.3, k = 0 were the old rounding of (1 - p)^n and
  are now the true values (the commit message says why), and one new test
  checks finding 067's inputs. **Cleared:** all 197 `binom_pmf` and 213
  `binom_logpmf` points of 067 and its 10 `bernoulli_logpmf` points (420;
  worst 5.3e-14, 2.3e-16, 2.4e-14 on `bernoulli_pmf`, 1.4e-16); new checks
  in `crates/check-statrs-fix` with bounds 6e-14, 3e-16, 3e-14 and 2e-16,
  and a test `binomial_pmf_branches_and_far_tail` (each branch, the far
  tail, statrs's answers at p = 0, p = 1 and k > n). **Off the grid:**
  33,000 random points with n up to 1e12 (finding 067's scheme, seeds
  79001 and 79002) within 7.3e-14 (`pmf`) and 3.1e-16 (`ln_pmf`); 150,000
  far-tail points with ln pmf from -745 to -1 (seeds 79003 to 79005) none
  above 2e-13 (worst 1.9e-13, 1.3 ulps of the log pmf; SciPy fails 10,339
  of 20,000 there). **Property rerun** on the combined patch (statrs's own
  check crate against the patched source, debug build, not committed):
  1,392 property points listed in findings now pass, among them all 57 of
  067 (5 cdf + sf, 4 round trips, 34 running sums, 14 sums to 1), so part
  77's 8 `Binomial` running sums are gone; 11 of the 13 of 012 pass and
  the other 2 still fail only through the `Poisson` pmf (finding 065,
  outside this milestone). The only points that fail with the patch and
  are not listed for statrs are the ones part 77 already explained: 18
  `Hypergeometric` quantiles (052), 2 `NegativeBinomial` quantiles at
  q = 5e-324 (066) and 3 `NegativeBinomial` running sums (its pmf, 070).
  On the grid the same run clears 8,118 listed check points, including
  1,204 of finding 048's 1,254 `Levy` points through the fixed `erfc`
  (noted in the finding; `Levy` is not in the fix crate). **Mutation
  check:** the first CI run left 8 of 184 testable mutants (95.7%), all in
  the low-order terms of the two-double sums; a second test,
  `binomial_pmf_low_order_terms` (11 points where each term matters most
  out of 202,068 checked, `ln_pmf` to 5e-17), catches 7, and the 8th, `<=`
  at |v| = 1/2 in the deviance, is excluded (26 of the 202,068 points move
  by the last ulps). No new finding;
  nothing went to any other project; next finding number 144.

  **Milestone 7 in sum** (parts 73 to 79, PRs #98 to #103 and this one):
  6,826 reference points of the fix crate cleared (73: 1,697; 74: 331; 75:
  1,475; 76: 900; 77: 581; 78: 1,422; 79: 420) against the proposal's
  estimate of about 6,976; fixed in `crates/statrs-fix`: findings 004, 009,
  010, 011, 012, 013, 019, 020, 021, 022, 024, 026, 027, 031, 032, 039, 050
  and 067, most of 035 and 066, and the cdf and sf part of 070. **Open:**
  069 (a quantile at level 1 needs an API change), 029 (`skewtest`, 49), 3 `Chi::cdf` points of 035, 19 discrete
  quantiles at q = 5e-324 (066), the `Hypergeometric` and `DiscreteUniform`
  points of 052 and 072 that the new search exposes, the `Poisson` and
  `NegativeBinomial` pmf (065, 070), draft finding 139 (statrs beta with
  far-apart shapes, not covered), and two documented limits of part 78 (a
  quantile at a shape above about 1e9 with p below about 1e-200; the F cdf
  at x = 1 with both freedoms above 1e154). The patch is held: nothing is
  submitted until the project is finished and tested, and then only with
  the owner's approval (`fixes/README.md` has the draft pull request text).

- **Milestone 8, signal processing first** (owner, "Signal first" and
  "Start Milestone 8", 2026-12-14): parts 80 to 87, one at a time, each
  merging its own PR.
  - **Part 80** ([PR #105](https://github.com/traderhall757-arch/rust-sci-verify/pull/105), merged): array datasets under rule C, and `find_peaks`.
    **Rule C is in force:** `docs/conventions.md` ("Arrays") has the scaled
    rule |v_i - r_i| <= T max(|r_i|, s_i) and the seven shared rules (shape
    first, complex by modulus, per-element non-finite rules, exact index
    outputs with the new `near-threshold` tag (verdict Skipped), outputs
    judged separately, per-point reports with the worst element and the
    count of failing elements, no allowance from SciPy).
    `docs/data-format.md` has the two optional header fields (`exact`,
    `scale`) and the per-point `scale` lists; scalar headers are unchanged.
    The generator (`spec.py`: `exact_outputs`, `scale_formulas`, `scale_fn`;
    `generate.py`: element-wise overflow, NaN and stability checks, scale
    validation, no `pole` tags on arrays yet), the reader (`data.rs`:
    names, lengths, scales checked), the judging (`compare.rs`:
    `scaled_error`, exact outputs bit for bit, `near-threshold` skipped) and
    the report (a "Failing elements" column and a rule C line for array
    datasets; "[]" for an empty array) support it. **Datasets:**
    `find_peaks` (36 points: positions exact, prominences scaled with
    s = |x_peak| + |base|, tolerance 1e-13; 2 points tagged
    `near-threshold`) and `argrelmax` (27 points, 12 with NaN or
    infinities), decided exactly on the double inputs and tested against a
    brute-force reading of SciPy's definitions and against SciPy on random
    whole-number arrays. **Crate:** new `crates/check-find-peaks`
    (find_peaks 0.1.5, MIT): crate wrong at 7 of 36 and 7 of 27 points, all
    from finding 093's causes (steps counted as peaks, upper plateau
    middle, plateaus touching an end, threshold at plateau edges,
    prominence before distance, a non-finite first value); its prominences
    are right wherever it finds the right peaks. **Finding 093 approved**
    (checklist complete). `argrelmax` is checked as the crate's peaks with
    plateau size at most 1 (its strict local maxima), a fairer call than
    part 63d's. Gap map: rows `find_peaks` and `argrelmax` now "dataset
    here, crate wrong", next `fix (verified)`. No new finding; nothing went
    to any other project; next finding number 144.
  - **Part 81** ([PR #106](https://github.com/traderhall757-arch/rust-sci-verify/pull/106), merged): window functions. **Datasets:** `get_window`
    (486 points: 18 window types, coded by number, symmetric lengths 1 to
    9, 16, 17, 32, 33, 64 and periodic lengths 2 to 9, 16, 17, 32, 33, 64;
    parameters fixed at scirs2-signal's defaults, kaiser beta 8.6,
    gaussian std 1, tukey alpha 0.5, exponential tau 2) and `hann`
    (39 points, lengths 0 to 257, both symmetries). Rule C, tolerance
    1e-13; each window's scale (its terms' absolute values plus the
    angle's rounding, |w| for rational windows) is in the header and is
    tested to bound a careful double evaluation within 2^-48. The
    reference evaluates the formulas on exact rational sample positions
    (cospi, sinpi), so exact zeros stay exact; every window is compared
    with a second route (sin^2 form, quadrature for bohman, power series
    for gaussian, exponential and the Kaiser I0, SciPy's branch-by-branch
    rational windows in exact arithmetic). Length 1 is [1] (SciPy, NumPy
    and MATLAB); the periodic length 1 (SciPy 1, definition the end value)
    is left out. **Crates:** new `crates/check-scirs2-signal`
    (scirs2-signal 0.6.6, `window::get_window`): crate wrong at 196 of 486
    points, in 9 window types (barthann, bartlett, cosine, kaiser,
    lanczos, nuttall, parzen, triang, tukey); the other 9 pass every
    point. New `crates/check-windowfunctions` (windowfunctions 0.1.1,
    Hann): wrong at 2 of 39 (length 1 symmetric gives NaN, length 0
    symmetric panics). **Findings 092 and 129 approved** (checklist
    complete), each with an off-grid scan against mpmath. Gap map: rows
    `get_window` and `windows.hann` now "dataset here, crate wrong", next
    `fix (verified)`. Not covered: scirs2-signal's other window types
    (welch, poisson, dpss, kaiser_bessel_derived), other parameter values
    through `get_window_with_params`, and its own `window::hann`. No new
    finding; nothing went to any other project; next finding number 144.
  - **Part 82** ([PR #107](https://github.com/traderhall757-arch/rust-sci-verify/pull/107), merged): `hilbert`, and complex outputs. **Rule C's
    shared rule 2 is in force:** a complex output is a scaled output named
    in the new header field `complex`, stored as real and imaginary parts in
    turn with one scale per complex element, and judged by the modulus,
    |v_i - r_i| <= T max(|r_i|, s_i) (`docs/conventions.md`,
    `docs/data-format.md`). Generator (`Spec.complex_outputs`, checked to
    be scaled; parts flattened in `generate.py`, scales counted per element),
    reader (`data.rs`: `complex` must be scaled, even part counts, scale
    lengths), judging (`compare.rs`: `complex_error`) and report (the rule
    line says "complex: |.| is the modulus"; failing elements print as
    a+bi). Scalar and real array datasets are unchanged. **Dataset:**
    `hilbert` (157 points: lengths 1 to 17, 32, 33, 64; impulse, ramp,
    alternating, constant, whole numbers, decimals, and the decimals times
    2^996 and 2^-1000), tolerance 1e-13, scale s = sum_k |x_k| for every
    element, tested: SciPy's FFT is within 2.0 2^-53 of max(|r|, s) on the
    grid and on random signals up to length 300 (also with an offset of
    1e6). The mpmath route is a circular convolution with the closed-form
    discrete Hilbert kernel on exact input differences, so exact zeros stay
    exact (no tags on the grid); it is tested against the direct DFT route
    and the kernel against the plain sum of sines. **Crate:**
    `check-scirs2-signal` now also checks `hilbert::hilbert`: wrong at 104
    of 157 points, every signal at every length that is not a power of two,
    right at all 53 points at powers of two (finding 091's cause: the FFT
    pads to a power of two). **Finding 091 approved** (checklist complete);
    its table's true values corrected in the last digits (the draft had a
    double evaluation's digits). Gap map: row `hilbert` now "dataset here,
    crate wrong", next `fix (verified)`. Not covered: the crate's
    `envelope`, `instantaneous_frequency` and `instantaneous_phase` (built
    on `hilbert`), and SciPy's `N` argument (padding or truncating). No new
    finding; nothing went to any other project; next finding number 144.
  - **Part 83** ([PR #108](https://github.com/traderhall757-arch/rust-sci-verify/pull/108), merged): spectral density and detrending. **Datasets:**
    `detrend` (274 points: lengths 1 to 9, 16, 17, 32, 33, 64; impulse,
    ramp, alternating, constant, whole numbers, decimals, decimals + 1e8,
    finding 127's shape at offset 1e12, decimals times 2^996 and 2^-1000;
    constant and linear), exact fractions, scale |x_i| + mean |x| (constant;
    linear adds the slope term |t_i - tbar| sum |t_k - tbar| |x_k| / Sxx);
    `periodogram` (255 points: lengths 4 to 17, 32, 33, 64; six symmetric
    windows, mean removed or kept, also at an offset of 1e6), scale
    c (2 |X_k| + n 2^-53 A) A / sum w^2 for the density and the scalar rule
    for the frequencies; `welch` (24 points: the segment sizes welch-sde's
    builder picks for 12 (n, k, overlap) cases, in the crate's conventions:
    symmetric Hann, no detrending, two-sided, Nyquist bin dropped), the
    same scale per segment, averaged. Tolerance 1e-13 for all three; tested:
    SciPy within 2^-48 of max(|r|, s) on the grids and on random signals up
    to length 300 (periodogram 2.8 2^-53, welch 1.8 2^-53), and a direct
    double DFT sum, like the crates', within 17 2^-53. The spectral scale's
    second term is the rounding level of X_k, not A itself, so a factor of
    2 in a bin cannot hide behind a large offset (tested on finding 128's
    halved bin). The mpmath routes (exact centroid fit; direct DFT sums,
    exact where the terms are rational) are tested against independent
    routes (normal equations; autocorrelation). **Crates:** new
    `check-scirs2-stats` (periodogram: wrong at all 120 odd-length points,
    the last bin halved; right at all 135 even-length points) and
    `check-welch-sde` (wrong at all 24 points: frequencies spaced by
    1 / (nfft - 2), and at the 16 points whose builder forms another number
    of segments than requested the density is scaled by formed / requested);
    `check-scirs2-signal` now also checks `detrend::detrend`: right at all
    274 points. **Findings 094, 127 and 128 approved** (checklist
    complete). 127's failures need about 1e5 samples, too long for a data
    file; part 83 measured linear detrend at 1.70 times the allowance on its
    reproduction (the same left-to-right mean). **Harness fix:** rule C's
    `scaled_error` gave an infinite error to a finite value above about
    4e-16 against an exact 0 whatever the scale (the scalar error's division
    by 2.2e-308 overflowed), against `docs/conventions.md`; it now follows
    the documented rule. It turned four `detrend` points (linear, near
    1e300) from "SciPy wrong" into passes; no other report changed. Gap map:
    `welch`, `periodogram` and `detrend` now "dataset here, crate wrong",
    next `fix (verified)` (gaps unchanged, total 775.1). Not covered:
    scirs2-stats `welch` (same `dft_to_psd`, so probably the same halved
    bin at odd segment lengths), scirs2-signal's own `periodogram`/`welch`
    and `detrend_axis`, SciPy's `bp` breakpoints, fs other than 1,
    welch-sde's `PowerSpectrum` and other windows, periodogram below 4
    samples (the crate refuses them). No new finding; nothing went to any
    other project; next finding number 144.
  - **Part 84** ([PR #109](https://github.com/traderhall757-arch/rust-sci-verify/pull/109), merged): filter design. **Datasets:** `butter` (112
    points: orders 1 to 8; digital lowpass, highpass, bandpass, bandstop;
    analog lowpass, highpass, bandpass; outputs b, a), `iirfilter` (112,
    Butterworth, outputs z, p, k), `cheby2` (144: orders 1 to 8, rs 20, 40
    and 60 dB, stopband edge 0.2, 0.3 and 0.6, lowpass and highpass),
    `firwin` (204: 3 to 64 taps, six windows, lowpass and highpass),
    `tf2zpk` (41: real and complex root sets, degree 0 to 8, Butterworth
    denominators, finding 125's cubic), `freqz` (16 filters at 7
    frequencies, complex output) and `iirnotch` (42: w0 times Q). Every
    design is SciPy's steps (buttap, cheb2ap, the zpk band transforms,
    bilinear at fs = 2 with prewarping, zpk2tf) in mpmath at 50 and 100
    digits; the scales carry each step's rounding size to first order,
    tested to bound SciPy (within 2^-48 of max(|r|, s); iirfilter's gain,
    judged relatively, within 2^-46, worst 36 units of 2^-53 at order 8).
    Independent checks: Butterworth and Chebyshev magnitudes from the
    closed forms, firwin against the windowed ideal response by
    quadrature, tf2zpk roots against companion-matrix eigenvalues, freqz
    against direct polynomial evaluation, iirnotch identities. **New
    shared rule 8 (`docs/conventions.md`):** a set of roots is compared in
    any order (header `unordered`, a subset of `complex`; the harness pairs
    the crate's elements with mpmath's by the smallest worst error, and the
    report shows them in mpmath's order); used by `iirfilter` z, p and
    `tf2zpk` z, p. **Crates:** new `check-sci-rs` (sci-rs 0.4.1:
    `butter_dyn` b, a wrong at 74 of 112 points, every lowpass, highpass and
    analog bandpass, padded with N zeros; `iirfilter_dyn` z, p, k right at
    all 112) and `check-biquad` (biquad 0.6.0 notch right at all 42 once
    SciPy's Q is converted to the cookbook's, sin(pi w0) / (2 tan(pi w0 /
    (2 Q)))); `check-scirs2-signal` now also checks `cheby2` (wrong at all
    144), `firwin` (wrong at 138 of 204; 3-tap hann and blackman lowpass
    pass), `tf_to_zpk` (wrong at 31 of 41, exactly the degree 3 and up)
    and `frequency_response` (wrong at 10 of 16: unequal b and a lengths,
    and a gain-only filter). **Findings 095, 114, 123, 124 and 125
    approved** (checklist complete); 095's table corrected to mpmath's
    digits and its cases extended to analog bandpass. Gap map: `butter`,
    `cheby2`, `firwin`, `tf2zpk`, `freqz` "dataset here, crate wrong", next
    `fix (verified)`; `iirfilter` "dataset here, passes; partial match"
    (095 stays: same `b, a` code, next `fix (verified)`); `iirnotch` the
    same basis, next `none (partial match passes)`; gaps unchanged, total
    775.1. Not covered: `cheby2` bandpass and bandstop; sci-rs Chebyshev,
    elliptic and Bessel designs (`todo!`); even-length highpass `firwin`
    (SciPy refuses it); scirs2-signal's own `butter`, `iirnotch` and `sos`
    outputs; repeated roots in `tf2zpk`; `freqz` with an integer worN (the
    FFT path); fs other than 2. No new finding; nothing went to any other
    project; next finding number 144.
  - **Part 85** ([PR #110](https://github.com/traderhall757-arch/rust-sci-verify/pull/110), merged): filtering. **Datasets:** `lfilter` (44 points:
    11 FIR and IIR filters, Butterworth designs among them, on 4 signals of
    32 samples), `lfilter_zi` (12, two pure gains), `sosfilt` (20: five
    Butterworth designs as second-order sections on 4 signals),
    `sosfiltfilt` (17, two `pole`), `lfilter_butter` (40: ten Butterworth
    designs on 4 signals, for the butterworth crate's one-pass filter),
    `filtfilt` (64, two `pole`: padlen 3 N and 3 (N + 1) for ten designs on
    3 signals, plus short signals around the padding), `savgol_filter` (70:
    11 window, order, derivative and delta choices in all five modes, plus
    a ramp) and `medfilt` (11 2-D arrays, square kernels 1 to 9; exact).
    The filters run SciPy's own steps (normalising by a0, `lfilter_zi`'s
    formula, the odd extension, transposed direct form II) in exact
    rational arithmetic on the double inputs, the Butterworth designs from
    part 84's mpmath route; the scale bounds the rounding of a double
    evaluation of the same recurrence (each step's rounding carried through
    the filter's impulse responses), tested to bound SciPy (within 2^-48 of
    max(|r|, s); worst 27 units of 2^-53, `savgol_filter`) and to stay at
    the rounding level (an error of 1e-9 times the signal fails).
    Independent checks: superposition of impulse responses, the
    steady-state linear system, exact-fraction cascades, `mpmath.qr_solve`
    least squares, `ndimage.convolve1d` extensions, `numpy.median`. **Array
    rule 3 extended (`docs/conventions.md`):** a whole-point `pole` on an
    array dataset (a signal not longer than its padding) records `[]` for
    every array output; only an error is accepted there. **Crates:** new
    `check-butterworth` (butterworth 0.1.0: `bidirectional_with_padding`
    right at all 62 defined `filtfilt` points, panics at the 6-sample signal
    with padding 6, `Err` at the 5-sample one; `forward` wrong at the 12
    even-order highpass and bandstop points, sign flipped) and
    `check-numeris` (numeris 0.7.1 `imageproc::median_filter` right at all
    11); `check-sci-rs` now also checks `lfilter_zi_dyn` (each point in its
    own process; the two pure gains panic, the other 10 right),
    `sosfilt_dyn` (right at all 20) and `sosfiltfilt_dyn` (right at the 15
    defined points, panics at the two `pole` points); `check-scirs2-signal`
    now also checks `lfilter` (right at all 44) and `savgol_filter` (wrong
    at 60 of 70). **Findings 097, 099 and 126 approved** (checklist
    complete); **new finding 144** (sci-rs `sosfiltfilt_dyn` panics where
    SciPy raises, medium, approved). Gap map: `filtfilt`, `savgol_filter`,
    `lfilter_zi` "dataset here, crate wrong", next `fix (verified)`;
    `lfilter`, `sosfilt` "dataset here, passes"; `medfilt` "dataset here,
    passes; partial match"; `sosfiltfilt` gap 0 to 2 (finding 144), total
    775.1 to 780.1. Not covered: sci-rs `savgol_filter`; `lfilter_zi` with
    b and a of different lengths (sci-rs asserts equal lengths);
    `savgol_filter` with a high polyorder in a wide window (SciPy's
    least-squares solve loses digits there, e.g. (11, 4) is ~500 units
    off, so no fair reference at 1e-13); `filtfilt` and `sosfiltfilt` with
    narrow or high-order designs, other padtypes and Gustafsson's method;
    `lfilter` with an initial state (`zi`) or along an axis; `medfilt` in
    1-D and with non-square kernels; scirs2-signal's own `filtfilt`,
    `sosfilt` and `medfilt`. Nothing went to any other project; next
    finding number 145.
  - **Part 86** ([PR #111](https://github.com/traderhall757-arch/rust-sci-verify/pull/111), merged): resampling. **Datasets:** `resample` (189
    points: 24 (length, num) pairs from 1 to 3 up to 33 to 20, odd and even
    lengths, up and down, num = length; part 82's seven signals per length)
    and `resample_poly` (319: 11 (up, down) pairs from 1/1 to 5/3 and 2/5,
    pairs with a common factor among them, on signals of length 1, 3, 8 and
    17). `resample` is SciPy's real-path definition as a Dirichlet kernel,
    y_q = (1/n) sum_j x_j D(q/num - j/n), with closed-form sums of cosines
    at exact rational arguments; `resample_poly` is SciPy's gcd reduction,
    `firwin` taps with a Kaiser window (beta 5) and the `upfirdn` sum; both
    in mpmath at 50 and 100 digits, exact zeros of the definition flushed
    as in part 84. Scales: sum |x| for `resample`, and the summed rounding
    sizes of the taps (sinc, window, normalisation) times |x| for
    `resample_poly`, each tested to bound a double evaluation and SciPy
    (within 2^-48 of max(|r|, s); worst 1.04 and 0.85 units of 2^-53) and
    to stay at the rounding level. Independent checks: the complex DFT with
    SciPy's bins and weights, and the full upsample-filter-downsample
    convolution with a series Kaiser window; random signals up to length
    300 and 200. **Crates:** `check-sci-rs` now enables sci-rs's `std`
    feature (which holds the FFT `resample` module; the other sci-rs
    results are unchanged) and checks `signal::resample::resample`: wrong at
    110 of 189. `check-scirs2-signal` now checks `resampling::resample_poly`
    with SciPy's filter (cutoff 1.0 divided by max(up, down), Kaiser beta
    5.0, half length 10 max / up after reducing): wrong at 222 of 319, right
    at every point with up = 1. **New findings 145** (sci-rs `resample`
    drops the bin m // 2 for odd m = min(len, num), so a one-sample signal
    gives zeros, and does not double the bin num/2 when downsampling to an
    even num; high, approved) **and 146** (scirs2-signal `resample_poly`
    repeats the phase-0 branch at every other phase when up > 1, a step
    hold; the correct `polyphase_sample` runs only when the sum is exactly
    0.0; high, approved). **Finding 098 stays draft:** rubato's `Fft` is a
    different algorithm (chunked FFT with its own sinc filter), 2e-4 to
    1.3e-3 from SciPy's `resample_poly` and about 3e-11 from `resample`
    even when aligned, so neither dataset can judge it at rounding level.
    Gap map: the rows keep rubato (the part 62 match) and their scores;
    total 780.1 unchanged (`docs/gap-map.md`, "Part 86"). Not covered:
    rubato; `resample` with a window, `t` or the complex path; `resample_poly`
    with a custom window, `padtype` or an axis; pairs where 10 max is not a
    multiple of up after reducing (the crate cannot be given SciPy's tap
    count); scirs2-signal's own `resample` (its own polyphase filter, not
    SciPy's FFT) and `resample_to_length`. Nothing went to any other
    project; next finding number 147.
  - **Part 87** ([PR #112](https://github.com/traderhall757-arch/rust-sci-verify/pull/112), merged): convolution, and the milestone's end.
    **Datasets:** `convolve`, `correlate` and `fftconvolve` (385 points
    each, one shared grid): 1-D signals of lengths 1, 3, 8, 17 and 33 (part
    82's signals) against five kernels of 1 to 7 taps in mode full, the
    ramp, whole numbers and decimals also in modes same and valid; 2-D
    decimal arrays (3 x 4, 5 x 5, 6 x 8, 2 x 9) against six kernels (1 x 1
    to 4 x 4, the Laplacian among them) in all three modes. Inputs are the
    flattened arrays with their shapes (`x_shape`, `h_shape`, row by row)
    and a mode code. The reference is the exact sum of products in
    rational arithmetic, rounded once; correlate is the convolution with
    the kernel reversed along every axis. Rule C, tolerance 1e-13. Scales:
    the sum of |terms| of each element for the direct `convolve` and
    `correlate`; min(|x|_2 |h|_1, |x|_1 |h|_2) for every element of
    `fftconvolve` (an FFT spreads every product's rounding over every
    element). Both bound SciPy within 2^-48 of max(|r|, s) on the grid
    (worst 3.2, 2.2 and 1.4 units of 2^-53) and on random 1-D and 2-D
    arrays up to 300 samples with large offsets, and stay at the rounding
    level (an error of 1e-9 of max|x| sum|h| fails). Independent checks:
    the convolution and correlation theorems as zero-padded DFTs in mpmath
    (1-D and 2-D), and every mode against SciPy's exact integer arithmetic
    on random whole-number arrays (kernels longer than the signal
    included). Three known mistakes fail the check (the same window off by
    one sample, a kernel not reversed, an FFT in single precision).
    "valid" is on the grid only where x is at least as large as h along
    every axis: ndarray-conv refuses the rest, while SciPy swaps the inputs
    in 1-D. **Crate:** new `crates/check-ndarray-conv` (ndarray-conv 0.6.1,
    MIT OR Apache-2.0, with ndarray 0.17.2): `conv` (convolve), `conv` with
    `no_reverse()` (correlate) and `conv_fft` (fftconvolve), zero padding,
    pass all 1,155 points (worst 3.5e-16, 2.4e-16 and 2.9e-16). Part 63's
    spot-check passes are confirmed. Gap map: the three rows now "dataset
    here, passes", next `none (no gap found)`; gaps unchanged, total 780.1
    (`docs/gap-map.md`, "Part 87"). Not covered: the `other_matches`
    crates (sci-rs, scirs2-signal, numeris and others, 1-D only; part 63's
    lead on scirs2-signal's hard-coded "same" output stays a lead); valid
    mode with a kernel larger than the signal; complex inputs; 3-D and
    higher; SciPy's `axes` argument and ndarray-conv's other padding modes
    and dilation. No new finding; nothing went to any other project; next
    finding number 147.

  **Milestone 8 in sum** (parts 80 to 87, PRs #105 to #112):
  28 datasets with 3,910 points, all judged by rule C (80: 63; 81: 525;
  82: 157; 83: 553; 84: 671; 85: 278; 86: 508; 87: 1,155). New conventions:
  rule C itself and its seven shared rules (part 80), complex outputs by
  modulus (82), unordered root sets (rule 8, 84) and empty outputs for a
  signal not longer than its padding (85); one harness fix (83, exact-zero
  references). **Findings approved:** 093 (80), 092 and 129 (81), 091 (82),
  094, 127 and 128 (83), 095, 114, 123, 124 and 125 (84), 097, 099 and 126
  (85), 15 drafts in all; **new:** 144 (85), 145 and 146 (86). **Still
  draft:** 098 (rubato's `Fft`, a different algorithm; it would need its
  own dataset with a looser, filter-accuracy tolerance, a conventions
  change the owner decides). Of the gap map's 27 signal rows, 25 now have
  datasets: 17 crate wrong (next `fix (verified)`), 5 pass (`lfilter`,
  `sosfilt`, `convolve`, `correlate`, `fftconvolve`), 3 pass as partial
  matches (`iirfilter`, `iirnotch`, `medfilt`); `resample` and
  `resample_poly` keep rubato and its draft. Gap total 775.1 to 780.1
  (finding 144). **Not covered across the milestone** (details in each
  part above): other window types and parameters (81); `envelope` and the
  instantaneous frequency and phase (82); scirs2-stats `welch`,
  scirs2-signal's own spectral functions, `bp`, fs other than 1 (83);
  `cheby2` bandpass and bandstop, sci-rs's other designs, repeated roots,
  integer worN (84); narrow or high-order `filtfilt` designs, other
  padtypes, `lfilter` with `zi`, wide high-order `savgol_filter`, 1-D
  `medfilt` (85); rubato, windowed or complex `resample`, custom
  `resample_poly` filters (86); the convolution `other_matches` and valid
  mode with a larger kernel (87). Nothing went to any other project; no
  patch was written in this milestone.

- **Milestone 9, special functions** (owner, "Special functions" and
  "Start Milestone 9", 2026-12-14): parts 88 to 94, one at a time, each
  merging its own PR. Roadmap step 2.
  - **Part 88** (this PR): libm, xsf and statrs on special-function
    datasets. **Datasets:** `j0` and `j1` (263 points each: x = 0..20 step
    0.25, 10^-k down to 1e-300, 5e-324, 1e-310, 2^-1022, each with its
    negative; tolerances 1e-13 and 2e-13 from condition numbers 284 and
    562), `j0_large` and `j1_large` (42 points each, |x| from 25 to 1e6;
    5e-10 and 2e-10 from condition numbers 2.2e6 and 4.6e5), `k0` (172
    points: x = 0..25 step 0.25, 10^-k, the smallest subnormals, 30 to
    1e300 across the underflow from about 705.3; x <= 0 tagged pole by
    rule; tolerance 1e-13 as for `kv`). Independent checks: J_0 and J_1
    against Bessel's integral (DLMF 10.9.2) and the Hankel expansion at
    large x; K_0 against its integral (DLMF 10.32.9) and the small-x
    expansion; the condition numbers and the underflow points are tested.
    **Crates:** new `crates/check-libm` (libm 0.2.16, MIT, a port of
    musl, from FreeBSD msun): `erf` (211 pass), `erfc` (281: 279 pass, 2
    SciPy wrong), `j0` (263 + 42 pass), `j1` (263 + 42 pass); new
    `crates/check-xsf` (xsf 0.7.0, BSD-3-Clause): `bessel_j` on `jv` and
    `jv_large` (200: 199 pass, 1 SciPy wrong), `bessel_i` on `iv`,
    `iv_large` and `iv_nonint` (296: 278 pass, 1 SciPy wrong, 17
    conventions), `loggamma` on `gammaln` restricted to x > 0 and its poles
    (831: 787 pass, 8 SciPy wrong, 36 conventions), `bessel_k0` on `k0`
    (172: 165 pass, 5 conventions, 2 wrong); statrs `erf_inv` on `erfinv`
    in `check-statrs` (263: 261 pass, 2 conventions). Part 71's spot-check
    passes are confirmed for all but `k0`. **New finding 147** (approved,
    low): xsf `bessel_k0` returns +inf at x = 5e-324 and is off by up to
    3.9e-4 at odd multiples of 2^-1074 below about 5.6e-314, because
    0.5 * x rounds before the log (SciPy the same). Gap map: eight rows
    `dataset here, passes`; `k0` gap 0 to 1, score 3.0; total 780.1 to
    783.1 (`docs/gap-map.md`, "Part 88"). Not covered: the `other_matches`
    (xsf's own `erf`, `bessel_j0`, `bessel_j1`, puruspe, scirs2-special);
    complex `loggamma` (per-part judging near zeros is a conventions
    decision for the owner); no patch for 147 (none written). Nothing went
    to any other project; next finding number 148.
  - **Part 89** (this PR): the Fresnel integrals Rust already has
    (owner's option B, part 70). **Datasets:** `fresnel_s` and `fresnel_c`
    (279 points each: x = 0..20 step 0.25, eight extra points at the
    crates' branch edges, 10^-k down to 1e-300, 5e-324, 1e-310, 2^-1022, each
    with its negative; tolerance 1e-13 from condition numbers |x f'/f| up
    to 38 for S and 40 for C), `fresnel_s_large` and `fresnel_c_large`
    (302 points each, |x| from 25 through sqrt(DBL_MAX) and DBL_MAX to
    infinity; tolerances 2.5e-8 and 2e-8, twice the worst rounding loss
    on the grid, 1.24e-8 for S at 1e8 and 9.6e-9 for C at 6.6e7, as for
    `j0_large`: x itself is rounded, and the phase pi x^2 / 2 moves by up
    to about x^2 2^-53). The mpmath route uses 2 log10|x| + 10 extra
    digits above |x| = 1 as a margin; part 70's note that 50 plain digits
    disagree from 1e25 did not reproduce in doubles (grid and 300 random
    points from 1e5 to 1e300 agree). Independent checks: the power series
    (DLMF 7.6.4, 7.6.6), the erf route (DLMF 7.5.7) and the auxiliary
    expansions with the phase reduced exactly (DLMF 7.5.10, 7.5.11,
    7.12.2, 7.12.3); the condition numbers and rounding losses are tested.
    SciPy 1.18.1 returns NaN above sqrt(DBL_MAX) (x * x overflows): 28
    `SciPy wrong` points in each large dataset. **Crates:** xsf 0.7.0
    `fresnel` in `check-xsf` passes all 1,162 points (worst 6.8e-16 up to
    |x| = 20, 4.5e-9 above; 56 SciPy wrong); new `crates/check-spec-math`
    (spec_math 0.1.6, Cephes): 279 + 279 pass, large 270 pass and 32 wrong
    in each; new `crates/check-scirs2-special` (scirs2-special 0.6.6,
    default features off): `fresnels` 127 of 279 and 262 of 302 pass
    (152 + 12 wrong), `fresnelc` 83 of 279 and 252 of 302 (196 + 22
    wrong). **New finding 148** (approved, high): scirs2-special
    `fresnels` and `fresnelc` are silently wrong from |x| = 2.5 to about
    1800 (S(6) = -2.4e15, C(10) = 0.5) and return 0 below 1e-100 (C(x) =
    x there): a power series without enough precision or terms, and wrong
    asymptotic coefficients. **New finding 149** (approved, medium):
    spec_math is NaN for |x| above sqrt(DBL_MAX / pi) = 7.56e153 (pi x^2
    overflows before the sine). Off-grid scan (seed 89, 6,201 points):
    xsf none, spec_math 376, scirs2 1,965 (S) and 2,571 (C). Gap map:
    Fresnel has no row (0 corpus packages), total stays 783.1. Not
    covered: the `fresnel` 0.1.0 crate (Cephes, same code as spec_math per
    part 70) and few_special_functions; complex arguments and
    scirs2-special's complex and modified Fresnel functions; no patches
    written. Nothing went to any other project; next finding number 150.
  - **Part 90** (this PR): the binomial coefficient, ln B and B.
    **Datasets:** `binom` (836 points: 38 values of n from -100.5 to
    1e300, including 1e-300 to 1e-4 and the negative whole n = -1 and -5,
    tagged pole by rule, times 22 values of k from -2.5 to 1e5; tolerance
    1e-13 as for `beta`, since every region has a method that keeps a few
    ulps), `betaln` (666 points, the `beta` grid; tolerance 2e-13, which
    covers ln of a B correct to 4 ulps at the smallest |ln B| on the grid,
    0.00242 at (0.25, 171.5)). The mpmath routes raise the working
    precision with the size of the arguments and with -log10 of tiny ones
    (plain 50-digit `binomial` is wrong at (1e-300, 1) and (1e300, 0.5),
    tested). Independent checks: binom against the exact product for whole
    k, Euler's integral, the reflection formula, the exact form n! / (pi
    poch(k - n, n + 1)) for whole n with half-integer k, the large-n
    expansion and the n -> 0 limit; betaln against closed forms, the log
    of mpmath's `beta` where a + b is exact and asymptotics at the grid's
    ends. SciPy 1.18.1: `binom` beyond 1e-13 at 128 points (up to 3.6e-8),
    `betaln` at 102 (inf at a = 5e-324, NaN with both arguments 1e100 or
    more). **Crates:** xsf 0.7.0 `binom` in `check-xsf` (836: 610 pass,
    71 both wrong, 57 SciPy wrong, 98 conventions); statrs 0.19.1 `ln_beta` on `betaln`
    (340 of 666 wrong) and `beta` on `beta` (353 of 666 wrong) in
    `check-statrs`. **Findings approved:** 087 (low, widened: tiny n
    through the large-k expansion, whole k through the product that
    rounds n, and whole n with large half-integer k through `beta`; worst
    3.6e-8), 115 (high, `ln_beta` cancellation) and 139 (high, `beta` as
    exp of it). **New finding 150** (approved, low): statrs `ln_gamma` is
    off by up to 6.2e-5 at subnormal x below about 3.8e-315, because
    `PI * x` rounds before the log; it causes the 27 `ln_beta` failures at
    a = 5e-324. The Milestone 7 fix crate does not cover `ln_beta` or
    `beta`. Off-grid scans: seeds 90 and 91 (binom), 150 (ln_gamma). Gap
    map: the three rows move to `dataset here, crate wrong`, next `fix
    (verified)`; scores unchanged, total stays 783.1 (`docs/gap-map.md`,
    "Part 90"). Not covered: xsf's own `beta` and `betaln`, other statrs
    callers of `ln_gamma` at subnormal x; no patches written. Nothing went
    to any other project; next finding number 151.
  - **Part 91** (this PR): polygamma and the Faddeeva function at the
    largest |z|. **Datasets:** `polygamma` (1,344 points: n in {2, 3, 4, 5,
    6, 8, 10, 15, 20, 30, 50, 75, 100, 125, 150, 170, 171, 172, 200, 250,
    300} times 64 values of x from 0 (a pole by rule) through 5e-324 to the
    largest double, crossing the windows of draft 141; 208 `overflow` by
    rule; tolerance 1e-13, since |x psi^(n+1) / psi^(n)| is at most n + 1,
    so rounding an argument costs at most 3.4e-14 at n = 300) and
    `faddeeva_huge` (324 points: x in +-{0, 1e300, 1e305, ..., 1.27e308,
    ..., the largest double} and y in the same positive values and 0, z = 0
    left out; tolerance 1e-13 as for `faddeeva`; 556 of the 648 parts are
    subnormal). The mpmath routes are `mpmath.polygamma` and the existing
    `faddeeva` route. Independent checks: polygamma against the recurrence
    shifted to n + 40 and the asymptotic series (DLMF 5.15.5, 5.15.8) at
    every point of finding 141's table and the grid's ends, against
    (-1)^(n+1) n! zeta(n + 1, x) where stable, and the closed forms at 1
    and 1/2; the condition-number bound is tested on the grid;
    `faddeeva_huge` against the leading term i/(sqrt(pi) z). SciPy 1.18.1
    is wrong at the same points as xsf on both. **Crates:** xsf 0.7.0
    `polygamma` in `check-xsf` (1,344: 852 pass, 263 both wrong, 229
    conventions), `wofz` on `faddeeva` (1,755: 1,753 pass, 2 both wrong)
    and `faddeeva_huge` (324: 206 pass, 118 both wrong); `check-xsf` now
    also depends on num-complex 0.4.6 (pinned) for `wofz`'s argument.
    **Findings approved:** 141 (high: inf or NaN for every n of 171 or
    more, 0 or lost digits in a window of x for n from 10 to 170, because
    the result is n! times zeta(n + 1, x), two doubles) and 140 (low: 0
    where |w| is subnormal, |z| above 1.27e308). Gap map: both rows move
    to `dataset here, crate wrong`, next `fix (verified)`; total stays 783.1
    (`docs/gap-map.md`, "Part 91"). Not covered: polygamma at negative x
    (zeros for even n), `wofz` in the lower half plane (the owner's
    conventions call, see below); no patches written. Nothing went to any
    other project; next finding number 151.
  - **Part 92** (this PR): the logistic function, its inverse and the
    inverse Box-Cox transformation. **Datasets:** `expit` (625 points: x =
    -50..50 step 0.25, 10^-k, the decades, 5e-324, 1e-310, 2^-1022, the
    largest double and infinity, each with its negative, and a tail
    +-{700, ..., 1000} crossing -709.78, where e^-x overflows, and -745.13,
    where the result rounds to 0; tolerance 1e-13, since exp of an exact
    argument and a few roundings are all a sound method needs), `logit`
    (351 points: p in steps of 1/128 and 1/100, the doubles next to 1/2
    and 1/2 +- 10^-k and +- 2.6 x 10^-k, xsf's switch points 0.3 and 0.65
    with their neighbours, small p down to 5e-324 and p up to 1 - 2^-53;
    p = 0 and 1 tagged pole by rule; tolerance 1e-13 with no
    condition-number allowance, the owner's part 72 decision) and
    `inv_boxcox` (1,261 points: y in {0, +-5e-324, ..., +-100} times
    lambda in {0, +-5e-324, +-1e-320, +-1e-310, +-2^-1022, ..., +-10},
    keeping the pairs with 1 + lambda y > 0, decided exactly; tolerance
    1e-13, since a sound evaluation of e^E, E = log1p(lambda y) / lambda,
    loses about (3|E| + |y / (1 + lambda y)| + 2) 2^-53, at most 4.5e-14
    on the grid, tested). The mpmath routes: e^x / (1 + e^x) for x < 0 and
    1 / (1 + e^-x) otherwise; 2 atanh(2p - 1) for 1/4 <= p <= 3/4 and
    log p - log1p(-p) elsewhere; exp(log1p(lambda y) / lambda) and e^y at
    lambda = 0. Independent checks: expit against (1 + tanh(x / 2)) / 2
    and the tail series e^x - e^(2x); logit against log(p / (1 - p)) at
    400 digits and the two formulas against each other where they meet;
    inv_boxcox against (1 + lambda y)^(1/lambda) at 3,000 bits and the
    series exp(y (1 - t/2 + t^2/3 - ...)), t = lambda y, plus finding
    134's table. SciPy 1.18.1 is wrong at 11 `expit` points (0 where the
    answer is subnormal) and 52 `inv_boxcox` points (subnormal lambda),
    right on all of `logit`. **Crates:** statrs 0.19.1 `logistic` on
    `expit` (625: 614 pass, 11 both wrong) and `logit` on `logit` (351:
    309 pass, 40 wrong, 2 pole conventions) in `check-statrs`; xsf 0.7.0
    `expit` (625: 614 pass, 11 SciPy wrong), `logit` (351: 349 pass, 2
    conventions) and `inv_boxcox` (1,261: 1,209 pass, 52 both wrong) in
    `check-xsf`. **Findings approved:** 084 (low: statrs `logistic` is 0
    for x from -709.78 to about -738.3, where the true value is
    subnormal, because `exp(-x)` overflows), 142 (low: statrs `logit`
    loses relative accuracy for |p - 1/2| below 2.6e-4, up to 0.5 at
    1/2 - 2^-54, because the ratio p / (1 - p) is rounded before the log)
    and 134 (low: xsf `inv_boxcox` is wrong for lambda below about 1e-311
    in size, because lambda y keeps only a few bits). Gap map: the three
    rows move to `dataset here, crate wrong`, next `fix (verified)`; total
    stays 783.1 (`docs/gap-map.md`, "Part 92"). Not covered:
    scirs2-special's `expit`, `logit` and `inv_boxcox`, u-numflow's
    `inverse_box_cox`; no patches written. Nothing went to any other
    project; next finding number 151.
  - **Part 93** (this PR): the nine functions part 63 only spot-checked.
    **Datasets:** `logsumexp` (296 points: one to 100 elements, pairs from
    0 to 800 apart at shifts up to +-1.8e308, infinite elements; tolerance
    1e-13, keeping only points where a sound evaluation loses at most
    400 2^-53, computed per point), `comb` (2,472 points: all of n = 0..67
    and, for k = 1..33, the largest n whose result fits in 64 bits; the
    exact integer as two 32-bit halves, compared exactly), `factorial` (188
    points: n = 0..180 and seven larger; 1e-13), `xlogy` (930 points; y = 0
    and y < 0 tagged pole unless x = 0; 1e-13), `entr` (384 points; 1e-13),
    `ellipk` (269 points: m from -inf to 1; 1e-13), `hyp2f1` (5,648 points:
    36 pairs {a, b} times 8 values of c and 22 of z from -1e6 to 1, 132
    tagged pole; 1e-13, keeping only points where the best standard
    transformation loses at most 400 2^-53, computed per point),
    `sph_harm_y` (3,289 points: n up to 100, and 300 with |m| <= 2; one
    complex output under rule C, scale = the effect of rounding
    cos(theta)) and `jnyn_zeros` (20 calls, 2,240 zeros of J_n, J_n', Y_n,
    Y_n', orders 0 to 1000; scale 0, so plain relative errors; 1e-13).
    Independent checks: the unshifted sum at 500 digits; Pascal's triangle
    and rational products; exact factorials and Stirling's series; log by
    atanh; the 2F1 series and a hand-written AGM; for `hyp2f1` the
    transformations and connection formulas of DLMF 15.8 written out,
    Euler's integral, closed forms and Gauss's theorem; mpmath's
    `spherharm`; sign changes, interlacing and gap order of the Bessel
    zeros. **Crates:** in `check-xsf` (0.7.0) `logsumexp` (289 pass, 7
    conventions), `sph_harm_y` (3,289 pass), `xlogy` (798 pass, 132
    conventions), `entr` (374 pass, 10 conventions), `bessel_zeros` (20
    pass), `hyp2f1` (5,445 pass, 3 both wrong, 68 SciPy wrong, 132
    conventions), and xsf's own `comb` (2,472 pass), `factorial` (35 pass)
    and `ellipk` (268 pass, 1 convention); new `crates/check-num-integer`
    (0.1.47) `binomial` (2,472 pass); statrs `factorial` (171 pass, 17
    conventions); special `elliptic_k` (268 pass, 1 convention). **New
    finding 151** (approved, low): xsf `hyp2f1` is off by up to 1.0e-12 at
    scattered points next to z = 1 (the power series stops too early), for
    a or b above c + 1 (a recurrence that cancels) and for large negative
    z. Eight of the nine passes are confirmed. Gap map: `hyp2f1` gap 0 to
    1, score 5.0; total 783.1 to 788.1 (`docs/gap-map.md`, "Part 93", with
    the list of what is not covered). No patches written. Nothing went to
    any other project; next finding number 152.
  - **Part 94** (this PR): the milestone's wrap-up. The other crates that
    offer the functions of parts 88 to 93, on the datasets already here; no
    new dataset, tolerance or convention. **xsf 0.7.0**, 29 more checks in
    `check-xsf`: `erf`, `erfc`, `erfcx`, `erfinv`, `dawsn`, `bessel_j0`,
    `bessel_j1`, `bessel_y`, `bessel_k` (also at order 0 on `k0`), `gamma`,
    `gammaln`, `gammasgn`, `digamma`, `trigamma`, `beta`, `betaln`,
    `betainc`, `ndtr`, `ndtri` and `gammainc` for large a pass every point;
    `gammainc` and `gammaincc` fail one point in each of three datasets.
    **scirs2-special 0.6.6**, 36 more checks: `erf`, `erfc`, `erfcx`,
    `erfinv`, `dawsn`, `j0`, `j1`, `jv`, `gamma`, `gammaln`, `gammasgn`,
    `digamma`, `polygamma`, `gammainc`, `gammaincc`, `ndtr`, `ndtri`, `entr`,
    `xlogy`, `factorial` and `binomial` pass; `beta` and `betaln` (2 of 666
    points each), `hyp2f1` (1,637 of 5,648), `expit` (11), `logit` (40),
    `inv_boxcox` (118), `k0` (39), `logsumexp` (8) and `ellipk` (4) do not.
    **statrs 0.19.1** `binomial` fails 26 of the 132 whole-number points of
    `binom`; **puruspe 0.4.4** `Jn` at orders 0 and 1 and `Kn` at order 0
    pass on `j0`, `j1` (and large) and `k0`. **New findings** (all
    approved): 152 (low: xsf `gammainc` and `gammaincc` are 0 where the
    result is subnormal), 153 (high: statrs `binomial` is silently wrong for
    large n, C(1e15, 1) = 4.3e15), 154 (high: scirs2-special `hyp2f1` is
    silently wrong for every z < -1 and near z = -1 and 1), 155 to 160 (low:
    scirs2-special `expit`, `logit`, `inv_boxcox`, `k0`, `logsumexp`,
    `ellipk`), 161 (medium: scirs2-special `beta` and `betaln` panic, or
    give NaN in release builds, where a + b overflows). Off-grid scans:
    seeds 9400 to 9409, about 40,000 points. **For 10 of the 14 gap rows of
    step 2 a second crate checked here is right at every dataset point**
    (table in `docs/gap-map.md`, "Part 94"). No score changes: a row is
    scored by its matched crate, so the total stays 788.1.
    **Leads, not judged** (scratch runs on existing datasets; each needs its
    own check and finding): scirs2-special `iv` (115 of 120 points of `iv`
    fail, I_5(0.25) by a factor of 292), `kv` (64 of 120, up to 6.1e-10),
    `faddeeva_complex` (1,477 of 1,755, often NaN) and `sph_harm_complex`
    (1,040 of 3,289); xsf `lambertw` at SciPy's default stopping tolerance
    (40 of 1,821: an imaginary part 3 times too large at |z| from 1e300);
    xsf `betaln`, which passes the dataset but gave NaN at 13 of 3,000
    random points with both arguments above 3e305.
    Nothing went to any other project; no patches written; next finding
    number 162.

  **Milestone 9 in sum** (parts 88 to 94, PRs #113 to #118 and this one):
  25 datasets with 20,847 points (88: 782; 89: 1,162; 90: 1,502; 91: 1,668;
  92: 2,237; 93: 13,496) and no change to a convention or an existing
  tolerance. Five new check crates (`check-libm`, `check-xsf`,
  `check-spec-math`, `check-scirs2-special`, `check-num-integer`). **Findings approved:** the
  drafts 084 (92), 087, 115 and 139 (90), 134 and 142 (92), 140 and 141
  (91), 8 in all; **new:** 147 (88), 148 and 149 (89), 150 (90), 151 (93),
  152 to 161 (94), 15 in all. All 32 special-function rows of the gap map
  now have a verdict from a dataset, except `gammaincc`, a spot check that
  repeats approved finding 012: 18 pass, 14 are
  gaps with next step `fix (verified)`. Gap total 780.1 to 788.1
  (findings 147 and 151). Of those 14 rows, 10 have another crate here
  that is right at every dataset point; the four without one are `binom`
  at non-integer arguments, `hyp2f1`, `inv_boxcox` and `wofz`, where xsf is
  the best (off by at most 3.6e-8 and 1.3e-13, and wrong only at subnormal
  lambda and where the result is subnormal). **Not covered across the
  milestone, and why:** the crates fresnel 0.1.0 (the same Cephes code as
  spec_math, finding 149) and few_special_functions (Fresnel has no
  gap-map row, and each would be a new dependency for a function that xsf
  already gets right), logaddexp, logsumexp and ellip (`other_matches` of
  rows whose matched crate passes; special's `elliptic_k` already calls
  ellip), and u-numflow's `inverse_box_cox` (a partial match; part 109
  brings that crate in for `boxcox`); xsf `log_expit`, `boxcox` and
  `inv_boxcox1p`, complex Fresnel and complex `hyp2f1` arguments, `ellipk`
  for m > 1 and non-integer `comb` and `factorial` (each needs a new
  dataset, and no gap-map row asks for it; `boxcox` comes with part 109);
  polygamma at negative x, `wofz` in the lower half plane, complex
  `loggamma` and `logsumexp` near 0 (they wait for the owner's judging
  rule, "Questions for the owner" below). Nothing went to any other
  project; no patch was written in this milestone.

- **Milestone 10, statistics datasets** (owner, 2026-12-23; parts 95 to 102,
  one at a time, each merging its own PR):
  - **Part 95** ([PR #120](https://github.com/traderhall757-arch/rust-sci-verify/pull/120), merged): the density functions. **Datasets:** `norm_pdf` and
    `norm_logpdf` (687 points each: the `norm_cdf` grid, tenths, the edges at
    37.52, 38.57 and 1.9e154; tolerance 1e-13, the pdf's from rounding
    x^2 / 2), `t_pdf` and `t_logpdf` (1,470 each: 30 values of df from 1e-5
    to 1e20 times 49 of x up to the largest double; 2e-13 and 1e-13),
    `gamma_pdf` (1,162: shapes 0.01 to 1e15), `chi2_pdf` (1,032: df 0.01 to
    1e15) and `beta_pdf` (1,985: shapes 0.1 to 1e10), each across the axis and
    at the mean plus k standard deviations; 2e-13, as for the matching pmfs
    `poisson_pmf` and `binom_pmf`. x = 0 (and x = 1 for beta) is tagged pole
    where the density is infinite. **Independent checks:** mpmath's `npdf`,
    the derivative of the cdf, the t density through the beta function at
    every point up to df = 1e10, closed forms for df = 1 to 4 and the
    expansion around the normal density above, the direct products with
    mpmath's gamma and beta functions at every point, exact rational
    arithmetic for whole beta shapes; and two plain double evaluations
    (Loader's saddle-point form for the gamma density, the gamma-ratio series
    for t) that stay within the tolerances at every shape above 1 and every
    df from 100, so the tolerances can be met. **Crates:** statrs 0.19.1 in
    `check-statrs`: `Normal::pdf` and `ln_pdf` pass; `Gamma::pdf` (197 wrong),
    `ChiSquared::pdf` (192), `Erlang::pdf` on the whole-number shapes (186),
    `StudentsT::pdf` (244) and `ln_pdf` (544) and `Beta::pdf` (432) do not.
    scirs2-stats 0.6.6 in `check-scirs2-stats`: `Normal::pdf` passes,
    `StudentT::pdf` (292), `ChiSquare::pdf` (95), `Beta::pdf` (350) and
    `Gamma::pdf` (19) do not. **Findings approved:** the drafts 082 (high,
    corrected: inf from shape 133, not 144; also inf at subnormal x) and 083
    (high, corrected: the switch to the normal density at df = 1e8 costs up
    to 0.4% in `pdf` and everything in the far tail of `ln_pdf`). **New
    findings** (all approved): 162 (high: statrs `Gamma::pdf` above shape
    160), 163 (low: statrs `StudentsT` below df = 1e8), 164 (high: statrs
    `Beta::pdf`), 165, 166, 167 (high: scirs2-stats `StudentT`, `ChiSquare`,
    `Beta`), 168 (medium: scirs2-stats `Gamma::pdf` panics at x below about
    1e-309). Six of the seven share one cause: log-gamma values that nearly
    cancel. Off-grid scans: seeds 9500 to 9516. Gap map: `beta.pdf` gap 1 to 3
    (finding 164 instead of the note in 115), total 788.1 to 790.1
    (`docs/gap-map.md`, "Part 95", with what is not covered). No existing
    tolerance or convention changed; no patches written. Nothing went to any
    other project; next finding number 169.
  - **Part 96** ([PR #121](https://github.com/traderhall757-arch/rust-sci-verify/pull/121), merged): the correlation tests. **Datasets** (coefficient and
    p-value): `pearsonr` (161 points: n = 3 to 100, r from -1 to 1, exact lines
    and r = 0 in whole numbers, one sample scaled from 1e-200 to 1e200; tolerance
    1e-12), `pearsonr_near` (16: samples 1e-6 to 1e-8 off a line, 1 - r^2 from 1e-17 to
    1e-12, p-value only; 5e-7), `spearmanr` (153, with ties and with two
    neighbours swapped; 2e-12) and `kendalltau` (161: tau-b and tau-c, the
    normal-approximation p-value; 5e-13). Constant samples are tagged pole
    (0 / 0). The tolerances follow the rule of `ttest_1samp` (condition numbers
    in the data, tested); near |r| = 1 they allow what forming 1 - r^2 from
    the residuals costs, not what subtracting the rounded r^2 from 1 costs, and
    a plain double evaluation in the tests meets them. SciPy itself
    fails 40 points: every one of `pearsonr_near`, and p = 1.3e-8 instead of 0
    for [1, 2, 3] against [2, 4, 6]. **Independent checks:** the null density of r itself,
    the rank-difference formula, the sign-matrix definition of tau-b, the variance
    of S over every ordering, SciPy's documented example. **Crates:**
    anofox-statistics 0.10.1 in the new `check-anofox-statistics` (two-sided only):
    `pearson` wrong at 25 of 77 points, `spearman` 6 of 59, `kendall` 51 of 67;
    scirs2-stats 0.6.6 in `check-scirs2-stats`: `pearsonr` 74 of 177, `spearmanr` 58
    of 153, `kendalltau` 101 of 161. **Findings approved:** the drafts 088 (high,
    corrected: the digits are lost in 1 - r^2, not in statrs) and 100 (low); both
    had called made-up values for constant samples a convention, which the
    conventions do not allow: now 170. **New findings** (all approved, all high): 169
    (anofox-statistics `pearson` for values below 1e-155 or above 1e154), 170
    (anofox-statistics: 0 and p = 1 for constant samples), 171 (scirs2-stats: p = 1 for one-sided
    tests against the sign, and for rank tests at n = 3), 172 (scirs2-stats
    `kendalltau` with ties, and tau-c), 173 (scirs2-stats: 088's loss), 174 (scirs2-stats
    `pearsonr` for values above 1e77 or below 1e-8). Off-grid scans: seeds
    9601 to 9608. Gap map: `spearmanr` and `kendalltau` gap 1 to 3, total 790.1 to
    818.1 (`docs/gap-map.md`, "Part 96", with what is not covered). Harness:
    `locked_version`, which names the reports, now takes the version the check
    crates use when a crate is locked twice (anofox-statistics brings in
    statrs 0.18.0 next to 0.19.1). No existing
    tolerance or convention changed; no patches written. Nothing went to any
    other project; next finding number 175.
  - **Part 97** ([PR #122](https://github.com/traderhall757-arch/rust-sci-verify/pull/122), merged): regression, skewness and the geometric mean. **Datasets:** `linregress` (66
    points: n = 3 to 100, x moved by up to 1e10, x or y scaled from 1e-200 to 1e200, exact lines; slope, intercept, r,
    two-sided p-value, both standard errors; tolerance 1e-12), `skew` (41; 1e-13) and `skew_offset` (60: the same samples
    moved by 10, 1e4 and 1e8; 1e-13), `gmean` (38; 1e-13) and `gmean_wide` (28: values from 5e-324 to 1.5e308;
    5e-13). Constant x or constant data (0 / 0) and negative values under a logarithm are tagged pole. **Long samples**
    (up to 1e6 values, where draft 118's error shows) are given as a short pattern and how often it is repeated, so
    the expected lists stay short and the n <= 100 rule (PR #29) keeps its purpose. The tolerances follow the condition
    numbers in the deviations from the mean, not in the data: the inputs are exact and a second pass removes the
    rounded mean's error, so distance from 0 costs nothing that double precision forces (the reason `logit` was overruled in
    part 72; question 7 below). A plain double evaluation in the tests meets every tolerance at every scale and offset;
    SciPy fails 57 points. **Independent checks:** the uncentred normal equations, the null density of r, raw power sums, scale
    invariance, a hand calculation, the n-th root of the exact product. **Crates:** linregress 0.5.4 in the new
    `check-linregress` (22 of 66 wrong), statrs 0.19.1 `OnlineMoments::<3>::skewness` (12 of 41 and 33 of 60) and
    `geometric_mean` (16 of 38 and 15 of 28), scirs2-stats 0.6.6 `linregress` (13 of 66) and `skew` (12 of 41 and 34 of
    60), ndarray-stats 0.7.0 in the new `check-ndarray-stats`: `skewness` (11 of 41 and 28 of 60) and `geometric_mean` (11 of 38
    and 10 of 28). **Findings approved:** the drafts 101 (high; exact lines added), 102 (high, corrected: 0 for
    constant data is crate wrong, not a convention, and data far from 0 lose digits) and 118 (low, corrected: from about 100
    values on). **New findings** (all approved): 175 and 176 (high: linregress for very small or large x, and for a
    constant x), 177 and 178 (high: scirs2-stats `linregress` at extreme sizes and near a line), 179 (high: scirs2-stats `skew`), 180
    (high: ndarray-stats takes the wrong binomial row when it corrects the mean), 181 (high: ndarray-stats `skewness` of constant data, NaN at
    extreme scales), 182 (low: ndarray-stats `geometric_mean`). Off-grid scans: seeds 9701 to 9710. Gap map: no
    gap changes, total 818.1 (`docs/gap-map.md`, "Part 97", with what is not covered). No existing tolerance or
    convention changed; no patches written. Nothing went to any other project; next finding number 183.
  - **Part 98** ([PR #123](https://github.com/traderhall757-arch/rust-sci-verify/pull/123), merged): three hypothesis tests. **Datasets:** `chi2_contingency` (63 tables, 2 x 2 to 10 x 3, with and without Yates'
    correction; tolerance 5e-13) and `chi2_contingency_near` (16: two groups of 1e6 to 1e9 with nearly the same rate; 1e-13), `ttest_ind` (130: Student and
    Welch, sizes 2 to 30 and patterns repeated up to 2,000 times, scaled from 1e-200 to 1e200; t, degrees of freedom, p-value; 1e-12), `ttest_ind_offset` (24: the samples moved by 1e4 and
    1e8; 1e-12), `ttest_ind_constant` (6), `ttest_ind_ci` (58 confidence intervals; 5e-13), `wilcoxon` (272: exact, normal with and without the continuity
    correction, ties, zeros left out or ranked by Pratt's method; W+, min(W+, W-), p-value; 1e-13). Tables with an empty row or column, equal
    constant samples and, for the normal approximation, no nonzero difference are tagged pole (0 / 0). The tolerances follow part 97's rule (condition numbers in the exact inputs, tested, and
    met by a plain double evaluation at every scale and offset); counts and ranks are whole numbers, so nothing cancels in them.
    SciPy fails 42 points, and gives finite values for constant samples of 0.1. **Independent checks:** the determinant formula and closed forms, uncentred power sums of the samples in full, the integral of the t density,
    the analysis of variance, Walsh averages, every sign pattern, the normal cdf, SciPy's documented example. **Crates:** anofox-statistics 0.10.1: `chisq_test` wrong at 8 of 63 and
    11 of 16 points, `t_test` at 16 of 130, 22 of 24 and 4 of 6, its confidence interval at 9 of 58, `wilcoxon_signed_rank` at 116 of 236; scirs2-stats 0.6.6:
    `chi2_independence` with `chi2_yates` at 20 of 63 and 10 of 16, `chi2_contingency` at 24 and 10, `ttest_ind` at 23 of 130, 24 of 24 and 4 of 6, `wilcoxon` at 37 of 76,
    `wilcoxon_signed_rank` at 63 of 182. **Findings approved:** the drafts 105 (corrected from low to high: the confidence limits of
    large samples are off by up to 0.27% of the half-width), 119 (low) and 120 (high). **New findings** (all approved): 183 to 186 for anofox-statistics (high: extreme sizes; high: undefined
    tests; high: far from 0; low: nearly independent tables) and 187 to 195 for scirs2-stats, all high but 192 (low): 187 the chi-square cdf is wrong above its mean, so ordinary chi-square tests are off by 4 to 14%
    and more; 188 `ttest_ind` gives 0 for small p-values; 189 to 192 as 183 to 186; 193 `wilcoxon` ignores ties and miscounts zeros; 194 the continuity
    correction has the wrong sign; 195 tiny differences count as ties. Off-grid scans: seeds 9801 to 9809. Gap map: `ttest_ind` and `wilcoxon` gap 1 to 3, total
    818.1 to 836.1 (`docs/gap-map.md`, "Part 98", with what is not covered). No existing tolerance or convention changed; no patches written. Nothing
    went to any other project; next finding number 196.
  - **Part 99** ([PR #124](https://github.com/traderhall757-arch/rust-sci-verify/pull/124), merged): the inverse survival functions. **Datasets:** `f_isf` (1,127 points), `gamma_isf` (368), `chi2_isf` (345), `beta_isf` (1,127), each
    with 23 values of q from the smallest double 5e-324 to 1, tolerance 2e-13 as for the matching quantiles, and `binom_isf` (1,277; whole numbers, exact). q = 0
    is tagged pole where the answer is infinite. A subnormal q is an exact input whose logarithm is as good as any other's, and a plain double evaluation in the
    tests meets the tolerance at every such point, so those points count. The mpmath routes are those of `gamma_ppf`, `betaincinv`, `f_ppf` and `binom_ppf`, solved for q itself instead of 1 - q;
    they now bracket the root with 30 digits before Newton's method runs at full precision, which nearly halves their time and changes no
    value (the six existing datasets whose code changed came out byte for byte the same). SciPy fails 723 points: its F and binomial isf invert the cdf at the rounded 1 - q.
    **Independent checks:** closed forms, the finite sum for whole shapes, `mpmath.gammainc`, the beta series, the reciprocal of the F quantile, exact fractions at
    every binomial point with n <= 1000. **Crates:** xsf 0.7.0: `gammainccinv` wrong at 19 points, `chdtri` at 17, `betainccinv` at 19, all with a subnormal q; cdflib 0.4.4 in the
    new `check-cdflib`: `inverse_ccdf` of `FisherSnedecor` wrong at 677 points, `ChiSquared` 265, `Beta` 1,006, `Binomial` (rounded up to SciPy's whole number) 509, `Gamma` 73;
    spec_math 0.1.6: `igamci` 22, `chdtri` 17; scirs2-special 0.6.6 `gammainccinv` 27; scirs2-stats 0.6.6: `Gamma::isf` 27, `ChiSquare` 304, `Beta` 680. **Findings approved:** the drafts
    085 (low), 086 (high; the errors at tiny q have a cause of their own, an underflow that loses the search's bracket), 116 (corrected from high to low, as 147 and 150 grade
    errors at subnormal arguments) and 135 (low). **New findings** (all approved): 196 to 199 for cdflib (high: chi-squared, beta, binomial; medium: gamma), 200 (high: scirs2-stats's
    chi-squared critical values are wrong at ordinary inputs, 13.58 instead of 18.31 for 10 degrees of freedom at 5%), 201 (high: scirs2-stats `Beta`), 202 and 203 (low: subnormal q in scirs2 and
    spec_math). Off-grid scans: seeds 9901 to 9907. Gap map: `gamma.isf` gap 3 to 1, `binom.isf` 1 to 3, total still
    836.1 (`docs/gap-map.md`, "Part 99", with what is not covered). No existing tolerance or convention changed; no patches written. Nothing
    went to any other project; no new question for the owner; next finding number 204.
  - **Part 100** ([PR #125](https://github.com/traderhall757-arch/rust-sci-verify/pull/125), merged): the studentized range distribution, behind Tukey's test. **Datasets:** `studentized_range_sf` (750 points: k = 2, 3, 5, 10 and 20 means, df from 1 to
    infinity, q from 0 to 1e4; tolerance 4e-13, by the rule of `norm_sf`) and `studentized_range_ppf` (630: the same without df = 1e5, p from 1e-10 to 1 - 1e-15; 2e-13). p = 1 is tagged pole (infinite). **Route:** the double integral by trapezoidal rules, with an integral of positive
    terms for each tail, so 1e-287 keeps its digits; the number of nodes follows from the transform of the density. It aims at half the working digits, 25 at a precision of 50 and 50 at 100, because the
    cost grows steeply with the digits. Every point shares its nodes with the others, which is what makes the datasets affordable; df = 1e5 is left out of the quantiles because it cannot share. SciPy fails 533 points. **Independent
    checks:** Student's t for k = 2, a single integral by adaptive quadrature for k = 3, the closed-form mean range of 5 normals, printed means and critical values up to k = 20; and a plain double evaluation
    that meets both tolerances at every point. **Crates:** anofox-statistics 0.10.1 `ptukey` wrong at 634 points and `qtukey` at 545; scirs2-stats 0.6.6 `tukey_hsd` (p-value) at all 180 points that a test of up to 6 equal groups can have. **Finding
    approved:** the draft 122 (high, corrected: far larger errors at few degrees of freedom, a switch to infinite df above 25,000, NaN or values far off from `qtukey`, 78 of its 480 wrong points). **New findings** (both approved): 204 (medium: anofox-statistics gives NaN for df = 1) and 205 (high:
    the p-values of scirs2-stats `tukey_hsd` are 0 for df <= 10 and rise with the difference above). Off-grid scans: seeds 10001 to 10006. Gap map: no gap changes, total 836.1 (`docs/gap-map.md`, "Part 100", with what is not covered). No existing
    tolerance or convention changed; no patches written. Nothing went to any other project; no new question for the owner; next finding number 206.
  - **Part 101** ([PR #126](https://github.com/traderhall757-arch/rust-sci-verify/pull/126), merged): the last statistics rows. **Datasets:** `iqr` (120 points: five interpolation methods, n = 1 to 100) and `iqr_offset` (24: samples moved by 1e4 and 1e8), `mode` (17, whole numbers, exact), `norm_moment` (85) and `t_moment` (152: raw moments of
    order 1 to 3, what a mean, a variance and a skewness give), `norm_interval` (119), `multivariate_normal_logpdf` (95: 1 to 400 dimensions, large ones as a small block with a repeat count; 1e-13, like the others) and `multivariate_normal_logpdf_near` (40: correlations of 1 - 1e-5 and 1 - 1e-6;
    2e-10, the cost of rounding in a Cholesky factor). Moments that do not exist, the interval of probability 1 and covariances that are not positive definite are tagged pole. The tolerances follow part 97's rule (bounds from the exact inputs, tested, and met by a plain double evaluation).
    SciPy fails 20 points: 13 of `iqr_offset`, one midpoint near 1.5e308, and 6 covariances it calls singular because the variances are 1e12 or more apart. **Independent checks:** the standard library's quartiles and definitions by counting, sorted runs, integrals over the densities, the beta function form of the
    t variance, `erfinv`, mpmath's LU solve and determinant, conditional densities. **Crates:** scirs2-stats 0.6.6: `iqr` wrong at 7 of 120 and 13 of 24 points, `iqr_simd` at 39 and 14, `StudentT`'s variance at 3 of 104, `MultivariateNormal::logpdf` at 8 of 95; `mode`, `Normal`'s
    moments and interval and the near-collinear points pass. statrs 0.19.1: `MultivariateNormal::ln_pdf` at 11 of 95 and 8 of 40, `StudentsT`'s moments at 2 of 152; `Normal`'s moments and interval pass. **Findings approved:** the drafts 121 and 137, both corrected from medium to high (a wrong
    number or an infinity without an error is high); 137 needs no extreme covariance, 100 variables with a standard deviation of 0.01 are enough. **New findings** (all approved): 206 (high: scirs2-stats `iqr_simd`, `quantile_simd` and `median_simd` pick the wrong values: the median of 1 to 9 is given as 7), 207 (high: `iqr` far
    from 0, as question 7 is judged now), 208 (high: "midpoint" overflows), 209 (high: scirs2-stats has the mistake of 137), 210 (medium: NaN variance at infinite df), 211 (high: statrs `ln_pdf` of exactly three strongly correlated variables) and 212 (high: statrs's t variance overflows for scales above about 1e144). Off-grid scans: seeds 10101 to 10109. Gap map: `iqr` and
    `multivariate_normal.logpdf` gap 2 to 3, `t.moment` 1 to 3, total 836.1 to 842.1 (`docs/gap-map.md`, "Part 101", with what is not covered). No existing tolerance or convention changed; no patches written. Nothing went to any other project; no new
    question for the owner (5, 7 and 8 have a line more); next finding number 213.
  - **Part 102** ([PR #127](https://github.com/traderhall757-arch/rust-sci-verify/pull/127), merged): what parts 95 to 101 left open, and the wrap-up. **Datasets:** `norm_isf` (138 points; tolerance 1e-13, as `norm_ppf`), `norm_logcdf` (441: the `norm_cdf` grid; 4e-13, from the condition number 1,408 at x = 37.5), `t_isf` (475: 19 values of df, q from 5e-324 to 1; 2e-13, as
    `t_ppf`), `t_interval` (216: c from 0 to 1, df from 1 to 1e6, three locations and scales; 2e-13), `kurtosis` (41) and `kurtosis_offset` (60), built like `skew` and `skew_offset` (1e-13). q = 0 and 1, c = 1 and constant samples are tagged pole, results beyond the largest double overflow.
    SciPy fails 113 points. **Independent checks:** the round trip through the separate cdf and sf routes, the integral of the hazard and the asymptotic forms of the normal tail, 1 / tan(pi q) for df = 1, raw power sums, a hand calculation, and a plain double evaluation that meets the kurtosis tolerance
    at every scale and offset. **Crates:** 65 new checks of crates already in the build, on these and on the older statistics datasets: xsf 0.7.0 (21), cdflib 0.4.4 (25), scirs2-stats 0.6.6 (13), anofox-statistics 0.10.1 (3), ndarray-stats 0.7.0 (2), statrs 0.19.1 (1). 29 of them pass at every
    point. **New findings** (all approved): 213 (high: cdflib t isf has 6 to 10 digits, is far off at tiny q and fails above 1e30), 214 (high: cdflib gamma, chi-squared, beta and binomial densities at large parameters), 215 (high, only for |t| above 1.3e154: cdflib's t tail is 0), 216 (low: cdflib gamma and
    binomial tails for shapes above 1e6), 217 (high: cdflib returns 0 for beta and F tails up to 1e-262), 218 (low: cdflib normal isf next to q = 1/2 and at subnormal q), 219 (low: xsf F quantiles with a parameter of 1e5), 220 (low: xsf gamma, beta and F quantiles at subnormal p), 221 (high: scirs2-stats
    `mann_whitney` reports the wrong side, ignores ties and corrects in the wrong direction) and 222 (high: scirs2-stats `kurtosis` always returns 1.7 for five values). **Extended:** 011, 119, 180, 181, 187, 188, 200, 202 and 205, each with the counts of its new check. Off-grid scans: seeds 10201 to 10240. Gap map:
    `kurtosis` gap 0 to 3, total 842.1 to 866.1 (`docs/gap-map.md`, "Part 102", with every item left open and why, and the right crate for each row). No existing tolerance or convention changed; no patches written. Nothing went to any other project; no new question for the owner (1 to 8 are rewritten so that
    each can be answered on its own); next finding number 223.

  **Milestone 10 in sum** (parts 95 to 102, PRs #120 to #126 and this one):
  44 datasets with 17,433 points (95: 8,493 in 7 datasets; 96: 491 in 4;
  97: 233 in 5; 98: 569 in 7; 99: 4,244 in 5; 100: 1,380 in 2; 101: 652 in
  8; 102: 1,371 in 6) and no change to a convention or an existing
  tolerance. **Crates checked:** statrs, anofox-statistics, scirs2-stats,
  linregress, ndarray-stats, cdflib, xsf, spec_math and scirs2-special; four
  new check crates (`check-anofox-statistics`, `check-linregress`,
  `check-ndarray-stats`, `check-cdflib`). **Findings approved:** 17 drafts
  (11 high, 6 low): 082 and 083 (95), 088 and 100 (96), 101, 102 and 118
  (97), 105, 119 and 120 (98), 085, 086, 116 and 135 (99), 122 (100), 121
  and 137 (101). **New:** 61 (47 high, 4 medium, 10 low): 162 to 168 (95),
  169 to 174 (96), 175 to 182 (97), 183 to 195 (98), 196 to 203 (99), 204
  and 205 (100), 206 to 212 (101), 213 to 222 (102). **Gap total 788.1 to
  866.1:** `kurtosis` +24, `spearmanr` +16, `kendalltau` +12, `ttest_ind`
  +10, `wilcoxon` +8, `iqr` +3, `beta.pdf` +2, `t.moment` +2,
  `multivariate_normal.logpdf` +1, and `binom.isf` +2 against `gamma.isf`
  -2. It rose because rows that a spot check had passed or found nearly
  right failed a full dataset, not because a crate got worse. **Verdicts:**
  every row of step 1 (statistics and distributions) has a verdict from a
  dataset except `entropy`, which the owner skipped: 49 gaps with next step
  `fix (verified)`, 3 partial matches that pass (`mode`, `norm.interval`,
  `norm.moment`), and 6 rows without a gap (`norm.ppf`, `norm.pdf`,
  `norm.logpdf`, `norm.isf`, `norm.logcdf`, `t.isf`). **Of the 49 gaps, 18
  have another crate here that is right at every dataset point:**
  - xsf: `t.ppf`, `t.cdf`, `t.sf`, `t.interval`, `norm.cdf`, `norm.sf`,
    `f.cdf`, `f.sf`, `beta.cdf`, `beta.sf`, `binom.cdf`, `binom.sf`;
  - scirs2-special: `chi2.cdf`, `chi2.sf`, `gamma.sf` (its incomplete gamma
    functions);
  - cdflib: `t.pdf`, `t.logpdf`;
  - anofox-statistics: `ttest_1samp` (and `chisquare`, but only with
    `ddof = 0`, so it is not counted).

  Nearly right: xsf for the gamma, chi-squared, beta and F quantiles and
  inverse survival functions (wrong only below the smallest normal double,
  and F in the last digits with a parameter of 1e5), and scirs2-stats
  `Gamma::pdf` for `gamma.pdf` and `chi2.pdf` (wrong only at x below 1e-309).
  For the tests on samples (`pearsonr`, `spearmanr`, `kendalltau`,
  `linregress`, `skew`, `kurtosis`, `ttest_ind`, `wilcoxon`,
  `mannwhitneyu`, `chi2_contingency`, `iqr`, `gmean`) no crate is right at every point;
  `docs/gap-map.md` says for each which one to use and when.
  **Not covered across the milestone, and why** (the full list is in
  `docs/gap-map.md`, "Part 102"): the less used crates statskit,
  anofox-regression, incr_stats, u-numflow, nalgebra-mvn and statify
  (question 8 below); cdflib's quantiles and scirs2-stats's t, F and beta
  distribution functions (leads: scratch runs show the faults of approved
  findings); log densities of gamma, chi-squared and beta, and samples whose
  skewness is exactly 0 (true values of 0: question 2 below); the
  studentized range for other numbers of means and its lower tail (costly,
  no row asks for it); `tukey_hsd` with unequal groups; exact p-values with
  ties for the signed-rank test and Kendall's exact p-value, moments above
  order 3, `mode` of numbers that are not whole, and one-sided `linregress`
  p-values (no crate here has them). Nothing went to any other project; no
  patch was written in this milestone.

- **Milestone 11, array functions** (owner, 2026-12-23; parts 103 to 110, one at a time, each merging its own PR; judged by rule C):
  - **Part 103** ([PR #128](https://github.com/traderhall757-arch/rust-sci-verify/pull/128), merged): ranks and standard scores. **Datasets:** `rankdata` (84 points: 21 samples, average, min, max and ordinal ranks; exact), `zscore` (65; tolerance 1e-13 with the scale
    |z| + mean |z|) and `zscore_offset` (69: the samples moved by 10, 1e4 and 1e8; the same). Long samples (up to 7e5 values) are a short pattern and its repeat count, as for `gmean`. A sample with a NaN has no ranks and a constant one no scores: tagged pole.
    **New in the format:** such a point records one NaN per value, because the length of the result is known, and accepts NaN per element or an error (`Spec.undefined_length`; conventions, arrays, shared rule 3); so far a pole on an array dataset had no elements and accepted
    only an error. No existing dataset changes. SciPy fails 14 and 34 points of the two `zscore` datasets and none of `rankdata`. **Independent checks:** sorting and sharing out tied places, the sum of the ranks; pairwise
    differences without a mean, sum z = 0 and sum z^2 = n, a hand calculation, and a plain double evaluation within 2^-51 of the scale at every size, offset and length. **Crates:** statrs 0.19.1 `ranks` wrong at 28 of 84, anofox-statistics 0.10.1 `rank` passes its
    21 points (average ranks), sci-rs 0.4.1 `zscore` wrong at 21 of 65 and 40 of 69, scirs2-stats 0.6.6 `normalize_inplace` at 23 and 42. **Findings approved:** the drafts 089 and 106 (both high, both
    extended). **New finding:** 223 (high: scirs2-stats `normalize_inplace` refuses data with a standard deviation of 1.5e-8 or less, gives 0 above 1e154, loses digits far from 0). Off-grid scans: seeds 10301 to 10306. Gap map: no gap changes, total
    866.1 (`docs/gap-map.md`, "Part 103", with what is not covered). No existing tolerance changed; no patches written; no crate added. The owner answered questions 1 to 8 during this part ("Decisions recorded" below; Milestone 13 in `docs/roadmap.md`). Nothing
    went to any other project; no new question for the owner; next finding number 224.
  - **Part 104** ([PR #129](https://github.com/traderhall757-arch/rust-sci-verify/pull/129), merged): integrals of a function. **Datasets:** `quad` (97 points), `quad_inf` (24, infinite ranges) and `dblquad` (40, rectangles), integrals with closed forms: powers, waves, peaks, bell curves, kinks, jumps, singular ends. The integrand is an input, a code and two parameters;
    its formulas are in the new crate `crates/integrands` (test tooling, role `harness`). Every function is asked for an accuracy of 1e-10; the tolerance is 1e-9, the largest relative error that a right answer can have, since every integral is at least 0.1. **Clarified in the conventions** ("A function that takes the accuracy as an
    argument"): what such a tolerance is, that limits on the work must not decide, that the value alone is judged. SciPy fails 1, 0 and 2 points. **Independent checks:** derivatives of the closed forms, numerical integration at 30 digits, graded Gauss-Legendre sums in double precision (within 1e-12), known integrals.
    **Crates** (three new check crates: `check-quadrature`, `check-scirs2-integrate`, `check-quad-rs`): quad-rs 0.5.0 `integrate_interval` right at all 97; quadrature 0.1.2 `integrate` wrong at 20; numeris 0.7.1 `adaptive_simpson` at 16; scirs2-integrate 0.6.6 `quad` at 7, `quad_vec` at 46, `tanhsinh` at 25 and 1 of 24, `cubature` at
    all 24, `nquad` at 22 of 40. quad-rs came in under answer 8, because the other three are wrong on ordinary data. **Findings approved:** the drafts 090 and 109 (both high, both extended). **New:** 224 (high: numeris takes a function with 4, 8, ... periods in the range for a constant), 225 (high: scirs2-integrate `quad`, the same with 20,
    40, ... periods), 226 (medium: `quad_vec` halves the wrong piece) and 227 (high: `tanhsinh` leaves out the ends of the range). Off-grid scans: seeds 10401 to 10413. Gap map: no gap changes, total 866.1 (`docs/gap-map.md`, "Part 104", with what is not covered). No existing tolerance changed; no patches written. Nothing went to any
    other project; new question 9 for the owner (error estimates); next finding number 228.
  - **Part 105** ([PR #130](https://github.com/traderhall757-arch/rust-sci-verify/pull/130), merged): the trapezoid and Simpson rules. **Datasets:** `trapezoid` (40 points) and `simpson` (35) for equally spaced samples, as SciPy takes them; `trapezoid_function` and `simpson_function` (95 each) for a function on equal steps, as the crates take it, with the integrands of part 104. The reference is the exact value of the rule, not
    of the integral; tolerance 1e-13 (the largest bound of a careful sum is 2.3e-14). Long samples (up to 1e6 values) are a pattern and its repeat count. SciPy fails 1, 1, 0 and 0 points. **Independent checks:** the exact area under the lines or parabolas through the samples in fractions, the weighted sum term by term,
    the Euler-Maclaurin error against the integral, a compensated sum in double precision. **Crates** (new check crate `check-gauss-quad`; the samples are passed as a function, `Samples` in `crates/integrands`): gauss-quad 0.3.2 wrong at 8 and 7 points, numeris 0.7.1 at 8 and 6, scirs2-integrate 0.6.6 at 8 and 7; all three right at all 95 points of
    both function datasets. **Finding approved:** the draft 107, corrected (it also covers `Trapezoid`, and starts at about 7,000 equal samples, not 1.3 million) and raised from low to high because the sum can overflow to infinity. **New:** 228 (numeris) and 229 (scirs2-integrate), the same fault, the same severity. Off-grid scans: seeds 10501 to 10506. Gap map: `trapezoid` and
    `simpson` gap 1 to 3, total 866.1 to 883.1, all of it from values near the largest double (`docs/gap-map.md`, "Part 105", with what is not covered). No existing tolerance changed; no rule changed; no patches written. Nothing went to any other project; new question 10 for the owner (how much such cases should weigh); next finding number 230.
  - **Part 106** ([PR #131](https://github.com/traderhall757-arch/rust-sci-verify/pull/131), merged): interpolation. **Datasets** (1,126 points, tolerance 1e-13): `cubic_spline` (103) and `cubic_spline_extrapolate` (103), `cubic_spline_derivative` (285, orders 1 to 3), `cubic_spline_integral` (103), `pchip` and `pchip_extrapolate` (26 each), `interp1d` and `interp1d_extrapolate` (240 each, nine kinds). One point is a curve
    of 2 to 30 points at up to 13 places, with every end condition of SciPy, sizes from 1e-300 to 1e300 and data far from 0. **Reference:** exact fractions from the equations for the slopes. **Scale** (rule C): the absolute terms of the cubic in powers of the distance to the data point on the left; the condition of the slopes' equations stays below 37 on the grid, so a careful evaluation stays within
    4.2e-14. SciPy fails 8, 8, 0, 12, 4, 4, 0 and 3 points. **Independent checks:** the spline as a sum of truncated powers, solved with row exchanges, also for derivatives, integrals and the quadratic kind; Fritsch and Butland's form of the slopes with Newton's divided differences; each kind of `interp1d` by its definition; a plain double evaluation.
    **Crates** (new check crates `check-ndarray-interp` and `check-scirs2-interpolate`): ndarray-interp 0.6.0 `CubicSpline` wrong at 27 of 99 and 27 of 99 points, its `Linear` right at all 26 and 26; scirs2-interpolate 0.6.6 right at all points of the four spline datasets, `pchip` and `interp1d`, wrong at 3 of 26 of `pchip_extrapolate` and 3 of 240 of `interp1d_extrapolate`.
    **Findings approved:** the drafts 096 (high; cause confirmed with a corrected copy) and 111 (low; corrected: its example is within rounding by rule C, data far from 0 are what loses digits; cause confirmed). **New:** 230 (high, only for steps below 1e-154 or above 1e154: ndarray-interp squares the steps) and 231 (low: `interp1d` cubic and quadratic extrapolated far from 0, as in SciPy).
    Off-grid scans: seeds 10601 to 10609. Gap map: `interp1d` gap 0 to 1 through 231, total 883.1 to 895.1 (`docs/gap-map.md`, "Part 106", with what is not covered). `scripts/select_datasets.py` allows the import of `scipy.interpolate`. No existing tolerance or convention changed; no patches written. Nothing went to any other project; new question 11 for the owner
    (the quadratic kind far from 0); next finding number 232.
  - **Part 107** ([PR #132](https://github.com/traderhall757-arch/rust-sci-verify/pull/132), merged after part 110): smoothing splines and curves. **Datasets** (456 points): `lsq_spline` and `lsq_spline_extrapolate` (72 each, least squares on given knots), `univariate_spline` and `univariate_spline_extrapolate` (93 each, `UnivariateSpline` where s leaves no choice of knots), `splprep` (40) and `splprep_knots` (36, the same for curves in 2 and 3
    dimensions), tolerance 1e-13; `univariate_spline_smooth` (30) and `splprep_smooth` (20), smoothing with knots that the function chooses, tolerance 1e-3. **Reference:** exact fractions, B-splines as polynomials and the normal equations. **Scale** (rule C): |y_1| plus the data's differences from y_1, each times the weight with which it enters the value; the problem's
    condition stays below 31 on the grid. SciPy fails 1, 3, 0, 1, 0, 1, 0 and 0 points. **Clarified in the conventions** ("The smoothing factor s"): s is an accuracy that the function takes as an argument, so a smoothed curve is judged at the data points, against the data, to the accuracy asked for; between them it is not judged.
    **Independent checks:** truncated powers with row exchanges at every point, FITPACK's knots from SciPy, the condition number, a plain double evaluation (within 2e-14), FITPACK's smoothing spline solved exactly on SciPy's knots.
    **Crates:** scirs2-interpolate 0.6.6 `make_lsq_bspline` wrong at 2 of 72, 3 of 72 and 2 of 36 points, `make_interp_bspline` right at 53 and 22 and wrong at 1 of 53. rusty-fitpack 0.1.2 (GPL-3.0) and splinify 0.2.2 (needs gfortran) are **not in the build** (answers 12 and 13 below); they were run on the same datasets from a scratch project: rusty-fitpack wrong at 1, 3,
    0, 1 and all 30 smoothing points, splinify refuses the 10 linear interpolations and 2 of 30 smoothing points and is wrong at 15 of 21 curves with equal steps. **Findings approved:** the drafts 103 (medium) and 138 (high; extended to `SplineCurveFit`). **New:** 232 (low: weights that differ by 1,000 times), 233 (medium: splinify refuses every interpolating
    linear spline; cause confirmed) and 234 (low: rusty-fitpack extrapolated far from 0). **Extended:** 231 (low) to the B-splines of scirs2-interpolate. Off-grid scans: seeds 10701 to 10704. Gap map: `InterpolatedUnivariateSpline` and `make_interp_spline` gap 0 to 1, total 928.1 to 932.6 (`docs/gap-map.md`, "Part 107", with what is not covered). No existing
    tolerance changed; no crate added; no patches written. Nothing went to any other project; the owner answered its questions 12 to 14 on 2026-12-24 (below); next finding number 247.
  - **Part 108** ([PR #133](https://github.com/traderhall757-arch/rust-sci-verify/pull/133), merged): interpolation on triangles and Bernstein polynomials. **Datasets** (342 points, tolerance 1e-13): `clough_tocher` (31 clouds of 3 to 20 points) and `clough_tocher_offset` (26, far from 0) for `CloughTocher2DInterpolator`; `bpoly` (41, Bernstein coefficients given), `bpoly_hermite` (42, `BPoly.from_derivatives`, cubic and quintic),
    `bpoly_hermite_extrapolate` (40), `bpoly_hermite_derivative` (120, orders 1 to 3) and `bpoly_hermite_integral` (42). **Reference:** exact fractions for `BPoly`; for Clough-Tocher Delaunay's triangles decided exactly, the gradients from the linear equations of the least bending energy (every function is asked for 1e-14, the reference is the limit), the element in lengths taken between points.
    **Scale** (rule C): the largest Bernstein or Bezier coefficient, in the absolute terms of the data; the distance of the points from 0 is in none. SciPy fails 5, 7, 0, 0, 0, 18 and 0 points. **Independent checks:** empty circles and the hull's area; the bending energy integrated edge by edge; the element's smoothness, fitted from its values alone; planes and quadratics;
    de Casteljau's scheme, powers of t and the conditions solved directly; a careful double evaluation with its own iteration. **Crate:** scirs2-interpolate 0.6.6 `TriangulationInterpolator` wrong at 4 of 31 and 19 of 26, `BezierCurve` right at its 29 points, `HermiteSpline` right at all 244.
    **Finding approved:** the draft 130, lowered from medium to low (cause proven with a copy that takes the coordinates from a corner of the triangle). **New:** 235 (high, only for distances below about 1e-103 or above 1e102: their cube leaves the range of numbers). Off-grid scans: seeds 10801 to 10810. Gap map: `CloughTocher2DInterpolator` gap 2 to 3 through 235 alone, total 895.1 to 896.6 without part 107
    (`docs/gap-map.md`, "Part 108", with what is not covered). No existing tolerance changed; two rules clarified in the conventions (iterations with a limit; inputs with several right answers); no patches written, no crate added. Nothing went to any other project; no new question for the owner (the next one is number 15); next finding number 236.
  - **Part 109** ([PR #134](https://github.com/traderhall757-arch/rust-sci-verify/pull/134), merged): assignments, the Box-Cox transformation and kernel densities. **Datasets** (274 points): `linear_sum_assignment` (76 cost matrices up to 30 x 30 with one best assignment, exact) and `linear_sum_assignment_cost` (21 with several, the total cost, exact); `boxcox` (116, a given lambda, 1e-13);
    `gaussian_kde` (30), `gaussian_kde_offset` (18, far from 0) and `gaussian_kde_2d` (13), the bandwidth given, 1e-13. **Reference:** shortest augmenting paths in exact fractions; expm1(lambda ln y) / lambda; the sum of the kernels with exact exponents. SciPy fails 5, 0, 0, 6, 10 and 0 points. **Independent checks:** every assignment tried (up to 7 columns), at every size a proof that no
    exchange is as good and by what margin; the power series and powers at 420 digits; sums and products of normal densities, total mass and mean; careful double evaluations. **Crates** (new check crates `check-lsap` and `check-u-numflow`; statrs with its feature `kde`): lsap 1.0.2 wrong at 16 of 76 and 2 of 21, u-numflow 0.17.0 `box_cox` at 20 of 116, xsf 0.7.0 `boxcox` right at all 116,
    scirs2-special 0.6.6 `boxcox` wrong at 49; statrs 0.19.1 `kde_pdf` at 2 of the 5 points it can take; scirs2-stats 0.6.6 `KernelDensityEstimate` at 4 of 48, `KDE2D` right at all 13, `KernelDensityEstimator` wrong at 6 of 48 and all 11 in two dimensions, `kernel_density_estimation` at all 48. u-numflow's skewness and kurtosis against the four datasets of parts 97 and 102: wrong at 81 points.
    **Findings approved:** the drafts 104 (medium) and 143 (low), as they were. **New:** 236 (high only near the largest double: lsap's path lengths, as in SciPy), 237 (high: u-numflow skewness and kurtosis), 238 (low: scirs2-special `boxcox`), 239 (high: scirs2-stats takes 1 for a bandwidth of 0), 240 (high: scirs2-stats `KernelDensityEstimator` and
    `kernel_density_estimation`) and 241 (high: statrs takes the bandwidth for a squared distance). Off-grid scans: seeds 10901 to 10913. Gap map: `gaussian_kde` gap 1 to 3 and `linear_sum_assignment` 2 to 3, total 896.6 to 910.1 without part 107 (`docs/gap-map.md`, "Part 109", with what is not covered). `scripts/select_datasets.py` allows the import of `scipy.optimize`.
    No existing tolerance changed; one rule clarified in the conventions (inputs with several right answers); no patches written. Nothing went to any other project; new question 15 for the owner (the estimated lambda); next finding number 242.
  - **Part 110** ([PR #135](https://github.com/traderhall757-arch/rust-sci-verify/pull/135), merged): what parts 103 to 109 left open, and the wrap-up. **Datasets** (625 points, tolerance 1e-13): `bspline` (71), `bspline_extrapolate` (36), `bspline_integral` (19), `rect_bivariate_spline` (64), `interpn` (53), `interpn_extrapolate` (47), `linear_nd` (30), `linear_nd_offset` (20, far from 0), `nearest_nd` (38, exact),
    `rv_continuous_ppf` (232: quantiles from a distribution function alone) and `linear_constraint` (15 linear programs with one best corner). **Reference:** exact fractions for all but the quantiles, which are formulas. **Scale** (rule C): for splines through data |w| |A| |c|, the absolute terms of the equations A c = z for the coefficients, as far as they move the value; for the others the absolute
    terms of the last sum. SciPy fails 132 points. **Independent checks:** de Boor's triangle of polynomials; splines as sums of truncated powers; hats, Newton's form and sorted distances for `interpn`; empty spheres and closed hulls, planes solved directly; the distribution function in other words at 90 digits; every corner of each linear program; plain double evaluations below a tenth of the tolerance.
    **Crates** (new check crate `check-good-lp`): scirs2-interpolate 0.6.6 `BSpline` right at all 126, `make_interp_nd` at all 53 inside the grid and wrong at 3 of 47 outside, `RectBivariateSpline` wrong at 9 of 64, `LinearNdInterpolator`, `TriangulationInterpolator` and linear `griddata` right everywhere, the nearest point and `griddata` wrong at 4 of 38;
    good_lp 1.16.0 right at all 15; statrs 0.19.1 `inverse_cdf` (default) wrong at 93 of 232, scirs2-stats 0.6.6 `ppf` (default) at 215; quad-rs 0.5.0 nested on `dblquad` wrong at 1 of 40. **Finding approved:** the draft 117 (high, extended to distributions in small units). **New:** 242 (high: quad-rs accepts some kinks with errors up to 1.2e-6 at a requested 1e-10, as SciPy does), 243
    (medium: scirs2-interpolate `RectBivariateSpline` refuses values above about 1e168), 244 (low: its derivatives far from 0), 245 (medium: the nearest point at extreme distances) and 246 (high: scirs2-stats's default quantile). **Extended:** 111 and 231 (both low) to `make_interp_nd`. Off-grid scans: seeds 11001 to 11020. Gap map: total 910.1 to 928.1 (`docs/gap-map.md`, "Part 110", with every item left open
    and why, and the right crate for each row). No existing tolerance or convention changed; the mutation test of a pull request now builds everything at opt-level 1, because its tests ran out of their 20 s on a slower machine (`docs/guardrails.md`); no patches written. Nothing went to any other project; the owner answered questions 9 to 15 during this part ("Decisions recorded" below); no new question; next finding number 247.

  **Milestone 11 in sum** (parts 103 to 110, PRs #128 to #135):
  50 datasets with 3,467 points (103: 218 in 3 datasets; 104: 161 in 3; 105:
  265 in 4; 106: 1,126 in 8; 107: 456 in 8; 108: 342 in 7; 109: 274 in 6; 110: 625 in 11) and no
  change to an existing tolerance. The conventions gained one new form (one NaN
  per value at an undefined point of known length, part 103) and four
  clarifications (functions that take the accuracy as an argument, part 104;
  the smoothing factor s as such an accuracy, part 107;
  iterations with a limit, part 108; inputs with several right answers, parts 108
  and 109). **Crates checked:** 16, statrs, anofox-statistics, sci-rs, scirs2-stats,
  scirs2-special, xsf, quadrature, numeris, quad-rs, scirs2-integrate,
  gauss-quad, ndarray-interp, scirs2-interpolate, lsap, u-numflow and good_lp;
  nine new check crates (`check-quadrature`, `check-scirs2-integrate`,
  `check-quad-rs`, `check-gauss-quad`, `check-ndarray-interp`,
  `check-scirs2-interpolate`, `check-lsap`, `check-u-numflow`,
  `check-good-lp`); rusty-fitpack and splinify were run outside the repository.
  **Findings approved:** 13 drafts (8 high, 2 medium, 3 low):
  089 and 106 (103), 090 and 109 (104), 107 (105), 096 and 111 (106), 103 and
  138 (107), 130 (108), 104 and 143 (109), 117 (110). **New:** 24 (15 high, 4 medium, 5 low): 223
  (103), 224 to 227 (104), 228 and 229 (105), 230 and 231 (106), 232 to 234 (107), 235 (108), 236
  to 241 (109), 242 to 246 (110). Of the 15 graded high, 228, 229, 230, 235 and 236
  are so only for very large or very small numbers. **Gap total 866.1 to 932.6:**
  `trapezoid` +12, `interp1d` +12, `gaussian_kde` +11, `RectBivariateSpline` +6,
  `simpson` +5, `NearestNDInterpolator` +5, `griddata` +5,
  `linear_sum_assignment` +2.5, `InterpolatedUnivariateSpline` +2.5, `interpn` +2,
  `make_interp_spline` +2, `CloughTocher2DInterpolator`
  +1.5. It rose because full datasets found faults that spot checks had passed,
  not because a crate got worse; 34.0 of the 66.5 come from extreme numbers
  alone. **Verdicts:** 28 rows have one from a dataset: 23 gaps with next step
  `fix (verified)`, 2 partial matches that pass (`BPoly`,
  `LinearConstraint`) and 3 rows without a gap (`splev`, `BSpline`,
  `LinearNDInterpolator`). **Of the 23 gaps, 3 have another crate here that is
  right at every dataset point:**
  - quad-rs: `quad` (finite ranges);
  - scirs2-interpolate: `CubicSpline`;
  - xsf: `boxcox` (lambda given).

  Right for a part of the row: anofox-statistics `rank` (average ranks),
  scirs2-stats `KDE2D` (`gaussian_kde` in two dimensions), ndarray-interp
  `Linear` (linear `interp1d`), and scirs2-interpolate inside the data for
  `interp1d`, `PchipInterpolator`, `interpn`, `InterpolatedUnivariateSpline` and
  `make_interp_spline` and for linear `griddata`. For the
  other rows `docs/gap-map.md`, "Part 110", says which crate to use and what to
  watch. **Not covered, and why** (the full list is there too): smoothed
  curves between the data points (question 14); `cumulative_trapezoid`, `norm.expect` and
  `chi2.expect` (no crate); everything whose result depends on where a search
  stops: the estimated Box-Cox lambda, cubic `griddata`, linear programs near a
  solver's own accuracy (part 116); quadratic `interp1d` with x far from 0
  (question 11); inputs with several right answers, options that no crate has,
  and NaN or infinite data. Nothing went to any other project; no patch was
  written in this milestone.

- **Milestone 12, signal fixes** (parts 111 to 117; patches held in `fixes/`,
  nothing upstream):
  - **Part 111** (this PR): the sci-rs patch. `fixes/sci-rs/` (one patch against
    0.4.1) and the new fix crate `crates/sci-rs-fix`, checked in
    `crates/check-sci-rs/src/fix.rs` on the existing datasets. **Fixed in
    full:** 145 (`resample`: 110 of 189 points failed, now none), 126
    (`lfilter_zi_dyn`, and `companion_dyn`, which wrote out of bounds itself:
    2 of 12, now none) and 095 (`butter_dyn`, `iirfilter_dyn`: 74 of 112, now
    none); worst error 3.8e-15 at a tolerance of 1e-13. **144**
    (`sosfiltfilt_dyn` panics on a short signal, 2 of 17 points) needed a change
    of the public API, question 16, and followed in a second pull request (below). **Off the grid:** 4,000
    resamplings (seed 11101) and 4,000 designs (11102) against SciPy, 3,000
    filters (11103) against exact fractions: none wrong (the release: 2,659,
    2,526 and 278), and the release's bits wherever it was right. sci-rs's own
    tests pass with the patch (58, of them 5 new); one changed,
    `can_resample_like_scipy`, which was marked as expected to fail because
    of 145. **What users notice:** shorter b and a, other values from
    `resample`; see `fixes/README.md`. The guardrail for fixes takes a lock
    file and features for the patched crate's tests, because sci-rs ships no
    `Cargo.lock`. No new finding, no dataset, tolerance or gap changed (total
    932.6 with part 107: the gap map scores published crates). Not covered: `zscore` (106),
    which is in no part yet; filter types other than Butterworth (sci-rs has
    none); inputs as `f32`. **A lead, not taken up:** `scripts/relax_pins.py`
    skips pins written as `name = { version = "=x.y.z", ... }`, 11 lines in 9
    check crates (sci-rs, statrs and four scirs2 crates among them), and a fix
    crate's exact pin holds sci-rs and statrs back as well, so the weekly job
    does not try new releases of these. Nothing went to any other project;
    next finding number still 247.
  - **Part 111, finding 144** ([PR #139](https://github.com/traderhall757-arch/rust-sci-verify/pull/139), merged, after the owner's answer to question 16): the
    sci-rs patch adds `try_sosfiltfilt_dyn`, which returns an error for a signal not
    longer than the padding: right at all 17 points of `sosfiltfilt` and on 4,000
    random filters and signals (seed 11104). `sosfiltfilt_dyn` keeps its signature,
    still panics at its 2 points (expected failures under 144 in the fix crate
    too) and says so in its documentation. sci-rs's own suite passes with the patch (60
    unit tests, 7 of them new). No gap changes (total 932.6). Nothing went to any other project.
  - **Part 112** ([PR #137](https://github.com/traderhall757-arch/rust-sci-verify/pull/137), merged): the first part of the scirs2-signal patch.
    `fixes/scirs2-signal/` (one patch against 0.6.6) and the new fix crate
    `crates/scirs2-signal-fix`, whose files have the paths of the upstream files so
    that parts 113 and 114 can add theirs; checked in
    `crates/check-scirs2-signal/src/fix.rs`. **Fixed in full:** 091 (`hilbert`: 104 of
    157 points failed, now none), 092 (`get_window`: 196 of 486, now none) and 127
    (`detrend`: its long signal was 1.70 times the allowance off, now less than 0.01;
    the 274 points passed before and pass now); worst error 1.0e-15 at a tolerance of
    1e-13. 091 is fixed in scirs2-signal, by giving the FFT its length, not in scirs2-fft, whose
    default length caused it. **New finding 247** (high, approved, fixed too): the crate has a
    second Kaiser window, `window::kaiser`, which is 0 at both ends (26 of 27
    points, now none). **Off the grid** (seeds 11201 to 11205, 24701): 1,513
    signals for `hilbert` against SciPy, 1,899 windows at fixed lengths up to 2,048 and 2,000 random
    Kaiser and Tukey windows against mpmath, 630 signals up to 1,000,000 samples for
    `detrend` against exact fractions: none wrong (the release: 1,466, 1,625, 2,000
    and 11). scirs2-signal's own unit tests pass (1,849, of them 12
    new, none changed). **A choice made here:** `get_window("lanczos")` gives SciPy's Lanczos
    window through a new function, `sinc_window`, and `lanczos(m, a, sym)` stays the
    interpolation kernel that its parameter describes. **What users notice:** see
    `fixes/README.md`. The guardrail for fixes compares items by file, because two upstream files have a
    `kaiser`, and can run a part of the upstream tests (`test_targets`). No dataset, tolerance or
    gap changed (total 932.6). **Leads, not taken up:** `kaiser_bessel_derived` is wrong (finding
    247, "Notes"); `periodogram`, `welch` and `stft` in `spectral/legacy.rs` have their own copy of
    the old `detrend`; 16 other files call the FFT without a length as `hilbert` did; six other copies of
    the coarse I0 remain (finding 092, "Fix"); the weekly job's lead above now holds for scirs2-signal
    too, through the fix crate's exact pins. `docs/roadmap.md` has Milestones 14 and 15 now (owner,
    2026-12-24). Nothing went to any other project; next finding number 248, next question 17.
  - **Part 113** ([PR #138](https://github.com/traderhall757-arch/rust-sci-verify/pull/138)): `savgol_filter` and `resample_poly` in the scirs2-signal patch, which
    stays one patch (its file has a new name). **Fixed in full:** 099 (`savgol_filter`: 60 of 70
    points failed, now none, worst 5.3e-16) and 146 (`resample_poly`: 222 of 319, now none, worst
    1.1e-16). The weights of `savgol_coeffs` come from orthonormal polynomials (Forsythe 1957;
    Brubeck, Nakatsukasa and Trefethen 2021) for every window, order, derivative, spacing and
    position. **New finding 248** (high, approved, fixed too): `resample_poly` never takes a
    cutoff below 0.01, so its filter is wrong for factors above 100 (above 90 with its default), such
    as 44,100 to 48,000 Hz. No dataset holds such a factor (their pairs go up to 5); a test in
    `crates/check-scirs2-signal/src/fix.rs` shows the release wrong and the fix right.
    **Off the grid** (seeds 11301 to 11307, 24801): 1,800 signals for `savgol_filter` against exact
    fractions, 300 sets of weights, 1,020 signals for `resample_poly` against mpmath and 798
    against SciPy: none wrong (the release: 1,339, 288, 703 and 610). scirs2-signal's own unit tests
    pass (1,855, of them 6 new in this part, none changed). **What users notice:** see
    `fixes/README.md`. No dataset, tolerance or gap changed (total 932.6). Not covered: even windows,
    which the crate refuses and SciPy allows. **Leads, not taken up:** the crate's second Savitzky-Golay
    filter, `parallel_filtering_v2::parallel_savgol_filter`, gives its result half a window late (finding
    099, "Notes"); the default filter of `resample_poly` is too short for strong downsampling (finding 146,
    "Notes"). Nothing went to any other project; next finding number 249, next question 17.
  - **Part 114** ([PR #140](https://github.com/traderhall757-arch/rust-sci-verify/pull/140)): filter design and polynomial roots in the scirs2-signal patch, which stays
    one patch (its file has a new name). **Fixed in full:** 114 (`frequency_response`: 10 of 16 points failed),
    123 (`cheby2`: 144 of 144), 124 (`firwin`: 138 of 204) and 125 (`tf_to_zpk`: 31 of 41), now none, worst
    8.5e-16. Finding 123's open question is answered: its bandpass and bandstop filters are wrong too (all 24
    points of the new dataset `cheby2_band`). **New findings, all high and approved:** 249
    (`check_filter_stability` calls 458 of 1,374 random unstable filters stable, and `find_poles_zeros` and
    `minimum_phase` lose roots: a second copy of the root finder), 250 (`cheby1`, wrong at all 48 points of its
    new dataset) and 251 (`butter_bandpass_bandstop`, wrong at all 32 band designs of `butter`, often unstable)
    are fixed in the patch, because they share the code of the four; **252** (`bessel`: a gain far from 1
    at every order, wrong poles at orders 3, 7, 8 and from 9) is **not fixed**. All filter types now go through one
    function, and all roots come from one: the eigenvalues of the companion matrix (Parlett and Reinsch 1969;
    Francis 1961 and 1962), refined where that is safe (Adams 1967). **Off the grid** (seeds 11401 to 11405,
    24901, 24902, 25001, 25002, 25101): 8,100 random filters and designs against mpmath, none wrong (the release: 7,073).
    scirs2-signal's own unit tests pass (1,868, of them 13 new in this part, none changed). **What users
    notice:** see `fixes/README.md`; among others, `firwin` refuses a highpass filter of even length, as SciPy does. No
    existing dataset, tolerance or gap changed (total 932.6). `docs/roadmap.md` has parts 143 to 145 now (owner, 2026-12-24). **Leads, not taken
    up:** `ellip` of an even order has the gain 1 at frequency 0, SciPy's the lower end of the ripple (meant so, by its
    source; finding 252, "Notes"); at least seven other root finders in the crate (finding 249, "Notes"); `group_delay`
    differences two phases, which can jump (finding 114, "Fix"). Nothing went to any other project; next finding number 253, next question 17.
  - **Part 115** ([PR #141](https://github.com/traderhall757-arch/rust-sci-verify/pull/141)): patches for five smaller signal
    crates, each with its fix crate (`crates/<crate>-fix`), checked in `fix.rs` of the crate's check crate. **Fixed in full:** 093
    (find_peaks: 7 of 36 points of `find_peaks` and 7 of 27 of `argrelmax` failed), 129 (windowfunctions: 2 of 39), 097 (butterworth: 12
    of 40 of `lfilter_butter` and 1 of 64 of `filtfilt`), 094 (welch-sde: 24 of 24) and 128 (scirs2-stats `periodogram`: 120 of 255), now
    none, worst 1.9e-15. **More of the same faults, fixed with them** and written into those findings: all windows of windowfunctions
    but the rectangular one have 129's fault; scirs2-stats's `welch`, `bartlett` and `cross_spectral_density` have 128's; welch-sde's
    `PowerSpectrum` has 094's, and an overlap that rounds to a whole segment panics; butterworth's `forward` panics on no data. No new
    finding number. **Off the grid** (seeds 11501 to 11505): 6,000 series for find_peaks, 8,822 windows, 3,000 filters, 3,000 Welch
    estimates and 1,500 pairs of signals against SciPy: none wrong (the releases: 1,702, 19, 802, 3,000 and 759), and
    the releases' bits wherever they were right. The upstream unit tests pass, none changed (20 new).
    **A choice made here:** find_peaks's `with_min_difference` keeps its meaning, the difference at the edges of a plateau, because an
    upstream test asks for it; SciPy's `threshold` is a new method, `with_min_threshold` (and `with_max_threshold`). So the old method
    still differs from SciPy at one point, an expected failure under 093 in the fix crate. **What users notice:** see
    `fixes/README.md`. **For parts 129 and 130:** `fixes/scirs2-stats/` holds one patch, and the files of `crates/scirs2-stats-fix` have the
    paths of the upstream files; add to both. The new fix crates have no exact pins, so they do not hold back
    the weekly job (part 144). The guardrail for fixes also compares `enum` items and methods of impl blocks with a where
    clause, and can leave a dev-dependency out of the upstream test run (welch-sde's chart crate, which needs system font
    libraries). **Mutation testing:** the first CI run left 26 of 816 testable mutants (96.8% caught), none of which a test can
    fail: equal values at a boundary, a Tukey branch that never runs, a factor of 1, and three endless loops. They are excluded with
    reasons. No dataset, tolerance or gap changed (total 932.6). `bessel` (finding 252) joined part 143 in the roadmap. **Leads, not taken up:** the
    length that windowfunctions's iterator reports is wrong after its first value (finding 129, "Notes"); one of welch-sde's own
    documentation tests aborts on Rust 1.97, before and after the patch, because of a chart crate. Nothing went to
    any other project; next finding number 253, next question 17.
  - **Part 143** ([PR #142](https://github.com/traderhall757-arch/rust-sci-verify/pull/142)): what was left of scirs2-signal, in the same
    patch (its file has a new name). **Fixed in full:** 252 (`bessel` and its band filters: all 40 points of the new dataset `bessel`
    failed, now none, worst 9.8e-15). **New findings, all high, approved and fixed too:** 253 (`kaiser_bessel_derived`, wrong at all 32
    points of its new dataset), 254 (`periodogram`, `welch`, `stft` and `spectrogram`, wrong at all 245 points of the datasets
    `periodogram` and `welch` that they can take), 255 (`parallel_savgol_filter`, half a window late, 8 of 8) and 256 (`resample_poly`
    takes `up` samples for each of the documented zero crossings and not max(up, down), so when downsampling by 16 it lets through 57% of a
    tone that the new rate cannot hold). **Finding 254 is more than the card said:** the old copy of `detrend` is the smallest of its faults. The
    densities are 2 n times too small, the Nyquist bin is missing, power is at the wrong frequency for every length that is
    not a power of two (091's cause), the times of `stft` are half a segment late, and
    `sysid::estimate_frequency_response` panics for every even segment length, because it reads the missing bin. All of it is fixed, since the
    three functions would have stayed wrong at every point otherwise. **Off the grid** (seeds 14301 to 14308): 550 windows, 2,000 filters, 4,500 spectra, 24 long
    signals, 600 smoothed and 1,000 resampled signals and 300 frequency responses against mpmath, exact fractions or SciPy: the fix is
    wrong at one, a window with beta 624 whose error of 1.25e-13 SciPy has too (the release: 550, 2,000, 4,500, 5, 536,
    920 and 300). scirs2-signal's own unit tests pass (1,880, of them 12 new in this part, none
    changed but one of this patch's own). **Choices made here:** the spectral windows stay symmetric and `stft` unscaled, which are conventions;
    `kaiser_bessel_derived` refuses odd lengths and the periodic form, as SciPy does; the patch's changes to `estimate_frequency_response` have no
    copy in the fix crate and are tested by a unit test in the patch and the random check. **What users notice:** see `fixes/README.md`; most of all, densities
    are other numbers, so thresholds on them need new values. **Mutation testing:** the first
    CI run left 3 of 167 testable mutants (98.2% caught), all in steps that could not change a result; the patch is simpler without those
    steps, so nothing had to be excluded. No existing dataset, tolerance or gap changed (total 932.6). **Leads, not taken
    up:** 15 other files still call the FFT without a length (finding 091); the private `kaiser_bessel_derived` of
    `window::applications::filter_design` (finding 253, "Notes"); `get_window_simd_ultra` returns NaN for one sample (finding 254, "Notes"); `ellip` and the
    root finders of part 114. Nothing went to any other project; next finding number 257, next question 17.
  - **Part 144** ([PR #143](https://github.com/traderhall757-arch/rust-sci-verify/pull/143)): the weekly job tries the newest
    release of all 31 checked crates. **What was skipped:** good_lp, numeris, sci-rs, scirs2-integrate, scirs2-interpolate,
    scirs2-signal, scirs2-special, scirs2-stats and statrs, 9 crates in 10 check crates. `scripts/relax_pins.py` read only `name = "=x.y.z"`,
    not `name = { version = "=x.y.z", ... }`, and the exact pins of three fix crates (sci-rs, scirs2-signal, statrs) and of
    scirs2-core held theirs back as well. **Now:** it loosens every way a pin is written, in the fix crates too, sets helper crates such as
    nalgebra to the version the checked crate uses, and compares each crate with the newest release on crates.io, so one that
    Cargo holds back is reported. `scripts/weekly_test.py` (new) leaves out what does not build, names it with its compiler error and checks the rest;
    before, one crate that did not build hid the results of all the others. `scripts/weekly_compare.py` now also compares every row of a function that has
    several datasets (only the last one counted before) and names a crate without a report. A test in the `guardrails` job fails if a
    checked crate would be skipped (`docs/guardrails.md`, "Weekly job"). **Shown to work** in throwaway clones: with the release before the
    last one committed for those 9 crates, the old script stayed on it for all 9 and the new one took the last one for all 9; with two crates broken on purpose, the job
    named them and checked the others. The committed pins, `Cargo.lock` and data did not change.
    **Today's run (2026-12-25), all crates built:** two crates have a newer release than the committed one.
    quad-rs 0.7.0 (committed 0.5.0): every verdict the same. xsf 0.8.0 (committed 0.7.0): 456 expected failures are
    right now, all of findings 134 (`inv_boxcox`), 140 (`wofz`), 141 (`polygamma`, high) and 152 (subnormal `gammainc` and relatives) and 15
    points of 219 (`fdtri`); 22 points of `binom` are newly counted wrong, which is question 17 below. The other 29 reports are identical, byte for byte.
    All 287 datasets, rebuilt with NumPy 2.5.5 (committed: 2.5.4; SciPy and mpmath have no newer release), have the same values. No crate is held back.
    **Leads, not taken up:** the weekly full mutation run (`mutants-full`) was cancelled at its limit of 120 minutes on 2026-12-15 and
    2026-12-21, so there has been no weekly score since 2026-12-07 (it took 13 minutes then); and adopting both releases in a pull request of its own. `polygamma`, `inv_boxcox` and `wofz` are rows of the gap
    map scored on xsf 0.7.0 (18.0 of 932.6 together). No finding, dataset, tolerance or gap changed (total 932.6). Nothing went
    to any other project; next finding number 257, next question 18.
  - **Part 145** ([PR #144](https://github.com/traderhall757-arch/rust-sci-verify/pull/144)): `zscore` in the sci-rs patch, which stays one patch (its file
    has a new name). **Fixed in full:** 106 (21 of 65 points of `zscore` and 40 of 69 of `zscore_offset` failed, now none, worst 1.9e-16; SciPy fails 48
    of them). **The same fault in four more functions**, fixed with it and written into finding 106: `mean`, `variance`, `stdev` and `autocorr`,
    which had the code that `zscore` uses. Values are scaled by a power of 2, sums are compensated (Kahan 1965), and what a rounded mean lacks is taken off the
    deviations (Chan, Golub and LeVeque 1983). **Off the grid** (seeds 14501 to 14514): 21,836 samples against exact integer arithmetic, ordinary, far from 0, of every
    size, constant, nearly constant, with an outlier and long: `zscore`, `variance`, `stdev` and `autocorr` wrong at none (the release: 8,791, 4,589, 6,031 and
    6,801), `mean` at one whose sum overflows (248). Ordinary data did not get worse: worst error 3.0e-16, before 1.8e-14. 4,000 samples in single precision: none wrong. sci-rs's own
    suite passes with the patch (66 unit tests, 6 of them new in this part, none changed). **How `stdev`, `variance` and `mean` are checked:** no dataset holds them, so
    `crates/check-sci-rs/src/fix.rs` judges the scores that follow from them against `zscore` and `zscore_offset`; `autocorr` has no copy in the fix crate and is tested by
    unit tests in the patch and the random check. **What users notice:** see `fixes/README.md`; constant data give NaN, and the four functions that need deviations take 4 to 8
    times as long (about 10 ns more per value). No finding number used, no dataset, tolerance or gap changed (total 932.6). **Leads, not taken up** (finding 106, "Fix"): `mean`
    overflows where a plain sum does; `rmssd`, `rms_fast32` and `autocorr_fast32` square without a scale; `median` of an even number of values near the largest
    double overflows. `docs/roadmap.md` has part 146 now (owner, 2026-12-25). Nothing went to any other project; next finding number 257, next question 18.
  - **Part 116** ([PR #145](https://github.com/traderhall757-arch/rust-sci-verify/pull/145)): the proposal of judging rules for solvers and random draws, `docs/solver-random-rule-proposal.md`. **It adopts nothing:**
    seven decisions wait for the owner (questions 18 to 24 below), and no convention, dataset, tolerance, verdict or gap score changed (total 932.6). **Tried with real numbers**, in scratch
    programs that the proposal describes and that are not committed: ten differential equations with 15 methods, seven functions with ten minimizers, seven root problems, four curve fits, the
    samplers of statrs and rand_distr with up to 10 million draws, the Box-Cox lambda, cubic `griddata` and small linear programs, against mpmath, with SciPy and ten crates (scirs2-integrate, scirs2-interpolate,
    numeris, statrs, rand_distr, good_lp, u-numflow, argmin, levenberg-marquardt, roots). **What decided the suggestions:** a fixed multiple of the requested accuracy blames sound
    differential equation solvers in 49 of 240 runs, the same multiple carried forward by the equation in 2; a fixed distance of 1e-6 blames sound minimizers 15 times in 61, the distance that the request allows never; a limit of 1 in 100 blamed two sound
    samplers, 1 in a million none, and with 10 million draws it still finds a spread 0.5% too wide every time. **Leads for parts 136 to 140** (no findings, the list is in the proposal): numeris `brent` and roots `find_root_brent` stop on small function
    values far from the root, numeris `minimize_bfgs` runs out of steps on a long valley, cubic `griddata` of scirs2-interpolate loses digits when the heights are small, exactly as SciPy does. **CI:** the harness's own test `time_limit_counts_from_the_start_of_each_call` failed once, because it started its clock after the thread it times
    (499.85 ms measured for a limit of 500); it now starts the clock first, with the same limits. Nothing went to any other project; next finding number 257, next question 25.

  - **Part 146** ([PR #146](https://github.com/traderhall757-arch/rust-sci-verify/pull/146)): what was left of finding 091 in the scirs2-signal patch, which stays one patch. **15 other files call a transform without a
    length, but only two give a user wrong results for it:** `wiener` (`wiener_filter`, `wiener_filter_freq`, `iterative_wiener_filter`, `spectral_subtraction`, `psd_wiener_filter`) and `time_frequency`
    (`instantaneous_amplitude`, `instantaneous_frequency` and five Wigner-Ville distributions), at every length that is not a power of two. A third, `cqt`, does so only with a kernel made by hand. Nine files call `rfft`, which takes the
    signal's own length, and three pass powers of two or have the call in code that no public function reaches; finding 091, "The other files", has the reason for each. All that reaches a user is fixed. **Two datasets:** `envelope`
    (104 points, the release wrong at 80) and `wiener_spectrum` (110 points for three functions, wrong at 162 of 275); the fix is right at all. **Off the grid** (seeds 14601 to 14603): 10,600 signals and windows against SciPy or the
    definition on NumPy's transforms: the release wrong at 8,647 of 10,000 signals and at all 600 windows, the fix at none, and nothing that was right got worse. scirs2-signal's own unit tests pass (1,889, of them 9 new, none changed). **Two small
    faults fixed with it:** the second `kaiser_bessel_derived` (finding 253, "Notes") and the NaN of `get_window_simd_ultra` for one sample (finding 254, "Notes"). **Four new findings in the same files, all high and
    approved:** 257 (the Wigner-Ville distributions report twice the frequency; fixed here, one formula) and three **not fixed**, because each needs a choice of definition or method: 258 (the Wiener filter and
    spectral subtraction leave more than 99% of the noise), 259 (`reassigned_spectrogram` moves a tone of 20.5 Hz to -47 Hz) and 260 (`bicoherence` is up to 2.5e8 instead of at most 1). They have no part yet. **Not in the fix crate:**
    the changes to the five distributions, `cqt`, `filter_design` and `get_window_simd_ultra`, which unit tests in the patch and the random checks cover. **What users notice:** see `fixes/README.md`. **Mutation testing:** the first CI run left 8 of 143 testable mutants
    (94.4% caught): two showed a gap in the tests, now closed, four are gone because the patch is simpler, and two that change nothing are excluded with a reason. **Leads, not taken up:** `cohens_class` with
    `kernel_wigner_ville` is not `wigner_ville`, and the kernel of `choi_williams` (finding 257, "Notes"). The answer to question 17 is recorded below, and `docs/roadmap.md` has parts 147 and 148 (owner,
    2026-12-25). No existing dataset, tolerance or gap changed (total 932.6). Nothing went to any other project; next finding number 261, next question 25.

  - **Part 147** ([PR #147](https://github.com/traderhall757-arch/rust-sci-verify/pull/147)): the answer to question 17, then the checks moved to two new releases. **The `binom` rule:** at a negative
    whole n and whole k of 0 or more the value counts (DLMF 1.2.6), so 22 points of `binom` lost the tag `pole`; the other 22 with a negative whole n keep it. SciPy 1.18.1 and xsf 0.7.0 are NaN at all 22 and count as wrong there,
    xsf 0.8.0 is right at all. No other crate is affected: statrs, scirs2-special and num-integer take unsigned whole numbers.
    **xsf 0.7.0 to 0.8.0:** 456 expected failures are right now. Fixed upstream, the first findings with that status: 134 (`inv_boxcox`), 140 (`wofz`), 141 (`polygamma`, high) and 152 (subnormal `gammainc`
    and relatives); 219 (`fdtri`) at 15 of its 17 points and 151 (`hyp2f1`) for part of z < -1, off the dataset. Not fixed, with the same digits: 085, 087 (71 points), 116, 135, 147, 220. No point that was right is wrong now.
    **quad-rs 0.5.0 to 0.7.0:** every verdict the same; 242 stays, now with jumps as well as kinks (4% of random jumps lose more than asked for, up to 1.2e-3; SciPy more). **Off the grid** (seeds 14700 to 14761, 14710 to 14721): both xsf releases on 3,000 random points
    near the grid for each of 62 pairs of function and dataset, with mpmath where they differ: nothing got worse. Five larger scans of what is fixed (16,042 points): 0.8.0 wrong at none. 38,000 integrals: the two quad-rs releases are wrong at the same ones.
    **Gap total 932.6 to 914.6:** `polygamma` (12.0), `inv_boxcox` (3.0) and `wofz` (3.0) are closed, the first rows that a crate's own release has closed. No tolerance changed and no new finding. **Leads, not taken up** (`docs/gap-map.md`, "Part 147"): neither release has
    one of the 3 missing functions; xsf 0.8.0 adds exact null distributions for `mannwhitneyu`, `kendalltau` and the two-sample Kolmogorov-Smirnov test. Nothing went to any other project; next finding number 261, next question 25.
  - **Part 148** ([PR #148](https://github.com/traderhall757-arch/rust-sci-verify/pull/148)): the weekly mutation run on all code finishes again. **Why it ran out of time:** it had 363 mutants on 2026-12-07 and
    4,434 on 2026-12-15 and 2026-12-21 (7,977 on 2026-12-25), nearly all in the fix crates, still in one job. And every mutant ran the tests of the whole workspace in alphabetical order, so a mutant in statrs-fix met `check-statrs` first,
    which cannot see that crate and needs over 5 minutes: it was stopped after 20 s and counted as not caught. Of the 160 mutants counted that way before the job was cut off on 2026-12-15, 118 were in statrs-fix. **Now**
    (`scripts/weekly_mutants.py`; `docs/guardrails.md`, "Weekly full run"): one job lists the mutants, up to 15 at a time try up to 400 each, and one puts the results together. A mutant gets every test that links its code, `check-statrs`
    included where it does, last and with enough time. A shard first runs those tests on the unchanged code, which cargo-mutants does only for the mutated package's own. A shard that fails or is cut off, or a mutant with no result, makes the run fail
    with no score (seen on a run cancelled part way). **First full run:** 7,977 mutants, 5,975 of 5,991 testable ones caught (99.7%), 16 missed, none timed out, in 47 minutes. **The 16:** two have a test now, `ln_gamma` of puruspe-fix (stays within 1 ulp, but is
    correctly rounded at 461 instead of 647 of 714 points) and `beta_reg` of statrs-fix near the smallest double (6e-6 off). Eight were excluded already, by entries whose line or function name had moved. Six are in the stopping test of
    `invbetai`, whose result is as accurate with them (random points against mpmath). A new step in the pull-request job fails when an exclusion fits no mutant any more; ten others were for mutants that cargo-mutants does not make, and are gone. **Final version, in full:** 7,963 mutants, all 5,977 testable ones caught (100.0%), none timed out, in 62 minutes.
    **Minutes:** 599 in 27 jobs, the longest 49 of its 120; before, the run took 120 without finishing. GitHub bills none of them: the repository is public, and its record of these runs says 0. No crate, dataset, tolerance or gap changed (total 914.6).
    **Leads, not taken up:** a mutant that replaces a whole function body leaves its arguments unused, which our lint settings turn into a compile error, so it counts as "does not compile" and is never tried (1,986 of the 7,977
    do not compile, for this and other reasons; not counted apart). cargo-mutants has `--cap-lints` for this, for the weekly and the pull-request job. Nothing went to any other project; next finding number 261, next question 25.
  - **Part 117** ([PR #149](https://github.com/traderhall757-arch/rust-sci-verify/pull/149)): the wrap-up. **Leftovers fixed** in the held patches, which keep their names: sci-rs `rmssd` and `median` at extreme sizes (finding 106, "Fix") and
    the length that windowfunctions's iterator reports (finding 129, "Fix"). **Two new findings, both high, approved and fixed too,** found by checking two leads: 261 (sci-rs `autocorr_fast32` loses up to three products at three lags in four: 6 instead of
    10 for lag 0 of -2, -1, 0, 1, 2) and 262 (scirs2-signal `group_delay` is 3.14 million samples off where the phase wraps, for example at pi / 2 for a delay of 2 samples; the patch had left this in). None of the four has a dataset or a copy in the fix
    crates; unit tests in the patches cover them, `len` has a copy. **Off the grid** (seeds 11701 to 11703 and 11705): `median` wrong at 1,714 of 6,000 samples in the release, `rmssd` at 2,033 of 6,000, `autocorr_fast32` at 17,964 of 23,600 lags,
    `group_delay` at 894 of 68,641 frequencies; the fixes at none. The upstream suites pass (sci-rs 69 unit tests, scirs2-signal 1,890, windowfunctions 23).
    **A test that failed by chance:** `test_pareto_rvs` runs in the `guardrails` job, where `scripts/check_fixes.py` runs scirs2-stats's own unit tests on the patched crate. It asks that the mean of 1,000 unseeded draws is
    within 0.2, which a right generator misses about once in 7,400 runs (108 of 800,000 simulated), and it did on `main` on 2026-12-25. The upstream tests get fixed seeds now, from a small library in front of `getrandom`
    (`docs/guardrails.md`, "Random numbers in the upstream tests"): the same tests with the same limits, and the same numbers in every run. **Checked against each other:** 262 findings, 40 reports, the gap map and the roadmap. Corrected: a link to
    finding 034 in puruspe-fix, the list of the crate's copies of I0 in finding 092, and `README.md`, which listed 3 of the 31 crates and said that the owner merges. All nine patches apply to the release that they name, and each is still the
    newest on crates.io. No dataset, tolerance, convention or gap changed (total 914.6). A second pull request, [#150](https://github.com/traderhall757-arch/rust-sci-verify/pull/150), records the owner's answers to questions 18 to 26, which came
    just after the first was merged. Nothing went to any other project; next finding number 263, next question 27.

  - **Part 149** ([PR #151](https://github.com/traderhall757-arch/rust-sci-verify/pull/151), question 26): the mutants that our own lints kept from compiling are tried now, in the weekly run and in the `mutants` job of a pull request
    (`cap_lints = true` in `.cargo/mutants.toml`: lints are warnings in the builds of mutants, and errors everywhere else as before). **Count:** of 7,967 mutants 881 don't compile, before 1,986 of 7,963, and none of the 881 because of a lint; the
    weekly summary now lists the reasons. They are type errors in what cargo-mutants puts in: values that a type does not have (E0277, E0599, E0271, 802 of them), and operators or arguments that do not fit. **First full run with the setting:** 7,086
    tried (5,977 before), 7,078 caught (99.9%), 8 missed, none timed out. No mutant of the harness, `integrands`, sci-rs-fix, scirs2-signal-fix, scirs2-stats-fix, butterworth-fix, find-peaks-fix or windowfunctions-fix was missed.
    **One real gap:** no test called `PowerSpectrum::builder` of welch-sde-fix, so it could have ignored the signal it was given; the test of the segments goes through it now and fails on that mutant. No reference check runs through it,
    so no verdict depended on it. **Seven that no test can tell apart,** excluded with the reason: the start of `invgammp` (puruspe-fix) as the constant 1, and the start of the beta quantile and the bound on it (statrs-fix) as 0, 1 and -1. A solver
    reaches the same root from any of them. Compared by hand on 200,000 points of `invgammp` and 240,000 beta and F quantiles (seeds 14901 and 14902), and against mpmath where they differ most: neither version is better. **Final version, in full:** 7,960 mutants, all 7,079
    testable ones caught (100.0%), none timed out, 881 that don't compile, in 72 minutes. **Minutes:** 676 in 27 jobs (687 in the first run, 599 in part 148), the longest 63 of its 120 (sci-rs-fix, 49 in the first run; `scripts/weekly_mutants.py` says when to make the shards smaller). GitHub bills none of them.
    **Lead, not taken up:** cargo-mutants knows `Result` by its name only, so for the 50 functions of scirs2-signal-fix and scirs2-stats-fix that return `SignalResult` or `StatsResult` nothing that it puts in for the whole body compiles, and they are
    not tried empty (their operators are). The coverage report shows that the tests call every one of them. No crate, dataset, tolerance or gap changed (total 914.6). Nothing went to any other project; next finding number 263, next question 27.

  **Milestone 12 in sum** (parts 111 to 117 and 143 to 148, PRs #136 to #149; two of them for part 111):
  seven new held patches with their fix crates, for sci-rs, scirs2-signal, find_peaks, windowfunctions, butterworth, welch-sde and scirs2-stats. With
  the puruspe and statrs patches there are nine; none is sent (rule 8). **What was fixed,** as reference points that the release gets wrong and
  the patch gets right:

  | Crate | Wrong before | Wrong now | Functions |
  |---|---|---|---|
  | scirs2-signal 0.6.6 | 1,633 | 0 | `hilbert`, windows, `savgol_filter`, `resample_poly`, all filter designs, `freqz`, roots, spectra, Wiener filters, envelope |
  | sci-rs 0.4.1 | 249 | 2 | `resample`, `butter`, `iirfilter`, `lfilter_zi`, `zscore`; `sosfiltfilt_dyn` still panics at 2, and the new `try_sosfiltfilt_dyn` returns an error there (answer 16) |
  | scirs2-stats 0.6.6 | 120 | 0 | `periodogram`, `welch`, `bartlett`, `cross_spectral_density` |
  | welch-sde 0.1.0 | 24 | 0 | the densities and their frequencies |
  | find_peaks 0.1.5 | 14 | 0 | `find_peaks`, `argrelmax` (the old `with_min_difference` keeps its own meaning, at 1 point) |
  | butterworth 0.1.0 | 13 | 0 | `forward`, `bidirectional_with_padding` |
  | windowfunctions 0.1.1 | 2 | 0 | symmetric windows of length 0 and 1 |
  | all | 2,055 | 2 | |

  Outside the datasets the patches also fix `detrend` on long signals, `group_delay`, the Wigner-Ville distributions, `minimum_phase`, `check_filter_stability`, `mean`, `variance`, `stdev`,
  `autocorr`, `autocorr_fast32`, `rmssd` and `median`. **New releases:** xsf 0.8.0 is right at 456 points where 0.7.0 was wrong (134, 140, 141, 152), the first findings fixed upstream, and quad-rs 0.7.0 has
  the same verdicts as 0.5.0. **New datasets:** 6 with 358 points (`cheby1`, `cheby2_band`, `bessel`, `kaiser_bessel_derived`, `envelope`, `wiener_spectrum`), and no change to an existing tolerance. One
  convention changed: `binom` at a negative whole n (question 17). **New findings:** 16, all high and approved: 247 to 260 and 262 in scirs2-signal, 261 in sci-rs. All are fixed
  in the patches but 258 to 260. **The checks themselves:** the weekly job tries the newest release of all 31 crates (part 144), the full mutation run finishes again with a score of
  100.0% of 5,977 mutants (part 148), and the upstream tests give the same answer in every run (part 117).
  **Gap total 932.6 to 914.6:** `polygamma` 12.0 to 0, `inv_boxcox` 3.0 to 0 and `wofz` 3.0 to 0, all by xsf 0.8.0; no other row moved. The patches move none, because the map scores the published crates. **If their authors took the
  seven patches of this milestone, 18 more rows would close, worth 110.5:** 17 of the signal step (103.0 of its 127.5) and `zscore` (7.5).
  **What is left, with a suggestion for each:**

  | Left open | Suggestion |
  |---|---|
  | 258 (Wiener filter, spectral subtraction), 259 (`reassigned_spectrogram`) and 260 (`bicoherence`) of scirs2-signal need a choice of definition | done in part 150 |
  | 1,986 mutants that don't compile and so are never tried, some only because of our lint settings | done in part 149: 881 are left, all with a real type error |
  | 50 functions of the scirs2 fix crates that no mutant empties, because cargo-mutants does not know their own names for `Result` (part 149) | leave it: the tests call all 50, and their operators are mutated |
  | scirs2-signal, not checked: at least seven more root finders (249), five coarse copies of I0 (092), `cohens_class` with `kernel_wigner_ville` and the kernel of `choi_williams` (257) | done in part 150: findings 324 to 331, fixed; 332 (the last two) needs a choice, question 29 |
  | exact p-value functions of xsf 0.8.0 for `mannwhitneyu` and `kendalltau`, where no crate is right at every point | done in part 120: right at every exact point |
  | quad-rs loses digits at jumps and kinks (242) | part 134, with the other small crates |
  | what part 116 saw in numeris, roots, argmin, scirs2-integrate and scirs2-interpolate | parts 136 to 140 (questions 18 to 24 are answered) |
  | sci-rs `mean` of values whose plain sum overflows, `rms_fast32` and `autocorr_fast32` beyond about 1e19 | leave it: `mean` also takes integers and so cannot scale, and the other two are meant to be fast; finding 106 says so |
  | `ellip` of even order (252) and even windows of `savgol_filter` (part 113) | leave it: a convention that its source explains, and an error instead of a wrong value |
  | a welch-sde documentation test that aborts on Rust 1.97 | leave it: a chart crate's fault, the same without the patch |

- **Milestone 13, the owner's answers of 2026-12-24** (parts 118 to 125, one at a time, each merging its own PR):
  - **Part 118** ([PR #152](https://github.com/traderhall757-arch/rust-sci-verify/pull/152)): functions next to their zeros, by the answers to questions 1 and 2, which are rules now (`docs/conventions.md`, "Next to a zero"). **Five datasets, 7,115 points, all with tolerance 1e-13:**
    `faddeeva_lower` (1,223: `wofz` below the real axis), `loggamma_complex` (2,120) and `lambertw_near` (1,910: around -1/e and 0, where `lambertw` has no points), each judged as one complex number; `polygamma_negative`
    (1,576: x <= 0, orders 2 to 200, 398 overflow, 64 poles; of its x values 120 are left out as right next to a zero, 106 of them exactly halfway between two poles); `logsumexp_near_zero` (286: log-probabilities that add up to almost 1, judged against
    the largest input). **The rule for "right next to a zero"** comes from the defining sum: (n + 3) times how much its terms cancel is above 800, which is a distance of 0.001 or less. **No point that was judged before is judged more
    loosely:** the old datasets keep their rules, and no point is in two (tested). **mpmath routes** are tested against Kummer's function, `mpmath.erfc` at 900 digits, the argument principle (the first five zeros of w), the
    equation and range of each Lambert W branch at every point, the recurrence with Stirling's series, Hurwitz zeta and direct sums.
    **Crates:** xsf 0.8.0 right at 7,091 of 7,115 (14 of `lambertw_near`, 10 of `loggamma_complex`); scirs2-special 0.6.6 wrong at 710, 66, 929, 0 and 0 of the five in the order above; puruspe 0.4.4 wrong at 360 of `faddeeva_lower` and 179 of
    `lambertw_near`; scirs2-stats 0.6.6 `logsumexp` right. SciPy 1.18.1 is wrong at 130 of `lambertw_near` and 10 of `loggamma_complex`. Lambert W and Faddeeva functions that had no check yet are now also checked on the older datasets: special `lambert_w0` and `lambert_wm1` (131 wrong),
    xsf `lambertw` (40 wrong), scirs2-special `lambert_w`, `lambert_w_real` and `faddeeva_complex` (733, 155 and 1,477 wrong).
    **Findings, all approved:** 263 (high: puruspe `lambert_w` returns W_0 for k = 1 just below the real axis up to x = 0.63, loses digits next to -1/e, NaN for tiny z), 264 (high: special `lambert_w0`, the same code as finding 063), 265 (high: scirs2-special
    `lambert_w` returns W_1 for k = -1 below the real axis next to -1/e, and stops too early), 266 (high: scirs2-special `faddeeva_complex` has few or no digits from |z| = 4, NaN from 27), 267 (low: scirs2-special `loggamma_complex` next to its zeros at 1 and 2), 268 (medium by
    answer 10: xsf `lambertw`, imaginary part 3 times too large where y / x^2 underflows), 269 (low: xsf complex `loggamma` for a subnormal imaginary part next to a pole). 061 and 062 now cover the lower half plane.
    **Off the grid** (seeds 11800 to 11810): about 48,000 points; no failure outside the ranges that the findings give, and none of xsf's `wofz`, `polygamma` or `logsumexp`. **Gap total 914.6 to 917.6:** `loggamma` 0 to 3.0 (269); no other row moved. **Left open:** branches |k| >= 2 and
    the branch cuts themselves (no rule is missing, no row asks); `polygamma` right next to its zeros, where SciPy is far off (psi^(10)(-999.5) by a factor of 3.6e17) and xsf and scirs2-special are right at the 6 points tried. The crates
    logaddexp and logsumexp are for part 120. No patch was written and nothing went to any other project; next finding number 270, next question 27.
  - **Part 119** ([PR #153](https://github.com/traderhall757-arch/rust-sci-verify/pull/153)): rubato's resampler, by the answer to question 3, which is a rule now (`docs/conventions.md`, "Resampling by a filter of the crate's own"). **The limit: 8e-8 of full scale,**
    from the documentation of rubato's filter and not from its results. rubato gives no figure in decibels, but it names the window (squared Blackman-Harris) and how the cutoff is chosen, and that fixes the filter's highest sidelobe, 7.65e-8 (-142 dB) at every length, which is also the largest error
    in its passband (computed with sine integrals, tested). **Datasets:** `resample_bandlimited` (490 points: tones under a Gaussian, inside the documented passband; 12 pairs of rates up and down, chunks of 300 and 1024, input, output or both fixed, FFT sizes odd and even, clips of 700 to 5,000 samples,
    at most 20 frames each) and `resample_length` (440 points: the number of frames, exact, every ordered pair of 11 usual rates). Second routes: the sampling theorem (the signal rebuilt from its samples alone) and the definition of the count. SciPy's column is `resample_poly` with the documented
    filter, right at every point, worst 2.8e-8. **Crate:** new `crates/check-rubato` (rubato 5.1.1, MIT OR Apache-2.0), `Fft::new` with `process_all`: 381 of 490 clips right (worst 2.6e-8, the smallest error of a wrong one 0.016) and 424 of 440 lengths.
    **Finding 098 approved** (high, 104 points): with an odd FFT size the whole clip is shifted by up to half a sample, for example in the README's case, 44100 to 48000 Hz in chunks of 1024. **New, both approved:** 270 (low, 16 points; the length part of the old draft): one frame too many for whole numbers of blocks,
    48001 for one second of 44100 to 48000 Hz; 271 (high, 5 points): with a fixed output size `process_all` can leave up to one FFT block of the clip's end unread, the last 293 samples in a quarter of all lengths from 44100 to 48000 Hz. **Off the grid** (seeds 11901 to 11904): 24,000 clips, every frame; the
    three causes explain every failure, and with the first and third corrected all are within the limit (worst 7.8e-8). **Gap total unchanged, 917.6:** `resample` and `resample_poly` are now verified wrong. **Left open:** `f32`; the other windows and block sizes of `Fft::new_custom`;
    the asynchronous resamplers (`Async`, where the loop of 271 left 3 samples unread in 1 of 596 clips tried); filters shorter than 32 or longer than 2048, for which rubato documents nothing. No patch was written (098, 270 and 271 are in no part yet; 134, the remaining smaller crates, would fit) and nothing went to any other project; next finding number 272, next question 27.
  - **Part 120** ([PR #154](https://github.com/traderhall757-arch/rust-sci-verify/pull/154)): less used crates, by the answer to question 8: only for a function where every crate checked so far is wrong on ordinary data. The list of those functions, of the crates added and of those left out, each with its
    reason, is in `docs/gap-map.md`, "Part 120". **Six crates added,** each read first, MIT or MIT/Apache-2.0, pinned to the newest release: hilbert_transform 0.1.2 (`hilbert`: right at all 157 points), idsp 0.23.1 (`freqz`: right at all 16), kendalls 1.0.0 (`kendalltau`, tau-b with xsf's normal
    distribution: right at all 149), apodize 1.0.0 (seven windows of `get_window`: 183 of 189, the 6 of length 1 wrong), savgol-rs 0.1.0 (`savgol_filter`, mode interp: all 14), statskit 0.4.0 (`wilcoxon` 10 of 30, `mannwhitneyu` 0 of 65). xsf's exact p-values are checked too: `mannwhitneyu` right at all 105 exact points, `kendalltau` at all 168.
    **Three datasets,** because the existing ones hold short samples, no exact p-values and low degrees: `kendalltau_long` (12 points, tolerance 5e-13 as `kendalltau`: up to 8,000 values, a short sample and a number of repeats), `kendalltau_exact` (168, 1e-13) and `savgol_filter_high` (21, 1e-13: windows to 101, degrees to 7; SciPy is wrong at 9). mpmath routes tested
    against the samples written out, enumeration of all orderings, and polynomials orthogonal on the window. **Findings, all approved:** 272 (high: kendalls's z overflows for samples with ties from about 2,300 values on), 273 (high: savgol-rs loses digits from degree 3 on, 6e-4 off at degree 7), 274 (medium: savgol-rs panics for a derivative
    two or more above the degree), 275 (high: statskit's normal p-values have 7 decimals, so small ones are wrong or 0), 276 (high: statskit takes values within 1e-15 as equal), 277 (medium: apodize windows of one sample), 278 (low: apodize's long triangular windows, off the grid only). 099, 100 and 172 now cover the new datasets.
    **Off the grid** (seeds 12001, 12002, 12010 to 12012, 12020 to 12023): hilbert_transform on 3,000 signals and idsp on 20,000 filters never wrong; the others only where their findings say. **Left out:** logaddexp and logsumexp (xsf is right at every point of `logsumexp`, so question 8 doesn't let them in),
    anofox-regression, incr_stats, nalgebra-mvn, iir_filters, statify, staged-sg-filter and others (a checked crate is right on ordinary data, or they compute something else), scilib (GPL). **Gap total unchanged, 917.6** (question 4). **Left open:** nothing that a crate could still fill: 20-odd rows qualify
    and have no other crate (listed there). 272 to 278 have fix parts since 2026-12-25: 151 and 152. No patch was written and nothing went to any other project; next finding number 279, next question 27.
  - **Part 121** ([PR #155](https://github.com/traderhall757-arch/rust-sci-verify/pull/155)): the held statrs patch, six special functions (question 5). **A second patch,** `fixes/statrs/0002-Fix-ln_beta-beta-binomial-logistic-logit-and-ln_gamm.patch`, on top of 0001, copied in `crates/statrs-fix` and
    checked by `check-statrs-fix` on seven more datasets. **All 770 points of the six findings pass:** `ln_beta` 340 of 666 were wrong (313 of finding 115, 27 of 150), `beta` 353 of 666 (139), `binomial` 26 of 132 (153), `logistic` 11 of 625 (084),
    `logit` 40 of 351 (142). `ln_gamma` for subnormal x (150) has no dataset of its own and is tested at three points. **Methods:** `beta` is the prefactor of the incomplete beta function at its mean (DiDonato and Morris 1992), with the rounding errors of a / (a + b) and
    a + b put back; `ln_beta` its logarithm, with a series next to a = b = 1 and Stirling's formula where B underflows; `binomial` is exact in integers below 2^53 and comes from the factors of `beta` above. No signature changes, so question 16's rule (a second function) was not needed.
    **Off the grid** (seeds 12101 to 12112, 42,100 inputs): none beyond the datasets' tolerances. Worst errors: `beta` 7.1e-15, `ln_beta` 6.7e-14 where |ln B| is at least 0.002 and 4.7e-15 absolute closer to 0, `binomial` 2.3e-15, `logistic` 1.7e-16, `logit` 3.0e-16, `ln_gamma` 3.7e-16, `beta_inc` 1.6e-13.
    **What else changed in statrs:** all 178,956 points of `check-statrs` were run on statrs with 0001 and with both patches. Besides the six functions only the hypergeometric pmf and the Kolmogorov-Smirnov tests move, for the better. `Hypergeometric::pmf` (052) divides three binomial coefficients: 28 of its 216 wrong
    points pass now; it needed one line of its own (0 above the support), or a point that was right by luck would have become NaN. 4 points at N = 1e18 that gave 1 give NaN, wrong before and after. 3 property points now fail in that run (the running sum of the pmf against the cdf, N = 10,000): the sums are exact now and the cdf (052) is
    7.7e-12 off, where the errors of both used to agree. **Speed:** `beta` 126 ns instead of 64, `ln_beta` 81 instead of 56, `binomial` 10 instead of 20 at n = 20 and at most 5 times slower, 99 ns, at n = 170. **For parts 122 and 123:** patches are made in a copy of statrs 0.19.1 with 0001 and 0002 applied, as a commit of its own on top (0003 for part 122); 123 merges them into one.
    `beta::beta_factors(a, b)` gives B(a, b) as two factors that do not underflow, and `beta::beta_power_terms(a, b, x, y)` gives x^a y^b / B(a, b): the beta density is that divided by x (1 - x), and Student's t and F densities can be written with it; the gamma density has `gamma::gamma_power_terms(a, x)` / x. New items stand at the end of
    `beta.rs` and `gamma.rs` in the fix crate, so that the line numbers in `.cargo/mutants.toml` stay. **Left open:** `ln_binomial` and `multinomial` have the cancellation of 153 and are in no finding; the hypergeometric cdf, sf and `ln_pmf` go through `ln_binomial` (052, for part 127); `ln_gamma` at its poles and next to 1 and 2 (030). Held:
    nothing went to any other project. The gap total stays 917.6, because the scores judge published crates. Mutation testing caught all 249 mutants, with no new exclusion. No new finding; next finding number 279, next question 27.
    **Two parts added** (owner, 2026-12-25: "Make a new card or cards for those 7 new findings"): 151 (savgol-rs 273 and 274, apodize 277 and 278) and 152 (kendalls 272, statskit 275 and 276), held patches, after part 134 and before the wrap-up, part 135.
  - **Part 122** ([PR #156](https://github.com/traderhall757-arch/rust-sci-verify/pull/156)): the held statrs patch, densities (question 5). **A third patch,** `fixes/statrs/0003-Fix-the-gamma-chi-squared-Erlang-Student-s-t-and-bet.patch`, on top of 0001 and 0002, copied in `crates/statrs-fix`; `check-statrs-fix` now runs the
    five density datasets, and those of the normal density, which Student's t takes for infinite degrees of freedom. **All 1,795 points of the five findings pass** (082, 083, 162, 163, 164): `Gamma::pdf` 197 of 1,162 were wrong, `Erlang::pdf` 186 of 854, `ChiSquared::pdf` 192 of 1,032, `StudentsT::pdf`
    244 and `ln_pdf` 544 of 1,470 each, `Beta::pdf` 432 of 1,985. **Methods:** the gamma and beta densities are a Poisson and a binomial probability in Loader's saddle-point form (from the paper of 2000, not R's code) with the deviance that part 79 wrote for the binomial pmf, now for real arguments;
    for a shape of at most 1, the plain formula, where nothing large cancels. Student's t takes its constant from part 121's `beta` and its power from `ln_1p`. Each density is kept as a factor and an exponent until the end, so neither overflows alone, and `ln_pdf` comes from the same two numbers.
    No signature changes, so question 16's rule was not needed. **Off the grid** (seeds 12201 to 12204, 255,000 inputs from 34 regions, up to the ends of `f64`): gamma, chi-squared and Erlang never beyond 2e-13 (worst 1.6e-13), Student's t with location 0 and scale 1 neither (1.3e-13), beta neither up to shapes of 1e30
    (9.9e-14); `ln_pdf` within 6e-14 there, or absolute where the density is close to 1. Beyond 2e-13: 59 points of Student's t with other locations and scales (3.3e-13 at most: (x - location) / scale is rounded), and 83 of beta with shapes above 1e30 (1.4e-11). The released crate is beyond it at 112,145 inputs, and right at none where the patch
    is not. **What else changed in statrs:** nothing. All 179,032 points of `check-statrs` were run on statrs with two and with three patches, and only those six rows differ; no other function calls these densities. **Speed:** 1.7 to 3 times slower: `Gamma` 74 ns a call instead of 42, `ChiSquared` 96
    instead of 59, `StudentsT` 143 instead of 46, `Beta` 164 instead of 75. **Not covered:** the log densities of gamma and beta still have no dataset (question 2) and are tested at 40 points and off the grid. **Leads, in no finding:** `Exp::pdf` multiplies `rate` and `exp(-rate x)`, which underflows alone for rates far above 1; `InverseGamma` (its overflow is in 025), `Chi`, `FisherSnedecor`, `Dirichlet` and
    `MultivariateStudent` have densities of their own, with powers or log-gammas like the ones fixed here, and no dataset. **For part 123:** patches go on top of 0003 (as 0004), and are then merged into one; `internal::SplitDensity`, `real_deviance` and `product_deviance` serve any density of this kind. Held: nothing went to any other
    project. The gap total stays 917.6, because the scores judge published crates. No new finding; next finding number 279, next question 27.
  - **Part 123** ([PR #157](https://github.com/traderhall757-arch/rust-sci-verify/pull/157)): the held statrs patch, the small fixes (question 5), **and one combined patch**, `fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch`, in ten parts, in place of the
    three before it. **All 97 points of the five findings pass** (102, 118, 137, 211, 212): `OnlineMoments` skewness 12 of 41 and 33 of 60 were wrong, `geometric_mean` 16 of 38 and 15 of 28, `MultivariateNormal::ln_pdf` 11 of 95 and 8 of 40, the t variance 2 of 152. `check-statrs-fix` runs
    these seven datasets now. **Methods:** the multivariate normal density takes the determinant from the diagonal of its Cholesky factor, with the exponent kept apart, and the quadratic form from a triangular solve instead of the inverse matrix; `pdf` shared both faults and is right too, and so is `MultivariateStudent`
    for infinite degrees of freedom, which shares the code. The t variance divides before it multiplies, and `std_dev` no longer is the root of a variance that overflows. `geometric_mean` has a compensated sum. The skewness comes from sums of powers of the deviations from the first observation in twice the working precision, scaled by a power of two. No signature changes, so question 16's rule was not needed. **Two results change in kind:** the skewness of constant data is
    `Some(NaN)` instead of `Some(0.0)` (question 6; `None` still means fewer than two values, so no caller that unwraps panics), and `std_dev` can be finite where the variance is infinite. **Off the grid** (seeds 12301 to 12304, 59,860 inputs over the whole range of `f64`): no result beyond the datasets' limits, where the release has 4,268 of 5,660 for the skewness, 917 of 2,120 for the geometric mean,
    2,884 of 50,000 for the variance and 13,566 for the standard deviation, 534 and 436 of 2,080 for the log density and the density. Worst errors: skewness 4.0e-16, variance 3.2e-16, geometric mean 1.4e-13, densities at most half of what a careful method may lose. **Correction to finding 211:** two strongly correlated variables also lose a little more than they should
    (80 of 2,100, seed 12305), through the inverse matrix; the patch fixes that too. **What else changed in statrs:** nothing. All 179,032 points of `check-statrs` were run on statrs with three and with four patches, and only these seven rows differ. **The combined patch** applies to the published statrs 0.19.1 with `git apply` and `git am`, and gives the same files, byte for byte, as the four patches one after the other
    (0001 to 0003 at `508c000`, 0004 at `3b1e4ba`); statrs's own suite passes (827 tests in the library, 7 new, and 193 documentation tests), with no existing test changed by this part. **Speed:** the skewness 32 ns per value instead of 7, `geometric_mean` 5.3 instead of 4.8, the t variance the same, the multivariate normal density 26 to 33 ns instead of 50 for 2 variables, 105 to 117 instead of 82 for 10, 1.6 us instead of 2.3 for 100.
    **Leads, in no finding, left as they are:** `MultivariateNormal::entropy` (entropy is skipped) and the density of `MultivariateStudent` for finite degrees of freedom form the determinant that overflows and cancels, `MultivariateStudent::variance` multiplies before it divides, and `harmonic_mean` adds one by one like the old `geometric_mean`. Held: nothing went to any other project. The gap total stays 917.6. The mutation result is in the pull request. No new finding; next finding number 279, next question 27.

  - **Part 124** ([PR #158](https://github.com/traderhall757-arch/rust-sci-verify/pull/158)): the grades of findings that need extreme numbers (question 10). **The rule** is in `findings/README.md`, "Severity": a fault that shows only with numbers beyond 1e150 or below 1e-150, given to the function, is medium at most. All 202 findings graded high were gone through.
    **16 regraded from high to medium:** 035, 036, 042, 044, 045, 048, 049, 064, 075, 107, 169, 208, 215, 228, 229, 236. Each was run on ordinary numbers of every combination of sizes first (seeds 12401 to 12403). **10 close calls stay high,** with the reason in the finding:
    177, 183, 189 and 230 are silently wrong for ordinary sizes too, which their text did not say (corrected: `linregress` gives p = 1 for x and y of 1e77, Welch's test a wrong p near 1e-80, ndarray-interp's spline a wrong curve for steps and values of 1e-110); 235 fails at 1e-107 to 1e-103 and 1e102 to 1e103, inside the limits; 212 from a scale of 1e144 on; 041 with a scale of 1e-10; 198 at q = 1;
    079 and 089 need infinite values (new question 27). **Gap total 917.6 to 906.6:** `trapezoid` 18.0 to 12.0, `simpson` 7.5 to 5.0, `linear_sum_assignment` 7.5 to 5.0; no other score changes (`docs/gap-map.md`, "Part 124"). Findings now: 186 high, 41 medium, 51 low. No code, data, tolerance, expected failure or tag changed, and nothing went to any other project.
    **For parts 126 to 134:** the fixes of 177, 183, 189 and 230 must hold for x and y of different sizes, not for one size at a time. No new finding; next finding number 279, next question 28.

  - **Part 125** ([PR #159](https://github.com/traderhall757-arch/rust-sci-verify/pull/159)): a check of splinify, by the answer to question 13. **New crate** `crates/check-splinify` (splinify 0.2.2 with dierckx-sys 0.1.1 and spliny 0.3.0, the newest releases; MIT OR Apache-2.0, the Fortran files inside from netlib without licence restrictions), **outside the workspace**, with its
    own `Cargo.lock`: it compiles Fortran, and nobody who builds the workspace needs gfortran. **New CI job `splinify`,** the only one that installs gfortran (Ubuntu's own package, release 13): format, clippy, tests, unchanged report, coverage (99% of lines) and orphans for this crate. The pins, the public-function rule and unused dependencies are checked for it in `guardrails` with all others;
    the weekly job has a job of its own for it, with an issue of its own (label `weekly-splinify`); mutation testing leaves it out, because check crates have only test code. `scripts/outside.py` reads the `exclude` list of `Cargo.toml`, and `scripts/check_pins.py` fails if a crate on it lacks one of these jobs or steps (`docs/guardrails.md`, "The crate outside the workspace").
    **Results** on six datasets of part 107, 153 of 215 points right: `univariate_spline` 73 of 83, `univariate_spline_smooth` 28 of 30, `splprep` 28 of 28, `splprep_smooth` 12 of 12, `splprep_knots` 6 of 21 with `ParameterSplineCurveFit::cardinal_spline` and 6 of 21 with `SplineCurveFit::cardinal_spline`, `lsq_spline` 0 of 20 with the latter. This confirms part 107's scratch run point for point;
    the two rows of `SplineCurveFit::cardinal_spline` are new. Every wrong point is finding 138 (50) or 233 (12): 56 refused with an error, 6 silently a knot short. **No new finding.** **Also corrected:** the `coverage` job piped its command into `tee` without `pipefail`, so neither coverage below 90% nor a failing test could turn that job red; now either does (this part measured 98.9%
    of lines). The new job takes 1 minute on GitHub, 13 seconds of it for gfortran. Mutation testing caught all 5 mutants in the changed `harness` code. README's number of checked crates was 32 and is 39. **For the owner:** GitHub's rules on `main` require seven checks by name, and `splinify` is not one of them, so a red `splinify` does not block a merge by itself until the owner adds it (Settings, Rules); sessions wait for it by rule 11 of `CLAUDE.md` all the same. Gap total unchanged, 906.6. No dataset, tolerance, convention or tag
    changed, and nothing went to any other project. Next finding number 279, next question 28.

  **Milestone 13 in sum** (parts 118 to 125, PRs #152 to #159; **done**):

  | Part | What | Result |
  |---|---|---|
  | 118 | functions next to their zeros (questions 1, 2) | 5 datasets, 7,115 points; 7 findings |
  | 119 | rubato's resampler (question 3) | 2 datasets, 930 points; 2 findings, and 098 settled |
  | 120 | less used crates (question 8) | 6 crates, 3 datasets with 201 points; 7 findings |
  | 121 | statrs patch, special functions (question 5) | 6 findings fixed, 770 points, and 28 of 052 |
  | 122 | statrs patch, densities (question 5) | 5 findings fixed, 1,795 points |
  | 123 | statrs patch, small fixes, one patch (question 5) | 5 findings fixed, 97 points |
  | 124 | grades of findings that need extreme numbers (question 10) | 16 findings from high to medium |
  | 125 | a check of splinify with gfortran (question 13) | 1 crate, outside the workspace, with CI and weekly jobs of its own; 153 of 215 points right, the rest known |

  **New data:** 10 datasets with 8,246 points, 8 more crates (rubato, hilbert_transform, idsp, kendalls, apodize, savgol-rs, statskit, splinify). No tolerance of an existing dataset changed; three rules came into the conventions (complex results as one number, `logsumexp` against its largest input, a resampler by its own documented filter).
  **Findings:** 16 new, 263 to 278, all approved: 9 high, 3 medium, 4 low; 098 went from draft to approved. **The statrs patch:** 16 findings fixed in this milestone, 2,690 points; with Milestone 7's, 9,516 points of 0.19.1 that were wrong are right, and none that was right is wrong. **Gap total 914.6 to 917.6** (`loggamma` 0 to 3.0, finding 269), **then 906.6** with part 124's grades.
  The patch moves no row until a release has it; **if statrs took it, 40 rows would close, worth 348.0 of the 906.6,** 13 of them (81.0) through this milestone's parts.
  **What is left, with its place:**

  | Left open | Where |
  |---|---|
  | splinify's own faults (138, 233) | not named in any part (134, the remaining smaller crates, would fit): a patch would need gfortran in the job that tests the patches; scirs2-interpolate is right where 138 fails, and `ParameterSplineCurveFit` where 233 does |
  | the other statrs findings (the continuous distributions are fixed since part 126, the discrete ones and 069 since part 127): hypothesis tests, density estimation (`ranks`, 089, is fixed since part 127; the rest since part 128) | done |
  | 263 and 264 (puruspe, special); 265 to 267 (scirs2-special); 098, 270 and 271 (rubato) | parts 133; 131; 134 |
  | 272 to 278 (kendalls, savgol-rs, statskit, apodize) | parts 151 and 152 |
  | 268 and 269 (xsf, tiny numbers only) | in no part |
  | statrs leads without a dataset: `ln_binomial` and `multinomial` (part 121) are findings 287 and 288, fixed in part 127; those of parts 122 and 123 are findings 279 to 286, fixed in part 126, except `MultivariateNormal::entropy` (skipped) | done |

  - **Part 126** (first of two pull requests, [PR #160](https://github.com/traderhall757-arch/rust-sci-verify/pull/160); the first part of Milestone 14): the held statrs patch, the cdf, sf and quantiles of the other continuous distributions, and the default quantile. **The patch has eleven parts now;** part 11 is new and copied in `crates/statrs-fix`, and
    `check-statrs-fix` runs 31 more pairs of a dataset and a function. **Every point of the 20 findings passes,** 2,122 that parts 1 to 10 left wrong. Wrong in the release, all right now: `Exp` cdf 45 (023); `Weibull` cdf 177, sf 180, quantile 214 (037, 038); `Pareto` 121, 9 and 1 (040, 041); `Gumbel` 4, 4 and 20 (042, 043); `Laplace` 4, 4 and 13 (044, 045);
    `Cauchy` 56, 56 and 62 (046, 047); `Levy` 873, 381 and 5 (048, 049; part 1 had cleared 833 and 371 of them); `Triangular` 239, 239 and 97 (073, 074); `Uniform` 146, 146 and 58 (075, 076); `InverseGamma` quantile 38 (025); `Chi` quantile 14 (036); the default quantile 93 (117). With them go the last 3 points of 035 (`Chi` cdf) and the 25 of 079 (`Dirac` at -inf, by
    the new default quantile; question 27 stays open). **Methods:** (x - location) / scale in two doubles, powers and roots with their rounding errors put back, no difference that cancels, no step that leaves the range of `f64` where the result does not; the `InverseGamma` and `Chi` quantiles from the gamma quantile of part 5; the default quantile bisects in the logarithm of x, then in x. No signature
    changes, so question 16's rule was not needed. **Changes in kind:** the default `inverse_cdf` panics for a p outside [0, 1], where it gave a number or never returned, and `try_inverse_cdf` gives an error; `Laplace::inverse_cdf` gives -inf and +inf at 0 and 1, where it panicked. **Off the grid** (seeds 12601 to 12603, 219,000 inputs over the whole range of `f64`): 3 beyond the limits
    (`Weibull` sf by at most 1.5e-13, where x / scale is itself beyond the largest double), where the patch without part 11 has 27,921; the default quantile (seed 12604, 34,930 inputs) none, 17,140 before. **What else changed in statrs:** all 179,032 points of `check-statrs` were run on statrs with parts 1 to 10 and with part 11: no point that was right is wrong, and outside these functions only 4 of the 48
    wrong `anderson_darling` points have another value, still wrong (028, for part 128). **The patch** applies to the published statrs 0.19.1; statrs's own suite passes (851 tests in the library, 24 more, and 193 documentation tests), with four expected values corrected (`fixes/README.md`). **Speed:** 1 to 14 ns more a call; the searching quantiles 1.76 us instead of 1.45 (`InverseGamma`),
    1.50 instead of 1.37 (`Chi`) and about 1.0 instead of 0.73 (default). **Seen, in no dataset:** the densities of these distributions (`Weibull::pdf` still uses scale^-shape), and `Gumbel`'s random draws: every draw is NaN (`((-x).ln()).ln()` with x in (0, 1); 100,000 of 100,000), for part 139. The leads of parts 122 and 123 (densities, a variance, `harmonic_mean`) are the second pull request. Held: nothing went to any other project. The gap total stays 906.6, because the scores judge published crates.
    No new finding; next finding number 279, next question 28.

  - **Part 126, second pull request** ([PR #161](https://github.com/traderhall757-arch/rust-sci-verify/pull/161)): the leads of parts 122 and 123. **All eight are real faults,** findings 279 to 286, approved and fixed in the held statrs patch, which has **twelve parts** now. Wrong in statrs 0.19.1, all right with the patch: `Exp::pdf` 20 of 176 points (279, high: 0 or lost digits where exp(-rate x) alone leaves the range);
    `InverseGamma::pdf` 312 of 852 (280, high: infinite or NaN at the mode from shapes of 137 on); `Chi::pdf` 76 of 469 (281, high: 0 or NaN far out, no right digit at 1e15 degrees of freedom); `FisherSnedecor::pdf` 1,108 of 2,128 (282, high: 0 or NaN from 68 and 68 degrees of freedom on); `Dirichlet::ln_pdf` 9 of 62 (283, high: digits lost for large parameters);
    `MultivariateStudent::ln_pdf` 71 of 201 (284, high: infinite for many variables, digits lost for many degrees of freedom); `MultivariateStudent::variance` 3 of 24 (285, medium: NaN for infinite degrees of freedom); `harmonic_mean` 24 of 66 (286, medium: digits lost for long data, 0 for tiny values). Together 1,623 of 3,978, and the patch clears 13,261 points in all.
    **Datasets** (seven new, 3,954 points; the variance is checked on the 24 points of `t_moment` that one gives): `expon_pdf`, `invgamma_pdf`, `chi_pdf`, `f_pdf` (tolerance 2e-13, as the other densities), `dirichlet_logpdf`, `multivariate_t_logpdf`, `hmean` (1e-13). Each true value is tested against a second route (direct products, closed forms, exact fractions,
    linear algebra), and the last three tolerances against a careful evaluation in doubles too. SciPy fails at 20, 72, 50, 507, 6, 84 and 0 points. **Methods:** Loader's saddle-point form (the paper of 2000) with the rounding errors of the arguments put back, the Cholesky factor, products in place of differences of log-gammas, a compensated sum. No signature changes, so question 16's rule was not needed.
    **Off the grid** (seeds 12605 to 12607, 440,780 inputs over the whole range of `f64`): 36 beyond the limits, all `pdf` (`MultivariateStudent` 29, at most 5.9e-13; `Dirichlet` 6; `FisherSnedecor` 1), where the release has 174,371; at 6 of the 36 the release was within the limits. **What else changed in statrs:** nothing: all 179,427 other points of `check-statrs` were run on statrs with parts 1 to 11
    and with part 12, and only these eight functions differ. statrs's own suite passes (860 tests in the library, 9 new, and 193 documentation tests; two documentation examples held the old errors). **Speed:** the densities 1.2 to 4 times as long (`fixes/README.md`), `MultivariateStudent` with 100 variables 1.26 us instead of 6.9, `harmonic_mean` 3.1 ns a value instead of 1.0.
    **Left:** the densities at x = 0 for `Chi` with one degree of freedom and `FisherSnedecor` with up to two (new question 28); `MultivariateNormal::entropy` (entropy is skipped); no dataset has the densities of `Weibull`, `Pareto`, `Gumbel`, `Laplace`, `Cauchy`, `Levy`, `Triangular` and `Uniform`, nor `Dirichlet`'s variance. The gap total stays 906.6: no scanned package calls these functions
    often enough for a row. Held: nothing went to any other project. Next finding number 287, next question 29.

  - **Part 127** (first of two pull requests, [PR #162](https://github.com/traderhall757-arch/rust-sci-verify/pull/162)): the held statrs patch, the discrete distributions. **The patch has thirteen parts now;** part 13 is new and copied in `crates/statrs-fix`, and `check-statrs-fix` runs 32 more pairs of a dataset and a function.
    **Every listed point passes,** 3,016 that parts 1 to 12 left wrong. Wrong in the release, right now: `Hypergeometric` pmf 216, ln_pmf 163 and the 25 panics, cdf 142, sf 173, quantile 59 (052, 071); `Poisson` pmf 50 and ln_pmf 33 (065); `Geometric` 128, 59 and 3 (068); `NegativeBinomial` pmf 381 and ln_pmf 422 (the rest of 070, which the card did not name);
    `DiscreteUniform` pmf 45, ln_pmf 45, quantile 41 (072 and 066); `Categorical` pmf 5, ln_pmf 12, cdf 5, sf 14, quantile 93 (077, 078); `Empirical` quantile 453 (080); `Multinomial` pmf 251 and ln_pmf 272 (081). `Dirac` (079) was right since part 126, confirmed. **069 by question 16's rule:** the new `DiscreteCDF::try_inverse_cdf` gives an error at all 77 points where the quantile is
    infinite, and where it is above 2^64; `inverse_cdf` keeps `u64::MAX`, so its 77 points stay failures. No signature changes. **Two points got worse:** the `Hypergeometric` quantile at q = 5e-324 for (1e5, 3e4, 2e4) and (1e9, 5e8, 1e4), which the release gets right because its cdf is wrong there (066, "Fix": 21 points at 5e-324 now). **Methods:** Loader's form with the counts and their means in
    two doubles; the hypergeometric tails summed from x away from the mode; weights scaled by a power of 2 and kept with their rounding errors. **Off the grid** (seeds 12701, 12702, 12704, 12705: 755,304 values, populations and counts up to 2^64 - 1, weights over the whole range of `f64`): none beyond the limits, worst 1.2e-13, where the release has 229,270; 92 wide hypergeometric distributions (seed 12703) worst 5.0e-14. The fresh seed 12704
    found one more fault while the part ran (a logarithm of 0 for a subnormal weight beside weights whose sum overflows), which is fixed and in the unit tests. **What else changed in statrs:** all 183,000 points of `check-statrs` were run on statrs with parts 1 to 12 and with part 13: outside these functions only `fishers_exact_with_odds_ratio` changes, 117 of its 165 wrong points are right (the other 48 are 051, for part 128), and nothing that was right is wrong but the two quantiles.
    **The patch** applies to the published statrs 0.19.1; statrs's own suite passes (878 tests in the library, 18 new, and 194 documentation tests), with five tests corrected (`fixes/README.md`). **Changes in kind:** `Categorical::inverse_cdf` accepts 0 and 1; `Empirical::inverse_cdf` panics outside [0, 1] and, like its random draws, returns data points; `Categorical::new` and `Multinomial::new` refuse an infinite weight.
    **Speed:** the probabilities 1.2 to 5 times as long (`Geometric` up to 8 times: 11 ns instead of 1.3), the hypergeometric cdf and sf 1.6 to 850 times faster, the `Empirical` quantile 14 to 25 times faster. **Seen, in no dataset:** `Hypergeometric::mode` overflows u64 for large counts, `DiscreteUniform::mean`, `median`, `mode` and `variance` overflow i64 near its ends (072, "Notes"), and `NegativeBinomial`'s cdf and `inverse_cdf` panic for r = 0,
    which `new` accepts. Left for the second pull request: the leads `ln_binomial` and `multinomial`, and question 28, which the owner answered on 2026-12-26 ("Count them as wrong"). Held: nothing went to any other project. The gap total stays 906.6, because the scores judge published crates. No new finding; next finding number 287, next question 29.
  - **Part 127, the leads, question 28 and `ranks`** (second pull request, [PR #163](https://github.com/traderhall757-arch/rust-sci-verify/pull/163)). **The patch has fifteen parts now;** parts 14 and 15 are new. **Both leads are faults,** three new findings, all high and approved: 287 (`ln_binomial`, 90 of 397 points: ln C(1e18, 1) is 0 instead of 41.4), 288 (`multinomial` and
    `checked_multinomial`, 22 of 64: 1.0018e12 for the counts (1e12, 1)) and 289 (the density at x = 0 is 0 for `Chi` with one degree of freedom, 1 point, and `FisherSnedecor` with up to two in the numerator, 27 points), which follows from the owner's answer to question 28. **Datasets:** `log_binom` (397 points, 65 of them poles; tolerance 1e-13) and `multinomial_coefficient` (64 vectors
    of counts; 1e-13) are new; `chi_pdf` has 470 points and `f_pdf` 2,155, with x = 0. **Fixed in the patch,** all 140 points: `ln_binomial` is the logarithm of the patched `binomial`, or -ln B where that overflows; the multinomial coefficient is a product of binomials; the two densities have the limit from the right at 0. **Off the grid** (seeds 12706 and 12707, 40,000 inputs of each function): none beyond 1e-13, worst 5.3e-16 and
    3.6e-15, where the release has 14,825 and 16,074. **What else changed in statrs:** nothing, on all 183,935 points of `check-statrs`. **Speed:** `ln_binomial` 14 to 243 ns instead of 26 to 92, `multinomial` 7 to 331 instead of 43 to 131. Two of statrs's own `Chi` tests are corrected (`fixes/README.md`). **Seen, in no dataset (for part 128):** `Triangular` with the mode at the minimum has a NaN density there, and `Levy::pdf(1e-300)` is NaN; no other
    statrs density answers 0 at an end of its support where the formula has another value.
    **`ranks` (089)** moved here from part 128: the owner asked on 2026-12-26 for the two statrs faults that need infinite values next ("fix those two next"); the other, `Dirac` (079), is right since part 126. Equal infinities tie now, and a sample with a NaN gets NaN for every rank: all 28 failing points of `rankdata` pass, 20,000 random samples (seed 12715) equal the definition, and
    finite samples keep their ranks. Nothing else in statrs changes. If statrs took the patch, the row `rankdata` (13.5) would close too: 41 rows worth 361.5. Question 27, the grade of 079 and 089, is still open. Held: nothing went to any other project. The gap total stays 906.6. **Part 127 is done.** Next finding number 290, next question 29.
  - **Part 128** (first of two pull requests, [PR #164](https://github.com/traderhall757-arch/rust-sci-verify/pull/164)): the held statrs patch, the hypothesis tests, the gamma functions and the density estimates. **The patch has sixteen parts now;** part 16 is new and copied in `crates/statrs-fix`, and `check-statrs-fix` runs 12 more pairs of a dataset and a function.
    **Every listed point passes,** 467 that parts 1 to 15 left wrong: `gamma` 187 (003), `ln_gamma` 39 (030), `f_oneway` 34 (028), `skewtest` 49 (029), `fishers_exact` 48 (051; the other 117 of its 165 went with part 13), `ks_onesample` 30 (053), `ks_twosample` 30 (054, with the 4 that never returned), `anderson_darling` 48 (055), `kde_pdf` 2 (241).
    **New dataset** `knn_density` (51 points, tolerance 1e-13) for `knn_pdf`, the other function of 241: the release is wrong at 35, the patch right at all. No new finding. **Methods:** Stirling's series, the Taylor series at 2 and an exact reflection for the gamma functions; sums of squared deviations in two doubles; tails that are summed and never subtracted from 1 (the exact Kolmogorov-Smirnov
    p-value after Durbin 1973); a new pair of provided methods, `ContinuousCDF::ln_cdf` and `ln_sf`, for `anderson_darling`. No signature changes, so question 16's rule was not needed. **Off the grid** (seeds 12801 to 12822): 40,000 arguments of the gamma functions, 5,000 of `ln_cdf` and `ln_sf`, 10,000 samples and tables: none beyond the limits, where the release fails at 14,863 of the 40,000 and at 15% to 86% of
    the ordinary samples and tables. **What else changed in statrs** (all 183,935 points of `check-statrs`, with 15 parts and with 16): only the quantiles of `Gamma`, `ChiSquared`, `Erlang`, `InverseGamma` and `Chi`, which start from `ln_gamma`, in their last digits; nothing that was right is wrong. For shapes near 0.001 rounding is worth up to 4e-13 there, as before (seed 12820).
    **The patch** applies to the published statrs 0.19.1; statrs's own suite passes (892 tests in the library, 11 more, or 893 with the feature `kde`, and 196 documentation tests), with some expected values corrected (`fixes/README.md`). **Changes in kind:** `gamma` is NaN at the negative integers; a symmetric sample has a `skewtest` statistic of 0 (SciPy says 1.01); the bandwidth of `kde_pdf` and `knn_pdf` is a distance, as documented; `fishers_exact`
    gives an error for counts that add up to 2^64. **Speed:** `gamma` 36 to 46 ns instead of 24 to 34, `f_oneway` 3.5 times and `skewtest` 9 times as long, the exact `ks_onesample` up to 25 times (0.12 to 0.3 ms for 100 values), `fishers_exact` 3 to 900 times faster for large tables. **Stays wrong:** `anderson_darling` is infinite where a tail of a distribution other than `Exp` and `Normal` is below the smallest double.
    Held: nothing went to any other project. The gap total stays 906.6. Left for the second pull request: the leads of parts 126 and 127, and the sum of the whole patch. Next finding number 290, next question 29.
  - **Part 128, the leads** (second pull request, [PR #165](https://github.com/traderhall757-arch/rust-sci-verify/pull/165)). **The patch has seventeen parts now;** part 17 is new, and with it the statrs part of Milestone 14 is complete. **All leads are faults,** in twelve functions or families that no dataset held, twelve new findings, all approved. High: 290 (`Weibull`: density 0 instead of 0.038 for shape 103 and scale 1000, then NaN), 291 (`Pareto`: 0 instead of
    0.102, infinite or NaN), 292 (`Gumbel::ln_pdf` -inf instead of -1090 seven scales below the location), 293 (`Laplace::ln_pdf` -inf beyond 745 scales), 294 (`Cauchy`: 0 and -inf beyond 1e154 scales), 295 (`Levy`: 0 or few digits close above the location, NaN at 1e-300), 297 (`Dirichlet::variance` cancels: 9.54e-26 instead of 1.00e-25), 298 (`Hypergeometric::mode` overflows above
    4e9), 299 (`DiscreteUniform` mean, variance and mode near the ends of `i64`). Medium: 296 (`Triangular`: NaN at a mode that is the minimum), 300 (`NegativeBinomial` with r = 0 panics), 301 (`Uniform`: 0 where max - min overflows, only with ends beyond 8.9e307). **20 new datasets** with 3,759 points: `pdf` and `logpdf` of `weibull`, `pareto`, `gumbel`, `laplace`, `cauchy`, `levy`,
    `triang` and `uniform` (tolerances 2e-13 and 1e-13), `dirichlet_cov` (1e-13), `hypergeom_mode` and `randint_stats` (1e-15), `nbinom_zero` (exact). The release is wrong at 675 points: `Weibull` 160 and 137, `Pareto` 130 and 2, `Gumbel` 10 and 40, `Laplace` 6 and 52, `Cauchy` 6 and 24, `Levy` 8 and 1, `Triangular` 22 and 20, `Uniform` 3 and 3, `Dirichlet` 15, `Hypergeometric` 7,
    `DiscreteUniform` 5, `NegativeBinomial` 24. SciPy fails at 268 (NaN for r = 0 at 24; `pareto` and `laplace` log densities 87 and 48). **With the patch every point passes,** worst 5.4e-14 (`Weibull::pdf`). **Methods:** a power of the quotient in place of a quotient of powers, exponents kept apart from their factors, 128-bit whole numbers; all from the definitions. No signature changes. **Off the grid** (seeds 12832 to
    12835): 1,200 points per density with ordinary parameters and 1,200 with any size, 6,000 covariance entries, 12,000 modes and moments: none beyond the limits, where the release fails at up to 174 of 1,200, 342 of 1,200, 879 and 2,095. **What else changed in statrs:** nothing, on all 183,935 points of the older datasets. **The patch** applies to the published statrs 0.19.1; statrs's own
    suite passes (904 tests in the library, 12 new, and 196 documentation tests), five expected values corrected (`fixes/README.md`). **Speed:** `pdf` up to 4.4 times and `ln_pdf` up to 10 times as long (at most 52 ns; `Cauchy::pdf` as before). **Left as it is:** `DiscreteUniform::median` overflows like the mean did; medians are skipped (owner, 2026-12-01). `Gumbel`'s random draws belong to part 139. Held: nothing went
    to any other project. The gap total stays 906.6. **Part 128 is done.** Next finding number 302, next question 29.
  - **Part 129** (first of two pull requests, [PR #166](https://github.com/traderhall757-arch/rust-sci-verify/pull/166)): the held scirs2-stats patch, the correlations and the regression line. **It is a series of two patches now;** the second one is new and copied in `crates/scirs2-stats-fix`. **Every listed point passes,** 757 that the release has wrong: `pearsonr` 58, 16 next to a line and 24 far from 0, `spearmanr` 58, `kendalltau` 101 and 11,
    `linregress` 13 and 24, `StudentT::cdf` and `sf` 144 each, `point_biserialr` 53, `partial_corrr` 111 (findings 171 to 174, 177, 178, 302 to 304); worst error 7.1e-14 (`StudentT`). **Three new findings, all approved:** 302 (medium: `StudentT::cdf` and `sf` lose digits as the degrees of freedom grow, 9e-8 at 1e8, and give 0 for 1e300), 303 (high: `pearson_r`, `pearsonr` and `linregress` lose digits for data far from 0 compared with their
    spread, 33% in p at 1e14 times) and 304 (high: `partial_corr` and `partial_corrr` depend on the size and the position of the control). Finding 171 now covers `point_biserialr` and `partial_corrr` too: the latter gives p = 1 for every sample of up to five values with one control. **Three new datasets:** `pearsonr_offset` (36 points, tolerance 1e-12), `pointbiserialr` (123, 1e-12) and `partial_corr` (150, 2e-12).
    **Methods:** deviations from the first value in units of a power of two, without rounding, and compensated sums (Ogita, Rump and Oishi 2005); 1 - r^2 from the residuals next to a line; Student's t tail by DLMF 8.17.20 and the expansion of DiDonato and Morris (1992); projections instead of normal equations for the partial correlation. No signature changes, so question 16's rule was not needed. **Off the grid** (seeds 12901,
    12902 and 12904): 7,773 tails, 14,400 samples of six kinds for five functions and 3,600 partial and point-biserial correlations, sizes up to 1e300 with x and y of different sizes among them: none beyond the limits, where the release fails at 3,056 tails and, for example, 538 of 600 `linregress` fits of any size. **What else changed in scirs2-stats:** `corrcoef` and `corrcoef_parallel_enhanced` give the same bits on 9,900 random matrices; the p-values
    of `linear_regression`, `polyfit` and `huber_regression` move by at most 1.3e-11 (seed 12903), because their Student's t was off by that. **The patch** applies to the published scirs2-stats 0.6.6 after the first one; its unit tests pass (2,488, 9 new), no expected value changed. **Speed:** `linregress` 0.64 instead of 0.33 microseconds for 10 pairs and 19 instead of 1.8 for 1,000, `pearsonr` 19 instead of 12 for 1,000,
    `kendalltau` and `pearson_r` 3 to 7 times faster from 100 pairs up and 2 to 4 times slower for 10, Student's t 1.4 to 6 times faster (`fixes/README.md`). Held: nothing went to any other project. The gap total stays 906.6. Left for the second pull request: the tests (187 to 195, 205, 221) and the leads found next to them. **Lead for part 130:** `spearmanr` and `kendalltau` return finite numbers for samples with a NaN (SciPy gives NaN); `pearson_r_simd_enhanced` and the other enhanced copies of the correlations, which this patch does not touch, have not been tested for extreme sizes or data far from 0. Next finding number 305, next question 29.

  - **Part 129** (second of two pull requests, [PR #167](https://github.com/traderhall757-arch/rust-sci-verify/pull/167)): the held scirs2-stats patch, the hypothesis tests: a third patch in the series, copied in `crates/scirs2-stats-fix`. **Every listed point passes,** 1,344 that the release has wrong:
    `chi2_independence` and `chi2_yates` 30, `chi2_contingency` 34 and, for the G-test, 56, `chi2_gof` 23, `ChiSquare::cdf` 79 and `sf` 22, `ttest_ind` 51, `ttest_1samp` and `ttest_rel` 60 each, `tests::ttest_ind` 87, `tests::ttest_rel` 258, `wilcoxon` 37, `wilcoxon_signed_rank` 63, `mann_whitney` 268, `mann_whitney_u` 2,
    `one_way_anova` 20, `tukey_hsd` 194 (findings 187 to 195, 205, 221 and 305 to 309); worst error 1.3e-13 (`chi2_gof`, tolerance 5e-12). **Five new findings, all approved:** 305 (high: `tests::ttest_ind` and `tests::ttest_rel` ignore the alternative and the NaN policy, `ttest_rel` drops pairs with NaN), 306 (low:
    `ChiSquare::sf` loses digits from about 1,000 degrees of freedom), 307 (high: `mann_whitney_u` corrects a U at its centre and takes values within 1e-15 for ties), 308 (high: `one_way_anova` gives p = 0 below 1e-16 and depends on unit and offset) and 309 (high: the G-test of `chi2_contingency` ignores the correction
    and loses digits near independence). **One new dataset:** `chi2_contingency_g` (79 points, tolerance 5e-13). **Methods:** the chi-square tail of scirs2-core; O N - R C instead of O - E; the sums of the second patch; Student's t and F tails taken directly; one normal approximation for all rank tests, with the variances for ties and for Pratt's zeros
    (Lehmann 1975, Cureton 1967); the studentized range by the trapezoidal rule. No signature changes, so question 16's rule was not needed. **Off the grid** (seed 12905): about 35,000 tests, tables and tails, sizes up to 1e300 with x and y of different sizes among them: none beyond the limits, worst 3.2e-13. **What else changed in scirs2-stats:**
    `kruskal_wallis_h` shares the ranking and gives the same bits on 20,000 random samples, but no longer takes values within 1e-15 for ties (that is of part 130's functions); `ChiSquare`'s `isf` does not change on 2,000 random points (seed 12906); the Jarque-Bera p-value of `advanced_bootstrap` and the posterior p-value of `bayesian_advanced::diagnostics` take the mended cdf.
    **The patch** applies to the published scirs2-stats 0.6.6 after the first two; its unit tests pass (2,513, 25 new), no expected value changed. **Speed:** the t-tests, the rank tests and the ANOVA take 0.7 to 3 times as long as before, `tukey_hsd` about 0.1 ms for each pair of groups instead of 0.2 microseconds (`fixes/README.md`). **Still wrong or missing:** a NaN in the samples of the
    rank tests is not passed on (as before); `zsplit` is still refused; sums of squares in `one_way_anova`'s result can overflow where F does not, and p is 0 where F itself is above the largest double. Held: nothing went to any other project. The gap total stays 906.6. **Leads for part 130,** besides those above: `ChiSquare::ppf` has the formula and the constants of finding 200;
    at least five private copies of a chi-square tail (`src/survival/`, `src/compositional.rs`, `src/time_series/acf.rs`) and `kruskal_wallis_h`'s and `friedman_test`'s `1 - P` have not been compared with mpmath; `F::sf` takes statrs's `beta_reg`, which loses digits for many degrees of freedom; `bayesian_advanced::diagnostics` and `advanced_bootstrap` take `1 - cdf`.
    **Part 129 is done.** Next finding number 310, next question 29.

  - **Part 130** (first of its pull requests, [PR #168](https://github.com/traderhall757-arch/rust-sci-verify/pull/168)): the held scirs2-stats patch, densities, tails and quantiles: a fourth patch in the series, copied in `crates/scirs2-stats-fix`. **Every listed point passes,** 4,044 that the release has wrong:
    `StudentT::pdf` 292 and its variance 3, `ChiSquare::pdf` 95, `ppf` 381 and `isf` 304, `Beta::pdf` 350, `ppf` 1,287, `isf` 680, `cdf` 153 and `sf` 224, `Gamma::pdf` 19, `ppf` 6 and `isf` 27, `MultivariateNormal` 8, the default `ppf` 215 (findings 165 to 168, 200, 201, 209, 210, 246, the scirs2-stats half of 202, and 310); worst error 1.3e-13
    (`Beta::ppf`, tolerance 2e-13). **One new finding, approved:** 310 (high: `Beta::sf` is 1 instead of 0.974 at a = 0.1, b = 10,000, x = 1e-20; `cdf` and `sf` lose digits for large shapes). Finding 201 now covers `Beta::ppf` on `betaincinv` too. **Methods:** the factor x^a y^b / B(a, b) from three gamma densities of scirs2-core, in which the
    large logarithms cancel; the continued fraction DLMF 8.17.22, and where it is slow or cancels the integral by the trapezoidal rule after a double-exponential change of variables; quantiles by Newton's method in ln(x / (1 - x)) from the tail that is given; the default quantiles by bisection down to neighbouring numbers. No signature changes, so question 16's rule was
    not needed; the trait `ContinuousDistribution` gets two provided methods, `upper_tail` and `support`. **Off the grid** (seeds 13022 and 13030): about 7,500 densities, tails and quantiles of 14 kinds and 399 multivariate normal distributions: none beyond the limits, worst 1.3e-13. **What else changed in scirs2-stats:** `BetaBinomial::credible_interval`
    moves by up to 4e-6 on 3,000 random posteriors, towards the true value; `GammaPoisson::credible_interval` and `InverseGaussian::ppf` give the same bits; `MultivariateLognormal` and the entropy of `MultivariateNormal` move by at most 3e-14; `InverseGaussian`'s `isf` takes the new default. **The patch** applies to the published scirs2-stats 0.6.6 after
    the first three; its unit tests pass (2,524, 11 new), and one expected value was wrong and is corrected (`test_chi_square_pdf`: the density at 0 with two degrees of freedom is 1/2). **Speed:** a chi-square quantile takes 1 to 4 microseconds instead of 0.07, the beta tails 2 to 6 times as long, its quantiles 0.3 to 0.7 times, the densities at most 0.3 microseconds
    (`fixes/README.md`). **Very large shapes:** one shape alone may be as large as it will (600 random points with one up to 1e150, 0 wrong). Two shapes that are both above 1e17 lose digits next to the mean: a part in 1e11 at 1e18, 5e-8 at 1e22, all of them at 1e30 (the release has none
    left at 1e15). The first mutation run found 148 untested changes; writing their tests showed that the first version of the fix gave a quantile of 1 for a shape above 1e16, which no dataset reaches. Both are mended. **Still wrong:** the default `ppf` of a distribution that gives neither `upper_tail` nor `support` is as inaccurate above 1/2 as 1 - cdf is; scirs2-core's gamma routines still panic in debug builds where x / shape rounds to 0 (168), for their other callers. **Leads for the rest of part 130:** `StudentT::ppf` does not return for
    some points of `t_ppf`; `F::cdf`, `sf`, `pdf` and `ppf` are wrong at hundreds of points. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 311, next question 29.

  - **Part 130** (second pull request, [PR #169](https://github.com/traderhall757-arch/rust-sci-verify/pull/169)): the held scirs2-stats patch, summaries and density estimates: a fifth patch in the series, copied in `crates/scirs2-stats-fix`. **Every listed point passes,** 398 that the release has wrong: `iqr` 20, `iqr_simd` 53, `skew` 46, `kurtosis` 56, `normalize_inplace` 65, `KernelDensityEstimate` 4,
    `KernelDensityEstimator` 95, `kernel_density_estimation` 48 and the bandwidth rules 11 (findings 121, 179, 206 to 208, 222, 223, 239 and 240); worst error 8.9e-15 (tolerance 1e-13). **Two new datasets:** `kernel_density` (155 points: the other kernels and up to five dimensions, 78 wrong) and `bandwidth_rules` (21 points, 11 wrong). No new finding; **finding 206 is corrected:**
    `quantiles_simd` is affected too, because its sort shares the faulty partition, and so are `mad_simd` and `gini_simd`. **Methods:** the compensated sums of `centered`, relative to the exact mean and a power of two; one partition for selection and sort; ranges from differences; the integral of each kernel over the space of the data. No signature changes, so question 16's rule was not needed.
    **Off the grid** (seed 13041): 7,534 samples of 13 kinds, sizes from 1e-300 to 1e300 and up to 1e14 away from 0: all within 3e-14, but for two skewnesses next to 0 (absolute error 2e-16). **What else changed in scirs2-stats:** on 300 ordinary samples `improved_sheather_jones`, `cross_validation_bandwidth` and the other methods of
    `KernelDensityEstimate` and `KDE2D` stay the same to 3e-15. **The patch** applies to the published scirs2-stats 0.6.6 after the first four; its unit tests pass (2,532, 9 new), two of them corrected (`test_kde_single_point`, `test_kde_constant_data`: a density for data without spread) and one gone with the private function it tested. **Speed:** `skew` and `kurtosis`
    take 5 to 6 times as long (2.9 microseconds for 100 values), `normalize_inplace` 2 to 3 times, the rest 0.3 to 1.5 times; for 10 values `skew`, `kurtosis` and `silverman_bandwidth` 12, 19 and 2.6 times, at most 0.5 microseconds (`fixes/README.md`). **Left as it is:** Scott's and Silverman's factors in `KernelDensityEstimator` are not multiplied by the spread of the data, and
    with the default configuration they replace a given bandwidth; `percentile_range_simd` subtracts two rounded percentiles. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 311, next question 29.

  - **Part 130** (third pull request, [PR #170](https://github.com/traderhall757-arch/rust-sci-verify/pull/170)): the leads of part 129 in the held scirs2-stats patch: a sixth and a seventh patch, copied in `crates/scirs2-stats-fix`. **Every lead was a fault,** but for the sums of squares of `one_way_anova`: they are infinite only where their true values are above 1.8e308. **Ten new findings, all high, approved:**
    311 (`F`: density 514 of 2,155 points wrong, `cdf` 211, `sf` 222, `ppf` 1,509 of 1,620), 312 (`StudentT::ppf` 219 and `isf` 246; some calls never return), 313 (`LogRankTest` 32 of 32, p = 0.020 for 0.048; `KaplanMeier::log_rank_test` 26), 314 (`GSquaredTest` 12), 315 (`dagostino_k2` 26 of 28, with negative p-values), 316 (`kruskal_wallis_h` 10, `friedman` 6, `friedman_test` 15),
    317 (`HausmanTest` 146 of 165, and 1 - P in five more tests), 318 (`ks_2samp` 90 of 97 two-sided, `nonparametric::ks_2samp` 4), 319 (a NaN in a sample: ten rank tests give a number that depends on its place, panic, or never return; 180 points) and 320 (nine copies of the Pearson correlation and `partial_correlation_simd`, 306 points; `correlation_matrix_parallel_advanced` panics from 1,000 rows).
    **With the patches all 3,774 points pass,** worst 6.0e-13 (`dagostino_k2`, tolerance 2e-12). (`correlation_matrix_parallel_advanced`, 32 of them, is not in the fix crate; a test in the patch shows that it gives the same values.) **Five new datasets:** `kruskal` (37 points), `friedmanchisquare` (31), `normaltest` (28; SciPy fails at 2), `logrank` (32) and `rank_tests_nan` (18).
    **The leads that turned out right:** the chi-square tails of `survival::cox`, `competing_risks` and `kaplan_meier`; `kruskal_wallis`; `spearman_r_simd`. The Ljung-Box test in `src/time_series` has the fault too, but no `mod` line names the module, so nobody can call it. **Methods:** `incomplete_beta` for F and Student's t, with the rounding error of d1 x / (d1 x + d2) carried along; `chi2_sf` of scirs2-core in place of nine private tails;
    the transformations of D'Agostino and of Anscombe and Glynn; Kolmogorov's distribution by two series; one statistic for the two versions of each test. No signature changes, so question 16's rule was not needed. **Off the grid** (seeds 13101, 13102, 13111 to 13114, 13121): 2,900 random arguments, samples and tables: none beyond the limits, worst 2.4e-13; 340 more for `F` and Student's t with one number of degrees of freedom up to 1e300 (seeds 13131 and 13132), none wrong either; the release is wrong at 49 of 240 F densities, 237 of 240 F quantiles and
    78 of 80 correlations of random sizes. **What else changed in scirs2-stats:** on 300 ordinary samples the p-values of `linear_regression` and `one_way_anova` move by up to 2e-12, those of `neutrality_test` by 2e-8 and the tests of over-identifying restrictions by up to 9e-4 of p for p near 1e-14, all towards the true value; `bartlett`, `levene` and two-stage least squares do not change. The Jarque-Bera
    p-value of `advanced_bootstrap` and `posterior_p_value` of `bayesian_advanced` are no longer 0 below 1e-16. **The patches** apply to the published scirs2-stats 0.6.6 after the first five; its unit tests pass (2,540 and 2,543, 12 new), four expected values corrected (`fixes/README.md`). **Speed:** F 2 to 3 times as long, its quantiles a quarter; the Friedman tests 3 times (8.6 microseconds for 100 rows); Pearson correlations a fifth.
    **Checks changed:** 25 lists of expected failures for the findings, two lints allowed in the copied code (`doc_overindented_list_items`, `type_complexity`), exclusions in `.cargo/mutants.toml`, each with its reason, and three checks of the release that wait for endless calls are left out of the mutation jobs only (`docs/guardrails.md`). **Missing, not wrong:** the `zsplit` option of `wilcoxon`, exact p-values of `ks_2samp`. **Seen, not compared with mpmath, no finding:** `quantile`, `gini_coefficient`, `ks_1samp`, `runs_test` and about 100 more places that sort a sample with a NaN
    as if it had an order; `mean_parallel_enhanced` and `variance_parallel_enhanced`, which panic for a view of 1,000 values that is not contiguous; six more copies of the correlation (listed in 320); private copies of the incomplete beta function in `copulas`, `outlier_detection`, `econometrics`, `causal`, `truncated`, `bayesian::regression` and `correlation::intraclass`; `ttest_ind_simd`'s p-value; `sign_test`, `anderson_darling_test` and `brown_forsythe`;
    the covariance functions; `mean` of `Beta`, `Gamma` and `ChiSquare`, which ignores the location; `f_pvalue` of the panel models and the test of parallel trends, which call themselves approximations; "less" and "greater" of `nonparametric::ks_2samp`, which are the other way round than in `ks_2samp`. Held: nothing went to any other project. The gap total stays 906.6. **Part 130 is done.** Next finding number 321, next question 29.

  - **Part 150** (first of its pull requests, [PR #171](https://github.com/traderhall757-arch/rust-sci-verify/pull/171)): findings 258, 259 and 260 in the held scirs2-signal patch, which stays one patch. **Each fix follows a published definition** (question 25; the table is in `docs/conventions.md`, "Functions with several usual definitions"):
    - **258, the noise's scale: Lim and Oppenheim 1979.** Noise of the variance v has the power n v in a bin of a transform of n samples (Parseval). The gain is P / (P + n v), and each further iteration filters the noisy signal again with the power of the last result. `prior_snr` is the signal's power over the noise's and counts only without a `noise_power`. With neither, the noise is
      the median power of the bins over ln 2 (Allen et al., Phys. Rev. D 85 (2012), 122006), because the old estimate, from the spread of the samples, takes a strong signal for noise. **Rejected:** the gain max(P - n v, 0) / P, which adds isolated tones ("musical noise") and is not the crate's formula; one gain for every frequency, from `prior_snr` alone (Scalart and Filho 1996 estimate
      it for each bin), which filters nothing; reading a given noise spectrum as a density, which would change calls that work today.
    - **259, the window's derivative: Auger and Flandrin 1995, with central differences** of the samples and zeros beyond the ends. For a pure tone this moves every bin to the tone, but for the factor sin(d) / d with d the distance in radians per sample. **Rejected:** a spline through the samples (rings where a window starts with a jump), one-sided differences (half a sample off), and the phase difference of
      two frames (Kodera et al. 1978), which jumps where the phase wraps. The time of a frame is the middle of its window, half a sample earlier than before for even lengths.
    - **260, the bicoherence: Kim and Powers 1979**, the root and not the square. It cannot exceed 1 (Cauchy-Schwarz). **Rejected:** Hinich's (1982) normalization by three powers, which is not bounded, and the square, because the crate calls the value an amplitude ratio and compares it with a threshold.
      `skewness_spectrum` is that of Hinich, as documented, with powers from the same segments. With one segment the bicoherence is 1 everywhere, so `detect_phase_coupling` is an error there now.
    **Three new findings in the same functions, all high, approved and fixed with them:** 321 (`bispectrum` applies its window twice, is wrong for odd `nfft` and panics for too many segments), 322 (three Wiener filters erase signals below about 1e-5) and 323 (`denoise_wiener_1d` takes low frequencies for high ones, and gives NaN for silence).
    **Six new datasets** (327 points): `wiener_filter` (156), `spectral_subtraction` (24), `bispectrum`, `bicoherence` and `skewness_spectrum` (43 each), `reassigned_spectrogram` (18). The release is wrong at 438 of the 463 results they are compared with, and at 50 more of the 110 of `wiener_spectrum`: `wiener_filter` 39 of 39, `wiener_filter_freq` 125, `iterative_wiener_filter` 156 of 156, `denoise_wiener_1d` 16 of 19,
    `spectral_subtraction` 24 of 24, `bispectrum` 24 of 43, `bicoherence` and `skewness_spectrum` 43 of 43, `reassigned_spectrogram` 18 of 18. **With the patch all pass,** worst 6.2e-16. **Off the grid** (seed 15001): 2,583 random signals against mpmath, the release wrong at 2,482, the patch at none, worst 9.4e-16. **How much noise is left** of white noise (seed 15010): 35 to 42% of its power instead of
    99.1 to 99.95%; on 300 tones in noise the error falls to 0.47 times the noise (0.22 with five iterations). **Tones** (seed 14606): within 1.2e-4 cycles per sample. The largest bicoherence was 9.7e9 and is 1. **What stays wrong:** nothing that was compared. By design: `spectral_subtraction` without a noise spectrum needs a start without signal; the median takes a signal that fills more than half of the bins for noise.
    No signature changes, so question 16's rule was not needed. **Seen, not changed:** `biamplitude` and `trispectrum` use only the first `nfft` samples; `wiener_filter_time` and `wiener_filter_2d` keep the estimate from the samples' spread, which is right for a local filter. scirs2-signal's own unit tests pass (1,904, 14 new, no expected value changed). **Speed:** the same or faster (`fixes/README.md`).
    **Checks changed:** ten lists of expected failures for 258, 259, 260 and 321; the check of the Wiener filters on `wiener_spectrum` hands the release the variance, not n times it; one test of the release did the same. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 324, next question 29.

  - **Part 150, the leads** (second pull request, [PR #172](https://github.com/traderhall757-arch/rust-sci-verify/pull/172)): what findings 249, 092 and 257 had left unchecked in scirs2-signal, in the same held patch. **All but one are faults,** nine new findings, all high and approved; eight are fixed:
    - **The root finders (249): in eight modules, all wrong.** 324 (`TransferFunction::to_zpk`: wrong poles from degree 3, and stable systems called unstable), 325 (`pole_zero_analysis`, `root_locus`, the Pisarenko method: 5 digits, or all roots 0, from `scirs2_linalg::eig`), 326 (`IirStabilizer`: another filter), 327 (`parallel_minimum_phase`: the same made-up filter for all
      inputs of one length from 64 coefficients), 328 (poles of ARMA models, and an infinite stability margin of ARX models), 329 (`RootMUSIC` and `TlsESPRIT`: 48.6 degrees for a source at 15).
    - **The copies of I0 (092): four of five are coarse,** 330. Two of them are also in a wrong formula, so the Kaiser windows of the filter banks have ends of 0.110 instead of 0.017. The fifth, for `f32`, is right.
    - **Found on the way:** 331, two modules with the fault of 259 in another form (`spectral::reassignment` and `synchrosqueezing`): the frequency correction is divided by the transform's length, so nothing moves.
    - **`cohens_class` and `choi_williams` (257): wrong,** 332, **not fixed**: the documented units of the kernel's arguments don't fit a frequency (question 29).
    **Methods:** the root finder of finding 249 for real coefficients; Aberth (1973) for complex ones; Jacobi rotations for Hermitian matrices (Forsythe and Henrici 1960), because the old method lost equal eigenvalues; `bessel_i0e` for the windows; the definition of finding 259 for the synchrosqueezed transforms (Thakur and Wu 2011). **A fault of our own patch,** in no dataset until now: its `minimum_phase` lost
    all digits for filters of about 64 coefficients (1% off) and more. The zeros are multiplied in Leja's order now (Calvetti and Reichel 2003), right to 3e-14 for 100. **Five new datasets** (198 points): `minimum_phase` and `stabilized_filter` (48 each), `root_music` (18), `kaiser_prototype` (70), `squeezed_transform` (14). The release is wrong at 412 of the 467 results they and `tf2zpk` are compared with:
    `to_zpk` 31, `pole_zero_analysis` 20 and the ARMA poles 37 of 41, `minimum_phase` 44, `parallel_minimum_phase` 39 and `stabilize_filter` 48 of 48, `RootMUSIC` 18 of 18, `CosineModulatedFilterBank` 63 and `batch_generate_windows` 70 of 70, the three transforms 14 of 14. **With the patch all pass,** worst 1.9e-15. **Off the grid** (seed 15101): 1,428 random inputs, the release wrong at 1,308, the patch at none, worst 2.9e-15.
    `MUSICEstimator` and `ESPRIT` use the new eigenvectors and give the same directions as before (200 random matrices). **What stays wrong:** 332; the method `ZeroPlacement` of `stabilize_filter` does not always give a stable filter; the margin of a state-space model still comes from `scirs2_linalg::eig`. **Seen, not checked:** `cwt_synchrosqueeze`; two functions called `compute_stability_margin` disagree
    whether a model's polynomial has a leading 1; `estimate_arma_enhanced`; `dpss_approximation` for nw below 0.5. scirs2-signal's own unit tests pass (1,924, 20 new; one is stricter: `test_root_music_single_source` took either sign and 10 degrees). **Speed:** root-MUSIC 700 times faster, poles 4 to 20 times; `parallel_minimum_phase` and `stabilize_filter` take 7 to 870 microseconds, because they do the work now, and `batch_generate_windows` 4 times as long (`fixes/README.md`).
    **Checks changed:** ten lists of expected failures for the findings; `root_music` gets the bound of 2e-15 that the fix's `minimum_phase` has; exclusions in `.cargo/mutants.toml`, each with its reason. (Seen in the first pull request: cargo-mutants 27.1.0 ignores exclusions for deleted fields of a struct, so an unused field has to go.) No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 333, next question 30.
  - **Part 153** ([PR #177](https://github.com/traderhall757-arch/rust-sci-verify/pull/177)): the mutation check of a pull request runs on up to twelve machines at once (owner, 2026-12-28: "Yes, add the card"). One machine tried the mutants one
    after another, which took most of the time of the last parts (15 of the 18.5 hours of part 130). **Now** (`scripts/pr_mutants.py`; `docs/guardrails.md`, "Pull requests: how the check is split"): `mutants-plan` lists the mutants of the changed code, `mutants-shard` tries every n-th one, and
    `mutants`, the name that the rules of `main` require, gives the verdict. Mutants, tests, time limit and rule are the single job's. It fails also when a mutant has no result, and when planning or a shard fails, is cut off or cancelled. **Stricter in one point:** each shard first runs the tests on the unchanged
    code; the single job took every mutant for caught if a test in a check crate was broken.
    **Shown in CI,** on pull requests made for it and closed again (#174, #175, #176, #178). The first try of part 129, old and new side by side: 850 mutants, the same verdict for each one (600 caught, 56 missed, 13 timed out, 181 don't compile), and both checks fail. The first try of part 130, against the log
    of its old check: 1,113 mutants, the same 130 missed; 18 timed out before and 20 now, 6 mutants differ. Their tests take 11 to more than 20 s, and the limit is 20 s; GitHub's machines differ in speed. Tried on 24 machines (8 with the
    old command, 16 with the new one), both take the same time on the same processor, to a second or two: all six are caught on the fastest, and five of them time out on the slowest, with either command. That commit was made before `check-scirs2-stats` got its limit of 12 s (`src/clock.rs`). Seen to fail: a shard cut off, a cancelled run, a stale exclusion, a broken test. Seen to pass: all caught, nothing to mutate, no Rust changed.
    **Time,** from the first job to the verdict: 39 minutes instead of 5 hours 15 minutes for the 1,234 mutants of the third pull request of part 130 (914 caught, 320 don't compile, as before), 13 instead of 70 for the 850 of part 129. With the weekly run going on beside it, which takes 15 of GitHub's 20 machines, the
    850 took an hour. **Checks changed:** `ci.yml` (the split, and the tests on the unchanged code), the size of the weekly shards, and the sentence on infinite values in `findings/README.md`.
    **The weekly run of 2026-12-28 failed,** for another reason: the code has grown to 19,989 mutants since 2026-12-25, and five of the twelve shards of scirs2-stats-fix were cut off at 120 minutes. Its shards have 200 mutants now instead of 400. It shares code with the new check, so its three steps were run on two crates (harness, with
    `check-statrs` as its last pass, and windowfunctions-fix: 357 of 357 caught); the full run with the smaller shards comes on Monday. **Question 27 is recorded** ("Decisions recorded"): findings 079 and 089 stay high. No crate, dataset, tolerance or score changed; the gap total stays 906.6. Nothing went to any other project. Next finding number 333, next question 30.
  - **Part 150, `cohens_class` and `choi_williams`** (third pull request, [PR #179](https://github.com/traderhall757-arch/rust-sci-verify/pull/179)): the owner answered question 29 ("Radians"), so finding 332 is fixed, in the same held patch. **Definition:** Cohen, Proc. IEEE 77 (1989), 941-981, and Choi and Williams, IEEE Trans. ASSP 37 (1989), 862-871, with the frequency shift in radians per sample and the lag in
    samples. `cohens_class` multiplies the ambiguity function by the kernel; the integral over the shift is a sum over a grid 8 times as long as the signal, rounded up to a power of two. `choi_williams` has the same kernel as weights over time that add up to 1. `kernel_born_jordan` is sin(xi tau / 2) / (xi tau / 2) instead of sin(pi xi tau) / (pi xi tau). **Two new datasets:** `choi_williams` (24 points) and
    `cohens_class` (18, three kernels). The release is wrong at 20 and 18 (the other four have two samples, and nothing to smooth), the patch at none, worst below 1e-15. **Off the grid** (seed 15102): 800 random signals against mpmath, the release wrong at 787, the patch at none, worst 4.5e-15. **A correction:** the example in finding 332 compared the wrong bins (the release's labels are twice the frequency, finding 257); its verdict
    stands, its numbers are new. scirs2-signal's own unit tests pass (1,927, 3 new; three that only asked for a result compare values now). **Speed:** both add up all shifts now: `choi_williams` 3 times as long for 256 samples (3.3 ms) and 10 times for 1,000 (161 ms), `cohens_class` 4 and 8 times (7.1 and 235 ms). **Left:** `cohens_class` does not resolve a kernel narrower than its grid (Choi-Williams with a sigma of 0.1: off by up to 0.4% of
    the largest value; `choi_williams` has no grid). **Checks changed:** two lists of expected failures for 332. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. **Part 150 is done.** Next finding number 333, next question 30.
  - **Part 131, scirs2-integrate** (first of its pull requests, [PR #180](https://github.com/traderhall757-arch/rust-sci-verify/pull/180)): findings 109, 225, 226, 227 and 229 in a new held patch for scirs2-integrate 0.6.6, `fixes/scirs2-integrate/0001-*.patch`, copied in `crates/scirs2-integrate-fix`. **The method:** `quad`, `quad_vec` and `cubature` share one new module, globally adaptive Gauss-Kronrod integration as in QUADPACK (Piessens and others, 1983; no code copied), with three
    additions: a sample next to each end shows what the outermost node misses, the change that a split makes counts as an error of its parts, and next to a pole the panels shrink faster than by halves. `cubature` nests it and carries the inner errors along. `tanhsinh` (Takahasi and Mori 1974) gets nodes up to 1e-304 from the ends, a change of variable for each infinite range, and splits. `trapezoid` and `simpson` use compensated sums.
    **Points:** `quad` 7 of 97 wrong before, `quad_vec` 46 of 97, `tanhsinh` 25 of 97 and 1 of 24, `cubature` 24 of 24, `nquad` 22 of 40, `trapezoid` 8 of 40, `simpson` 7 of 35; none after. **New: finding 333** (high) with two datasets, `quad_line` (36 points) and `quad_log` (25): `tanhsinh` gives the integral of the whole line for every range from infinity down, sqrt(pi) for every function that equals e^(-x^2) at five
    points, and nonsense for logarithms on the whole line; wrong at 21 and 11 points (3 of them 227), the patch at none. **Off the grid** (seeds 13101 to 13104, asked for 1e-10): 9,330 results for 3,630 random integrals, the release wrong at 3,917, the patch at 3 (one kink, off by 2.8e-10, and two bell curves on the whole line that lie between the first nodes of `tanhsinh`). **Other users of the changed code:** `romberg` the same to
    rounding, `nsum` better (39 of 500 sums off by more than 1e-6 before, none after). The release's unit tests pass (1,720, 7 new; `test_infinite_integral` calls `tanhsinh` instead of a private function that is gone). **Speed:** `quad` 0.5 times as long for e^x and 2.9 times for sqrt(x), `quad_vec` 0.1 to 1 times, `tanhsinh` 0.7 to 1.4 times, `nquad` 19 times for e^(xy) (13 microseconds; 529 evaluations instead of 49).
    **Left:** in four and more dimensions the default accuracy of `cubature` is out of reach with the default `max_evals`, which `converged = false` says now; next to a pole at a point other than 0 `quad` gets about 8 digits and gives an error if asked for more. **Seen, not fixed:** `nsum` leaves out the last term where the steps add up to a little more than the end (0 to 0.3 by 0.1) and gives 0 with
    `success = true` for a sum from minus to plus infinity; its error leaves out the integral for the tail; `quad` with `use_simpson` reports an error of 1e-8 and `converged = true` whatever comes out. **Checks changed:** three lists of expected failures for 333 and 227; 25 mutants excluded in `.cargo/mutants.toml`, each with its reason. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 334, next question 30.
  - **Part 131, scirs2-special and scirs2-core** (second pull request, [PR #181](https://github.com/traderhall757-arch/rust-sci-verify/pull/181)): findings 148, 154 to 161, 238 and 265 to 267 in a new held patch for scirs2-special 0.6.6, `fixes/scirs2-special/0001-*.patch`, copied in `crates/scirs2-special-fix`, and 202 and the rest of 168 in one for scirs2-core 0.6.6, `fixes/scirs2-core/0001-*.patch`, copied in `crates/scirs2-core-fix`; `check-scirs2-special` checks both.
    **The methods:** `hyp2f1` in double-double arithmetic with Pfaff's transformation, the power series and the two series in 1 - z (DLMF 15.8.1, 15.8.4), interpolated in b next to a whole c - a - b. `faddeeva_complex` by the trapezoidal rule with the residue of the pole (Chiarella and Reichel 1968, Hunter and Regan 1972, Al Azah and Chandler-Wilde 2021), and `fresnel` through it above 1.5 (DLMF 7.5.10). `lambert_w` from closer first guesses, with a series next to -1/e, by
    Newton's method for w + ln w = ln z (Corless and others 1996). `k0` by its power series up to 2 and the integral DLMF 10.32.9 above. `loggamma_complex` with the Taylor series at 2 (DLMF 5.7.3). The others with `ln_1p`, `exp_m1` or another order of the operations. scirs2-core: ln z and ln a where z / a rounds to 0, and two Newton steps with the logarithm of the tail for probabilities below 1e-290, as the fourth scirs2-stats patch has them.
    **Points wrong before, none after:** Fresnel 382 of 1,162, `hyp2f1` 1,637 of 5,648, `faddeeva_complex` 2,187 of 2,978, `lambert_w` and `lambert_w_real` 1,817 of 4,031, `inv_boxcox` 118 of 1,261, `loggamma_complex` 66 of 2,120, `boxcox` 49 of 116, `logit` 40 of 351, `k0` 39 of 172, `gammainccinv` 27 of 368, `expit` 11 of 625, `logsumexp` 8 of 296, `ellipk` 4 of 269, `beta` and `betaln` 2 of 666 each: 6,389 in all.
    **Off the grid** (seeds 13106, 13107 and 13109): 5,417 arguments of `hyp2f1` and 24,038 of the other functions, of which the release has 10,412 wrong; the patch none (worst 1.8e-14), but `hyp2f1` returns an error at 64 of 5,417, where the terms cancel beyond 31 digits (a parameter of about 30 or more); 719 gamma quantiles, 118 wrong before, none after, and 1,351,005 other results of scirs2-core the same to the last bit.
    **Other users of the changed code** (seed 13108, 500 arguments each): `voigt_profile` 307 wrong before, none after; `k0e` and `k0_complex` on the real axis 138 and none; `gamma_complex` and `beta_complex` right before and after; the rest wrong for reasons of their own, below. The releases' unit tests pass (1,185 with 11 new, 2,094 with 2 new). scirs2-core's own tests of its lock-free containers are not steady, in the published 0.6.6 as well: in 36 runs of the 156 tests of `lock_free` and `concurrent` one ended in a segmentation fault and 4 in a failed `scheduler_runs_tasks`, and `distributed::lock_free`'s `test_stack_concurrent_push_pop` ran on for more than 3 seconds in 6 of 300 runs (normally far below one). `check_fixes.py` therefore runs the tests of `numeric`, the only module that uses the changed file (119 tests); all 2,094 passed here in 4 of 5 runs, the fifth failed `scheduler_runs_tasks`. **Speed:** `hyp2f1` 15 microseconds instead of 0.27, `faddeeva_complex` 0.4 times as long, `lambert_w` 0.3 times, the rest 0.8 to 1.3 times.
    **Seen, not fixed** (each compared with mpmath at a few points or, where a number of points is given, at 500 random ones; scirs2-special): `ellipe` is 0.7% off at m = 0.3 (1.4353, true 1.4454) and has no dataset; `wright_omega` wrong at all 500 and `wright_omega_real` an error or NaN below about -5 (149 of 500; true value e^x and less); `mod_fresnel_plus` and `mod_fresnelminus` wrong at all 500 of each; `k1`, and `k1_prime` and `kv` of whole order through it, up to 1.7e-7 off for x up to 8 (`k1_prime` at 345 of 500);
    `boxcox1p` and `inv_boxcox1p` with the loss of 238 and 157; `ellipkm1` infinite below 1.1e-16 (1e-20: 24.41); `erfc_complex` and `erfcx_complex` right to 5 digits at |z| = 4; `logsumexp` of nothing but NaN is minus infinity, and infinity beside a NaN is infinity, which the conventions accept; `k0` of a negative number is infinity. **Not in the fix crates:** `beta_parts` of scirs2-special and `ln_gamma_prefix_dd` of scirs2-core, each a few new lines in a long function that stays as it is; tests in the patches cover them. **Checks changed:** none for data that existed. 120 changes that the mutation check tries are excluded in `.cargo/mutants.toml`, each with its reason (most alter only a starting value, the number of steps, a digit below rounding, or which of two right formulas is used at exactly the limit; 14 make a loop endless, which shows as a timeout, each tried by hand). No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 334, next question 30.
  - **Part 131, scirs2-interpolate** (third pull request, [PR #182](https://github.com/traderhall757-arch/rust-sci-verify/pull/182)): findings 111, 130, 231, 232, 235 and 243 to 245 in a new held patch for scirs2-interpolate 0.6.6, `fixes/scirs2-interpolate/0001-*.patch`, copied in `crates/scirs2-interpolate-fix`. **The methods:** everything runs on differences. Outside the data, B-splines run de Boor's algorithm on the differences from the smallest coefficient of the window,
    and `make_interp_bspline`, `make_lsq_bspline` and the splines on grids solve for the residuals too, which gives what rounding left out of the coefficients (iterative refinement); PCHIP uses the power form of its end piece. Clough-Tocher takes a triangle from its first corner and forms the gradients' system in units of the distances. `RectBivariateSpline` fits the differences from one value where they are exact, in units of their size above 1e150.
    Uneven weights (a factor of more than 10) get rotations with twice the working precision (Dekker 1971; Cox and Higham 1998). Distances whose squares leave the range are formed in units of their size. **Points wrong before, none after:** `clough_tocher_offset` 19 of 26, `rect_bivariate_spline` 9 of 64, `nearest_nd` 4 of 38 for two functions each, `clough_tocher` 4 of 31, `pchip_extrapolate` 3 of 26, `interp1d_extrapolate` 3 of 240,
    `lsq_spline_extrapolate` 3 of 72, `interpn_extrapolate` 3 of 47, `lsq_spline` 2 of 72, `splprep_knots` 2 of 36, `univariate_spline_extrapolate` 1 of 53: 57 in all, worst error now 9.5e-16. **Off the grid** (seeds in the findings): 3,190 random cases, 1,288 wrong before, 3 after (Clough-Tocher surfaces with values of 1e-6: its `tol` is an absolute number, as in SciPy). **Other users of the changed code** (240 random data sets, 48 functions or uses):
    inside the data every spline, derivative, integral, PCHIP curve, grid, smoothing and multiscale spline is the same number as before, bit for bit; outside the data they differ only where values are far from zero, for the better. Shepard's method and the average of the k nearest points, wrong or refused at sizes of 1e-160 and 1e160, agree with the same points at size 1. **The crate's own tests** pass (1,271 unit tests, 10 new, and 69 files of integration tests); one
    compared bits outside the data and does so inside now. They found a fault in the first version of the fix, which took the differences from the first coefficient: next to a much larger one the small ones were lost. **Speed:** a point outside a spline 1.4 times as long (59 nanoseconds), making a spline 1.4 times, a least-squares fit 1.5 times and with uneven weights 6 times (82 microseconds for 100 points), a derivative of `RectBivariateSpline` at one point twice (3 microseconds), the rest 1 to 1.2 times.
    **Seen, not fixed:** derivatives and integrals of B-splines through values far from zero lose digits outside the data (an antiderivative up to 1.5e-10, for part 140); derivatives of `SmoothBivariateSpline` and `LSQBivariateSpline` solve for z itself, like the release's `RectBivariateSpline` (244), and have no dataset. **In the fix crate** the tree of the nearest-point search is a plain list, and what the patch leaves as it is comes from the release; the patch itself was run on every dataset point and every random case above.
    **Checks changed:** no list, tolerance or dataset; 24 mutants that no test can notice are excluded in `.cargo/mutants.toml`, each with its reason. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. **Part 131 is done.** Next finding number 334, next question 30.
  - **Part 132, anofox-statistics** (first pull request, [PR #183](https://github.com/traderhall757-arch/rust-sci-verify/pull/183)): findings 088, 100, 105, 119, 120, 122, 169, 170, 183 to 186 and 204, and the new 334 (the one-sample and the paired t-test far from zero and at extreme sizes) and 335 (the interval of a correlation next to 1 and -1), in a new held patch for anofox-statistics 0.10.1,
    `fixes/anofox-statistics/0001-*.patch`, copied in `crates/anofox-statistics-fix`. **The methods:** sums about the first value in twice the working precision (Dekker 1971) and in units of the data's size; 1 - r^2 from the residuals; Yates' correction of at most |O - E| in whole numbers; the studentized range by the trapezoidal rule (Trefethen and Weideman 2014) with an integral for each tail.
    The normal and t distributions are the patch's own (Chiarella and Reichel 1968, Hunter and Regan 1972; DLMF 8.17.20, DiDonato and Morris 1992), because the crate takes them from statrs 0.18.0 and the held statrs patch is for 0.19.1. **Points wrong before, none after** (worst error now 2.0e-13): `ptukey` 634 of 750, `qtukey` 545 of 630, `mann_whitney_u` 280 of 513, `wilcoxon_signed_rank` 116 of 236, `t_test` 84 of 265,
    `kendall` 62 of 79, `t_test_one_sample` 45 of 371, `pearson` 42 of 144, `chisq_test` 25 of 85, `spearman` 6 of 59: 1,839 of 3,132 in all. **Off the grid** (seeds in the findings): about 4,500 random samples, tables and arguments; the release wrong at a third to nearly all of each kind, the patch at none beyond 1e-12 (Tukey 1e-11), but for limits that cancel to nearly 0, where SciPy loses the same.
    **Other users of the changed code** (1,500 random samples): every other function that takes the distributions moves by at most 1e-9, towards the true value, but for p-values of `tukey_hsd` near 1e-14, which the release rounds away. **The crate's own tests:** 264 unit tests pass, 23 new and 2 corrected (they expected p = 1 with every value tied); 263 more need R's results, which the published crate leaves out, and fail with and without the patch.
    So its two comparisons of `ptukey` and `qtukey` with R were not run, and may need wider limits. **Speed:** a t-test of 10 values 1.3 times as long, `pearson` 4 times for 10 pairs and 12 for 1,000 (56 microseconds), the studentized range the same to 3.5 times.
    **New datasets** (138 points): `ttest_1samp_wide`, `ttest_1samp_constant`, `mannwhitneyu_tied`, `pearsonr_ci` and `chi2_contingency_tiny`. Findings 184 and 186 cover more now: constant samples in `t_test_one_sample`, every value tied in `mann_whitney_u`, and p = 1 for a statistic below 1e-15.
    **Seen, not fixed** (each compared with mpmath at a few points): `g_test` near independence ([[1e8, 1e8 + 100], [1e8 + 1, 1e8]]: 2.5547e-5, true 2.5502e-5) and for an empty row (0 and p = 1, like 184); `one_way_anova`, `yuen_test` and `partial_cor` of values far from zero (at 1e12 off by 2e-4, 5e-5 and 40%); these, `brown_forsythe` and `tost_*` have no answer at sizes of 1e160 and 1e-165.
    **Checks changed:** lists of expected failures for the new data and findings; 34 mutants that no test can notice are excluded in `.cargo/mutants.toml` in 24 entries, each with its reason (the exact limit between two right formulas, the start of an iteration, terms too small to count); the two crates' tests stop at the time limit that the mutation jobs set, like those of `check-scirs2-stats`. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 336, next question 30.
  - **Part 132, cdflib** (second pull request, [PR #184](https://github.com/traderhall757-arch/rust-sci-verify/pull/184)): findings 086, 196 to 199 and 213 to 218, and the new 336 (the lower quantiles), in a new held patch for cdflib 0.4.4, `fixes/cdflib/0001-*.patch`, copied in `crates/cdflib-fix`. **The shared cause** of 086, 196, 197, 198, 213 and 336 is one root search, CDFLIB's: it stops within 1e-10 or a relative 1e-8, and `dzror` compares signs by a product that underflows below about 1e-158.
    **The methods,** in a new module `tails`: densities in the saddle-point form in two doubles (Loader 2000); tails from parameters of 1,000 on and below 1e-200 by an integral without cancellation (double exponential rule, Takahasi and Mori 1974); quantiles by Newton's method on the logarithm of the smaller tail, which is concave, from a bound of the root for gamma (Laurent and Massart 2000) and from the mean for beta;
    F and t quantiles from the odds of a beta one; the binomial count by bisection; signs compared as signs in `dzror`. **Points wrong before, none after** (worst error now 3.7e-13): upper quantiles of beta 1,006 of 1,127, F 677 of 1,127, the binomial 509 of 1,277, t 274 of 475, chi-squared 265 of 345, gamma 73 of 368 and normal 9 of 138; lower quantiles of beta 1,423 of 1,620, F 1,023 of 1,620,
    chi-squared 307 and gamma 23 of 432, t 282 of 513, normal 9 of 138; densities 342 of 6,623; tails 24 of 15,280: 6,246 of 31,515 in all. **Off the grid** (seeds in the findings): 194,167 random cases with the final version, the release wrong at about 52,000, the patch beyond the limit at 5, each explained by rounding in finding 086.
    **Other users of the changed code** (24 functions, 6,000 random inputs each): the same bit for bit for probabilities above 1e-150; below, where the release is nearly always wrong, mostly right now. **The crate's own tests** all pass; the ones that compare quantiles with the Fortran tables bit for bit allow the search's own tolerances now, because the tables hold its errors.
    **Speed:** tails as before; a quantile 1.5 to 5 times as long (at most 6 microseconds), a density 2.6 to 5 times (at most 0.5); for parameters of 1,000 and more a tail takes 3 to 7 microseconds instead of 0.1 to 0.25, a gamma quantile 15 and a binomial one 160 for parameters 10,000 times the usual ones.
    **Seen, not fixed** (compared with mpmath): `FisherSnedecor::pdf` at 36 of 2,155 points of `f_pdf` (up to 9.7%), `Poisson::pmf` at 45 of 525 (up to 2.5e-7; the negative binomial's has the same form), `Binomial::inverse_cdf` at 26 of 1,713 of `binom_ppf`; the inverses of the Poisson, negative binomial and noncentral distributions and the searches for parameters keep the search's tolerances;
    noncentral lower tails and a few beta searches for probabilities below 1e-200 stay wrong. Limits of the patch: a gamma tail is 0 where rate times x underflows, and a beta or F quantile can be NaN for a parameter below 2.2e-308. **In the fix crate** the change of `dzror` is left out, because no copied item uses it; the patch's tests cover it.
    **Checks changed:** expected failures of the release's six lower quantiles, each citing finding 336 (`crates/check-cdflib/src/expected_lower.rs`); the tests of `check-cdflib` and the fix crate stop at the time limit that the mutation jobs set; 49 mutants that no test can notice are excluded in `.cargo/mutants.toml` in 31 entries, each with its reason (the exact limit between two right formulas, the start or the speed of an iteration, the scale of an integration rule). No dataset, tolerance or signature changes. Held: nothing went to any other project. The gap total stays 906.6. **Part 132 is done.** Next finding number 337, next question 30.
  - **Part 133, puruspe** (first pull request, [PR #185](https://github.com/traderhall757-arch/rust-sci-verify/pull/185)): findings 005 to 008, 058 to 064 and 263, and the new 337 to 339, in a second held patch for puruspe 0.4.4 on top of the first, `fixes/puruspe/0002-*.patch`, copied in `crates/puruspe-fix`. The first patch is unchanged.
    **The methods:** the Bessel functions of both kinds take their power series below x = 2 and Hankel's expansions from x = 25 on, and their recurrences divide by 2^512 where a value passes that; the cause of every wrong `Jn` and of a third of the wrong `In` was `ldexp`, which gives infinity where a result is too small. `erf` and `inverf` have Maclaurin series around 0, `inverfc` works with the logarithm of erfc for tiny probabilities.
    `beta` takes the prefactor of the first patch. `dawson` is Rybicki's method (1989) with each weight at its own term and the step 1/4, with a series at each end, and `faddeeva` takes the same asymptotic series next to the axes. All formulas are the DLMF's.
    **The Lambert W functions** (063, 064, 263) are the lambert_w crate's, which has its own authors. The patch puts a module of puruspe in front of it: series next to -1/e and 0 for the real functions, and a complex function of its own, the one of the scirs2-special patch (Corless and others 1996). So puruspe's users need no release of the other crate, whose newest version has the same faults (264). `sp_lambert_w0` and `sp_lambert_wm1`,
    which had 7 digits, return the same as the full ones.
    **Points wrong before, none after:** `faddeeva` 1,048 of 2,978, `lambert_w` 821 of 3,731, the four real Lambert W functions 524 of 812, `beta` 582 of 666 (226 of them through `ln_gamma`, which the first patch fixes), `dawson` 256 of 357, `inverf` 109 of 263, `erf` 94 of 211, `ldexp` 87 of 231, `Jnu_Ynu` 84 of 400, `In` 76 of 312, `Inu_Knu` 65 of 537, `Jn` 27 of 810, `Kn` 16 of 413, `inverfc` 10 of 138, `frexp` 6 of 23: 3,805 in all.
    The patch also passes all 324 points of `faddeeva_huge` (arguments next to the largest double), on which the release has no check and is wrong at 162. **New findings,** all high: **337**, `Kn` and the K of `Inu_Knu` are 0 above about x = 714 whatever the order (K_1000(1000) = 1.3e-233); **338**, `In(1, x)` is about 0 for x from -15 down; **339**, `ldexp` and `frexp` themselves, which are public. **Four new datasets** (487 points): `kv_large`, `iv_negative`, `ldexp`, `frexp`.
    mpmath's own `besselk` is wrong for large orders (a negative K at (546.18, 521.41) with 30 digits), so `kv_large` is made by the upward recurrence, checked with the Wronskian and an integral.
    **Off the grid** (seeds 13301 and 13302, scratch scans): 11,500 arguments of the other functions, the release wrong at 11% (W_-1) to 91% (`beta`) of them depending on the function, the patch at none; 3,000 arguments of the Bessel functions, each with the derivatives, orders up to 1e4 and x up to 1e12: none wrong by more than the rounding of the input costs. **Other users of the changed code:** `frexp` and the polynomials are also used by `erfc`, `erfcx` and `gamma`, which give the same verdicts as before;
    the cached Bessel functions call the fixed ones. **puruspe's own tests** pass (11 new); two lines expected W = -1 at the double -0.36787944117144233, which is below -1/e, and expect NaN now. **Speed:** `beta` 2.7 times as long (169 nanoseconds), `In` 1.9 times from x = 2 on, `Inu_Knu` and `Jnu_Ynu` below x = 25 1.2 to 1.6 times; `Jnu_Ynu` above 25 and up to 37 times faster, `erf` below 1/2 8 times, `inverf` and `inverfc` 1.6 times (`fixes/README.md`).
    **What stays wrong:** `besseljy` still panics for an order above 1e7 with x more than 9,800 above it, and a derivative that is a subnormal number can be off in the tenth digit. **Checks changed:** lists of expected failures for the three new findings; changes that the mutation check tries and no test can notice are excluded in `.cargo/mutants.toml`, each with its reason. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 340, next question 30.

  - **Part 133, special** (second pull request, [PR #186](https://github.com/traderhall757-arch/rust-sci-verify/pull/186)): findings 014 to 018 and 264, and the new 340, in one held patch against special 0.14.2, `fixes/special/0001-*.patch`, copied in `crates/special-fix`. **Part 133 is done.**
    **The methods:** the incomplete beta and gamma functions take their common factor in the form of DiDonato and Morris (ACM TOMS 12 and 18), in which nothing cancels, with a series, a continued fraction and the expansions of Algorithm 708 and of Temme for large parameters. `inv_inc_beta` is Newton's method on the logarithm of the smaller tail, which is concave, so it needs no bracket and always ends.
    `ln_beta` comes from the same factor, with a Taylor series next to its zero. `digamma` has a Taylor series at its zero, and it and `trigamma` take the exact distance to the nearest pole. Lambert W has the series of the puruspe patch (063) in front of the `lambert_w` crate, whose version 2.0.5 has the faults of 1.2.34. All formulas are from these papers and the DLMF.
    **Points wrong before, none after:** `inv_inc_beta` 462 of 1,620, `ln_beta` 311 of 666, `inc_beta` 236 of 1,033, `lambert_w0` 113 of 300, `inc_gamma` 48 of 781, `trigamma` 31 of 943, `lambert_wm1` 18 of 106, `digamma` 7 of 949: 1,226 of 6,398. Worst error of the patch 3.0e-13 (`betainc_large`). **New finding: 340** (high), `ln_beta` subtracts logarithms much larger than the result: 0 instead of -46.05 at (1, 1e20). The dataset `betaln` was there already.
    **Off the grid** (seed 13345, scratch scans): 33,186 arguments, the release wrong at 5% (`trigamma`) to 56% (`lambert_w0`) of them depending on the function (its `inv_inc_beta`, which can hang, was not run), the patch at none; and a million quantiles with shapes from 1e-4 to 1e300, each tested on both sides. 15,000 more with a shape below 0.1 led to one more method, the logarithm of the series for a shape up to 1/2. **Other users of the changed code:** none in the crate but the functions themselves; `gamma`, `ln_gamma`, the error functions and the elliptic integrals are untouched.
    **The `f32` versions** have the same faults in the release (`digamma` up to 6,260 ulps off, `trigamma` 2,610); they call the `f64` ones now and were within half an ulp at every argument tried. **special's own tests** pass (six new); two cases of `inc_gamma` expected 0 where the result is a subnormal number. **Speed:** `inc_beta` 3 times as long for ordinary parameters (0.4 microseconds) and a tenth of the time at 1e5, `inv_inc_beta` about twice as long below 1,000 and half at 1e4, `inc_gamma` 1.1 to 1.6 times and a seventh at 1e5, `ln_beta` 3.5 times (`fixes/README.md`).
    **What stays wrong:** no wrong value was found. Quantiles for a shape of about 0.001 can be off by 2.3e-13, as such a shape magnifies the rounding error of the probability a thousand times. **Checks changed:** the list of expected failures for 340; `Cargo.toml` turns debug assertions off for `special-fix` alone, so that the tests see what an optimized build returns outside the domains; changes that the mutation check tries and no test can notice are excluded in `.cargo/mutants.toml`, each with its reason. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 341, next question 30.

  - **Part 134, linregress, ndarray-stats, ndarray-interp, lsap and u-numflow** (first pull request, [PR #187](https://github.com/traderhall757-arch/rust-sci-verify/pull/187)): findings 101, 175, 176; 180, 181, 182; 096, 230; 104, 236; 143, 237, and the new 341, in one held patch for each crate (`fixes/<crate>/0001-*.patch`), copied in `crates/<crate>-fix`.
    **The methods:** linregress takes each column relative to its first value and in units of its size, makes the columns orthogonal with numbers of twice the digits of a double (Dekker 1971), and has a new tail of Student's t (DLMF 8.17.20; DiDonato and Morris, ACM TOMS 18). ndarray-stats and u-numflow take the central moments in units of a power of two near the largest deviation and keep the rounding errors of the sums;
    in ndarray-stats the binomial coefficients were also those of one order too high. In ndarray-interp one entry of the matrix for a not-a-knot end was the wrong step, and steps are divided by each other before they multiply a value, for x and y of any two sizes (the note of part 123 on 230). lsap accepts infinite costs and keeps the path lengths with twice the digits. u-numflow's Box-Cox functions use `exp_m1` and `ln_1p` down to |lambda| = 1e-25.
    **Points wrong before, none after:** u-numflow 300 (118 of them `inverse_box_cox`, 81 the adjusted `skewness` and `kurtosis`, none of which a check covered before), ndarray-stats 101, ndarray-interp 54, linregress 22, lsap 18: 495 in all. **New finding: 341** (low), `inverse_box_cox` loses 1e-16 / |lambda| for a small lambda. No new dataset: `inv_boxcox` was there. Finding 237 now names the adjusted functions too.
    **Off the grid** (seeds 13401 to 13405, scratch scans against mpmath or exact arithmetic): 3,200 matrices, 600 regressions with one to four regressors, 1,200 samples and some of a million values, 2,974 Box-Cox points and 1,500 splines. Wrong with the patches: 9 splines with a not-a-knot end and steps that differ by factors near 1e12 (worst 1.6e-8; SciPy has 8 such, worst 3.5e-8), and 5 inverse Box-Cox points where 1 + lambda y is within rounding of 0.
    **Results that should not change:** every other kind of spline is the release's to 1e-14, ties of whole-number costs are broken the same way, and regressors that depend on each other give the same smallest parameters. **The crates' own tests** pass; in linregress three expected values were rounding errors and are corrected (`fixes/README.md`). A test of u-numflow's gamma function, `the_gamma_holds_its_digits_to_a_shape_of_1e10`, fails for the release too, so CI runs its unit tests only.
    **Speed:** lsap 1.7 to 2.1 times as long for fractions, 1.2 to 1.7 for whole numbers; linregress 1.1 (10 points) to 2.6 times (1,000); ndarray-stats `skewness` 1.1 (10 values) to 2.6 times (1,000), `geometric_mean` up to 1.25; u-numflow `skewness` 4.2 times, its transforms and the splines the same.
    **Seen, not fixed:** ndarray-stats `harmonic_mean` and `mean` add without keeping rounding errors, so they lose digits for a million values; u-numflow's `WelfordAccumulator` squares and cubes deviations as they are, so it cannot hold for extreme sizes; lsap with costs whose sizes differ by more than 1e31 times; ndarray-interp panics for an x whose whole range is below 1e-308; linregress takes a residual below about 1e-30 of the largest value for 0.
    **Checks changed:** the list of expected failures for 341, and the lists of 237 now also for the two adjusted functions; lints allowed in the copied code of ndarray-interp and lsap (listed in the crates, with the reason); changes that the mutation check tries and no test can notice are excluded in `.cargo/mutants.toml`, each with its reason. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 342, next question 30.
    Ten mutants in the copied code are excluded with reasons in `.cargo/mutants.toml`, and `scripts/check_fixes.py` changed: upstream tests run with the Rust version of `rust-toolchain.toml` (they
    ran with the newest one of the machine), and a fix crate whose published source has compiler warnings of its own says so with `upstream_warnings`, with a reason; then the warnings are reported
    and not errors, and every test still runs (lsap: names like `SR`; ndarray-interp: two left out lifetimes).

  - **Part 134, quadrature, numeris, gauss-quad and quad-rs** (second pull request): findings 090; 224, 228; 107; 242, in one held patch for each crate, copied in `crates/<crate>-fix`.
    **The methods:** quadrature's tanh-sinh rule is applied to parts, the one with the largest error is split, and its nodes reach to the smallest distance from an end. numeris' `adaptive_simpson` splits at the golden ratio first, checks each piece at an uneven place and shares the tolerance by the errors. quad-rs takes the difference of its two sums as the error, without QUADPACK's power of 1.5, compares one more
    sample next to each end with the polynomial through the nodes, and counts the change of a split. The rules on equal steps in numeris and gauss-quad keep the rounding errors of their sums (Ogita, Rump and Oishi 2005).
    **Points wrong before, none after:** numeris 30, quadrature 20, gauss-quad 15, quad-rs 1: 66 in all. No new finding. gauss-quad's `Midpoint` has the fault of 107 too and is in the patch; SciPy has no match for it, so no dataset.
    **Off the grid** (seeds 13421 to 13423, closed forms in mpmath or exact fractions): 3,600 integrals of 12 kinds at each of the targets 1e-10, 1e-6 and 1e-3, for quadrature, numeris and quad-rs; 20,000 kinks and 3,000 jumps for quad-rs; 1,500 sums of up to a million steps. None is wrong with the patches (wrong in the release at 1e-10: quadrature 1,456, numeris 72 and 1,029 errors, quad-rs 22, and 344 of the 23,000).
    **Results that should not change:** the evaluations and results of 45 integrals for each of the three are tested (`crates/check-<crate>/src/fix.rs`), and smooth functions stay right to the last digits. **The crates' own tests** pass; three of quad-rs expected an error for a peak that is now integrated, and have a narrower one.
    **Speed:** quadrature 2 to 4 times as long for smooth functions and up to 19 times at a kink; numeris 2 to 4 times, and more at steep ends; quad-rs up to 1.15 times; the rules on equal steps 2.2 to 3 times where the function costs nothing.
    **What stays:** a steep pole at an end other than 0, such as (1 - x)^-0.5 on [0, 1], where the doubles are too far apart: quadrature says so in its estimate, numeris and quad-rs give an error. numeris gives an error for a pole inside the range. No rule sees a peak between all its samples.
    **Checks changed:** none but lints allowed in the copied code. No signature changes. Held: nothing went to any other project. The gap total stays 906.6. Next finding number 342, next question 30.

### The whole statrs patch in sum (parts 73 to 79, 121 to 123 and 126 to 128)

One patch against the published statrs 0.19.1, in seventeen parts, copied in `crates/statrs-fix` and held: nothing went to statrs.

- **Findings:** 102 are about statrs. The patch fixes 99 in full. Two keep listed points: 069 (`inverse_cdf(1)` keeps its `u64::MAX`, by question 16's rule; the new `try_inverse_cdf` gives an error) and 066 (21 quantiles at q = 5e-324). 136 (random draws of `Beta` for small shapes) is untouched, for part 139.
- **Points:** 17,620 reference points that the release has wrong pass: 6,826 from parts 1 to 7 of the patch, 798, 1,795, 97, 2,122, 1,623, 3,016 (less 2 quantiles at 5e-324 that turn wrong), 140, 28, 502 and 675 from parts 8 to 17.
- **What stays wrong,** in the data: 77 points of 069 and 21 of 066. Outside the data: `anderson_darling` is infinite where a tail of a distribution other than `Exp` and `Normal` is below the smallest double; `DiscreteUniform::median` and `MultivariateNormal::entropy` (medians and entropies are skipped); the draws of `Beta` (136) and `Gumbel` (always NaN), for part 139.
- **For users:** no signature changes. Three new methods, `DiscreteCDF::try_inverse_cdf` and `ContinuousCDF::ln_cdf` and `ln_sf`, and one new variant of the non-exhaustive `InverseCdfError`. The changes in kind and the speed of every part are in `fixes/README.md`.
- **Gap map:** the scores judge published crates, so the total stays 906.6. Once statrs has a release with the patch, 40 rows with a full match, worth 355.5, would go to gap 0, and the four partial ones (`gaussian_kde`, `rv_continuous`, `t.interval` and `t.moment`, 31.5) would fall from gap 3 to 1, to 10.5: 906.6 would become 530.1. (Part 127 counted 41 rows worth 361.5, with `t.interval` as closed.)
  The rows: `t.ppf`, `t.sf`, `t.cdf`, `t.pdf`, `t.logpdf`, `digamma`, `chi2.ppf`, `chi2.sf`, `chi2.cdf`, `chi2.pdf`, `skew`, `norm.cdf`, `norm.sf`, `ndtr`, `binom.cdf`, `binom.sf`, `binom.pmf`, `binom.ppf`, `f.sf`, `f.cdf`, `f.ppf`, `rankdata`, `betaln`, `beta`, `beta.cdf`, `beta.sf`, `beta.pdf`, `beta.ppf`, `chisquare`, `gamma.pdf`, `gamma.ppf`, `gamma.sf`, `gammainc`, `gammaincc`, `mannwhitneyu`,
  `ttest_1samp`, `expit`, `logit`, `gmean` and `multivariate_normal.logpdf`.

### The whole scirs2-stats series in sum (parts 115, 129 and 130)

Seven patches against the published scirs2-stats 0.6.6, one on top of the other, copied in `crates/scirs2-stats-fix` and held: nothing went to scirs2.

- **Findings:** 55 are about scirs2-stats. The series fixes all of them, and the scirs2-stats half of 202.
- **Points:** all 10,437 reference points that the release has wrong pass: 120, 757, 1,344, 4,044, 398, 3,288 and 486 from patches 1 to 7. (32 of the last are of `correlation_matrix_parallel_advanced`, shown by a test in the patch; the fix crate holds the rest.)
- **What stays wrong,** in the data: nothing. Outside the data: F and p of `one_way_anova` where F is above 1.8e308 (308); the default `ppf` above 1/2 for a distribution without `upper_tail` and `support` (246); the beta and F distributions next to the mean where both shapes are above about 1e17 (201); a panic in debug builds in scirs2-core's gamma routines for their other callers (168, for part 131). What was seen and not compared is listed at the end of part 130's entry. Entropies and medians are skipped.
- **Missing, not wrong:** exact p-values of `wilcoxon` and `ks_2samp`, the `zsplit` option of `wilcoxon`, a public function for the studentized range.
- **For users:** no signature changes. Two provided methods of `ContinuousDistribution`, `upper_tail` and `support`. The changes in kind and the speed of every patch are in `fixes/README.md`: most tests, all correlations and the quantiles of F and beta get faster; `skew` and `kurtosis` take 5 to 6 times as long, `linregress` 2 to 10 times, a chi-square quantile 1 to 4 microseconds instead of 0.07, `tukey_hsd` 0.1 ms for each pair of groups.
- **Gap map:** the scores judge published crates, so the total stays 906.6. Once scirs2-stats has a release with the series, 11 rows that the statrs patch does not close, worth 160.0, would go to gap 0: `pearsonr` (39), `kurtosis` (24), `spearmanr` (24), `kendalltau` (18), `linregress` (18), `ttest_ind` (15), `chi2_contingency` (9), `iqr` (9), `chi2.isf` (2), `beta.isf` (1) and `gamma.isf` (1). With releases of both, 530.1 would become 370.1.
  It would also cover 23 of the rows that the statrs patch closes, worth 218.0: the t, chi-square, F, beta and gamma distributions, `skew`, `chisquare`, `mannwhitneyu`, `ttest_1samp` and `multivariate_normal.logpdf`.

### The whole scirs2-signal patch in sum (parts 112 to 114, 117, 143, 146 and 150)

One patch against the published scirs2-signal 0.6.6, copied in `crates/scirs2-signal-fix` and held: nothing went to scirs2.

- **Findings:** 36 are about scirs2-signal. The patch fixes all of them.
- **Points:** all 2,571 reference results that the release has wrong pass: 1,633 up to part 117, and 938 from part 150.
- **What stays wrong,** in the data: nothing. Outside the data: what the second entry of part 150 lists, but for 332, which is fixed since.
- **For users:** no signature changes. The changes in kind and the speed are in `fixes/README.md`. The largest: windows, filter designs and spectra get other (right) values, Wigner-Ville frequencies halve, the Wiener filters take noise out, `bicoherence` lies between 0 and 1, so thresholds need new numbers, `RootMUSIC` finds the right directions, and the kernels of `cohens_class` get radians per sample.
- **Gap map:** the scores judge published crates, so the total stays 906.6. Once scirs2-signal has a release with the patch, eight rows worth 51.0 would go to gap 0: `get_window` (10.5), `hilbert` (10.5), `savgol_filter` (9.0), `freqz` (6.0), `cheby2`, `firwin` and `tf2zpk` (4.5 each) and `detrend` (1.5). With releases of statrs and scirs2-stats too, 370.1 would become 319.1.

### The scirs2-integrate patch in sum (part 131)

One patch against the published scirs2-integrate 0.6.6, copied in `crates/scirs2-integrate-fix` and held: nothing went to scirs2.

- **Findings:** 8 are about scirs2-integrate. The patch fixes 6 in full: 109, 225, 226, 227, 229 and 333. The other two, 108 and 110, are ODE solvers, for part 136.
- **Points:** all 172 reference results of these six that the release has wrong pass: 46, 7, 46, 29, 15 and 29.
- **What stays wrong,** in the data: nothing. Outside the data: narrow bell curves on the whole line that lie between the first nodes of `tanhsinh`, and what part 131's entry lists as seen.
- **For users:** no signature changes. `nquad` and `cubature` take more evaluations, keep to `max_evals` and can report `converged = false`; `quad` refuses infinite limits, for which it gave NaN. The rest, and the speed, are in `fixes/README.md`.
- **Gap map:** the scores judge published crates, so the total stays 906.6. Once scirs2-integrate has a release with the patch, `dblquad` would fall from gap 3 to 1 (6.0 to 2.0), because `nquad` takes rectangles only: 906.6 would become 902.6, and with releases of statrs, scirs2-stats and scirs2-signal too, 319.1 would become 315.1.

### The scirs2-special and scirs2-core patches in sum (part 131)

One patch each against the published scirs2-special 0.6.6 and scirs2-core 0.6.6, copied in `crates/scirs2-special-fix` and `crates/scirs2-core-fix` and held: nothing went to scirs2.

- **Findings:** 14 are about scirs2-special: 148, 154 to 161, 202, 238 and 265 to 267. The two patches fix all in full, 202 in scirs2-core, and the panic of 168 for every caller.
- **Points:** all 6,389 reference results that the release has wrong pass: 6,362 through the patch of scirs2-special and 27 (202) through that of scirs2-core.
- **What stays wrong,** in the data: nothing. Outside the data: `hyp2f1` returns an error where its terms cancel beyond 31 digits, with parameters of about 30 or more; other functions of the crate, which part 131's entry lists as seen.
- **For users:** no signature changes. `hyp2f1` refuses z > 1, where it is complex, and takes 15 microseconds instead of 0.27. The rest is in `fixes/README.md`.
- **Gap map:** no row is scored by scirs2-special or scirs2-core, so the total stays 906.6 with or without a release.

### The scirs2-interpolate patch in sum (part 131)

One patch against the published scirs2-interpolate 0.6.6, copied in `crates/scirs2-interpolate-fix` and held: nothing went to scirs2.

- **Findings:** 8 are about scirs2-interpolate: 111, 130, 231, 232, 235, 243, 244 and 245. The patch fixes all in full.
- **Points:** all 57 reference results that the release has wrong pass.
- **What stays wrong,** in the data: nothing. Outside the data: Clough-Tocher surfaces with values much smaller than 1 unless `tol` is set accordingly, and derivatives and integrals of splines far from zero outside the data (part 140).
- **For users:** no signature changes. Curves inside the data keep every bit; a least-squares fit with uneven weights takes 6 times as long. The rest is in `fixes/README.md`.
- **Gap map:** the scores judge published crates, so the total stays 906.6. Once scirs2-interpolate has a release with the patch, nine rows worth 40.0 would go to gap 0: `interp1d` (12.0), `RectBivariateSpline` (6.0), `NearestNDInterpolator` and `griddata` (5.0 each), `CloughTocher2DInterpolator` (4.5), `PchipInterpolator`, `interpn` and `make_interp_spline` (2.0 each) and `LSQUnivariateSpline` (1.5).
  906.6 would become 866.6, and with releases of statrs, scirs2-stats, scirs2-signal and scirs2-integrate too, 315.1 would become 275.1.

### The anofox-statistics patch in sum (part 132)

One patch against the published anofox-statistics 0.10.1, copied in `crates/anofox-statistics-fix` and held: nothing went to its authors.

- **Findings:** 15 are about anofox-statistics: 088, 100, 105, 119, 120, 122, 169, 170, 183 to 186, 204, 334 and 335. The patch fixes all in full.
- **Points:** all 1,839 reference results that the release has wrong pass.
- **What stays wrong,** in the data: nothing. Outside the data: `g_test`, `partial_cor`, the analyses of variance, Yuen's test and the equivalence tests far from zero and at extreme sizes, which part 132's entry lists as seen.
- **For users:** no signature changes. Tests without an answer give NaN instead of a number, and Tukey's distribution differs from R's where R is off. The rest is in `fixes/README.md`.
- **Gap map:** the scores judge published crates, so the total stays 906.6. Once anofox-statistics has a release with the patch, eight rows worth 129.0 would go to gap 0: `pearsonr` (39.0), `spearmanr` (24.0), `kendalltau` (18.0), `ttest_ind` (15.0), `wilcoxon` (12.0), `chi2_contingency` (9.0), `studentized_range.sf` (9.0) and `studentized_range.ppf` (3.0).
  906.6 would become 777.6, and with releases of the other patched crates too, 275.1 would become 251.1.

### The cdflib patch in sum (part 132)

One patch against the published cdflib 0.4.4, copied in `crates/cdflib-fix` and held: nothing went to its author.

- **Findings:** 12 are about cdflib: 086, 196 to 199, 213 to 218 and 336. The patch fixes all in full.
- **Points:** all 6,246 reference results that the release has wrong pass.
- **What stays wrong,** in the data of these findings: nothing. Outside: the F density, the Poisson and negative binomial masses, the binomial's whole-number quantile, and the searches that stay, which part 132's entry lists as seen.
- **For users:** no signature changes. Quantiles differ from CDFLIB's Fortran, which the crate reproduces on purpose; the draft text in `fixes/README.md` says so and offers separate functions.
- **Gap map:** the scores judge published crates, so the total stays 906.6. Once cdflib has a release with the patch, `f.isf` would go from 9.0 to 0 and `binom.isf` from 3.0 to 1.0, a partial match: 906.6 would become 895.6, and with releases of the other patched crates too, 251.1 would become 240.1.

### The puruspe patches in sum (parts 56 to 60 and 133)

Two patches against the published puruspe 0.4.4, the second on top of the first, copied in `crates/puruspe-fix` and held: nothing went to puruspe.

- **Findings:** 21 are about puruspe (001, 002, 005 to 008, 033, 034, 056 to 064, 263 and 337 to 339), and the patches fix all in full: six with the first (001, 002, 033, 034, 056, 057), fifteen with the second.
- **Points:** every reference point that the release has wrong passes: 3,321 of the first patch's six functions (counted in part 60) and 3,805 of the others.
- **What stays wrong,** in the data: nothing. Outside the data: `besseljy` panics for an order above 1e7 with x more than 9,800 above it; derivatives of the Bessel functions that are subnormal numbers can be off in the tenth digit.
- **For users:** no signature changes and no new dependency. `inverfc` and `inverf` are infinite at the ends, where they were 100 and -100, and `lambert_w0` and `lambert_wm1` are NaN at the double just below -1/e, where they were -1. The times are in `fixes/README.md`.
- **Gap map:** no row is scored by puruspe, so the total stays 906.6 with or without a release, and 240.1 with releases of all patched crates.

### The special patch in sum (part 133)

One patch against the published special 0.14.2, copied in `crates/special-fix` and held: nothing went to special.

- **Findings:** seven are about special (014 to 018, 264 and 340), and the patch fixes all in full.
- **Points:** every one of the 1,226 reference points that the release has wrong passes.
- **What stays wrong:** no wrong value was found, in the data or outside it. Quantiles for a shape of about 0.001 can be off by 2.3e-13, little more than the rounding of the probability costs.
- **For users:** no signature changes and no new dependency. The argument `ln_beta` of `inc_beta` and `inv_inc_beta` is not used any more. `trigamma` is infinite at its poles, and Lambert W is NaN at the double just below -1/e, where it was -1. The times are in `fixes/README.md`.
- **Gap map:** special is scored for `ellipk` alone, which passes, so the total stays 906.6 with or without a release, and 240.1 with releases of all patched crates.

## Next

1. **Milestones 5 and 6 are done** (owner's go-ahead 2026-12-10: run
   parts 56 to 64 one at a time, each merging its own PR, then pause).
   The owner's tolerance decision (5e-13) is applied (see above). **Next:**
   - **65** is done (see above): eight related datasets moved to 5e-13,
     six keep 1e-12 with their reasons. The run of parts 56 to 65 is
     complete; pause for the owner.
   - After that, the order set by the gap map (part 64) in
     `docs/roadmap.md`, "Order after Milestone 6", starting with the
     statrs patch for the 26 rows already verified wrong (owner,
     2026-12-12; `docs/statrs-patch-proposal.md`), then datasets for the
     statistics rows (`pearsonr`, `linregress`, `skew`, ...). The rule for
     judging whole arrays (needed from step 3) is option C, chosen by the
     owner on 2026-12-12 (`docs/array-rule-proposal.md`, part 69).
   - The 15 `other crate` and `partly` rows of part 62 were spot-checked in
     part 71 (see above); step 2 still wires 13 of them into check crates
     against the existing datasets, which verifies the 9 passes and gives
     findings 139 and 140 their expected failures.
   - **66** is done (see above): `splprep` is wrong (draft finding 138).
   - **67** is done (see above): no more false time-limit failures on
     busy machines. Parts 68 to 72 follow one at a time.
   - **68** is done (see above): the statrs patch proposal,
     `docs/statrs-patch-proposal.md`. The owner chose the full patch as
     step 1 of the next milestone (2026-12-12, see decisions); its parts
     are planned after part 72.
   - **69** is done (see above): the array-rule proposal,
     `docs/array-rule-proposal.md`. The owner chose option C on
     2026-12-12 (see decisions); it goes into the conventions with the
     first array dataset. Parts 70 to 72 follow one at a time.
   - **70** is done (see above): the Fresnel placement proposal,
     `docs/fresnel-placement-proposal.md`. The owner chose option B on
     2026-12-12 (see decisions): one part in step 2 checks the existing
     Rust Fresnel crates; building one stays in step 6. Parts 71 and 72
     follow.
   - **71** is done (see above): 10 of the 15 rows right, 5 wrong (draft
     findings 139 to 141). Part 72 follows.
   - **72** is done (see above): the owner overruled all three of part
     63's judgment calls (`logit` wrong, `boxcox` and `detrend`
     inaccurate; draft findings 142, 143 and a rewritten 127). The run of
     parts 66 to 72 is complete; the next milestone is planned with the
     owner.
   - **Milestone 7, the statrs patch** (owner, "Start Milestone 7",
     2026-12-12): parts 73 to 79, one at a time, each merging its own PR.
     **Done** (see above): one combined patch, held in
     `fixes/statrs/`; nothing submitted. **Next:** the next milestone is
     planned with the owner (open choices: datasets for draft findings 082
     to 143, starting with `pearsonr`; the Fresnel crate check; signal,
     step 3, now scores above special functions, step 2).
   - **Milestone 8, signal first** (owner, "Start Milestone 8",
     2026-12-14): parts 80 to 87, one at a time, each merging its own PR.
     **Done** (see above, "Milestone 8 in sum"). **Next:** the next
     milestone is planned with the owner (open choices: a rubato dataset
     with its own looser tolerance for draft 098, a conventions change;
     fixes for the 17 signal rows verified wrong; the convolution
     `other_matches`; datasets for the remaining drafts 082 to 143,
     starting with `pearsonr`; the Fresnel crate check). Notes kept from
     these parts for any later array dataset: an
     array output is exact or scaled (`Spec.exact_outputs`,
     `scale_formulas`, `scale_fn`); each scale needs its formula in the
     header and a test that it bounds a sound double evaluation (see
     `test_find_peaks_scale_bounds_a_double_subtraction`); complex outputs
     are supported since part 82 (`Spec.complex_outputs`, header `complex`,
     see `hilbert`); a tag covers the whole point (a `pole` on an array
     dataset records empty outputs and accepts only an error, since part
     85); per-element tags need adding with the first dataset that has
     them;
     `functions.py` may now import `scipy.signal`
     (`scripts/select_datasets.py`). Expected failures name whole points:
     keep arrays short so the lists stay small.
   - **Milestone 9, special functions** (owner, "Start Milestone 9",
     2026-12-14): parts 88 to 94, one at a time, each merging its own PR.
     **Done** (see above, "Milestone 9 in sum").
   - **Milestones 10 to 15** (owner, 2026-12-23: "Also create new milestones
     and cards for afterwards ... Don't stop to ask questions. Stop that part
     and move onto the next until I can answer your question."): parts 95 to
     117, listed in `docs/roadmap.md`, "Milestones 10 to 15", one at a time
     and in that order, each merging its own PR. A piece that needs the
     owner's decision is left out, added to "Questions for the owner" below,
     and the run goes on. Parts 95 to 102, Milestone 10, are **done** (see
     above, "Milestone 10 in sum"). Part 103, the first of Milestone 11 (array
     functions, judged by rule C), and parts 104 to 110 are **done** too (see above, "Milestone 11 in sum"). Part 111 (the first of Milestone 12,
     signal fixes) is **done**, and part 112 (scirs2-signal `hilbert`, windows,
     `detrend`), part 113 (`savgol_filter`, `resample_poly`), part 114 (filter design, in the same patch) and part 115 (five
     small signal crates) are **done**, and so are part 143 (the rest of scirs2-signal), part 144 (the weekly job tries every checked crate) and part 145 (sci-rs `zscore`). Part 116 (the proposal for solvers and random draws) is **done**; the owner picked its rules on 2026-12-25 (questions 18 to 24, "Decisions recorded"). Part 146 (what was left of finding 091) and part 147 (question 17, xsf 0.8.0 and quad-rs 0.7.0) are **done** too, and so are part 148 (the weekly full mutation run) and part 117, the wrap-up of Milestone 12 (see above, "Milestone 12 in sum"). Part 149 (the mutants that don't compile) is **done**. Part 118, the first of
     Milestone 13 (parts 118 to 125, from the
     owner's answers of 2026-12-24), is **done** too, and so are part 119 (rubato's resampler), part 120 (less used crates), part 121 (the statrs patch, special functions), part 122 (its densities), part 123 (its small fixes, and one combined patch), part 124 (the grades of findings that need extreme numbers) and part 125 (a check of splinify), the last of Milestone 13 (see above, "Milestone 13 in sum"). Part 126, the first of Milestone 14 (statrs's continuous distributions), is **done**, and so are part 127 (the discrete ones) and part 128 (its tests, gamma functions and other densities; the statrs patch is complete). Part 129 (the correlations and tests of scirs2-stats) is **done** too, and so are part 130 (the rest of scirs2-stats), part 150 (findings 258 to 260) part 153 (the mutation check of pull requests, split over parallel jobs), part 131 (the other scirs2 crates), part 132 (anofox-statistics and cdflib) and part 133 (puruspe and special). **Next:** part 134 and the rest of Milestones 14 (to part
     135, with parts 151 and 152 before part 135) and 15 (parts 136 to 142).
   - Draft findings 082 to 143 become approved when a dataset gives each
     its tested mpmath route (checklist step 2); 093 is approved (part 80),
     092 and 129 (part 81), 091 (part 82), 094, 127 and 128 (part 83),
     095, 114 and 123 to 125 (part 84), 097, 099, 126 and the new 144
     (part 85), the new 145 and 146 (part 86), 087, 115 and 139 and the
     new 150 (part 90), 140 and 141 (part 91), 084, 134 and 142 (part 92), the
     new 151 (part 93), 152 to 161 (part 94), 082, 083 and the new 162 to
     168 (part 95), 088, 100 and the new 169 to 174 (part 96), 101, 102, 118
     and the new 175 to 182 (part 97), 105, 119, 120 and the new 183 to 195
     (part 98), 085, 086, 116, 135 and the new 196 to 203 (part 99),
     122 and the new 204 and 205 (part 100), 121, 137 and the new 206 to 212 (part 101), the new 213 to 222 (part 102), 089, 106 and the new 223 (part 103), 090, 109 and the new 224 to 227 (part 104), 107 and the new 228 and 229 (part 105), 096, 111 and the new 230 and 231 (part 106), 103, 138 and the new 232 to 234 (part 107), 130 and the new 235 (part 108), 104, 143 and the new 236 to 241 (part 109), 117 and the new 242 to 246 (part 110).
     Root sets use `unordered`
     (rule 8).
   Notes kept from Milestone 4:
   - All statrs hypothesis tests are checked, every puruspe family, and
     every statrs distribution the owner added to Milestone 4 (2026-12-01
     and 2026-12-02): `Poisson` (part 42) to `Multinomial` (part 54), then
     the property checks over all of them (part 55).
   - Settled by the owner (2026-12-01): `entropy` and `median` are skipped
     for now (for every distribution; `mean` and `variance` are closed
     forms). Where the true quantile at q = 1 is +inf and statrs returns a
     finite number (Poisson's `inverse_cdf(1)` is `u64::MAX`), that point is
     crate wrong and gets a finding under the existing rule (conventions:
     a finite value at an overflow point), not a new convention. Where the
     true quantile at q = 1 is finite (Binomial: n), check it like any
     point. Done for Poisson, Geometric and NegativeBinomial (finding 069);
     every later
     distribution with an unbounded support includes q = 1 the same way.
   - Done in part 118, by the owner's answer to question 1: complex
     `lambert_w` around the branch point (`lambertw_near`) and `faddeeva` in the
     lower half plane (`faddeeva_lower`). Optional: branches |k| >= 2 and the
     values on the branch cut.
   - Done from that decision: every remaining distribution, the last
     being `Multinomial` (part 54). The default discrete
     `inverse_cdf` of finding 066 is shared by every discrete distribution
     that does not override it.
   - Optional: the K result of `Inu_Knu` on the `kv` grid (finding 008's
     code path).
   - Optional (the owner decides): `Empirical`'s `mean` and `variance`.
     Unlike the other distributions' closed forms, they are a streaming
     (Welford-style) sample mean and variance, updated by `add` and
     `remove`, so they could lose accuracy; not checked in part 53.
   - Keep expected lists small: vector inputs are listed value by value, so
     samples stay at n <= 100 (see PR #29); a longer sample is a short
     pattern with a repeat count (`gmean`, part 97).
2. Nothing is submitted upstream until the whole project is done and tested
   (owner, 2026-10-14). The puruspe fork (`traderhall757-arch/puruspe`,
   branch `fix-betai`) still holds the old commit; replace it with the
   revised patch only when submission is approved.

## Questions for the owner

None is open. Questions 1 to 16 were answered on 2026-12-24, 17 to 26 on 2026-12-25, 28 on 2026-12-26, and 27 and 29 on 2026-12-28; the
answers are in "Decisions recorded" below.

A new question goes here with its options, their tradeoffs and a suggestion, and
the work goes on without waiting (owner, 2026-12-23). The next number is 30.

## Decisions recorded (owner, 2026-10-14)

- Findings 001 to 004 approved; finding 005 approved (same day, after PR #12).
  Finding 006 and the J part of 005 approved by Claude (checklist); findings
  007 to 081 likewise (and finding 002's two extensions, 2026-10-15).
- **Claude approves future findings itself**, after the confirmation
  checklist in `findings/README.md` (reproduction, arbiter check, second
  opinion, off-grid check, root cause). Upstream contact still needs the
  owner's approval per item.
- Tolerance 1e-12 accepted for `gammainc` and `betainc` (1e-13 elsewhere);
  **revisit later** (owner's note), e.g. once a Boost/Temme-quality
  implementation shows what is achievable.
  Part 60 made that comparison (`docs/tolerance-proposal.md`); the owner
  decided on 2026-12-11 to tighten `gammainc`, `gammainc_large`,
  `gamma_cdf`, `gamma_sf`, `betainc` and `betainc_switch` to 5e-13
  (`betainc_large` stays 1e-12), and after Milestone 6 the related
  datasets the same way (part 65: `beta_cdf`, `beta_sf`, Poisson, chi and
  inverse gamma cdf/sf to 5e-13; F, binomial and negative binomial keep
  1e-12 because SciPy or unavoidable input rounding needs it).
- Milestone 2 split into one PR per function family.
- Finding 001's extended scope (all a, b > 3000) confirmed.
- Submitting `fixes/puruspe/0001-Fix-betai-for-large-a-and-b.patch` to puruspe
  approved (this one patch only; any later report or patch needs its own approval).
  On hold after the spot-check; the revised patch (Milestone 3 follow-up)
  needs approval again.
  Since part 60 it is part of one combined patch,
  `fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch`.
- Finding 001's wider scope (wrong answers also for a or b <= 3000, near the
  switch point) confirmed.
- **No upstream submissions** (patches, issues, pull requests) until the
  project is finished and everything is tested; the revised puruspe patch
  waits until then and needs approval at that time.
- The owner merges PRs without reviewing the numerical details (unfamiliar
  with the field), so CI checks and the evidence in each PR carry the
  verification; keep them complete and honest.
- **Claude sessions merge their own PRs** (owner, 2026-12-01): with a merge
  commit, once every required check passes and the branch is up to date with
  `main`; the owner can say stop at any time. `CLAUDE.md` rules 11 and 12
  record it. Direct commits to `main` stay forbidden.
- **statrs distributions join Milestone 4** (owner, 2026-12-01): Poisson
  first, then the other discrete distributions, `Triangular` and `Uniform`,
  then property checks as the last part (see "Next"). `Categorical`, `Dirac`,
  `Empirical` and `Multinomial` join too (owner, 2026-12-02), after `Uniform`
  and before the property checks. Sessions continue part by part until the owner says stop, merge each part
  under rule 11, and fix CI on their own branch, never by loosening a check.
- **statrs patch first** (owner, 2026-12-12: "Yes, patch first"): the full
  statrs patch of `docs/statrs-patch-proposal.md` (part 68; about 7 parts,
  one combined patch and a `statrs-fix` crate like the puruspe one) is
  step 1 of the next milestone, before the datasets for draft findings 082
  to 138. Its parts are planned with the owner after parts 69 to 72; no
  patch code before then. Nothing is sent to statrs (rule 8; submission
  waits for the end of the project and the owner's approval per item).
- **Fresnel is checked early, built later** (owner, 2026-12-12: "b";
  `docs/fresnel-placement-proposal.md`, part 70): one part in roadmap
  step 2, after the part that adds `check-xsf`, adds datasets
  `fresnel_s` and `fresnel_c` and checks `xsf::fresnel` (and scirs2-special
  and spec_math in their own check crates if the owner wants them), with
  findings for what fails. Building a Fresnel for puruspe (issue #20)
  stays in step 6; nothing is sent to puruspe (rule 8).
- **Array results are judged by option C** (owner, 2026-12-12: "C";
  `docs/array-rule-proposal.md`, part 69): each element of a returned
  array passes when |v_i - r_i| <= T max(|r_i|, s_i), with a scale s_i
  that the generator derives from the function's definition and tests, as
  scalar condition numbers are. The shared rules come with it: lengths must
  match, complex values by modulus, tags per element, exact index outputs
  with a `near-threshold` tag (Skipped), outputs judged separately. The
  "4 x SciPy" allowances part 63 used for some array rows are dropped:
  tolerances come from the mathematics only (rule 5). Effect on draft
  finding 127 (scirs2-signal `detrend` "constant" near 1e8): in part 69's
  test its error is 17.7 units of 2^-53 of the scale, well inside
  T = 1e-13, so under C it is not a failure; it is re-judged when `detrend`
  gets its dataset. `docs/conventions.md`, `docs/data-format.md` and the
  harness change in the PR that adds the first array dataset (roadmap step
  3), as one "Checks changed" item; nothing changes before then.
- **Part 63's three judgment calls overruled** (owner, 2026-12-12:
  "Overrule all three"; `docs/judgment-calls-review.md`, part 72): the
  condition-number allowance of the spot checks does not excuse rounding
  that a double-precision method can avoid (`logit`, draft finding 142); a
  documented inaccuracy is still counted (`boxcox`, draft finding 143, as
  for 135); array rows are judged by rule C (`detrend`, draft finding 127,
  now inaccurate).
- The `betai` accuracy floor (Boost-style prefactor, better `ln_gamma`; also
  helps `gammp`) becomes a later milestone, after Milestone 4.
- **Questions 1 to 8 answered** (owner, 2026-12-24: "Go with your picks", to the
  suggestions in part 102's list). Work that follows from them is Milestone 13 in
  `docs/roadmap.md`, parts 118 to 123, after part 117. Until part 119 is
  done, the points named in 3 stay left out.
  1. **Next to a zero of a complex or oscillating function:** `wofz` in the
     lower half plane, `loggamma` and `lambert_w` near its branch point are judged
     as one complex number (the distance to the true value divided by its size), as
     arrays are. `polygamma` at negative x is judged strictly, with only the
     points right next to a zero left out. A conventions change, **in force since part 118**
     (`docs/conventions.md`, "Next to a zero").
  2. **Real results that cancel to almost 0:** `logsumexp`, and only it, is judged
     against the size of its largest input (the mistake divided by the largest of
     |a|, |b|, ...). The log densities of gamma, chi-squared and beta and the
     skewness of nearly symmetric data stay left out. A conventions change,
     **in force since part 118**.
  3. **rubato's resampler** gets a dataset with a limit from its filter's
     documented accuracy, never from rubato's own results, so that draft finding
     098 can be settled. A conventions change, **in force since part 119** (`docs/conventions.md`, "Resampling by a filter of the crate's own").
  4. **The gap score** keeps judging each function by its most downloaded crate,
     with the right crate named next to the gap in `docs/gap-map.md`.
  5. **The held statrs patch** takes in the functions found wrong since it was
     written, after Milestone 12: special functions (findings 084, 115, 139, 142,
     150, 153) in part 121, densities (082, 083, 162, 163, 164) in part 122, the
     small fixes (102, 118, 137, 211, 212) and one combined patch in part 123.
     It stays held: nothing is sent to statrs (rule 8).
  6. **A made-up result for constant data** (0 / 0) is wrong with high severity:
     one rule for undefined points everywhere (findings 102, 170, 176, 179, 181,
     184, 190, 222 and 106).
  7. **Data far from 0** are judged strictly: double precision allows the right
     answer, as for `logit` in part 72 (findings 106, 180, 185, 191 and 207).
  8. **Less used crates** are added one at a time, and only where every crate
     checked so far is wrong on ordinary data (part 120).
- **Questions 9 to 15 answered** (owner, 2026-12-24: "Go with your picks", to the
  suggestions made with parts 104 to 109). The merge of PR #132
  got its own word the same day ("Merge 107 and 111"). Work that follows is in
  `docs/roadmap.md`, parts 116, 124 and 125.
  9. **Error estimates:** only the integral is judged, not the guess of its error
     that an integration function returns beside it. Findings still report guesses
     that are too small.
  10. **Extreme numbers:** a fault that shows only with numbers beyond 1e150 or below
     1e-150 is graded "medium" at most. The points still count as wrong. New findings
     follow this from part 110 on (243, 245). **In force for all since part 124**, which
     regraded 16 older ones (`findings/README.md`, "Severity").
  11. **Quadratic `interp1d` with x far from 0** stays out of the datasets: SciPy and
     scirs2-interpolate round the places halfway between the data points, where the
     curve changes its piece, and both curves go through every data point.
  12. **No crate under the GPL in the checks.** rusty-fitpack (matched to
     `UnivariateSpline` and `InterpolatedUnivariateSpline`) is run in scratch projects
     only, so the weekly job doesn't notice if it changes.
  13. **splinify, which needs a Fortran compiler,** gets a check crate outside the normal
     build with a CI check of its own, the only one that installs gfortran (part
     125, done; the weekly run of this crate, in a job of its own, installs it too).
  14. **Smoothing splines** are judged at the data points only, for now; a curve that
     swings between them is not caught. The findings may report such cases.
  15. **The lambda that `boxcox` estimates** waits for the rules for solvers (part 116).
     Until then it has no verdict.
- **Question 16 answered** (owner, 2026-12-24: "Yes to all three", to the suggestion).
  16. **A function that cannot report an error** (it returns a plain value and can
     only panic, or gives a made-up number): a held patch adds a second function
     beside it that returns a result or an error, and leaves the old one's signature
     and behaviour, with a line in its documentation on when it panics. No caller
     breaks. The old function's points stay wrong, with their finding; the new
     one must be right at all. The rejected ways: a new signature for the old
     function, and leaving such faults out of patches. It holds for later patches
     too, for example finding 069 (statrs quantiles at level 1), which is in no part yet.

- **Question 17 answered** (owner, 2026-12-25: "Yes", to "Should I go with all three?", after part 144).
  17. **`binom(n, k)` at a negative whole n** has a value where k is a whole number of 0 or more: option (a), accept the polynomial value (DLMF 1.2.6; binom(-5, 3) = -35),
     which mpmath's `binomial` gives too. The tag `pole` stays only at the other k. SciPy's NaN and xsf 0.7.0's then count as wrong at 22 points. Rejected: keeping the tag, so that a value that DLMF and
     mpmath give counts as wrong, and leaving the 22 points out, so that a real difference goes unreported. **In force since part 147** (`docs/conventions.md`, "Tags").
  The same answer approved two parts: 147, which applies this and then moves to xsf 0.8.0 and quad-rs 0.7.0, and 148, which gets the weekly full mutation run to finish again without testing less.

- **Questions 18 to 24 answered** (owner, 2026-12-25: "Do the pick for all seven", to "Should I use my pick for all seven?", the suggestions of
  part 116). [solver-random-rule-proposal.md](solver-random-rule-proposal.md) has the options and the numbers behind each. **Not in force yet:** each rule goes into `docs/conventions.md`, as a "Checks changed" item, in the first
  part that uses it (parts 136 to 140, which no longer wait).
  18. **Differential equations:** (b), the end value may be off by 100 times the accuracy asked for, carried forward by the equation. SciPy's BDF method counts as wrong on one long swing.
     Rejected: a fixed multiple, an error that only has to shrink, and 1,000 times.
  19. **Minimizers:** (d), the lowest point may be off by 10 times the distance that the accuracy asked for allows, worked out by mpmath. Problems where the request says too little are left out. Rejected: one
     fixed distance, the height only, the slope only.
  20. **Root finders and curve fits:** (c), the rule of 19 for the root and for the fitted numbers. Rejected: how close f(x) is to 0, and one fixed distance.
  21. **Random draws:** (b), 10 million draws counted in bins, with a limit of 1 in a million, fixed seeds and a generator that never changes, in an optimised build. Faults of about 0.1% stay unseen. Rejected: the
     test of part 63 with 1 in 100, and leaving draws out.
  22. **A solver that says it did not finish:** (a), its answer is judged like any other; no right answer is wrong, graded medium, or high if it claimed success. Rejected: a verdict of its own, and leaving such points out.
  23. **Problems with several right answers:** (a), any answer on the full list counts, only for problems whose list is provably complete; a method that promises the best one overall must find it.
     Rejected: only the one nearest to the start, and leaving such problems out.
  24. **Three leftovers:** (a), the rule of 19 with accuracy 1e-6 for the lambda of `boxcox` (question 15), 1e-6 of the largest height for cubic `griddata`, and linear programs judged as now but only with
     sizes of 1e-4 and more. Rejected: all three as strictly as everything else, and leaving them out.
- **Questions 25 and 26 answered** (owner, 2026-12-25), each with a part of its own.
  25. **scirs2-signal, findings 258, 259 and 260** ("Add this card"): part 150, after part 130 and before part 131. It takes a published definition for each (how strong the noise is in a bin, the
     derivative of a window given as samples, the scale of the bicoherence), says which, and adds the three to the held patch. Users of the patch then get other values from these functions once more.
  26. **Mutants that don't compile** ("Add the mutation card"): part 149 (done), right after part 117 and before part 118. It tries the mutants that fail to compile only because of our lint settings (`--cap-lints`), and
     closes the gaps in the tests that show up. The score can drop at first.
- **Question 29 answered** (owner, 2026-12-28: "Radians", to "Which unit should those two functions use?", after part 150): option (b). `cohens_class` of scirs2-signal hands its kernel the frequency shift in
  radians per sample and the lag in samples, the form of Cohen (1989) and of Choi and Williams (1989). The crate's Choi-Williams kernel stays as it is, its Born-Jordan kernel gets the factor 1 / (2 pi), and the weights of `choi_williams` add up to 1 over the shifts that
  the signal has room for. The cost: a caller's own kernel for cycles per sample has to divide by 2 pi. Rejected: (a) cycles per sample, with which callers of the Choi-Williams kernel with their own sigma would get another distribution, and (c) leaving both wrong.
  Applied in part 150 (finding 332, `docs/conventions.md`).
- **Question 28 answered** (owner, 2026-12-26: "Count them as wrong", to "Should those zeros count as wrong?", after part 126): at an end of
  its support a density has the value of its formula, the limit from inside. A 0 there is wrong where the formula gives another number or infinity: `Chi::pdf(0)`
  of statrs with one degree of freedom (0.798) and `FisherSnedecor::pdf(0)` with up to two in the numerator (infinity, or 1 for two). The reasons: SciPy and statrs's own `Gamma` do so, and a plot
  or a likelihood needs the limit. The cost: the held patch corrects a value that statrs's own `Chi` tests expect. Applied in part 127 (finding 289, `docs/conventions.md`).
- **Question 27 answered** (owner, 2026-12-28: "Keep both high"): option (a), infinite values don't count as extreme numbers. The rule of question 10
  (a fault that shows only with numbers beyond 1e150 is medium at most) is about sizes, and infinity isn't one: it turns up in ordinary work, such as the
  logarithm of 0 or a missing limit, and a rank is well defined for it. So findings 079 (statrs `Dirac` at -inf never returns a quantile) and 089 (statrs `ranks`
  gives repeated infinities different ranks) stay high. The cost: `rankdata` keeps its 13.5 points for a fault that finite data never show. Rejected: (b), infinity
  counts as beyond 1e150, both become medium and `rankdata` goes to 9.0. No score changes; the gap total stays 906.6. Written into the rule in part 153 (`findings/README.md`, "Severity").

## Known problems / notes

- SciPy values may differ in the last bit across platforms; CI (ubuntu-24.04) is
  the source of truth for `reference/data/` (so far CI reproduced it exactly).
- mpmath's `erfc` overflows internally for x > ~1e154; `erfcx` and `erfc` use an
  enveloping asymptotic series for x >= 1e6 (tested against the direct formula).
- `mpmath.betainc` takes minutes per point near the mode for a, b around 1e4, so
  the `betainc` dataset uses its own positive-term series (DLMF 8.17.8), tested
  against `mpmath.betainc` and the exact binomial sum.
- Under the error metric, a subnormal result flushed to zero is wrong (relative
  to the smallest normal double). SciPy does this for erfc(26.75), erfc(27.0)
  and gammainc(200, 2).
- `t_ppf` takes about 3 minutes to generate (bisection plus Newton on the
  continued fraction, at 50 and 100 digits) and `t_cdf` + `t_sf` about
  7 s; `gamma_ppf` about 5.5 minutes (2 of them at a = 1e6) and
  `gamma_cdf` + `gamma_sf` about 10 s; `betaincinv` about 5.5 minutes;
  `gammainc_large` about 1.5 minutes, `gammaln` and `gammasgn` about 2 s,
  `digamma` and `trigamma` about 3 s together; `beta_cdf` and `beta_sf`
  about 17 s together; `f_cdf` and `f_sf` about 23 s together, `f_ppf`
  about 6 minutes; the three `expon` datasets about 3 s; `chi_ppf` about
  15 s and `chi_cdf` + `chi_sf` about 1 s; the three `weibull` datasets under 1 s; the three `gumbel` datasets about 1 s; the three `laplace` datasets about 1 s; the three `levy` datasets about 1 s; `mannwhitneyu` under 1 s; `fisher_exact` about 2 s; `ks_1samp` about 8 s; `ks_2samp` under 1 s; `anderson` under 1 s; `erf` and `erfinv` under 1 s each; `faddeeva` about 11 s, `faddeeva_lower` about 40 s, `loggamma_complex`, `lambertw_near` and `polygamma_negative` about 4 to 12 s each, `logsumexp_near_zero` under 1 s; `lambertw0` and `lambertwm1` under 1 s, `lambertw` about 8 s;
  `poisson_pmf` and `poisson_logpmf` under 1 s each, `poisson_cdf` +
  `poisson_sf` about 33 s, `poisson_ppf` about 1.7 minutes (with p = 1);
  `binom_pmf` and `binom_logpmf` under 1 s each, `binom_cdf` + `binom_sf`
  about 17 s, `binom_ppf` about 1 minute; the five `geom` datasets under
  1 s together; `nbinom_pmf` and `nbinom_logpmf` under 3 s each,
  `nbinom_cdf` and `nbinom_sf` about 30 s each, `nbinom_ppf` about
  5 minutes; `hypergeom_pmf`, `hypergeom_logpmf`, `hypergeom_cdf` and
  `hypergeom_sf` under 3 s each, `hypergeom_ppf` about 46 s; the five
  `randint` datasets under 1 s together; the five `bernoulli` datasets
  under 1 s together; the three `triang` datasets under 1 s together; the
  five `categorical` datasets about 1 s together; the three `dirac`
  datasets under 1 s together; the three `empirical` datasets under 1 s
  together; `multinomial_pmf` and `multinomial_logpmf` under 1 s each;
  `jnyn_zeros` about 5 minutes, `hyp2f1` about 1 minute, `sph_harm_y` about
  10 s and the other six datasets of part 93 and the five of part 97
  under 1 s each; `ttest_ind_ci` about 50 s and the other six of part 98
  under 2 s each; the five `isf` datasets about 30 s to 3 minutes each; `studentized_range_sf`
  about 4 minutes and `studentized_range_ppf` about 6 minutes; the eight datasets of part 101 under 3 s each;
  `t_isf` about 2 minutes, `t_interval` about 1.2 minutes and the other four of part 102 under 1 s each, the three of part 103 too, the four of part 105 under 2 s each, the eight of part 106 under 1 s each, the eight of part 107 under 5 s each, the seven of part 108 under 5 s each, the six of part 109 under 4 s each, the eleven of part 110 under 10 s each and the seven of part 126 under 2 s each; a
  full regeneration took about
  26 minutes before the Poisson datasets.
- `yv` and `yv_large` take about 10 s together; `jv` and `jv_large` about 1 s; the three `iv` datasets about 1 s; the three `norm` datasets about 2 s. The `yv` grids leave out
  x = 0 (a pole; `Jnu_Ynu` documents a panic there).
- `betainc_large` takes about a minute to generate (mpmath series at a, b = 1e5);
  `betainc_switch` about 30 s. Its grid leaves out a = 1e5 with x = 1 - 1e-4,
  where the reference series needs millions of terms.
- Random spot-checks of `betai` are done with scratch scripts (not committed,
  rule 6); the method and seed are recorded in finding 001.
- Upstream puruspe `main` fails its own `cargo fmt --check` and `cargo clippy`
  on Rust 1.97, independently of our patch (`fixes/README.md`).
- The reference generator pins NumPy below AVX-512 and OpenBLAS to its
  Haswell kernels (`rsv_reference/__init__.py`), so SciPy columns do not
  depend on the CPU; it refuses to run otherwise. Run the whole reference
  `pytest` (not one file): a single test file that imports NumPy first
  defeats the pins (`test_generate.py` alone fails its two pin tests).
- The quantile grids leave out q within 1e-9 (relative) of a step of the
  cdf. That margin does not cover a subnormal q next to a subnormal cdf
  value (e.g. q = 8e-323 where F(0) = 7.9e-323): a cdf rounded to a
  subnormal double cannot separate them, so even a careful method can be off
  by one there. No grid point is such a case (q = 5e-324 is the only
  subnormal level, and where it matters it lies within the margin); the
  Categorical scan met 4 (finding 078, not counted against statrs).
- Hypothesis-test tolerances follow one rule: the largest bound
  max(kappa_p, 1) (kappa + n) 2^-53 a careful method can reach on the grid,
  rounded up (tested per dataset).
- The weekly job has been dry-run locally (last in part 144); it runs on
  Mondays, or by hand from the Actions tab.
