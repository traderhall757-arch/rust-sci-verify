# 336: cdflib inverse_cdf (lower quantiles) of F, beta, chi-squared, gamma, t and normal has 6 to 10 digits, is 0 below 1e-10 and fails at tiny p

- **Crate / version:** cdflib 0.4.4 (`FisherSnedecor::inverse_cdf`, `Beta::inverse_cdf`, `ChiSquared::inverse_cdf`, `Gamma::inverse_cdf`, `StudentsT::inverse_cdf`, `Normal::inverse_cdf`)
- **Severity:** high (silently wrong: 0 instead of 1.6e-12 for F(1, 10) at p = 1e-6, 6.1e-11 instead of 2.5e-12 for Beta(0.5, 0.5) at 1e-6); medium for the errors instead of answers at tiny p; low for the digits lost elsewhere and for `Normal`
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** F, beta, chi-squared and t: nearly every quantile, by up to 1e-8 relative or 1e-10 absolute, so that one below 1e-10 has no digit right; beta and t also end with an error at tiny p. Gamma: p below 2.2e-298 (an error). Normal: p next to 1/2 and subnormal p.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::traits::ContinuousCdf;
use cdflib::{Beta, ChiSquared, FisherSnedecor, Gamma, Normal, StudentsT};
fn main() {
    let show = |name: &str, x: &dyn std::fmt::Debug| println!("{name}: {x:?}");
    show("F(5, 10) at 0.95", &FisherSnedecor::new(5.0, 10.0).inverse_cdf(0.95));
    show("F(1, 10) at 1e-6", &FisherSnedecor::new(1.0, 10.0).inverse_cdf(1e-6));
    show("F(5, 30) at 1e-310", &FisherSnedecor::new(5.0, 30.0).inverse_cdf(1e-310));
    show("Beta(2, 10) at 0.5", &Beta::new(2.0, 10.0).inverse_cdf(0.5));
    show("Beta(0.5, 0.5) at 1e-6", &Beta::new(0.5, 0.5).inverse_cdf(1e-6));
    show("Beta(100, 100) at 1e-300", &Beta::new(100.0, 100.0).inverse_cdf(1e-300));
    show("chi-squared(1) at 1e-6", &ChiSquared::new(1.0).inverse_cdf(1e-6));
    show("chi-squared(10) at 0.9", &ChiSquared::new(10.0).inverse_cdf(0.9));
    show("t(4) at 0.9", &StudentsT::new(4.0).inverse_cdf(0.9));
    show("t(1) at 1e-50", &StudentsT::new(1.0).inverse_cdf(1e-50));
    show("gamma(1000) at 1e-300", &Gamma::new(1000.0, 1.0).inverse_cdf(1e-300));
    show("normal at 0.5000000001", &Normal::new(0.0, 1.0).inverse_cdf(0.5000000001));
}
```

Output:

```text
F(5, 10) at 0.95: Ok(3.325834530430915)
F(1, 10) at 1e-6: Ok(0.0)
F(5, 30) at 1e-310: Ok(0.0)
Beta(2, 10) at 0.5: Ok(0.1479634261668664)
Beta(0.5, 0.5) at 1e-6: Ok(6.103515625e-11)
Beta(100, 100) at 1e-300: Err(Search(AnswerAboveUpperBound { bound: 1.0 }))
chi-squared(1) at 1e-6: Ok(0.0)
chi-squared(10) at 0.9: Ok(15.987179172105188)
t(4) at 0.9: Ok(1.533206273713144)
t(1) at 1e-50: Err(Search(AnswerBelowLowerBound { bound: -1e30 }))
gamma(1000) at 1e-300: Err(GammaIncInv(UncertainAccuracy { value: 233.92845988514486 }))
normal at 0.5000000001: Ok(2.506628136979324e-10)
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| F(5, 10) at 0.95 | 3.325834530430915 | 3.325834530413011 | 3.3258345304130104 |
| F(1, 10) at 1e-6 | 0 | 1.6511967750072984e-12 | 1.6511967750072984e-12 |
| F(5, 30) at 1e-310 | 0 | 6.164311908877663e-125 | nan (also wrong) |
| Beta(2, 10) at 0.5 | 0.1479634261668664 | 0.14796342543060628 | 0.14796342543060637 |
| Beta(0.5, 0.5) at 1e-6 | 6.103515625e-11 | 2.46740110027031e-12 | 2.46740110027031e-12 |
| Beta(100, 100) at 1e-300 | error "answer above 1" | 0.0002591503618492309 | 0.00025915036184923085 |
| chi-squared(1) at 1e-6 | 0 | 1.5707963267957189e-12 | 1.5707963267957189e-12 |
| chi-squared(10) at 0.9 | 15.987179172105188 | 15.987179172105261 | 15.987179172105261 |
| t(4) at 0.9 | 1.533206273713144 | 1.533206274058944 | 1.533206274058944 |
| t(1) at 1e-50 | error "answer below -1e30" | -3.1830988618379065e49 | -3.1830988618379065e49 |
| gamma(1000) at 1e-300 | error (its value 233.928459) | 233.92836429052844 | 233.92836429052844 |
| normal at 0.5000000001 | 2.506628136979324e-10 | 2.506628482030354e-10 | 2.506628482030354e-10 |

At F(5, 30) SciPy is wrong too; the leading term of the series, (d1/2) B(d1/2, d2/2) p = z^(d1/2) with z = d1 x / (d1 x + d2), gives the same double. 50 and 100 digits agree for every row.

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. The lower quantiles come from the same routines as the upper ones of findings [086](086-cdflib-fisher-snedecor-inverse-ccdf.md), [196](196-cdflib-chi-squared-inverse-ccdf.md), [197](197-cdflib-beta-inverse-ccdf.md), [199](199-cdflib-gamma-inverse-ccdf.md), [213](213-cdflib-students-t-inverse-ccdf.md) and [218](218-cdflib-normal-inverse-ccdf.md): Newton's method on the logarithm of the smaller tail as a function of ln z, which is concave, so that from the first step on every one stays on the same side of the root. All points of the five datasets pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 1.4e-13).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13421 to 13424, about 14,000 points: the release is wrong at 1,799 of 2,474 F quantiles, 2,331 of 2,376 beta, 1,926 of 2,445 chi-squared, 163 of 2,360 gamma, 1,847 of 2,427 t and 689 of 2,308 normal ones; the fix at none. The scans of the final version are in finding [086](086-cdflib-fisher-snedecor-inverse-ccdf.md). Speed as in finding 086.

## Notes

- Met while the fix of the upper quantiles was written (part 132); the gap map had it as an open lead since part 99, and finding 213 mentions it.
- Root cause: the same search as in the findings above (`src/search/`, tolerances 1e-10 absolute and 1e-8 relative in `src/dist/*.rs`), with `dzror`'s sign test that fails where products of two values underflow; `schroder_q` for gamma ([199](199-cdflib-gamma-inverse-ccdf.md)) and `dinvnr` for the normal distribution ([218](218-cdflib-normal-inverse-ccdf.md)).
- Checklist step 2: `_mp_f_ppf`, `_mp_betaincinv`, `_mp_gamma_ppf`, `_mp_t_ppf` and `_mp_norm_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`.
- Failing points: 1,023 of 1,620 on `f_ppf` (lists `F_ZERO`, `F_SEARCH`, `F_TINY`), 1,423 of 1,620 on `betaincinv` (`BETA_TINY`, `BETA_SEARCH`, `BETA_ERROR`), on `gamma_ppf` 307 of 432 for `ChiSquared` (`CHI2_ZERO`, `CHI2_SEARCH`, `CHI2_TINY`) and 23 for `Gamma` (`GAMMA_ERROR`, `GAMMA_DIGITS`), 282 of 513 on `t_ppf` (`T_ERROR`, `T_SEARCH`, `T_TINY`) and 9 of 138 on `norm_ppf` (`NORMAL_DIGITS`), in `crates/check-cdflib/src/expected_lower.rs`.
- `Binomial::inverse_cdf`, which gives a whole number, is a different matter (26 of 1,713 points of `binom_ppf` wrong), listed in `docs/status.md`, part 132.
- Gap-map rows `scipy.stats.f.ppf`, `beta.ppf`, `gamma.ppf`, `chi2.ppf`, `t.ppf` and `norm.ppf`, where cdflib is another full match.
- Nothing was sent to the crate's authors.
