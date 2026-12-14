//! Property checks over the statrs distributions (Milestone 4, part 55).
//!
//! The checks in `verify.rs` compare each function with mpmath one point at a
//! time. These compare statrs's functions **with each other** over the same
//! reference points, by identities that hold exactly in real arithmetic:
//!
//! 1. **`cdf + sf = 1`** at every point of the cdf dataset (whose grid is the
//!    sf dataset's).
//! 2. **The cdf never decreases** between neighbouring grid points with the
//!    same parameters.
//! 3. **The discrete cdf equals the running sum of the pmf**: at every grid
//!    point `k`, the sum of `pmf(j)` over the domain up to `k` against
//!    `cdf(k)`.
//! 4. **The pmf sums to 1**: the sum over the whole domain where it is finite,
//!    otherwise the sum up to a grid point `k` plus the exact tail `sf(k)`
//!    from the reference data. For `Multinomial`, the sum over every count
//!    vector.
//! 5. **`inverse_cdf(cdf(x))` round trip**: the quantile of statrs's own cdf
//!    value must lie where the exact quantile of that value lies.
//!
//! # Tolerances (from the mathematics)
//!
//! Each property is judged with the bound that functions meeting their own
//! tolerances could reach, so that a correct statrs can never fail one. With
//! `t` the tolerance of the functions involved (from their datasets' headers,
//! the larger where two are involved), `u = 2^-53` the unit roundoff and
//! `m(v) = max(|v|, 2.2e-308)` (the conventions' error metric is relative to
//! `m` of the true value):
//!
//! 1. `|c + s - 1| <= t (m(C) + m(S)) + u <= t + 2u`: the error is `|c + s - 1|`
//!    and the tolerance `t + 2^-52`.
//! 2. With `C1 <= C2` the true values, `c1 - c2 <= t (m(C1) + m(C2))`, and
//!    `m(C) <= m(c) / (1 - t)`. The error is `max(c1 - c2, 0) / (m(c1) +
//!    m(c2))` and the tolerance `t / (1 - t) + 2^-52`.
//! 3. The sum of the true pmf values is the true cdf, so `|sum - c| <= t
//!    (sum of m(P_j) + m(C)) <= t / (1 - t) B` with `B = sum of m(p_j) +
//!    m(c)`; the compensated (Neumaier) sum adds at most `2u` times the sum
//!    of the terms. The error is `|sum - c| / B` and the tolerance `t / (1 -
//!    t) + 2^-51`.
//! 4. As 3 with the exact tail `T` (correctly rounded, so within `u m(T)`)
//!    in place of the cdf: the error is `|sum + T - 1| / (sum of m(p_j) +
//!    m(T))`, the tolerance `t / (1 - t) + 2^-51` with `t` the pmf's.
//! 5. statrs's `inverse_cdf` searches its own cdf, which may be off by the
//!    cdf's tolerance, so the check asks where the exact quantile of any
//!    value within that tolerance of `c` (statrs's cdf value) lies: between
//!    `c_lo = c - s` and `c_hi = c + s`, with `s = t_cdf / (1 - t_cdf) m(c)`.
//!    `Q` never decreases, so the reference data alone bounds it: by the ends
//!    of the domain; by every grid point `x'` of the cdf data whose exact
//!    cdf is certainly below `c_lo` (`next_up(F(x')) <= c_lo`, so the
//!    quantile is `>= x'`, and `>= x' + 1` for a discrete distribution) or
//!    above `c_hi` (`next_down(F(x')) >= c_hi`, so it is `<= x'`); and by every
//!    point `(p, Q(p))` of the quantile data with `p <= c_lo` (`>= Q(p)`) or
//!    `p >= c_hi` (`<= Q(p)`), widened by a rounding unit for a continuous
//!    quantile. statrs's answer may then miss the interval by the quantile
//!    dataset's own tolerance (relative to `m` of the end it misses; 0 for a
//!    discrete distribution). Where the interval is a single infinite value
//!    (`p = c` exactly is a pole of the quantile data, or a bound is
//!    infinite) the conventions' rule for tagged points applies: NaN, an
//!    infinity or an error is accepted, a finite value is crate wrong.
//!    Points where statrs's cdf is not a probability (NaN, below 0, above 1)
//!    have no round trip and are left to the cdf check.
//!
//! # Panics and loops
//!
//! A panic in a `cdf`, `sf` or `pmf` call is that point's outcome (a panic,
//! crate wrong unless a finding lists it) and counts as NaN in any sum or
//! neighbour comparison it feeds. The round trip runs in child processes with
//! a time limit per point for the distributions whose `inverse_cdf` the
//! per-point checks found looping (`Family::isolated`); the others' searches
//! end by construction and run in this process.
//!
//! Property 3 and 4 sum at most `MAX_TERMS` pmf values per parameter set;
//! grid points further from the lowest point of the domain are left out (the
//! report's grid line says how many points each check covers).
//!
//! # SciPy's column
//!
//! Properties 1 and 2 are also evaluated on SciPy's values at the same
//! points, which gives the usual second opinion (crate wrong, both wrong,
//! SciPy wrong). Properties 3 to 5 need values off the grid, which the data
//! does not hold, so SciPy has no opinion there: a failure is crate wrong.

use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};

use harness::{
    Check, Dataset, Expected, FunctionResult, Header, Outcome, Point, PointResult, Tag, Tolerance,
    Values, Verdict, workspace_root,
};
use statrs::distribution::{ContinuousCDF, Discrete, DiscreteCDF, Multinomial};

use super::{
    TIME_LIMIT, bernoulli, beta_dist, binomial, categorical, cauchy, chi, chi_squared, count,
    dirac, discrete_uniform, empirical, erlang, exponential, fisher_snedecor, gamma_dist,
    geometric, gumbel, hypergeometric, integer_shapes, inverse_gamma, laplace, levy, lognormal,
    negative_binomial, pareto, poisson, standard_normal, students_t, triangular, uniform, weibull,
    whole,
};
use crate::expected::{self, Expectations};

/// The unit roundoff, 2^-53.
const U: f64 = f64::EPSILON / 2.0;

/// The input that carries statrs's cdf value to `inverse_cdf` in the round
/// trip (a name no dataset uses: `c` is a parameter of `Levy` and
/// `Triangular`).
const LEVEL: &str = "level";

/// The most pmf values summed per parameter set (properties 3 and 4).
const MAX_TERMS: f64 = 1e4;

/// `max(|v|, smallest normal double)`, the scale of the conventions' error
/// metric.
fn m(v: f64) -> f64 {
    v.abs().max(f64::MIN_POSITIVE)
}

/// A statrs function of a point's parameters and one argument.
type Eval = fn(&Point, f64) -> f64;

/// One statrs distribution as the property checks see it.
#[derive(Clone, Copy)]
struct Family {
    /// The statrs type, e.g. `Normal`.
    name: &'static str,
    /// The cdf and sf datasets (one grid) and their argument's input name.
    cdf: &'static str,
    sf: &'static str,
    arg: &'static str,
    /// The quantile dataset and its probability's input name.
    ppf: &'static str,
    ppf_arg: &'static str,
    /// Loads a dataset: all of it, or the points this distribution covers.
    load: fn(&str) -> Dataset,
    eval_cdf: Eval,
    eval_sf: Eval,
    /// `inverse_cdf` (a discrete one converted to `f64`).
    quantile: Eval,
    /// Discrete distributions: the pmf dataset (the cdf's grid) and `pmf`.
    pmf: Option<(&'static str, Eval)>,
    /// The lowest and highest values the quantile can take.
    domain: fn(&Point) -> (f64, f64),
    /// Run the round trip in child processes with a time limit per point:
    /// the `inverse_cdf`s that the per-point checks found looping (findings
    /// 079, 080 and the time-limited quantile checks). The others run
    /// without a limit; their searches end by construction.
    isolated: bool,
    expected: Expectations,
}

/// `f()`, or the panic's message.
fn guard(f: impl FnOnce() -> f64) -> Result<f64, String> {
    catch_unwind(AssertUnwindSafe(f)).map_err(|e| {
        e.downcast_ref::<String>()
            .cloned()
            .or_else(|| e.downcast_ref::<&str>().map(ToString::to_string))
            .unwrap_or_else(|| "panic".into())
    })
}

/// `f()` or NaN where it panics (a sum with a panicking term is NaN, so the
/// property fails there).
fn or_nan(f: impl FnOnce() -> f64) -> f64 {
    guard(f).unwrap_or(f64::NAN)
}

/// Runs `body` with the panic hook silenced: statrs's panics are results
/// here, as in the harness, and must not flood the output.
/// A failed assertion in `body` still panics, with the hook restored.
fn silenced<T>(body: impl FnOnce() -> T) -> T {
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let out = catch_unwind(AssertUnwindSafe(body));
    std::panic::set_hook(hook);
    out.unwrap_or_else(|e| {
        let message = e
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| e.downcast_ref::<&str>().map(ToString::to_string))
            .unwrap_or_default();
        panic!("{message}")
    })
}

fn load(name: &str) -> Dataset {
    Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn everywhere(_: &Point) -> (f64, f64) {
    (f64::NEG_INFINITY, f64::INFINITY)
}

fn positive(_: &Point) -> (f64, f64) {
    (0.0, f64::INFINITY)
}

/// The defaults of a continuous distribution on the reference data's names.
const CONTINUOUS: Family = Family {
    name: "",
    cdf: "",
    sf: "",
    arg: "x",
    ppf: "",
    ppf_arg: "p",
    load,
    eval_cdf: |_, _| f64::NAN,
    eval_sf: |_, _| f64::NAN,
    quantile: |_, _| f64::NAN,
    pmf: None,
    domain: everywhere,
    isolated: false,
    expected: expected::NONE,
};

/// The defaults of a discrete distribution.
const DISCRETE: Family = Family {
    arg: "k",
    ppf_arg: "q",
    domain: positive,
    ..CONTINUOUS
};

#[expect(
    clippy::cast_precision_loss,
    reason = "discrete quantiles are whole numbers; u64::MAX rounds to 2^64, which only matters \
              where statrs returns it for an infinite quantile, judged as finite either way"
)]
fn families() -> Vec<Family> {
    vec![
        Family {
            name: "Normal",
            cdf: "norm_cdf",
            sf: "norm_sf",
            ppf: "norm_ppf",
            eval_cdf: |_, x| standard_normal().cdf(x),
            eval_sf: |_, x| standard_normal().sf(x),
            quantile: |_, c| standard_normal().inverse_cdf(c),
            expected: expected::PROPERTIES_NORMAL,
            ..CONTINUOUS
        },
        Family {
            name: "StudentsT",
            cdf: "t_cdf",
            sf: "t_sf",
            ppf: "t_ppf",
            eval_cdf: |p, x| students_t(p.scalar("df")).cdf(x),
            eval_sf: |p, x| students_t(p.scalar("df")).sf(x),
            quantile: |p, c| students_t(p.scalar("df")).inverse_cdf(c),
            isolated: true,
            expected: expected::PROPERTIES_STUDENTS_T,
            ..CONTINUOUS
        },
        Family {
            name: "Gamma",
            cdf: "gamma_cdf",
            sf: "gamma_sf",
            ppf: "gamma_ppf",
            eval_cdf: |p, x| gamma_dist(p.scalar("a")).cdf(x),
            eval_sf: |p, x| gamma_dist(p.scalar("a")).sf(x),
            quantile: |p, c| gamma_dist(p.scalar("a")).inverse_cdf(c),
            domain: positive,
            expected: expected::PROPERTIES_GAMMA,
            ..CONTINUOUS
        },
        // Chi-squared(2a) at 2x is gamma(a) at x (see `chi_squared`).
        Family {
            name: "ChiSquared",
            cdf: "gamma_cdf",
            sf: "gamma_sf",
            ppf: "gamma_ppf",
            eval_cdf: |p, x| chi_squared(p.scalar("a")).cdf(2.0 * x),
            eval_sf: |p, x| chi_squared(p.scalar("a")).sf(2.0 * x),
            quantile: |p, c| chi_squared(p.scalar("a")).inverse_cdf(c) / 2.0,
            domain: positive,
            expected: expected::PROPERTIES_CHI_SQUARED,
            ..CONTINUOUS
        },
        Family {
            name: "Erlang",
            cdf: "gamma_cdf",
            sf: "gamma_sf",
            ppf: "gamma_ppf",
            load: integer_shapes,
            eval_cdf: |p, x| erlang(p.scalar("a")).cdf(x),
            eval_sf: |p, x| erlang(p.scalar("a")).sf(x),
            quantile: |p, c| erlang(p.scalar("a")).inverse_cdf(c),
            domain: positive,
            expected: expected::PROPERTIES_ERLANG,
            ..CONTINUOUS
        },
        Family {
            name: "InverseGamma",
            cdf: "invgamma_cdf",
            sf: "invgamma_sf",
            ppf: "invgamma_ppf",
            eval_cdf: |p, x| inverse_gamma(p.scalar("a")).cdf(x),
            eval_sf: |p, x| inverse_gamma(p.scalar("a")).sf(x),
            quantile: |p, c| inverse_gamma(p.scalar("a")).inverse_cdf(c),
            domain: positive,
            expected: expected::PROPERTIES_INVERSE_GAMMA,
            ..CONTINUOUS
        },
        Family {
            name: "Chi",
            cdf: "chi_cdf",
            sf: "chi_sf",
            ppf: "chi_ppf",
            eval_cdf: |p, x| chi(p.scalar("k")).cdf(x),
            eval_sf: |p, x| chi(p.scalar("k")).sf(x),
            quantile: |p, c| chi(p.scalar("k")).inverse_cdf(c),
            domain: positive,
            expected: expected::PROPERTIES_CHI,
            ..CONTINUOUS
        },
        Family {
            name: "Weibull",
            cdf: "weibull_cdf",
            sf: "weibull_sf",
            ppf: "weibull_ppf",
            eval_cdf: |p, x| weibull(p.scalar("k"), p.scalar("lambda")).cdf(x),
            eval_sf: |p, x| weibull(p.scalar("k"), p.scalar("lambda")).sf(x),
            quantile: |p, c| weibull(p.scalar("k"), p.scalar("lambda")).inverse_cdf(c),
            domain: positive,
            expected: expected::PROPERTIES_WEIBULL,
            ..CONTINUOUS
        },
        Family {
            name: "LogNormal",
            cdf: "lognorm_cdf",
            sf: "lognorm_sf",
            ppf: "lognorm_ppf",
            eval_cdf: |p, x| lognormal(p.scalar("mu"), p.scalar("sigma")).cdf(x),
            eval_sf: |p, x| lognormal(p.scalar("mu"), p.scalar("sigma")).sf(x),
            quantile: |p, c| lognormal(p.scalar("mu"), p.scalar("sigma")).inverse_cdf(c),
            domain: positive,
            expected: expected::PROPERTIES_LOG_NORMAL,
            ..CONTINUOUS
        },
        Family {
            name: "Pareto",
            cdf: "pareto_cdf",
            sf: "pareto_sf",
            ppf: "pareto_ppf",
            eval_cdf: |p, x| pareto(p.scalar("alpha"), p.scalar("xm")).cdf(x),
            eval_sf: |p, x| pareto(p.scalar("alpha"), p.scalar("xm")).sf(x),
            quantile: |p, c| pareto(p.scalar("alpha"), p.scalar("xm")).inverse_cdf(c),
            domain: |p| (p.scalar("xm"), f64::INFINITY),
            expected: expected::PROPERTIES_PARETO,
            ..CONTINUOUS
        },
        Family {
            name: "Gumbel",
            cdf: "gumbel_cdf",
            sf: "gumbel_sf",
            ppf: "gumbel_ppf",
            eval_cdf: |p, x| gumbel(p.scalar("mu"), p.scalar("beta")).cdf(x),
            eval_sf: |p, x| gumbel(p.scalar("mu"), p.scalar("beta")).sf(x),
            quantile: |p, c| gumbel(p.scalar("mu"), p.scalar("beta")).inverse_cdf(c),
            expected: expected::PROPERTIES_GUMBEL,
            ..CONTINUOUS
        },
        Family {
            name: "Laplace",
            cdf: "laplace_cdf",
            sf: "laplace_sf",
            ppf: "laplace_ppf",
            eval_cdf: |p, x| laplace(p.scalar("mu"), p.scalar("b")).cdf(x),
            eval_sf: |p, x| laplace(p.scalar("mu"), p.scalar("b")).sf(x),
            quantile: |p, c| laplace(p.scalar("mu"), p.scalar("b")).inverse_cdf(c),
            expected: expected::PROPERTIES_LAPLACE,
            ..CONTINUOUS
        },
        Family {
            name: "Cauchy",
            cdf: "cauchy_cdf",
            sf: "cauchy_sf",
            ppf: "cauchy_ppf",
            eval_cdf: |p, x| cauchy(p.scalar("mu"), p.scalar("b")).cdf(x),
            eval_sf: |p, x| cauchy(p.scalar("mu"), p.scalar("b")).sf(x),
            quantile: |p, c| cauchy(p.scalar("mu"), p.scalar("b")).inverse_cdf(c),
            expected: expected::PROPERTIES_CAUCHY,
            ..CONTINUOUS
        },
        Family {
            name: "Levy",
            cdf: "levy_cdf",
            sf: "levy_sf",
            ppf: "levy_ppf",
            eval_cdf: |p, x| levy(p.scalar("mu"), p.scalar("c")).cdf(x),
            eval_sf: |p, x| levy(p.scalar("mu"), p.scalar("c")).sf(x),
            quantile: |p, c| levy(p.scalar("mu"), p.scalar("c")).inverse_cdf(c),
            domain: |p| (p.scalar("mu"), f64::INFINITY),
            expected: expected::PROPERTIES_LEVY,
            ..CONTINUOUS
        },
        Family {
            name: "Exp",
            cdf: "expon_cdf",
            sf: "expon_sf",
            ppf: "expon_ppf",
            eval_cdf: |_, x| exponential().cdf(x),
            eval_sf: |_, x| exponential().sf(x),
            quantile: |_, c| exponential().inverse_cdf(c),
            domain: positive,
            expected: expected::PROPERTIES_EXP,
            ..CONTINUOUS
        },
        Family {
            name: "Triangular",
            cdf: "triang_cdf",
            sf: "triang_sf",
            ppf: "triang_ppf",
            eval_cdf: |p, x| triangular(p).cdf(x),
            eval_sf: |p, x| triangular(p).sf(x),
            quantile: |p, c| triangular(p).inverse_cdf(c),
            domain: |p| (p.scalar("a"), p.scalar("b")),
            expected: expected::PROPERTIES_TRIANGULAR,
            ..CONTINUOUS
        },
        Family {
            name: "Uniform",
            cdf: "uniform_cdf",
            sf: "uniform_sf",
            ppf: "uniform_ppf",
            eval_cdf: |p, x| uniform(p).cdf(x),
            eval_sf: |p, x| uniform(p).sf(x),
            quantile: |p, c| uniform(p).inverse_cdf(c),
            domain: |p| (p.scalar("a"), p.scalar("b")),
            expected: expected::PROPERTIES_UNIFORM,
            ..CONTINUOUS
        },
        Family {
            name: "Dirac",
            cdf: "dirac_cdf",
            sf: "dirac_sf",
            ppf: "dirac_ppf",
            eval_cdf: |p, x| dirac(p.scalar("v")).cdf(x),
            eval_sf: |p, x| dirac(p.scalar("v")).sf(x),
            quantile: |p, c| dirac(p.scalar("v")).inverse_cdf(c),
            domain: |p| (p.scalar("v"), p.scalar("v")),
            isolated: true,
            expected: expected::PROPERTIES_DIRAC,
            ..CONTINUOUS
        },
        Family {
            name: "Empirical",
            cdf: "empirical_cdf",
            sf: "empirical_sf",
            ppf: "empirical_ppf",
            eval_cdf: |p, x| empirical(p).cdf(x),
            eval_sf: |p, x| empirical(p).sf(x),
            quantile: |p, c| empirical(p).inverse_cdf(c),
            domain: |p| {
                let s = &p.inputs["s"];
                (
                    s.iter().copied().fold(f64::INFINITY, f64::min),
                    s.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                )
            },
            isolated: true,
            expected: expected::PROPERTIES_EMPIRICAL,
            ..CONTINUOUS
        },
        Family {
            name: "Beta",
            cdf: "beta_cdf",
            sf: "beta_sf",
            ppf: "betaincinv",
            eval_cdf: |p, x| beta_dist(p.scalar("a"), p.scalar("b")).cdf(x),
            eval_sf: |p, x| beta_dist(p.scalar("a"), p.scalar("b")).sf(x),
            quantile: |p, c| beta_dist(p.scalar("a"), p.scalar("b")).inverse_cdf(c),
            domain: |_| (0.0, 1.0),
            isolated: true,
            expected: expected::PROPERTIES_BETA,
            ..CONTINUOUS
        },
        Family {
            name: "FisherSnedecor",
            cdf: "f_cdf",
            sf: "f_sf",
            ppf: "f_ppf",
            eval_cdf: |p, x| fisher_snedecor(p.scalar("d1"), p.scalar("d2")).cdf(x),
            eval_sf: |p, x| fisher_snedecor(p.scalar("d1"), p.scalar("d2")).sf(x),
            quantile: |p, c| fisher_snedecor(p.scalar("d1"), p.scalar("d2")).inverse_cdf(c),
            domain: positive,
            isolated: true,
            expected: expected::PROPERTIES_FISHER_SNEDECOR,
            ..CONTINUOUS
        },
        Family {
            name: "Poisson",
            cdf: "poisson_cdf",
            sf: "poisson_sf",
            ppf: "poisson_ppf",
            ppf_arg: "p",
            eval_cdf: |p, k| poisson(p.scalar("lambda")).cdf(count(k)),
            eval_sf: |p, k| poisson(p.scalar("lambda")).sf(count(k)),
            quantile: |p, c| poisson(p.scalar("lambda")).inverse_cdf(c) as f64,
            pmf: Some(("poisson_pmf", |p, k| {
                poisson(p.scalar("lambda")).pmf(count(k))
            })),
            expected: expected::PROPERTIES_POISSON,
            ..DISCRETE
        },
        Family {
            name: "Binomial",
            cdf: "binom_cdf",
            sf: "binom_sf",
            ppf: "binom_ppf",
            eval_cdf: |p, k| binomial(p.scalar("n"), p.scalar("p")).cdf(count(k)),
            eval_sf: |p, k| binomial(p.scalar("n"), p.scalar("p")).sf(count(k)),
            quantile: |p, c| binomial(p.scalar("n"), p.scalar("p")).inverse_cdf(c) as f64,
            pmf: Some(("binom_pmf", |p, k| {
                binomial(p.scalar("n"), p.scalar("p")).pmf(count(k))
            })),
            domain: |p| (0.0, p.scalar("n")),
            expected: expected::PROPERTIES_BINOMIAL,
            ..DISCRETE
        },
        Family {
            name: "Geometric",
            cdf: "geom_cdf",
            sf: "geom_sf",
            ppf: "geom_ppf",
            eval_cdf: |p, k| geometric(p.scalar("p")).cdf(count(k)),
            eval_sf: |p, k| geometric(p.scalar("p")).sf(count(k)),
            quantile: |p, c| geometric(p.scalar("p")).inverse_cdf(c) as f64,
            pmf: Some(("geom_pmf", |p, k| geometric(p.scalar("p")).pmf(count(k)))),
            domain: |_| (1.0, f64::INFINITY),
            expected: expected::PROPERTIES_GEOMETRIC,
            ..DISCRETE
        },
        Family {
            name: "NegativeBinomial",
            cdf: "nbinom_cdf",
            sf: "nbinom_sf",
            ppf: "nbinom_ppf",
            eval_cdf: |p, k| negative_binomial(p.scalar("r"), p.scalar("p")).cdf(count(k)),
            eval_sf: |p, k| negative_binomial(p.scalar("r"), p.scalar("p")).sf(count(k)),
            quantile: |p, c| negative_binomial(p.scalar("r"), p.scalar("p")).inverse_cdf(c) as f64,
            pmf: Some(("nbinom_pmf", |p, k| {
                negative_binomial(p.scalar("r"), p.scalar("p")).pmf(count(k))
            })),
            expected: expected::PROPERTIES_NEGATIVE_BINOMIAL,
            ..DISCRETE
        },
        Family {
            name: "Hypergeometric",
            cdf: "hypergeom_cdf",
            sf: "hypergeom_sf",
            ppf: "hypergeom_ppf",
            eval_cdf: |p, k| hypergeometric(p).cdf(count(k)),
            eval_sf: |p, k| hypergeometric(p).sf(count(k)),
            quantile: |p, c| hypergeometric(p).inverse_cdf(c) as f64,
            pmf: Some(("hypergeom_pmf", |p, k| hypergeometric(p).pmf(count(k)))),
            domain: |p| {
                let (big_n, big_k, n) = (p.scalar("N"), p.scalar("K"), p.scalar("n"));
                ((n + big_k - big_n).max(0.0), big_k.min(n))
            },
            expected: expected::PROPERTIES_HYPERGEOMETRIC,
            ..DISCRETE
        },
        Family {
            name: "DiscreteUniform",
            cdf: "randint_cdf",
            sf: "randint_sf",
            ppf: "randint_ppf",
            eval_cdf: |p, k| discrete_uniform(p).cdf(whole(k)),
            eval_sf: |p, k| discrete_uniform(p).sf(whole(k)),
            quantile: |p, c| discrete_uniform(p).inverse_cdf(c) as f64,
            pmf: Some(("randint_pmf", |p, k| discrete_uniform(p).pmf(whole(k)))),
            domain: |p| (p.scalar("a"), p.scalar("b")),
            expected: expected::PROPERTIES_DISCRETE_UNIFORM,
            ..DISCRETE
        },
        Family {
            name: "Bernoulli",
            cdf: "bernoulli_cdf",
            sf: "bernoulli_sf",
            ppf: "bernoulli_ppf",
            eval_cdf: |p, k| bernoulli(p.scalar("p")).cdf(count(k)),
            eval_sf: |p, k| bernoulli(p.scalar("p")).sf(count(k)),
            quantile: |p, c| bernoulli(p.scalar("p")).inverse_cdf(c) as f64,
            pmf: Some(("bernoulli_pmf", |p, k| {
                bernoulli(p.scalar("p")).pmf(count(k))
            })),
            domain: |_| (0.0, 1.0),
            expected: expected::PROPERTIES_BERNOULLI,
            ..DISCRETE
        },
        Family {
            name: "Categorical",
            cdf: "categorical_cdf",
            sf: "categorical_sf",
            ppf: "categorical_ppf",
            eval_cdf: |p, k| categorical(p).cdf(count(k)),
            eval_sf: |p, k| categorical(p).sf(count(k)),
            quantile: |p, c| categorical(p).inverse_cdf(c) as f64,
            pmf: Some(("categorical_pmf", |p, k| categorical(p).pmf(count(k)))),
            domain: |p| (0.0, (p.inputs["w"].len() - 1) as f64),
            expected: expected::PROPERTIES_CATEGORICAL,
            ..DISCRETE
        },
    ]
}

/// A family's data and statrs's cdf and sf at every grid point.
struct Data {
    family: Family,
    cdf: Dataset,
    sf: Dataset,
    /// statrs's cdf and sf at each point of `cdf` (NaN where one panicked).
    c: Vec<f64>,
    s: Vec<f64>,
    /// The panic of the cdf or sf, by point index.
    panics: BTreeMap<usize, String>,
}

impl Data {
    fn new(family: Family) -> Self {
        let cdf = (family.load)(family.cdf);
        let sf = (family.load)(family.sf);
        assert!(
            cdf.points.len() == sf.points.len()
                && cdf
                    .points
                    .iter()
                    .zip(&sf.points)
                    .all(|(a, b)| a.inputs == b.inputs),
            "{} and {} must share their grid",
            family.cdf,
            family.sf
        );
        for p in cdf.points.iter().chain(&sf.points) {
            assert!(
                !p.tags
                    .iter()
                    .any(|t| matches!(t, Tag::Pole | Tag::Overflow)),
                "{}: a cdf or sf point is tagged pole or overflow",
                family.name
            );
        }
        let (mut c, mut s, mut panics) = (Vec::new(), Vec::new(), BTreeMap::new());
        for (i, p) in cdf.points.iter().enumerate() {
            let x = p.scalar(family.arg);
            for (eval, out) in [(family.eval_cdf, &mut c), (family.eval_sf, &mut s)] {
                out.push(guard(|| eval(p, x)).unwrap_or_else(|e| {
                    panics.entry(i).or_insert(e);
                    f64::NAN
                }));
            }
        }
        Self {
            family,
            cdf,
            sf,
            c,
            s,
            panics,
        }
    }

    /// The panic at point `i` or `j`, if either panicked.
    fn panic(&self, i: usize, j: usize) -> Option<&String> {
        self.panics.get(&i).or_else(|| self.panics.get(&j))
    }

    /// The cdf tolerance.
    fn t_cdf(&self) -> f64 {
        self.cdf.header.tolerance.rel
    }

    /// Point indices grouped by parameters (every input but the argument),
    /// each group in increasing argument order.
    fn groups(&self) -> Vec<Vec<usize>> {
        groups(&self.cdf, self.family.arg)
    }
}

/// The point's inputs other than `arg`, as bit patterns (a grouping key).
fn params(p: &Point, arg: &str) -> BTreeMap<String, Vec<u64>> {
    p.inputs
        .iter()
        .filter(|(k, _)| *k != arg)
        .map(|(k, v)| (k.clone(), v.iter().map(|x| x.to_bits()).collect()))
        .collect()
}

/// Point indices of `data` grouped by every input but `arg`, in the order
/// the groups first appear, each sorted by `arg`.
fn groups(data: &Dataset, arg: &str) -> Vec<Vec<usize>> {
    let mut order: Vec<BTreeMap<String, Vec<u64>>> = Vec::new();
    let mut by: BTreeMap<BTreeMap<String, Vec<u64>>, Vec<usize>> = BTreeMap::new();
    for (i, p) in data.points.iter().enumerate() {
        let key = params(p, arg);
        if !by.contains_key(&key) {
            order.push(key.clone());
        }
        by.entry(key).or_default().push(i);
    }
    order
        .into_iter()
        .map(|key| {
            let mut g = by.remove(&key).unwrap_or_default();
            g.sort_by(|&a, &b| {
                data.points[a]
                    .scalar(arg)
                    .total_cmp(&data.points[b].scalar(arg))
            });
            g
        })
        .collect()
}

/// Pass, crate wrong, SciPy wrong or both wrong, from the crate's error and
/// SciPy's (`None`: SciPy has no opinion, so a failure is crate wrong).
fn verdict(error: f64, scipy: Option<f64>, tolerance: f64) -> Verdict {
    let ok = error <= tolerance;
    let scipy_ok = scipy.is_none_or(|e| e <= tolerance);
    match (ok, scipy_ok) {
        (true, true) => Verdict::Pass,
        (true, false) => Verdict::ScipyWrong,
        (false, true) => Verdict::CrateWrong,
        (false, false) => Verdict::BothWrong,
    }
}

/// An error for the report: NaN (a NaN value) counts as infinite.
fn shown(error: f64) -> f64 {
    if error.is_nan() { f64::INFINITY } else { error }
}

fn values(names: &[&str], v: &[f64]) -> Values {
    names
        .iter()
        .zip(v)
        .map(|(n, x)| ((*n).to_string(), vec![*x]))
        .collect()
}

/// A property's description, for a result's header.
struct Described {
    function: String,
    description: String,
    inputs: Vec<String>,
    outputs: Vec<&'static str>,
    tolerance: f64,
    reason: String,
    grid: String,
}

/// Wraps judged points as a report entry. The function name is leaked once
/// per check to give the `'static` name `Check` holds.
fn result(
    source: &Header,
    dataset: &'static str,
    d: Described,
    expected: &'static [Expected],
    points: Vec<PointResult>,
) -> FunctionResult {
    let header = Header {
        schema: source.schema,
        function: source.function.clone(),
        description: d.description,
        inputs: d.inputs,
        outputs: d.outputs.iter().map(ToString::to_string).collect(),
        points: points.len(),
        tolerance: Tolerance {
            rel: d.tolerance,
            reason: d.reason,
        },
        grid: d.grid,
        mpmath: source.mpmath.clone(),
        scipy: source.scipy.clone(),
        exact: Vec::new(),
        scale: BTreeMap::new(),
        complex: Vec::new(),
        unordered: Vec::new(),
    };
    FunctionResult {
        check: Check {
            function: Box::leak(d.function.into_boxed_str()),
            dataset,
            expected,
        },
        header,
        points,
    }
}

fn scalar_y(p: &Point, what: &str) -> f64 {
    match p.mpmath.get("y").map(Vec::as_slice) {
        Some([y]) if what == "mpmath" => *y,
        _ => match p.scipy.get("y").map(Vec::as_slice) {
            Some([y]) if what == "scipy" => *y,
            _ => panic!("no scalar output y"),
        },
    }
}

fn mp(p: &Point) -> f64 {
    scalar_y(p, "mpmath")
}

fn sp(p: &Point) -> f64 {
    scalar_y(p, "scipy")
}

/// Property 1: `cdf + sf = 1` at every grid point.
fn complement(d: &Data) -> FunctionResult {
    let f = d.family;
    let t = d.t_cdf().max(d.sf.header.tolerance.rel);
    let tolerance = t + 2.0 * U;
    let points = d
        .cdf
        .points
        .iter()
        .zip(&d.sf.points)
        .enumerate()
        .map(|(i, (pc, ps))| {
            let error = (d.c[i] + d.s[i] - 1.0).abs();
            let scipy = (sp(pc) + sp(ps) - 1.0).abs();
            PointResult {
                point: Point {
                    inputs: pc.inputs.clone(),
                    mpmath: values(&["cdf", "sf"], &[mp(pc), mp(ps)]),
                    scipy: values(&["cdf", "sf"], &[sp(pc), sp(ps)]),
                    scale: BTreeMap::new(),
                    tags: Vec::new(),
                },
                outcome: d.panic(i, i).map_or_else(
                    || Outcome::Value(vec![vec![d.c[i]], vec![d.s[i]]]),
                    |e| Outcome::Panic(e.clone()),
                ),
                verdict: verdict(error, Some(scipy), tolerance),
                error: shown(error),
            }
        })
        .collect();
    result(
        &d.cdf.header,
        f.cdf,
        Described {
            function: format!("statrs::distribution::{}: cdf + sf = 1", f.name),
            description: format!(
                "property: cdf(x) + sf(x) = 1 (the error is |cdf + sf - 1|, the columns show \
                 cdf and sf), over the points of {} and {}",
                f.cdf, f.sf
            ),
            inputs: d.cdf.header.inputs.clone(),
            outputs: vec!["cdf", "sf"],
            tolerance,
            reason: format!(
                "cdf and sf within their tolerance t = {t:e} of the exact C and S = 1 - C give \
                 |cdf + sf - 1| <= t (C + S) plus subnormal floors, and the sum adds a \
                 rounding: t + 2^-52"
            ),
            grid: format!("every point of {}", d.cdf.header.grid),
        },
        f.expected.complement,
        points,
    )
}

/// The input names of a pair property: the parameters, then `arg1`, `arg2`.
fn pair_inputs(header: &Header, arg: &str) -> Vec<String> {
    header
        .inputs
        .iter()
        .filter(|n| *n != arg)
        .cloned()
        .chain([format!("{arg}1"), format!("{arg}2")])
        .collect()
}

/// `max(a - b, 0) / (m(a) + m(b))`; NaN if either is NaN.
fn decrease(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a > b {
        (a - b) / (m(a) + m(b))
    } else {
        0.0
    }
}

/// Property 2: the cdf never decreases between neighbouring grid points.
fn monotone(d: &Data) -> FunctionResult {
    let f = d.family;
    let t = d.t_cdf();
    let tolerance = t / (1.0 - t) + 2.0 * U;
    let mut points = Vec::new();
    for g in d.groups() {
        for w in g.windows(2) {
            let (i, j) = (w[0], w[1]);
            let (p1, p2) = (&d.cdf.points[i], &d.cdf.points[j]);
            let (x1, x2) = (p1.scalar(f.arg), p2.scalar(f.arg));
            if x1 >= x2 {
                continue;
            }
            let mut inputs = p1.inputs.clone();
            inputs.remove(f.arg);
            inputs.insert(format!("{}1", f.arg), vec![x1]);
            inputs.insert(format!("{}2", f.arg), vec![x2]);
            let error = decrease(d.c[i], d.c[j]);
            let scipy = decrease(sp(p1), sp(p2));
            points.push(PointResult {
                point: Point {
                    inputs,
                    mpmath: values(&["cdf1", "cdf2"], &[mp(p1), mp(p2)]),
                    scipy: values(&["cdf1", "cdf2"], &[sp(p1), sp(p2)]),
                    scale: BTreeMap::new(),
                    tags: Vec::new(),
                },
                outcome: d.panic(i, j).map_or_else(
                    || Outcome::Value(vec![vec![d.c[i]], vec![d.c[j]]]),
                    |e| Outcome::Panic(e.clone()),
                ),
                verdict: verdict(error, Some(scipy), tolerance),
                error: shown(error),
            });
        }
    }
    let n = points.len();
    result(
        &d.cdf.header,
        f.cdf,
        Described {
            function: format!("statrs::distribution::{}: cdf never decreases", f.name),
            description: format!(
                "property: cdf({a}1) <= cdf({a}2) for neighbouring grid points {a}1 < {a}2 with \
                 the same parameters (the error is max(cdf1 - cdf2, 0) / (m(cdf1) + m(cdf2)), \
                 m(v) = max(|v|, 2.2e-308))",
                a = f.arg
            ),
            inputs: pair_inputs(&d.cdf.header, f.arg),
            outputs: vec!["cdf1", "cdf2"],
            tolerance,
            reason: format!(
                "cdf values within t = {t:e} of exact values C1 <= C2 differ by at most \
                 t (m(C1) + m(C2)) <= t / (1 - t) (m(cdf1) + m(cdf2)), plus a rounding"
            ),
            grid: format!(
                "the {n} pairs of neighbouring points of {}: {}",
                f.cdf, d.cdf.header.grid
            ),
        },
        f.expected.monotone,
        points,
    )
}

/// Compensated (Neumaier) running sums of `pmf(j)` for whole `j` from `lo`
/// to `hi`, with the sum of `m(pmf(j))`. Returns the pair after each `j`.
fn running_sums(lo: f64, hi: f64, pmf: impl Fn(f64) -> f64) -> Vec<(f64, f64)> {
    assert!(
        lo.fract() == 0.0 && hi.fract() == 0.0 && lo.abs() < 2f64.powi(53) && hi < 2f64.powi(53),
        "summation range {lo}..={hi} is not exact"
    );
    let (mut sum, mut comp, mut scale) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut out = Vec::new();
    let mut j = lo;
    while j <= hi {
        let v = pmf(j);
        let next = sum + v;
        comp += if sum.abs() >= v.abs() {
            (sum - next) + v
        } else {
            (v - next) + sum
        };
        sum = next;
        scale += m(v);
        out.push((sum + comp, scale));
        j += 1.0;
    }
    out
}

/// The sums up to `k` from `sums` (which start at `lo`), or none for
/// `k < lo`.
fn sums_at(sums: &[(f64, f64)], lo: f64, k: f64) -> (f64, f64) {
    if k < lo {
        (0.0, 0.0)
    } else {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "k - lo is a whole number below MAX_TERMS"
        )]
        sums[(k - lo) as usize]
    }
}

/// Properties 3 and 4 for a discrete distribution.
fn sums(d: &Data, pmf_name: &'static str, pmf: Eval) -> [FunctionResult; 2] {
    let f = d.family;
    let pmf_data = (f.load)(pmf_name);
    assert!(
        pmf_data.points.len() == d.cdf.points.len()
            && pmf_data
                .points
                .iter()
                .zip(&d.cdf.points)
                .all(|(a, b)| a.inputs == b.inputs),
        "{pmf_name} and {} must share their grid",
        f.cdf
    );
    let t_pmf = pmf_data.header.tolerance.rel;
    let t = t_pmf.max(d.t_cdf());
    let tol_running = t / (1.0 - t) + 4.0 * U;
    let tol_total = t_pmf / (1.0 - t_pmf) + 4.0 * U;
    let (mut running, mut total, mut left_out) = (Vec::new(), Vec::new(), 0_usize);
    let mut sets_left_out = 0_usize;
    for g in d.groups() {
        let first = &d.cdf.points[g[0]];
        let (lo, hi) = (f.domain)(first);
        // Unit steps from `lo` are exact below 2^53 (beyond, `DiscreteUniform`
        // bounds near the ends of `i64`): sets further out are left out.
        let exact = lo.abs() < 2f64.powi(53);
        let fits = |k: f64| exact && (k < lo || k - lo + 1.0 <= MAX_TERMS);
        let last_grid = g
            .iter()
            .map(|&i| d.cdf.points[i].scalar(f.arg))
            .filter(|&k| k >= lo && fits(k))
            .fold(f64::NEG_INFINITY, f64::max);
        let whole_domain = hi.is_finite() && fits(hi);
        let upto = if whole_domain {
            hi.max(last_grid)
        } else {
            last_grid
        };
        let sums = if upto >= lo {
            running_sums(lo, upto, |j| or_nan(|| pmf(first, j)))
        } else {
            Vec::new()
        };
        for &i in &g {
            let p = &d.cdf.points[i];
            let k = p.scalar(f.arg);
            if !fits(k) {
                left_out += 1;
                continue;
            }
            let (sum, scale) = sums_at(&sums, lo, k);
            let c = d.c[i];
            let error = (sum - c).abs() / (scale + m(c));
            running.push(PointResult {
                point: Point {
                    inputs: p.inputs.clone(),
                    mpmath: values(&["sum", "cdf"], &[mp(p), mp(p)]),
                    scipy: values(&["sum", "cdf"], &[f64::NAN, sp(p)]),
                    scale: BTreeMap::new(),
                    tags: Vec::new(),
                },
                outcome: Outcome::Value(vec![vec![sum], vec![c]]),
                verdict: verdict(error, None, tol_running),
                error: shown(error),
            });
        }
        // Property 4: the whole domain, or up to the last grid point that
        // fits, plus the exact tail there.
        let (k, tail, exact_sum) = if whole_domain {
            (hi, 0.0, 1.0)
        } else if last_grid >= lo {
            let at = g
                .iter()
                .copied()
                .find(|&i| d.cdf.points[i].scalar(f.arg).to_bits() == last_grid.to_bits())
                .expect("the last grid point is in its group");
            (last_grid, mp(&d.sf.points[at]), mp(&d.cdf.points[at]))
        } else {
            sets_left_out += 1;
            continue;
        };
        let (sum, scale) = sums_at(&sums, lo, k);
        let error = (sum + tail - 1.0).abs() / (scale + m(tail));
        let mut inputs = first.inputs.clone();
        inputs.insert(f.arg.to_string(), vec![k]);
        total.push(PointResult {
            point: Point {
                inputs,
                mpmath: values(&["sum", "tail"], &[exact_sum, tail]),
                scipy: values(&["sum", "tail"], &[f64::NAN, f64::NAN]),
                scale: BTreeMap::new(),
                tags: Vec::new(),
            },
            outcome: Outcome::Value(vec![vec![sum], vec![tail]]),
            verdict: verdict(error, None, tol_total),
            error: shown(error),
        });
    }
    let terms = format!("at most {MAX_TERMS:e} terms per parameter set");
    let (n_running, n_total) = (running.len(), total.len());
    [
        result(
            &d.cdf.header,
            f.cdf,
            Described {
                function: format!("statrs::distribution::{}: cdf = running sum of pmf", f.name),
                description: format!(
                    "property: cdf(k) = pmf(lo) + ... + pmf(k), lo the lowest point of the \
                     domain (compensated sum; the error is |sum - cdf| / (m(pmf(lo)) + ... + \
                     m(pmf(k)) + m(cdf)), m(v) = max(|v|, 2.2e-308); the mpmath column shows \
                     the exact cdf for both), at the points of {}",
                    f.cdf
                ),
                inputs: d.cdf.header.inputs.clone(),
                outputs: vec!["sum", "cdf"],
                tolerance: tol_running,
                reason: format!(
                    "pmf and cdf within t = {t:e} (the larger of their tolerances) of exact \
                     values whose sum is the exact cdf differ by at most t / (1 - t) times the \
                     error's denominator; the compensated sum adds at most 2^-52 of it"
                ),
                grid: format!(
                    "{n_running} points of {} ({terms}; {left_out} points left out: more than \
                     {MAX_TERMS:e} points above lo, or |lo| >= 2^53): {}",
                    f.cdf, d.cdf.header.grid
                ),
            },
            f.expected.running_sum,
            running,
        ),
        result(
            &d.cdf.header,
            pmf_name,
            Described {
                function: format!("statrs::distribution::{}: pmf sums to 1", f.name),
                description: format!(
                    "property: pmf(lo) + ... + pmf(k) + T = 1, with k the highest point of \
                     the domain (T = 0) where the domain is finite and has at most \
                     {MAX_TERMS:e} points, otherwise the highest point of {} that is at most \
                     {MAX_TERMS:e} points above lo and T the exact sf(k) from {} (the error is \
                     |sum + T - 1| / (m(pmf(lo)) + ... + m(pmf(k)) + m(T)); the mpmath column \
                     shows the exact sum)",
                    f.cdf, f.sf
                ),
                inputs: d.cdf.header.inputs.clone(),
                outputs: vec!["sum", "tail"],
                tolerance: tol_total,
                reason: format!(
                    "pmf values within their tolerance t = {t_pmf:e} of exact values that sum \
                     to 1 - T give at most t / (1 - t) times the error's denominator; T is \
                     correctly rounded and the compensated sum adds at most 2^-52"
                ),
                grid: format!(
                    "one point for each of {n_total} parameter sets of {} ({sets_left_out} \
                     left out: no grid point within {MAX_TERMS:e} of lo, or |lo| >= 2^53)",
                    pmf_name
                ),
            },
            f.expected.total,
            total,
        ),
    ]
}

/// Bounds on the exact quantile of `c`, from the reference data alone.
struct Bounds {
    lower: f64,
    upper: f64,
    /// `c` is a probability where the quantile data has a pole.
    pole: bool,
}

/// Bounds on `Q(c)` from the domain, the cdf grid points `cdf_group` (exact
/// cdf values) and the quantile points `ppf_group`.
fn bounds(
    c: f64,
    slack: f64,
    domain: (f64, f64),
    discrete: bool,
    cdf_group: &[(f64, &Point)],
    ppf_group: &[(f64, &Point)],
) -> Bounds {
    let (mut lower, mut upper) = domain;
    let mut pole = false;
    // statrs's `inverse_cdf` searches statrs's own cdf, which may be off by
    // its tolerance: any exact quantile of a probability within `slack` of
    // `c` is accepted.
    let (c_lo, c_hi) = (c - slack, c + slack);
    let usable = |p: &Point| !p.tags.contains(&Tag::UnstableReference);
    for &(x, p) in cdf_group.iter().filter(|(_, p)| usable(p)) {
        let fx = mp(p);
        if fx.next_up() <= c_lo {
            // F(x) < c: Q(c) >= x, and > x for a discrete distribution.
            lower = lower.max(if discrete { x + 1.0 } else { x });
        }
        if fx.next_down() >= c_hi {
            // F(x) > c: Q(c) <= x.
            upper = upper.min(x);
        }
    }
    for &(q, p) in ppf_group.iter().filter(|(_, p)| usable(p)) {
        if p.tags.contains(&Tag::Pole) {
            #[expect(clippy::float_cmp, reason = "the same probability exactly")]
            let same = q == c;
            pole |= same;
            continue;
        }
        let y = mp(p);
        // Within half an ulp of the exact quantile (exact if discrete).
        let (below, above) = if discrete || y.is_infinite() {
            (y, y)
        } else {
            (y.next_down(), y.next_up())
        };
        if q <= c_lo {
            lower = lower.max(below);
        }
        if q >= c_hi {
            upper = upper.min(above);
        }
    }
    Bounds { lower, upper, pole }
}

/// How far `y` is outside `[lower, upper]`, relative to `m` of the end it
/// misses (infinite ends bound nothing); NaN counts as infinitely far.
fn outside(y: f64, lower: f64, upper: f64) -> f64 {
    if y.is_nan() {
        return f64::INFINITY;
    }
    let below = if lower.is_finite() && y < lower {
        (lower - y) / m(lower)
    } else {
        0.0
    };
    let above = if upper.is_finite() && y > upper {
        (y - upper) / m(upper)
    } else {
        0.0
    };
    below.max(above)
}

/// The round trip's verdict and error for statrs's `inverse_cdf` outcome.
fn judge_round_trip(outcome: &Outcome, b: &Bounds, tolerance: f64) -> (Verdict, f64) {
    let y = match outcome {
        Outcome::Value(v) => v[0][0],
        Outcome::Error(_) if b.pole || b.lower == f64::INFINITY || b.upper == f64::NEG_INFINITY => {
            return (Verdict::Convention, f64::NAN);
        }
        _ => return (Verdict::CrateWrong, f64::INFINITY),
    };
    // The sign an infinity must have (0: either).
    let accepted = |sign: i8| {
        y.is_nan()
            || (y.is_infinite()
                && match sign {
                    0 => true,
                    1 => y > 0.0,
                    _ => y < 0.0,
                })
    };
    let tagged = if b.pole {
        Some(0)
    } else if b.lower == f64::INFINITY {
        Some(1)
    } else if b.upper == f64::NEG_INFINITY {
        Some(-1)
    } else {
        None
    };
    if let Some(sign) = tagged {
        return if accepted(sign) {
            (Verdict::Convention, f64::NAN)
        } else {
            (Verdict::CrateWrong, f64::NAN)
        };
    }
    assert!(
        b.lower <= b.upper,
        "inconsistent reference data: the quantile is at least {} and at most {}",
        b.lower,
        b.upper
    );
    let error = outside(y, b.lower, b.upper);
    (verdict(error, None, tolerance), error)
}

/// Property 5: `inverse_cdf(cdf(x))` lies where the exact quantile of
/// statrs's cdf value lies.
fn round_trip(d: &Data) -> FunctionResult {
    let f = d.family;
    let ppf = (f.load)(f.ppf);
    let tolerance = ppf.header.tolerance.rel;
    let t_cdf = d.t_cdf();
    let discrete = f.pmf.is_some();
    let names_match = {
        let a: Vec<_> = d.cdf.header.inputs.iter().filter(|n| *n != f.arg).collect();
        let b: Vec<_> = ppf
            .header
            .inputs
            .iter()
            .filter(|n| *n != f.ppf_arg)
            .collect();
        a == b
    };
    assert!(
        names_match,
        "{} and {} must share their parameters",
        f.cdf, f.ppf
    );
    let mut ppf_by: BTreeMap<_, Vec<(f64, &Point)>> = BTreeMap::new();
    for p in &ppf.points {
        ppf_by
            .entry(params(p, f.ppf_arg))
            .or_default()
            .push((p.scalar(f.ppf_arg), p));
    }
    // statrs's cdf values that are probabilities, as an input of the points
    // `inverse_cdf` is evaluated at.
    let defined: Vec<usize> = (0..d.c.len())
        .filter(|&i| (0.0..=1.0).contains(&d.c[i]))
        .collect();
    let mut eval = d.cdf.clone();
    eval.points = defined
        .iter()
        .map(|&i| {
            let mut p = d.cdf.points[i].clone();
            p.inputs.insert(LEVEL.into(), vec![d.c[i]]);
            p
        })
        .collect();
    eval.header.points = eval.points.len();
    let function = format!(
        "statrs::distribution::{}: inverse_cdf(cdf(x)) round trip",
        f.name
    );
    let runner = Check {
        function: Box::leak(function.clone().into_boxed_str()),
        dataset: f.cdf,
        expected: &[],
    };
    let quantile = f.quantile;
    let evaluate = move |p: &Point| Outcome::scalar(quantile(p, p.scalar(LEVEL)));
    let outcomes: Vec<Outcome> = if f.isolated {
        runner.run_on_isolated(
            eval,
            "verify::statrs_matches_reference",
            TIME_LIMIT,
            evaluate,
        )
    } else {
        runner.run_on(eval, evaluate)
    }
    .points
    .into_iter()
    .map(|p| p.outcome)
    .collect();
    let mut cdf_by: BTreeMap<_, Vec<(f64, &Point)>> = BTreeMap::new();
    for p in &d.cdf.points {
        cdf_by
            .entry(params(p, f.arg))
            .or_default()
            .push((p.scalar(f.arg), p));
    }
    let points = defined
        .iter()
        .zip(outcomes)
        .map(|(&i, outcome)| {
            let p = &d.cdf.points[i];
            let key = params(p, f.arg);
            let b = bounds(
                d.c[i],
                t_cdf / (1.0 - t_cdf) * m(d.c[i]),
                (f.domain)(p),
                discrete,
                &cdf_by[&key],
                ppf_by.get(&key).map_or(&[][..], Vec::as_slice),
            );
            let (verdict, error) = judge_round_trip(&outcome, &b, tolerance);
            let outcome = match outcome {
                Outcome::Value(v) => Outcome::Value(vec![vec![d.c[i]], v[0].clone()]),
                other => other,
            };
            PointResult {
                point: Point {
                    inputs: p.inputs.clone(),
                    mpmath: [
                        ("cdf".to_string(), vec![mp(p)]),
                        ("inverse_cdf".to_string(), vec![b.lower, b.upper]),
                    ]
                    .into(),
                    scipy: values(&["cdf", "inverse_cdf"], &[sp(p), f64::NAN]),
                    scale: BTreeMap::new(),
                    tags: if b.pole { vec![Tag::Pole] } else { Vec::new() },
                },
                outcome,
                verdict,
                error,
            }
        })
        .collect::<Vec<_>>();
    let n = points.len();
    result(
        &d.cdf.header,
        f.cdf,
        Described {
            function,
            description: format!(
                "property: inverse_cdf(c) with c = cdf(x) (both statrs's) lies in the interval \
                 [lower, upper] that the exact quantile of c lies in, from the domain, the exact \
                 cdf at the other points of {} and the points of {} (the columns show cdf and \
                 inverse_cdf; the mpmath column shows the exact cdf and the interval; the error \
                 is the distance outside the interval relative to m(end), m(v) = max(|v|, \
                 2.2e-308)). Where the exact quantile is infinite, the conventions' rule for \
                 tagged points applies",
                f.cdf, f.ppf
            ),
            inputs: d.cdf.header.inputs.clone(),
            outputs: vec!["cdf", "inverse_cdf"],
            tolerance,
            reason: format!(
                "the quantile's own tolerance ({}), relative to the interval's end",
                f.ppf
            ),
            grid: format!(
                "the {n} points of {} where statrs's cdf is a probability ({} left out): {}",
                f.cdf,
                d.c.len() - n,
                d.cdf.header.grid
            ),
        },
        f.expected.round_trip,
        points,
    )
}

/// Every count vector of `k` whole numbers adding up to `n`.
fn compositions(n: u64, k: usize) -> Vec<Vec<u64>> {
    if k == 1 {
        return vec![vec![n]];
    }
    (0..=n)
        .flat_map(|first| {
            compositions(n - first, k - 1)
                .into_iter()
                .map(move |mut rest| {
                    rest.insert(0, first);
                    rest
                })
        })
        .collect()
}

/// The number of count vectors of `k` whole numbers adding up to `n`,
/// binomial(n + k - 1, k - 1), as a float.
#[expect(
    clippy::cast_precision_loss,
    reason = "only compared with MAX_TERMS; large values may round"
)]
fn vectors(n: f64, k: usize) -> f64 {
    (1..k).fold(1.0, |acc, i| acc * (n + i as f64) / i as f64)
}

/// Property 4 for `Multinomial`: the pmf summed over every count vector.
fn multinomial_total() -> FunctionResult {
    let data = load("multinomial_pmf");
    let t = data.header.tolerance.rel;
    let tolerance = t / (1.0 - t) + 4.0 * U;
    let mut seen = std::collections::BTreeSet::new();
    let mut points = Vec::new();
    let mut sets = 0_usize;
    for p in &data.points {
        let key = params(p, "x");
        if !seen.insert(key) {
            continue;
        }
        sets += 1;
        let w = &p.inputs["w"];
        let n = p.scalar("n");
        if vectors(n, w.len()) > MAX_TERMS {
            continue;
        }
        let dist = Multinomial::new(w.clone(), count(n)).expect("valid parameters");
        let (mut sum, mut comp, mut scale) = (0.0_f64, 0.0_f64, 0.0_f64);
        for x in compositions(count(n), w.len()) {
            let v = or_nan(|| dist.pmf(&x.into()));
            let next = sum + v;
            comp += if sum.abs() >= v.abs() {
                (sum - next) + v
            } else {
                (v - next) + sum
            };
            sum = next;
            scale += m(v);
        }
        let sum = sum + comp;
        let error = (sum - 1.0).abs() / scale.max(f64::MIN_POSITIVE);
        let mut inputs = p.inputs.clone();
        inputs.remove("x");
        points.push(PointResult {
            point: Point {
                inputs,
                mpmath: values(&["sum"], &[1.0]),
                scipy: values(&["sum"], &[f64::NAN]),
                scale: BTreeMap::new(),
                tags: Vec::new(),
            },
            outcome: Outcome::scalar(sum),
            verdict: verdict(error, None, tolerance),
            error: shown(error),
        });
    }
    let n = points.len();
    result(
        &data.header,
        "multinomial_pmf",
        Described {
            function: "statrs::distribution::Multinomial: pmf sums to 1".into(),
            description: "property: the pmf summed over every count vector x with n trials is \
                          1 (compensated sum; the error is |sum - 1| / (m(pmf(x)) summed), \
                          m(v) = max(|v|, 2.2e-308))"
                .into(),
            inputs: vec!["w".into(), "n".into()],
            outputs: vec!["sum"],
            tolerance,
            reason: format!(
                "pmf values within their tolerance t = {t:e} of exact values that sum to 1 \
                 give at most t / (1 - t) times the error's denominator; the compensated sum \
                 adds at most 2^-52"
            ),
            grid: format!(
                "the {n} of the {sets} (w, n) of multinomial_pmf with at most {MAX_TERMS:e} \
                 count vectors"
            ),
        },
        expected::PROPERTIES_MULTINOMIAL,
        points,
    )
}

/// The round trip of the distribution whose `inverse_cdf` runs in child
/// processes (`Empirical`): it comes first in its test, after the other
/// isolated checks.
pub(super) fn isolated() -> Vec<FunctionResult> {
    families()
        .into_iter()
        .filter(|f| f.isolated)
        .map(|f| round_trip(&silenced(|| Data::new(f))))
        .collect()
}

/// Every other property check: properties 1 to 4, then the time-limited
/// round trips.
pub(super) fn checks() -> Vec<FunctionResult> {
    let data: Vec<Data> = silenced(|| families().into_iter().map(Data::new).collect());
    let mut out = Vec::new();
    for d in &data {
        out.push(complement(d));
        out.push(monotone(d));
        if let Some((name, pmf)) = d.family.pmf {
            out.extend(silenced(|| sums(d, name, pmf)));
        }
    }
    out.push(silenced(multinomial_total));
    for d in data.iter().filter(|d| !d.family.isolated) {
        out.push(round_trip(d));
    }
    out
}
