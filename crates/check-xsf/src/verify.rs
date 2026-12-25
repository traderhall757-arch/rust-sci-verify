use harness::{Check, Dataset, Expected, Outcome, Point, Tag, finish, workspace_root};

use num_complex::Complex64;

use crate::expected;

/// The points of the gammaln dataset where xsf's real `loggamma` is defined:
/// x > 0, and the poles. Like SciPy's `loggamma`, xsf's real function returns
/// NaN for x < 0 by design (log Gamma is complex there; the complex
/// `loggamma` gives the principal branch), so the points with x < 0 that are
/// not poles are not run. The report counts only these points, and its grid
/// line says so.
fn loggamma_domain() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "gammaln").unwrap_or_else(|e| panic!("gammaln: {e}"));
    data.points
        .retain(|p| p.scalar("x") > 0.0 || p.tags.contains(&Tag::Pole));
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the gammaln grid with x > 0 or a pole, {} of its points (xsf's real \
         loggamma is NaN for x < 0 by design, as SciPy's). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// J_nu(x) through the real-order function on real arguments.
fn bessel_j(p: &Point) -> Outcome {
    Outcome::scalar(xsf::bessel_j(p.scalar("nu"), p.scalar("x")))
}

/// I_nu(x) through the real-order function on real arguments.
fn bessel_i(p: &Point) -> Outcome {
    Outcome::scalar(xsf::bessel_i(p.scalar("nu"), p.scalar("x")))
}

/// S(x), the first of the pair xsf's real `fresnel` returns.
fn fresnel_s(p: &Point) -> Outcome {
    Outcome::scalar(xsf::fresnel(p.scalar("x")).0)
}

/// C(x), the second of the pair.
fn fresnel_c(p: &Point) -> Outcome {
    Outcome::scalar(xsf::fresnel(p.scalar("x")).1)
}

/// w(x + iy), the Faddeeva function, as its real and imaginary parts.
fn wofz(p: &Point) -> Outcome {
    let w = xsf::wofz(Complex64::new(p.scalar("x"), p.scalar("y")));
    Outcome::Value(vec![vec![w.re], vec![w.im]])
}

/// The argument z = x + iy of a complex function.
fn argument(p: &Point) -> Complex64 {
    Complex64::new(p.scalar("x"), p.scalar("y"))
}

/// One complex result, judged by its modulus.
fn complex(w: Complex64) -> Outcome {
    Outcome::Value(vec![vec![w.re, w.im]])
}

/// The stopping tolerance of SciPy's `lambertw`, which xsf has no default for.
const LAMBERTW_TOL: f64 = 1e-8;

/// W_k(x + iy) on the dataset's branch k = -1, 0 or 1.
fn lambertw(p: &Point) -> Complex64 {
    let k = p.scalar("k");
    let k = [-1, 0, 1]
        .into_iter()
        .find(|b: &i32| f64::from(*b).to_bits() == k.to_bits());
    let k = k.expect("a branch -1, 0 or 1") as isize;
    xsf::lambertw(argument(p), k, LAMBERTW_TOL)
}

/// W_k(x) of a real x: the real part where the imaginary part is 0, as the
/// dataset takes SciPy's value, and NaN otherwise.
fn real_lambertw(p: &Point, k: isize) -> Outcome {
    let w = xsf::lambertw(Complex64::new(p.scalar("x"), 0.0), k, LAMBERTW_TOL);
    Outcome::scalar(if w.im == 0.0 { w.re } else { f64::NAN })
}

/// psi^(n)(x); the dataset's orders are whole numbers from 2 to 300, exact
/// as doubles, so the conversion to `u32` is exact.
fn polygamma(p: &Point) -> Outcome {
    let n = p.scalar("n");
    assert!(
        n.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(&n),
        "order {n} is not a u32"
    );
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "n is a whole number in the u32 range (asserted above)"
    )]
    let n = n as u32;
    Outcome::scalar(xsf::polygamma(n, p.scalar("x")))
}

/// |v| for a whole number v stored as a double, exact.
fn magnitude(v: f64) -> u64 {
    let v = v.abs();
    assert!(
        v.fract() == 0.0 && v <= 9_007_199_254_740_992.0,
        "{v} is not a whole number up to 2^53"
    );
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "v is a whole number from 0 to 2^53 (asserted above)"
    )]
    let v = v as u64;
    v
}

/// A whole-number input, as the crate's integer argument.
fn whole(p: &Point, name: &str) -> u64 {
    let v = p.scalar(name);
    assert!(v >= 0.0, "{name} = {v} is negative");
    magnitude(v)
}

/// An integer as the `comb` dataset stores it: its high and low 32 bits.
fn limbs(c: u64) -> Outcome {
    let part = |v: u64| f64::from(u32::try_from(v & 0xFFFF_FFFF).expect("32 bits"));
    Outcome::Value(vec![vec![part(c >> 32), part(c)]])
}

/// The part of the factorial dataset with n <= 34, the largest n whose
/// factorial fits in xsf's widest integer type, u128.
fn factorial_domain() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "factorial").unwrap_or_else(|e| panic!("factorial: {e}"));
    data.points.retain(|p| p.scalar("n") <= 34.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the factorial grid with n <= 34, where n! fits in xsf's widest integer \
         type (u128). The full grid: {}",
        data.header.grid
    );
    data
}

/// n! as an exact integer, rounded once to a double.
fn factorial(p: &Point) -> Outcome {
    #[expect(
        clippy::cast_precision_loss,
        reason = "the reference is the correctly rounded double of the same integer"
    )]
    let y = xsf::factorial(u128::from(whole(p, "n"))) as f64;
    Outcome::scalar(y)
}

/// Y_n^m(theta, phi) as one complex element.
fn sph_harm_y(p: &Point) -> Outcome {
    let n = usize::try_from(whole(p, "n")).expect("a degree up to 300");
    let m = p.scalar("m");
    let order = isize::try_from(magnitude(m)).expect("an order up to 100");
    let order = if m < 0.0 { -order } else { order };
    let y = xsf::sph_harm_y(n, order, p.scalar("theta"), p.scalar("phi"));
    Outcome::Value(vec![vec![y.re, y.im]])
}

/// The first `nt` zeros of J_n, J_n', Y_n and Y_n'. xsf takes the count as a
/// const parameter, so each count on the grid has its own call.
fn bessel_zeros(p: &Point) -> Outcome {
    fn zeros<const N: usize>(n: u32) -> Vec<Vec<f64>> {
        xsf::bessel_zeros::<N>(n).map(|z| z.to_vec()).to_vec()
    }
    let n = u32::try_from(whole(p, "n")).expect("an order up to 1000");
    Outcome::Value(match whole(p, "nt") {
        20 => zeros::<20>(n),
        100 => zeros::<100>(n),
        nt => panic!("no call for nt = {nt}"),
    })
}

/// The number of trials, as the crate's integer argument.
fn trials(p: &Point) -> i32 {
    i32::try_from(whole(p, "n")).expect("at most 1e8 trials")
}

/// The central t interval from the two quantiles.
fn t_interval(p: &Point) -> Outcome {
    let [c, df, loc, scale] = ["confidence", "df", "loc", "scale"].map(|k| p.scalar(k));
    let limits = [(1.0 - c) / 2.0, (1.0 + c) / 2.0].map(|q| loc + scale * xsf::stdtri(df, q));
    Outcome::Value(limits.map(|v| vec![v]).to_vec())
}

/// Without the test statistic: xsf has the null distribution and no function for the statistic.
fn p_value_only(mut data: Dataset, points: &str) -> Dataset {
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "statistic");
    data.header.grid = format!(
        "{points}, {} of them, without the output statistic: xsf has the null distribution only, \
         and the check counts the pairs. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The exact points of `mannwhitneyu` (method 1).
fn exact_rank_sum_points() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "mannwhitneyu").unwrap_or_else(|e| panic!("{e}"));
    data.points
        .retain(|p| (0.5..1.5).contains(&p.scalar("method")));
    p_value_only(data, "the exact points (method 1)")
}

fn kendall_exact_points() -> Dataset {
    let data =
        Dataset::load(&workspace_root(), "kendalltau_exact").unwrap_or_else(|e| panic!("{e}"));
    p_value_only(data, "all points")
}

/// A length or a count of pairs as the crate takes it.
fn size(n: usize) -> i32 {
    i32::try_from(n).expect("a short sample")
}

/// The Mann-Whitney U test: U1 is the number of pairs with x above y (no ties here), and the tail
/// is taken at U1 (greater), U2 (less) or, twice, at the larger of them.
fn rank_sum_p_value(p: &Point) -> Outcome {
    let [x, y] = ["x", "y"].map(|k| &p.inputs[k]);
    let above = x.iter().map(|a| y.iter().filter(|b| a > b).count()).sum();
    let [u1, u2] = [above, x.len() * y.len() - above].map(|u: usize| f64::from(size(u)));
    let tail = |u| xsf::mannwhitneyuc(size(x.len()), size(y.len()), u);
    let alternative = p.scalar("alternative");
    Outcome::scalar(if alternative > 0.0 {
        tail(u1)
    } else if alternative < 0.0 {
        tail(u2)
    } else {
        (2.0 * tail(u1.max(u2))).min(1.0)
    })
}

/// Kendall's exact test from the number of discordant pairs (no ties here).
fn kendall_p_value(p: &Point) -> Outcome {
    let [x, y] = ["x", "y"].map(|k| &p.inputs[k]);
    let n = x.len();
    let discordant = (0..n)
        .map(|i| (0..i).filter(|&j| (x[i] > x[j]) != (y[i] > y[j])).count())
        .sum();
    let d = f64::from(size(discordant));
    let (lower, upper) = (xsf::kendalltau(size(n), d), xsf::kendalltauc(size(n), d));
    let alternative = p.scalar("alternative");
    Outcome::scalar(if alternative > 0.0 {
        lower
    } else if alternative < 0.0 {
        upper
    } else {
        (2.0 * lower.min(upper)).min(1.0)
    })
}

#[test]
fn xsf_matches_reference() {
    let results = [
        Check {
            function: "xsf::bessel_j",
            dataset: "jv",
            expected: &[],
        }
        .run(bessel_j),
        Check {
            function: "xsf::bessel_j",
            dataset: "jv_large",
            expected: &[],
        }
        .run(bessel_j),
        Check {
            function: "xsf::bessel_i",
            dataset: "iv",
            expected: &[],
        }
        .run(bessel_i),
        Check {
            function: "xsf::bessel_i",
            dataset: "iv_large",
            expected: &[],
        }
        .run(bessel_i),
        Check {
            function: "xsf::bessel_i",
            dataset: "iv_nonint",
            expected: &[],
        }
        .run(bessel_i),
        Check {
            function: "xsf::bessel_k0",
            dataset: "k0",
            expected: &[Expected {
                finding: "147-xsf-bessel_k0",
                points: expected::BESSEL_K0,
            }],
        }
        .run(|p| Outcome::scalar(xsf::bessel_k0(p.scalar("x")))),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_s",
            expected: &[],
        }
        .run(fresnel_s),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_s_large",
            expected: &[],
        }
        .run(fresnel_s),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_c",
            expected: &[],
        }
        .run(fresnel_c),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_c_large",
            expected: &[],
        }
        .run(fresnel_c),
        Check {
            function: "xsf::binom",
            dataset: "binom",
            expected: &[Expected {
                finding: "087-xsf-binom",
                points: expected::BINOM,
            }],
        }
        .run(|p| Outcome::scalar(xsf::binom(p.scalar("n"), p.scalar("k")))),
        Check {
            function: "xsf::expit",
            dataset: "expit",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::expit(p.scalar("x")))),
        Check {
            function: "xsf::logit",
            dataset: "logit",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::logit(p.scalar("p")))),
        Check {
            function: "xsf::boxcox, value by value",
            dataset: "boxcox",
            expected: &[],
        }
        .run(|p| {
            let t = |y: &f64| xsf::boxcox(*y, p.scalar("lmbda"));
            Outcome::Value(vec![p.inputs["y"].iter().map(t).collect()])
        }),
        Check {
            function: "xsf::inv_boxcox",
            dataset: "inv_boxcox",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::inv_boxcox(p.scalar("y"), p.scalar("lmbda")))),
        Check {
            function: "xsf::wofz",
            dataset: "faddeeva",
            expected: &[],
        }
        .run(wofz),
        Check {
            function: "xsf::wofz",
            dataset: "faddeeva_huge",
            expected: &[],
        }
        .run(wofz),
        Check {
            function: "xsf::polygamma",
            dataset: "polygamma",
            expected: &[],
        }
        .run(polygamma),
        Check {
            function: "xsf::loggamma",
            dataset: "gammaln",
            expected: &[],
        }
        .run_on(loggamma_domain(), |p| {
            Outcome::scalar(xsf::loggamma(p.scalar("x")))
        }),
        Check {
            function: "xsf::logsumexp",
            dataset: "logsumexp",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::logsumexp(&p.inputs["x"]))),
        Check {
            function: "xsf::comb",
            dataset: "comb",
            expected: &[],
        }
        .run(|p| limbs(xsf::comb(whole(p, "n"), whole(p, "k")))),
        Check {
            function: "xsf::factorial",
            dataset: "factorial",
            expected: &[],
        }
        .run_on(factorial_domain(), factorial),
        Check {
            function: "xsf::xlogy",
            dataset: "xlogy",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::xlogy(p.scalar("x"), p.scalar("y")))),
        Check {
            function: "xsf::entr",
            dataset: "entr",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::entr(p.scalar("x")))),
        Check {
            function: "xsf::ellipk",
            dataset: "ellipk",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::ellipk(p.scalar("m")))),
        Check {
            function: "xsf::hyp2f1",
            dataset: "hyp2f1",
            expected: &[Expected {
                finding: "151-xsf-hyp2f1",
                points: expected::HYP2F1,
            }],
        }
        .run(|p| {
            Outcome::scalar(xsf::hyp2f1(
                p.scalar("a"),
                p.scalar("b"),
                p.scalar("c"),
                p.scalar("z"),
            ))
        }),
        Check {
            function: "xsf::sph_harm_y",
            dataset: "sph_harm_y",
            expected: &[],
        }
        .run(sph_harm_y),
        Check {
            function: "xsf::bessel_zeros",
            dataset: "jnyn_zeros",
            expected: &[],
        }
        .run(bessel_zeros),
        Check {
            function: "xsf::erf",
            dataset: "erf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::erf(p.scalar("x")))),
        Check {
            function: "xsf::erfc",
            dataset: "erfc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::erfc(p.scalar("x")))),
        Check {
            function: "xsf::erfcx",
            dataset: "erfcx",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::erfcx(p.scalar("x")))),
        Check {
            function: "xsf::erfinv",
            dataset: "erfinv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::erfinv(p.scalar("p")))),
        Check {
            function: "xsf::dawsn",
            dataset: "dawson",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::dawsn(p.scalar("x")))),
        Check {
            function: "xsf::bessel_j0",
            dataset: "j0",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_j0(p.scalar("x")))),
        Check {
            function: "xsf::bessel_j0",
            dataset: "j0_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_j0(p.scalar("x")))),
        Check {
            function: "xsf::bessel_j1",
            dataset: "j1",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_j1(p.scalar("x")))),
        Check {
            function: "xsf::bessel_j1",
            dataset: "j1_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_j1(p.scalar("x")))),
        Check {
            function: "xsf::bessel_y",
            dataset: "yv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_y(p.scalar("nu"), p.scalar("x")))),
        Check {
            function: "xsf::bessel_y",
            dataset: "yv_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_y(p.scalar("nu"), p.scalar("x")))),
        Check {
            function: "xsf::bessel_k",
            dataset: "kv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_k(p.scalar("nu"), p.scalar("x")))),
        Check {
            function: "xsf::bessel_k",
            dataset: "k0",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bessel_k(0.0, p.scalar("x")))),
        Check {
            function: "xsf::gamma",
            dataset: "gamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gamma(p.scalar("x")))),
        Check {
            function: "xsf::gammaln",
            dataset: "gammaln",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gammaln(p.scalar("x")))),
        Check {
            function: "xsf::gammasgn",
            dataset: "gammasgn",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gammasgn(p.scalar("x")))),
        Check {
            function: "xsf::digamma",
            dataset: "digamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::digamma(p.scalar("x")))),
        Check {
            function: "xsf::trigamma",
            dataset: "trigamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::trigamma(p.scalar("x")))),
        Check {
            function: "xsf::beta",
            dataset: "beta",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::beta(p.scalar("a"), p.scalar("b")))),
        Check {
            function: "xsf::betaln",
            dataset: "betaln",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::betaln(p.scalar("a"), p.scalar("b")))),
        Check {
            function: "xsf::betainc",
            dataset: "betainc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::betainc(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "xsf::betainc",
            dataset: "betainc_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::betainc(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "xsf::betainc",
            dataset: "betainc_switch",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::betainc(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "xsf::ndtr",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::ndtr(p.scalar("x")))),
        Check {
            function: "xsf::ndtri",
            dataset: "norm_ppf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::ndtri(p.scalar("p")))),
        Check {
            function: "xsf::gammainc",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "xsf::gammainc",
            dataset: "gammainc_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "xsf::gammainc",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "xsf::gammaincc",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gammaincc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "xsf::gammainccinv",
            dataset: "gamma_isf",
            expected: &[Expected {
                finding: "116-xsf-gammainccinv-subnormal",
                points: expected::GAMMAINCCINV,
            }],
        }
        .run(|p| Outcome::scalar(xsf::gammainccinv(p.scalar("a"), p.scalar("q")))),
        Check {
            function: "xsf::chdtri",
            dataset: "chi2_isf",
            expected: &[Expected {
                finding: "085-xsf-chdtri",
                points: expected::CHDTRI,
            }],
        }
        .run(|p| Outcome::scalar(xsf::chdtri(p.scalar("df"), p.scalar("q")))),
        Check {
            function: "xsf::betainccinv",
            dataset: "beta_isf",
            expected: &[Expected {
                finding: "135-xsf-betainccinv-subnormal",
                points: expected::BETAINCCINV,
            }],
        }
        .run(|p| {
            Outcome::scalar(xsf::betainccinv(
                p.scalar("a"),
                p.scalar("b"),
                p.scalar("q"),
            ))
        }),
        // The distribution functions for the statistics rows (part 102).
        Check {
            function: "xsf::ndtr (upper tail, at -x)",
            dataset: "norm_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::ndtr(-p.scalar("x")))),
        Check {
            function: "xsf::log_ndtr",
            dataset: "norm_logcdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::log_ndtr(p.scalar("x")))),
        Check {
            function: "xsf::ndtri (isf, negated)",
            dataset: "norm_isf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(-xsf::ndtri(p.scalar("q")))),
        Check {
            function: "xsf::stdtr",
            dataset: "t_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::stdtr(p.scalar("df"), p.scalar("x")))),
        Check {
            function: "xsf::stdtr (upper tail, at -x)",
            dataset: "t_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::stdtr(p.scalar("df"), -p.scalar("x")))),
        Check {
            function: "xsf::stdtri",
            dataset: "t_ppf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::stdtri(p.scalar("df"), p.scalar("p")))),
        Check {
            function: "xsf::stdtri (isf, negated)",
            dataset: "t_isf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(-xsf::stdtri(p.scalar("df"), p.scalar("q")))),
        Check {
            function: "xsf::stdtri (interval)",
            dataset: "t_interval",
            expected: &[],
        }
        .run(t_interval),
        Check {
            function: "xsf::chdtr (at 2a and 2x)",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::chdtr(2.0 * p.scalar("a"), 2.0 * p.scalar("x")))),
        Check {
            function: "xsf::chdtrc (at 2a and 2x)",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::chdtrc(2.0 * p.scalar("a"), 2.0 * p.scalar("x")))),
        Check {
            function: "xsf::gdtrc",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::gdtrc(1.0, p.scalar("a"), p.scalar("x")))),
        Check {
            function: "xsf::gammaincinv",
            dataset: "gamma_ppf",
            expected: &[Expected {
                finding: "220-xsf-quantiles-subnormal",
                points: expected::GAMMAINCINV,
            }],
        }
        .run(|p| Outcome::scalar(xsf::gammaincinv(p.scalar("a"), p.scalar("p")))),
        Check {
            function: "xsf::betainc",
            dataset: "beta_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::betainc(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "xsf::betaincc",
            dataset: "beta_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::betaincc(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "xsf::betaincinv",
            dataset: "betaincinv",
            expected: &[Expected {
                finding: "220-xsf-quantiles-subnormal",
                points: expected::BETAINCINV,
            }],
        }
        .run(|p| Outcome::scalar(xsf::betaincinv(p.scalar("a"), p.scalar("b"), p.scalar("p")))),
        Check {
            function: "xsf::fdtr",
            dataset: "f_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::fdtr(p.scalar("d1"), p.scalar("d2"), p.scalar("x")))),
        Check {
            function: "xsf::fdtrc",
            dataset: "f_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::fdtrc(p.scalar("d1"), p.scalar("d2"), p.scalar("x")))),
        Check {
            function: "xsf::fdtri",
            dataset: "f_ppf",
            expected: &[
                Expected {
                    finding: "220-xsf-quantiles-subnormal",
                    points: expected::FDTRI,
                },
                Expected {
                    finding: "219-xsf-fdtri",
                    points: expected::FDTRI_DIGITS,
                },
            ],
        }
        .run(|p| Outcome::scalar(xsf::fdtri(p.scalar("d1"), p.scalar("d2"), p.scalar("p")))),
        Check {
            function: "xsf::fdtri (isf: 1 / fdtri(d2, d1, q))",
            dataset: "f_isf",
            expected: &[Expected {
                finding: "220-xsf-quantiles-subnormal",
                points: expected::FDTRI_ISF,
            }],
        }
        .run(|p| Outcome::scalar(1.0 / xsf::fdtri(p.scalar("d2"), p.scalar("d1"), p.scalar("q")))),
        Check {
            function: "xsf::bdtr",
            dataset: "binom_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bdtr(p.scalar("k"), trials(p), p.scalar("p")))),
        Check {
            function: "xsf::bdtrc",
            dataset: "binom_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::bdtrc(p.scalar("k"), trials(p), p.scalar("p")))),
        Check {
            function: "xsf::wofz",
            dataset: "faddeeva_lower",
            expected: &[],
        }
        .run(|p| complex(xsf::wofz(argument(p)))),
        Check {
            function: "xsf::loggamma (complex)",
            dataset: "loggamma_complex",
            expected: &[Expected {
                finding: "269-xsf-loggamma-complex",
                points: expected::LOGGAMMA_COMPLEX,
            }],
        }
        .run(|p| complex(xsf::loggamma(argument(p)))),
        Check {
            function: "xsf::lambertw",
            dataset: "lambertw",
            expected: &[Expected {
                finding: "268-xsf-lambertw",
                points: expected::LAMBERTW,
            }],
        }
        .run(|p| {
            let w = lambertw(p);
            Outcome::Value(vec![vec![w.re], vec![w.im]])
        }),
        Check {
            function: "xsf::lambertw",
            dataset: "lambertw_near",
            expected: &[Expected {
                finding: "268-xsf-lambertw",
                points: expected::LAMBERTW_NEAR,
            }],
        }
        .run(|p| complex(lambertw(p))),
        Check {
            function: "xsf::lambertw",
            dataset: "lambertw0",
            expected: &[],
        }
        .run(|p| real_lambertw(p, 0)),
        Check {
            function: "xsf::lambertw",
            dataset: "lambertwm1",
            expected: &[],
        }
        .run(|p| real_lambertw(p, -1)),
        Check {
            function: "xsf::polygamma",
            dataset: "polygamma_negative",
            expected: &[],
        }
        .run(polygamma),
        Check {
            function: "xsf::logsumexp",
            dataset: "logsumexp_near_zero",
            expected: &[],
        }
        .run(|p| Outcome::Value(vec![vec![xsf::logsumexp(&p.inputs["x"])]])),
        Check {
            function: "xsf::mannwhitneyuc (exact p-value; U counted by the check)",
            dataset: "mannwhitneyu",
            expected: &[],
        }
        .run_on(exact_rank_sum_points(), rank_sum_p_value),
        Check {
            function: "xsf::kendalltau, kendalltauc (exact p-value; pairs counted by the check)",
            dataset: "kendalltau_exact",
            expected: &[],
        }
        .run_on(kendall_exact_points(), kendall_p_value),
    ];
    finish("xsf", &results);
}
