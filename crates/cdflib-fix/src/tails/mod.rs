//! Tails and quantiles that keep their digits where CDFLIB's lose them.
//!
//! CDFLIB inverts the distributions by a root search that stops within
//! 10⁻¹⁰ or a relative 10⁻⁸ of the answer, and its incomplete Γ and Β
//! functions lose digits for large parameters and next to the smallest double.
//! The functions here have no counterpart in `cdflib.f90`.

mod beta;
mod count;
mod gamma;
mod terms;

pub(crate) use beta::{beta_density, beta_excess, beta_quantile, beta_tail_near_zero, beta_tails};
pub(crate) use count::count_quantile;
pub(crate) use gamma::{gamma_density, gamma_quantile, gamma_tail, normal_deviate};
pub(crate) use terms::{exp_times, product};

#[cfg(test)]
mod tests {
    use super::count::count_quantile;
    use super::normal_deviate;
    use super::terms::{beta_terms, deviance, excess, exp_times, gamma_terms, product};
    use crate::traits::{Continuous, ContinuousCdf, Discrete, DiscreteCdf};
    use crate::{Beta, Binomial, ChiSquared, FisherSnedecor, Gamma, Normal, StudentsT};

    /// Asserts a relative error of at most 2e-13; for a subnormal number, of one unit.
    #[track_caller]
    fn assert_digits(got: f64, expected: f64) {
        let allowed = (2e-13 * expected.abs()).max(5e-324);
        assert!(
            (got - expected).abs() <= allowed,
            "{got:e}, not {expected:e}"
        );
    }

    // The expected values are from mpmath with 60 digits.

    #[test]
    fn gamma_tails_at_large_shapes_and_deep_tails() {
        for (a, x, cdf, ccdf) in [
            (5e3, 4.8e3, 0.0021027954807304734, 0.9978972045192696),
            (5e3, 5.3e3, 0.9999844548842145, 1.5545115785517565e-5),
            (5e3, 5e3, 0.5018806340338173, 0.4981193659661826),
            (2e5, 2.02e5, 0.9999958647609134, 4.135239086622869e-6),
            (3.0, 600.0, 1.0, 4.786642678691315e-256),
            (40.0, 1e-4, 1.225497872531386e-208, 1.0),
        ] {
            let d = Gamma::new(a, 1.0);
            assert_digits(d.cdf(x), cdf);
            assert_digits(d.ccdf(x), ccdf);
            assert_digits(ChiSquared::new(2.0 * a).ccdf(2.0 * x), ccdf);
        }
        let d = Gamma::new(5e3, 1.0);
        assert_eq!((d.cdf(0.0), d.ccdf(0.0)), (0.0, 1.0));
        assert_eq!((d.cdf(1e300), d.ccdf(1e300)), (1.0, 0.0));
        // gamma_inc fails next to this mean.
        assert!((Gamma::new(1e29, 1.0).cdf(1e29) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn gamma_quantiles() {
        for (a, q, x) in [
            (5e3, 0.3, 5036.8376658534025),
            (5e3, 1e-250, 7784.601694352486),
            (5e3, 1.0 - 2f64.powi(-20), 4670.403923161427),
            (0.5, 1e-250, 571.8985551151578),
            (0.5, 1e-20, 43.58086671345491),
            (0.01, 0.5, 4.465535018910355e-31),
            (2.0, 5e-324, 751.0628918746461),
            (0.01, 1.0 - 1e-10, 0.0),
            (1e300, 0.3, 1e300),
        ] {
            assert_digits(Gamma::new(a, 1.0).inverse_ccdf(q).unwrap(), x);
            let df = 2.0 * a;
            assert_digits(ChiSquared::new(df).inverse_ccdf(q).unwrap(), 2.0 * x);
        }
    }

    #[test]
    fn beta_tails_at_large_parameters_and_deep_tails() {
        for (a, b, x, cdf, ccdf) in [
            (2e3, 3e3, 0.38, 0.0018533264846074399, 0.9981466735153925),
            (2e3, 3e3, 0.43, 0.9999914680846649, 8.53191533514226e-6),
            (2e3, 1.5, 0.999, 0.26119414081046, 0.73880585918954),
            (3.0, 4.0, 1e-90, 2e-269, 1.0),
            (0.5, 2e3, 1e-4, 0.47289525070820837, 0.5271047492917916),
            (1.5, 2e3, 1e-3, 0.7388058591895397, 0.2611941408104604),
        ] {
            let d = Beta::new(a, b);
            assert_digits(d.cdf(x), cdf);
            assert_digits(d.ccdf(x), ccdf);
        }
    }

    #[test]
    fn beta_quantiles() {
        for (a, b, q, x) in [
            (2e3, 3e3, 0.3, 0.40362359552494054),
            (2e3, 3e3, 1e-250, 0.635870359255218),
            (1.0, 1e5, 0.1, 2.3025585837069598e-5),
            (0.5, 0.5, 1e-9, 1.0),
            (0.5, 0.5, 1.0 - 2f64.powi(-30), 2.1401293066467156e-18),
            (0.01, 3.0, 0.9, 2.2452073024965983e-101),
            (2e3, 1.5, 0.5, 0.9994087552990798),
            (3e3, 0.5, 0.25, 0.999983076892276),
            // Normal odds, and odds of a Γ variable.
            (1e30, 1e30, 0.01, 0.5),
            (1e306, 1e306, 0.01, 0.5),
            (1.0, 1e306, 0.5, std::f64::consts::LN_2 / 1e306),
        ] {
            assert_digits(Beta::new(a, b).inverse_ccdf(q).unwrap(), x);
        }
    }

    #[test]
    fn quantiles_of_f_and_t_in_closed_form() {
        // F with dfn = 2: ccdf(f) = (1 + 2 f / dfd)^(-dfd / 2).
        for dfd in [0.3, 2.0, 7.0, 4e3] {
            for q in [0.9, 0.5, 0.01, 1e-30] {
                let f = 0.5 * dfd * (-2.0 * f64::ln(q) / dfd).exp_m1();
                assert_digits(FisherSnedecor::new(2.0, dfd).inverse_ccdf(q).unwrap(), f);
            }
        }
        // t with df = 2: t = (1 - 2 q) / sqrt(2 q (1 - q)).
        for q in [0.3f64, 1e-3, 1e-100, 1e-300] {
            let t = (1.0 - 2.0 * q) / (2.0 * q * (1.0 - q)).sqrt();
            let d = StudentsT::new(2.0);
            assert_digits(d.inverse_ccdf(q).unwrap(), t);
            assert_digits(d.inverse_cdf(q).unwrap(), -t);
        }
        assert_eq!(StudentsT::new(7.0).inverse_cdf(0.5).unwrap(), 0.0);
        // t^2 overflows: the tail of df = 1 is atan(1 / t) / pi.
        let tail = std::f64::consts::FRAC_1_PI / 1e200;
        assert_digits(StudentsT::new(1.0).ccdf(1e200), tail);
        assert_digits(StudentsT::new(1.0).cdf(-1e200), tail);
    }

    #[test]
    fn normal_quantiles_and_tails() {
        let d = Normal::new(0.0, 1.0);
        for (q, z) in [
            (0.45, 0.12566134685507402),
            (0.5 - 2f64.powi(-40), 2.2797651350911116e-12),
            (1e-310, 37.663060331949524),
        ] {
            assert_digits(d.inverse_ccdf(q).unwrap(), z);
            assert_digits(d.inverse_cdf(q).unwrap(), -z);
        }
        assert_eq!(d.inverse_cdf(0.5).unwrap(), 0.0);
        assert_eq!(normal_deviate(0.5, 0.5), 0.0);
        assert!((d.ccdf(38.0) / 2.88542835e-316 - 1.0).abs() < 1e-7);
        assert!((d.cdf(-38.0) / 2.88542835e-316 - 1.0).abs() < 1e-7);
    }

    #[test]
    fn binomial_quantiles_are_right_to_the_count() {
        for (n, pr) in [(1, 0.5), (4, 0.3), (40, 0.01), (1000, 0.7), (100_000, 0.2)] {
            let d = Binomial::new(n, pr);
            for q in [0.999, 0.7, 0.3, 1e-3, 1e-30, 1e-300] {
                let Ok(s) = d.inverse_ccdf(q) else {
                    assert!(d.ccdf(0) < q);
                    continue;
                };
                let s = s.ceil() as u64;
                assert!(d.ccdf(s) <= q, "{n} {pr} {q}: {s}");
                assert!(s == 0 || d.ccdf(s - 1) > q, "{n} {pr} {q}: {s}");
            }
        }
        assert_eq!(Binomial::new(7, 0.0).inverse_ccdf(0.0).unwrap(), 0.0);
        assert_eq!(Binomial::new(7, 1.0).inverse_ccdf(1.0).unwrap(), 0.0);
        assert!(Binomial::new(7, 0.5).inverse_ccdf(1.0).is_err());
    }

    #[test]
    fn densities_and_masses_at_large_parameters() {
        // The mode of Γ: the density is exp(ln R(a)) / a, by Stirling's series.
        let a = 1e12f64;
        let peak = (a / std::f64::consts::TAU).sqrt() * (-1.0 / (12.0 * a)).exp() / a;
        assert_digits(Gamma::new(a, 1.0).pdf(a), peak);
        assert_digits(Gamma::new(a, 2.0).pdf(0.5 * a), 2.0 * peak);
        assert_digits(Gamma::new(a, 1.0).ln_pdf(a), peak.ln());
        assert_digits(ChiSquared::new(2.0 * a).pdf(2.0 * a), 0.5 * peak);
        // C(2m, m) / 4^m = exp(-1 / (8 m) + 1 / (192 m^3)) / sqrt(pi m).
        let m = 5e8f64;
        let mass = (-1.0 / (8.0 * m)).exp() / (std::f64::consts::PI * m).sqrt();
        let d = Binomial::new(1_000_000_000, 0.5);
        assert_digits(d.pmf(500_000_000), mass);
        assert_digits(d.ln_pmf(500_000_000), mass.ln());
        // The density of Β(m, m) at 1/2 is 2 m times that mass.
        assert_digits(Beta::new(m, m).pdf(0.5), 2.0 * m * mass);
        assert_digits(Beta::new(m, m).ln_pdf(0.5), (2.0 * m * mass).ln());
    }

    #[test]
    fn small_shapes() {
        // The answers are powers of the probability, and can leave the range of a double.
        let t = StudentsT::new(0.002).inverse_cdf(0.2).unwrap();
        assert!((t / -2.0885554491409302e197 - 1.0).abs() < 1e-12, "{t:e}");
        // Here x / (1 - x) leaves the range too, but its square root does not.
        let t = StudentsT::new(0.001).inverse_cdf(0.3).unwrap();
        assert!((t / -1.1166011909601347e220 - 1.0).abs() < 1e-11, "{t:e}");
        assert_eq!(Gamma::new(1e-5, 1.0).inverse_cdf(0.99).unwrap(), 0.0);
        assert_eq!(Gamma::new(2e-28, 1.0).inverse_ccdf(1e-9).unwrap(), 0.0);
        assert_eq!(Beta::new(1e-3, 5.0).inverse_cdf(0.4).unwrap(), 0.0);
        let d = FisherSnedecor::new(5.0, 1e-3);
        assert_eq!(d.inverse_cdf(0.9).unwrap(), f64::INFINITY);
        let d = FisherSnedecor::new(1e-310, 5.0);
        assert_eq!(d.inverse_cdf(0.9).unwrap(), 0.0);
        // From an end of the range to the other one.
        let d = FisherSnedecor::new(0.007629534600803789, 1.0599163055382338e-05);
        let f = d.inverse_cdf(0.004027086638661963).unwrap();
        assert!((f / 1.1486915226272938e214 - 1.0).abs() < 1e-9, "{f:e}");
        // Both tails of a tiny shape have digits.
        assert_digits(Gamma::new(1e-35, 1.0).ccdf(1e-290), 6.671724613033717e-33);
        let d = Beta::new(1.3911842917743524e-227, 0.10269238876815148);
        assert_digits(d.ccdf(1.0288097388347423e-238), 7.756789481475528e-225);
        // A shape whose inverse is infinite: z^a e^-z / Gamma(a) = a e^-z.
        let (terms, _) = gamma_terms(1e-310, (1.0, 0.0));
        assert_digits(terms, 1e-310_f64.ln() - 1.0);
        // Densities next to the ends of the doubles.
        assert_digits(Gamma::new(0.5, 1e30).pdf(1e-310), 5.641895835477571e169);
        assert_digits(ChiSquared::new(1e290).pdf(1e290), 2.8209479177387815e-146);
        assert_digits(Gamma::new(1e-310, 1.0).pdf(1e-100), 1e-310 / 1e-100);
        assert_digits(ChiSquared::new(1e-318).pdf(1e-150), 0.5 * 1e-318 / 1e-150);
        assert_eq!(Beta::new(1e293, 37.0).pdf(1e-100), 0.0);
        let ln = ChiSquared::new(1e-318).ln_pdf(1e-300);
        assert_digits(ln, f64::ln(0.5 * 1e-318) - f64::ln(1e-300));
        assert_digits(Beta::new(1e-100, 1e-275).pdf(1e-239), 1e-275 / 1e-239);
    }

    #[test]
    fn shapes_at_the_end_of_the_range() {
        // Twice the sum of the shapes overflows, and x is above the mean.
        let d = Beta::new(9.56896637362622e306, 1.2504964340182442e308);
        assert_eq!(d.cdf(0.07108204719681903), 1.0);
        assert_eq!(d.ccdf(0.07108204719681903), 0.0);
        let d = Gamma::new(1.4267687408626836e308, 1.0);
        assert_eq!(d.cdf(1.4267696757232924e308), 1.0);
        assert_eq!(d.ccdf(1.4267696757232924e308), 0.0);
        assert_eq!(d.cdf(1.426767e308), 0.0);
    }

    #[test]
    fn f_tails_where_a_share_underflows() {
        let d = FisherSnedecor::new(1e300, 1.0);
        assert_digits(d.ccdf(1e9), 2.523132521599638e-5);
        let d = FisherSnedecor::new(0.5, 1e-10);
        assert_digits(d.cdf(f64::MAX), 3.678828204885366e-8);
        assert_digits(
            FisherSnedecor::new(1e-120, 3.0).ccdf(1e-200),
            3.686560682039413e-118,
        );
    }

    /// Asserts a relative error of at most 1e-12 for a sum of two doubles.
    #[track_caller]
    fn assert_sum(got: (f64, f64), expected: f64) {
        let sum = got.0 + got.1;
        assert!(
            (sum / expected - 1.0).abs() < 1e-12,
            "{sum:e}, not {expected:e}"
        );
    }

    #[test]
    fn deviances_use_both_parts_of_their_arguments() {
        for (x, m, expected) in [
            (1000.0, (1001.0, 1.25e-09), 0.0004996669177155845),
            (1000.0, (998.5, -8e-10), 0.0011261262683474535),
            (3.0, (120.0, 1.2000000000000002e-07), 105.9333617546582),
            (700.0, (7.0, 7.000000000000001e-09), 2530.619129498664),
        ] {
            assert_sum(deviance(x, m, (m.0 - x, m.1)), expected);
        }
        // Together the two doubles have more than 30 digits for a small distance.
        for (x, m, expected) in [
            (
                1000000000001.25,
                (1000010000000.625, 6e-05),
                (49.99966041976683, 2.8682831635882576e-15),
            ),
            (
                1000000000001.25,
                (999990000000.125, -5.5e-05),
                (50.00034458643399, 2.5071243912870936e-15),
            ),
        ] {
            let got = deviance(x, m, (m.0 - x, m.1));
            let error = (got.0 - expected.0) + (got.1 - expected.1);
            assert!(error.abs() < 1e-18, "{got:?}, not {expected:?}");
        }
        assert_eq!(product((3.0, 1e-20), 7.0), (21.0, 7e-20));
        for (a, b, x, expected) in [
            (
                6123.0432114166215,
                4007.153204200312,
                0.4468486166476047,
                (-502.97160622138364, -4.7510599188770466e-15),
            ),
            (
                8032.169950916234,
                3154.199596349091,
                0.5708348949452479,
                (-514.8339403738959, 5.200214999712758e-15),
            ),
        ] {
            let got = beta_terms(a, b, x, 1.0 - x);
            let error = (got.0 - expected.0) + (got.1 - expected.1);
            assert!(error.abs() < 3e-14, "{error:e}");
        }
        // A rate that is no double times x.
        let d = Gamma::new(1.2379400392853803e27, 0.1);
        assert_digits(d.pdf(1.2379400392854506e28), 1.528530137442884e-16);
    }

    #[test]
    fn exponentials_and_logarithms_at_the_ends() {
        assert_eq!(exp_times((f64::NEG_INFINITY, f64::NAN), 1.0), 0.0);
        assert_digits(exp_times((-1000.0, 0.0), 1e290), 5.075958897549457e-145);
        let ln = excess((-700.0, 1e-3), 2.0, 1e-310);
        assert!((ln - (-700.0 + 1e-3 + 2f64.ln() - 1e-310f64.ln())).abs() < 1e-12);
    }

    #[test]
    fn counts_between_two_whole_numbers() {
        assert_eq!(count_quantile(5.0, |s| s), Some(0.0));
        assert_eq!(count_quantile(5.0, |s| s + 1.0), None);
        for root in [0.25, 1.0, 1.5, 3.0, 2.999, 4.5, 5.0] {
            for power in [1, 3, 9] {
                let s = count_quantile(5.0, |s| (s / root).powi(power) - 1.0).unwrap();
                assert!((s - root).abs() < 1e-13, "{root} {power}: {s}");
                assert_eq!(s.ceil(), root.ceil(), "{root} {power}: {s}");
            }
        }
        // An end without a finite excess.
        let s = count_quantile(5.0, |s| if s >= 5.0 { f64::INFINITY } else { s - 4.25 });
        assert!((s.unwrap() - 4.25).abs() < 1e-14);
        // The excess is below 0 at 3, but by less than a digit of 3: the count is 4.
        let s = count_quantile(5.0, |s| if s <= 3.0 { -1e-30 } else { s - 3.0 + 1e-9 });
        assert!(s.unwrap() > 3.0 && s.unwrap() < 4.0);
    }
}
