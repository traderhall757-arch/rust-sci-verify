use cdflib::traits::Continuous;
use cdflib::{Normal, StudentsT};
use harness::{Check, Expected, Outcome, finish};

use crate::calls::release;
use crate::{expected, expected_lower};

#[test]
fn cdflib_matches_reference() {
    let results = [
        Check {
            function: "cdflib::FisherSnedecor::inverse_ccdf",
            dataset: "f_isf",
            expected: &[
                Expected {
                    finding: "086-cdflib-fisher-snedecor-inverse-ccdf",
                    points: expected::F_TINY,
                },
                Expected {
                    finding: "086-cdflib-fisher-snedecor-inverse-ccdf",
                    points: expected::F_RANGE,
                },
                Expected {
                    finding: "086-cdflib-fisher-snedecor-inverse-ccdf",
                    points: expected::F_SEARCH,
                },
            ],
        }
        .run(release::f_upper_quantile),
        Check {
            function: "cdflib::ChiSquared::inverse_ccdf",
            dataset: "chi2_isf",
            expected: &[
                Expected {
                    finding: "196-cdflib-chi-squared-inverse-ccdf",
                    points: expected::CHI2_TINY,
                },
                Expected {
                    finding: "196-cdflib-chi-squared-inverse-ccdf",
                    points: expected::CHI2_SEARCH,
                },
            ],
        }
        .run(release::chi2_upper_quantile),
        Check {
            function: "cdflib::Beta::inverse_ccdf",
            dataset: "beta_isf",
            expected: &[
                Expected {
                    finding: "197-cdflib-beta-inverse-ccdf",
                    points: expected::BETA_ERROR,
                },
                Expected {
                    finding: "197-cdflib-beta-inverse-ccdf",
                    points: expected::BETA_SEARCH,
                },
            ],
        }
        .run(release::beta_upper_quantile),
        Check {
            function: "cdflib::Binomial::inverse_ccdf, rounded up",
            dataset: "binom_isf",
            expected: &[
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_START,
                },
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_NO_MASS,
                },
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_TINY,
                },
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_SEARCH,
                },
            ],
        }
        .run(release::binomial_upper_quantile),
        Check {
            function: "cdflib::Gamma::inverse_ccdf",
            dataset: "gamma_isf",
            expected: &[
                Expected {
                    finding: "199-cdflib-gamma-inverse-ccdf",
                    points: expected::GAMMA_ERROR,
                },
                Expected {
                    finding: "199-cdflib-gamma-inverse-ccdf",
                    points: expected::GAMMA_DIGITS,
                },
            ],
        }
        .run(release::gamma_upper_quantile),
        // The distribution functions and densities (part 102).
        Check {
            function: "cdflib::Normal::cdf",
            dataset: "norm_cdf",
            expected: &[Expected {
                finding: "217-cdflib-cdf-zero",
                points: expected::NORMAL_CDF,
            }],
        }
        .run(release::normal_cdf),
        Check {
            function: "cdflib::StudentsT::cdf",
            dataset: "t_cdf",
            expected: &[Expected {
                finding: "215-cdflib-students-t-cdf-overflow",
                points: expected::T_CDF,
            }],
        }
        .run(release::t_cdf),
        Check {
            function: "cdflib::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[
                Expected {
                    finding: "217-cdflib-cdf-zero",
                    points: expected::GAMMA_CDF,
                },
                Expected {
                    finding: "216-cdflib-cdf-large-parameters",
                    points: expected::GAMMA_CDF_DIGITS,
                },
            ],
        }
        .run(release::gamma_cdf),
        Check {
            function: "cdflib::ChiSquared::cdf (at 2a and 2x)",
            dataset: "gamma_cdf",
            expected: &[
                Expected {
                    finding: "217-cdflib-cdf-zero",
                    points: expected::GAMMA_CDF,
                },
                Expected {
                    finding: "216-cdflib-cdf-large-parameters",
                    points: expected::GAMMA_CDF_DIGITS,
                },
            ],
        }
        .run(release::chi2_cdf),
        Check {
            function: "cdflib::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[],
        }
        .run(release::beta_cdf),
        Check {
            function: "cdflib::FisherSnedecor::cdf",
            dataset: "f_cdf",
            expected: &[],
        }
        .run(release::f_cdf),
        Check {
            function: "cdflib::Binomial::cdf",
            dataset: "binom_cdf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::BINOM_CDF,
            }],
        }
        .run(release::binomial_cdf),
        Check {
            function: "cdflib::Normal::ccdf",
            dataset: "norm_sf",
            expected: &[Expected {
                finding: "217-cdflib-cdf-zero",
                points: expected::NORMAL_CCDF,
            }],
        }
        .run(release::normal_ccdf),
        Check {
            function: "cdflib::StudentsT::ccdf",
            dataset: "t_sf",
            expected: &[Expected {
                finding: "215-cdflib-students-t-cdf-overflow",
                points: expected::T_CCDF,
            }],
        }
        .run(release::t_ccdf),
        Check {
            function: "cdflib::Gamma::ccdf",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::GAMMA_CCDF_DIGITS,
            }],
        }
        .run(release::gamma_ccdf),
        Check {
            function: "cdflib::ChiSquared::ccdf (at 2a and 2x)",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::GAMMA_CCDF_DIGITS,
            }],
        }
        .run(release::chi2_ccdf),
        Check {
            function: "cdflib::Beta::ccdf",
            dataset: "beta_sf",
            expected: &[],
        }
        .run(release::beta_ccdf),
        Check {
            function: "cdflib::FisherSnedecor::ccdf",
            dataset: "f_sf",
            expected: &[],
        }
        .run(release::f_ccdf),
        Check {
            function: "cdflib::Binomial::ccdf",
            dataset: "binom_sf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::BINOM_CCDF,
            }],
        }
        .run(release::binomial_ccdf),
        Check {
            function: "cdflib::Normal::pdf",
            dataset: "norm_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Normal::new(0.0, 1.0).pdf(p.scalar("x")))),
        Check {
            function: "cdflib::Normal::ln_pdf",
            dataset: "norm_logpdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Normal::new(0.0, 1.0).ln_pdf(p.scalar("x")))),
        Check {
            function: "cdflib::StudentsT::pdf",
            dataset: "t_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(StudentsT::new(p.scalar("df")).pdf(p.scalar("x")))),
        Check {
            function: "cdflib::StudentsT::ln_pdf",
            dataset: "t_logpdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(StudentsT::new(p.scalar("df")).ln_pdf(p.scalar("x")))),
        Check {
            function: "cdflib::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::GAMMA_PDF,
            }],
        }
        .run(release::gamma_pdf),
        Check {
            function: "cdflib::ChiSquared::pdf",
            dataset: "chi2_pdf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::CHI2_PDF,
            }],
        }
        .run(release::chi2_pdf),
        Check {
            function: "cdflib::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::BETA_PDF,
            }],
        }
        .run(release::beta_pdf),
        Check {
            function: "cdflib::Binomial::pmf",
            dataset: "binom_pmf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::BINOM_PMF,
            }],
        }
        .run(release::binomial_pmf),
        Check {
            function: "cdflib::Binomial::ln_pmf",
            dataset: "binom_logpmf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::BINOM_LN_PMF,
            }],
        }
        .run(release::binomial_ln_pmf),
        Check {
            function: "cdflib::Normal::inverse_ccdf",
            dataset: "norm_isf",
            expected: &[Expected {
                finding: "218-cdflib-normal-inverse-ccdf",
                points: expected::NORMAL_ISF,
            }],
        }
        .run(release::normal_upper_quantile),
        Check {
            function: "cdflib::StudentsT::inverse_ccdf",
            dataset: "t_isf",
            expected: &[
                Expected {
                    finding: "213-cdflib-students-t-inverse-ccdf",
                    points: expected::T_ISF_BOUND,
                },
                Expected {
                    finding: "213-cdflib-students-t-inverse-ccdf",
                    points: expected::T_ISF_TINY,
                },
                Expected {
                    finding: "213-cdflib-students-t-inverse-ccdf",
                    points: expected::T_ISF_SEARCH,
                },
            ],
        }
        .run(release::t_upper_quantile),
        // The quantiles from the lower tail (part 132): the searches of 086, 196, 197, 199, 213 and 218.
        Check {
            function: "cdflib::FisherSnedecor::inverse_cdf",
            dataset: "f_ppf",
            expected: &[
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::F_ZERO,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::F_SEARCH,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::F_TINY,
                },
            ],
        }
        .run(release::f_quantile),
        Check {
            function: "cdflib::Beta::inverse_cdf",
            dataset: "betaincinv",
            expected: &[
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::BETA_TINY,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::BETA_SEARCH,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::BETA_ERROR,
                },
            ],
        }
        .run(release::beta_quantile),
        Check {
            function: "cdflib::ChiSquared::inverse_cdf (at 2a, halved)",
            dataset: "gamma_ppf",
            expected: &[
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::CHI2_ZERO,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::CHI2_SEARCH,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::CHI2_TINY,
                },
            ],
        }
        .run(release::chi2_quantile),
        Check {
            function: "cdflib::Gamma::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::GAMMA_ERROR,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::GAMMA_DIGITS,
                },
            ],
        }
        .run(release::gamma_quantile),
        Check {
            function: "cdflib::StudentsT::inverse_cdf",
            dataset: "t_ppf",
            expected: &[
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::T_ERROR,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::T_SEARCH,
                },
                Expected {
                    finding: "336-cdflib-inverse-cdf",
                    points: expected_lower::T_TINY,
                },
            ],
        }
        .run(release::t_quantile),
        Check {
            function: "cdflib::Normal::inverse_cdf",
            dataset: "norm_ppf",
            expected: &[Expected {
                finding: "336-cdflib-inverse-cdf",
                points: expected_lower::NORMAL_DIGITS,
            }],
        }
        .run(release::normal_quantile),
    ];
    finish("cdflib", &results);
}
