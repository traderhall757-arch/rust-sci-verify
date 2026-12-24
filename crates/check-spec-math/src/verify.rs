use harness::{Check, Expected, Outcome, Point, finish};
use spec_math::Fresnel;
use spec_math::cephes64::{chdtri, igamci};

use crate::expected;

/// S(x) from spec_math's `Fresnel` trait on f64 (Cephes `fresnl`).
fn fresnel_s(p: &Point) -> Outcome {
    Outcome::scalar(p.scalar("x").fresnel().s)
}

/// C(x) from the same call.
fn fresnel_c(p: &Point) -> Outcome {
    Outcome::scalar(p.scalar("x").fresnel().c)
}

#[test]
fn spec_math_matches_reference() {
    let results = [
        Check {
            function: "spec_math::Fresnel::fresnel",
            dataset: "fresnel_s",
            expected: &[],
        }
        .run(fresnel_s),
        Check {
            function: "spec_math::Fresnel::fresnel",
            dataset: "fresnel_s_large",
            expected: &[Expected {
                finding: "149-spec_math-fresnel",
                points: expected::FRESNEL_LARGE,
            }],
        }
        .run(fresnel_s),
        Check {
            function: "spec_math::Fresnel::fresnel",
            dataset: "fresnel_c",
            expected: &[],
        }
        .run(fresnel_c),
        Check {
            function: "spec_math::Fresnel::fresnel",
            dataset: "fresnel_c_large",
            expected: &[Expected {
                finding: "149-spec_math-fresnel",
                points: expected::FRESNEL_LARGE,
            }],
        }
        .run(fresnel_c),
        Check {
            function: "spec_math::cephes64::igamci",
            dataset: "gamma_isf",
            expected: &[Expected {
                finding: "203-spec_math-igamci",
                points: expected::IGAMCI,
            }],
        }
        .run(|p| Outcome::scalar(igamci(p.scalar("a"), p.scalar("q")))),
        Check {
            function: "spec_math::cephes64::chdtri",
            dataset: "chi2_isf",
            expected: &[Expected {
                finding: "203-spec_math-igamci",
                points: expected::CHDTRI,
            }],
        }
        .run(|p| Outcome::scalar(chdtri(p.scalar("df"), p.scalar("q")))),
    ];
    finish("spec_math", &results);
}
