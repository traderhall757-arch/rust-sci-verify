use harness::{Check, Expected, Outcome, Point, finish};
use spec_math::Fresnel;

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
    ];
    finish("spec_math", &results);
}
