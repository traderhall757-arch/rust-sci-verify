use harness::{Check, Expected, Outcome, Point, finish};

use crate::expected;

/// A `SpecialResult` as an outcome: the value, or the error's message.
fn outcome(r: scirs2_special::SpecialResult<f64>) -> Outcome {
    match r {
        Ok(y) => Outcome::scalar(y),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn fresnel_s(p: &Point) -> Outcome {
    outcome(scirs2_special::fresnels(p.scalar("x")))
}

fn fresnel_c(p: &Point) -> Outcome {
    outcome(scirs2_special::fresnelc(p.scalar("x")))
}

#[test]
fn scirs2_special_matches_reference() {
    let results = [
        Check {
            function: "scirs2_special::fresnels",
            dataset: "fresnel_s",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELS,
            }],
        }
        .run(fresnel_s),
        Check {
            function: "scirs2_special::fresnels",
            dataset: "fresnel_s_large",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELS_LARGE,
            }],
        }
        .run(fresnel_s),
        Check {
            function: "scirs2_special::fresnelc",
            dataset: "fresnel_c",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELC,
            }],
        }
        .run(fresnel_c),
        Check {
            function: "scirs2_special::fresnelc",
            dataset: "fresnel_c_large",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELC_LARGE,
            }],
        }
        .run(fresnel_c),
    ];
    finish("scirs2-special", &results);
}
