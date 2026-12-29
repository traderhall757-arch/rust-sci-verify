use harness::{Check, Expected, finish};

use crate::calls::release::{
    adaptive, dblquad, function, gauss_kronrod, infinite_cubature, sampled, simpson, tanh_sinh,
    tanh_sinh_line, tanh_sinh_log, trapezoid,
};
use crate::expected;

#[test]
fn scirs2_integrate_matches_reference() {
    let results = [
        Check {
            function: "scirs2_integrate::quad",
            dataset: "quad",
            expected: &[Expected {
                finding: "225-scirs2-integrate-quad",
                points: expected::QUAD,
            }],
        }
        .run(adaptive),
        Check {
            function: "scirs2_integrate::quad_vec::quad_vec",
            dataset: "quad",
            expected: &[Expected {
                finding: "226-scirs2-integrate-quad-vec",
                points: expected::QUAD_VEC,
            }],
        }
        .run(gauss_kronrod),
        Check {
            function: "scirs2_integrate::tanhsinh::tanhsinh",
            dataset: "quad",
            expected: &[Expected {
                finding: "227-scirs2-integrate-tanhsinh",
                points: expected::TANHSINH,
            }],
        }
        .run(tanh_sinh),
        Check {
            function: "scirs2_integrate::tanhsinh::tanhsinh",
            dataset: "quad_inf",
            expected: &[Expected {
                finding: "227-scirs2-integrate-tanhsinh",
                points: expected::TANHSINH_INF,
            }],
        }
        .run(tanh_sinh),
        Check {
            function: "scirs2_integrate::tanhsinh::tanhsinh",
            dataset: "quad_line",
            expected: &[Expected {
                finding: "333-scirs2-integrate-tanhsinh-line",
                points: expected::TANHSINH_LINE,
            }],
        }
        .run(tanh_sinh_line),
        Check {
            function: "scirs2_integrate::tanhsinh::tanhsinh",
            dataset: "quad_log",
            expected: &[
                Expected {
                    finding: "227-scirs2-integrate-tanhsinh",
                    points: expected::TANHSINH_LOG_ENDS,
                },
                Expected {
                    finding: "333-scirs2-integrate-tanhsinh-line",
                    points: expected::TANHSINH_LOG_LINE,
                },
            ],
        }
        .run(tanh_sinh_log),
        Check {
            function: "scirs2_integrate::cubature::cubature",
            dataset: "quad_inf",
            expected: &[Expected {
                finding: "109-scirs2-integrate-nquad",
                points: expected::CUBATURE_INF,
            }],
        }
        .run(infinite_cubature),
        Check {
            function: "scirs2_integrate::cubature::nquad",
            dataset: "dblquad",
            expected: &[Expected {
                finding: "109-scirs2-integrate-nquad",
                points: expected::NQUAD,
            }],
        }
        .run(dblquad),
        Check {
            function: "scirs2_integrate::trapezoid",
            dataset: "trapezoid",
            expected: &[Expected {
                finding: "229-scirs2-integrate-trapezoid-simpson-summation",
                points: expected::TRAPEZOID,
            }],
        }
        .run(|p| sampled(p, trapezoid)),
        Check {
            function: "scirs2_integrate::simpson",
            dataset: "simpson",
            expected: &[Expected {
                finding: "229-scirs2-integrate-trapezoid-simpson-summation",
                points: expected::SIMPSON,
            }],
        }
        .run(|p| sampled(p, simpson)),
        Check {
            function: "scirs2_integrate::trapezoid",
            dataset: "trapezoid_function",
            expected: &[],
        }
        .run(|p| function(p, trapezoid)),
        Check {
            function: "scirs2_integrate::simpson",
            dataset: "simpson_function",
            expected: &[],
        }
        .run(|p| function(p, simpson)),
    ];
    finish("scirs2-integrate", &results);
}
