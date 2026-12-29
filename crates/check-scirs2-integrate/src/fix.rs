//! The fix in `fixes/scirs2-integrate/` (`scirs2_integrate_fix`) on the same data as
//! scirs2-integrate, and what the data do not show: errors, limits and numbers of evaluations.

use harness::{Check, FunctionResult, finish};

use crate::calls::patched::{
    adaptive, dblquad, function, gauss_kronrod, infinite_cubature, sampled, simpson, tanh_sinh,
    tanh_sinh_line, tanh_sinh_log, trapezoid,
};

/// The integration functions, asked for 1e-10, with the bound for their errors; the tolerance is 1e-9.
fn integrals() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_integrate_fix::quad::quad",
            dataset: "quad",
            expected: &[],
        }
        .run(adaptive),
        Check {
            function: "scirs2_integrate_fix::quad_vec::quad_vec",
            dataset: "quad",
            expected: &[],
        }
        .run(gauss_kronrod),
        Check {
            function: "scirs2_integrate_fix::tanhsinh::tanhsinh",
            dataset: "quad",
            expected: &[],
        }
        .run(tanh_sinh),
        Check {
            function: "scirs2_integrate_fix::tanhsinh::tanhsinh",
            dataset: "quad_inf",
            expected: &[],
        }
        .run(tanh_sinh),
        Check {
            function: "scirs2_integrate_fix::tanhsinh::tanhsinh",
            dataset: "quad_line",
            expected: &[],
        }
        .run(tanh_sinh_line),
        Check {
            function: "scirs2_integrate_fix::tanhsinh::tanhsinh",
            dataset: "quad_log",
            expected: &[],
        }
        .run(tanh_sinh_log),
        Check {
            function: "scirs2_integrate_fix::cubature::cubature",
            dataset: "quad_inf",
            expected: &[],
        }
        .run(infinite_cubature),
        Check {
            function: "scirs2_integrate_fix::cubature::nquad",
            dataset: "dblquad",
            expected: &[],
        }
        .run(dblquad),
    ];
    (1e-10, results)
}

/// The two rules on equal steps, with the bound for their errors; the tolerance is 1e-13.
fn rules() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_integrate_fix::quad::trapezoid",
            dataset: "trapezoid",
            expected: &[],
        }
        .run(|p| sampled(p, trapezoid)),
        Check {
            function: "scirs2_integrate_fix::quad::simpson",
            dataset: "simpson",
            expected: &[],
        }
        .run(|p| sampled(p, simpson)),
        Check {
            function: "scirs2_integrate_fix::quad::trapezoid",
            dataset: "trapezoid_function",
            expected: &[],
        }
        .run(|p| function(p, trapezoid)),
        Check {
            function: "scirs2_integrate_fix::quad::simpson",
            dataset: "simpson_function",
            expected: &[],
        }
        .run(|p| function(p, simpson)),
    ];
    (1e-15, results)
}

/// Every point of every dataset passes, and no error is above the bound of its group.
#[test]
fn scirs2_integrate_fix_matches_reference() {
    let groups = [integrals(), rules()];
    let bounds: Vec<f64> = groups
        .iter()
        .flat_map(|(bound, results)| vec![*bound; results.len()])
        .collect();
    let results: Vec<FunctionResult> = groups.into_iter().flat_map(|(_, r)| r).collect();
    finish("scirs2-integrate-fix", &results);
    for (result, bound) in results.iter().zip(bounds) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        println!(
            "{} on {}: {worst:e}",
            result.check.function, result.check.dataset
        );
        assert!(
            worst <= bound,
            "{} on {}: worst error {worst:e}",
            result.check.function,
            result.check.dataset
        );
    }
}
