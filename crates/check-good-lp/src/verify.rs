use good_lp::{Expression, ProblemVariables, Solution, SolverModel, constraint, microlp, variable};
use harness::{Check, Outcome, Point, finish};

/// `scipy.optimize.milp(c, constraints=LinearConstraint(A, row_low, row_high), bounds=...)`
/// without whole-number variables. A `good_lp::Constraint` has one side, so a row with two
/// limits becomes two of them, or one where they are equal.
fn linear_constraint(p: &Point) -> Outcome {
    let [c, a, row_low, row_high, low, high] =
        ["c", "a", "row_low", "row_high", "low", "high"].map(|name| &p.inputs[name]);
    let mut variables = ProblemVariables::new();
    let x: Vec<_> = low
        .iter()
        .zip(high)
        .map(|(&low, &high)| variables.add(variable().min(low).max(high)))
        .collect();
    let row = |v: &[f64]| -> Expression { v.iter().zip(&x).map(|(&v, &x)| v * x).sum() };
    let mut model = variables.minimise(row(c)).using(microlp);
    for ((a, &low), &high) in a.chunks(c.len()).zip(row_low).zip(row_high) {
        if low.to_bits() == high.to_bits() {
            model = model.with(constraint::eq(row(a), low));
            continue;
        }
        if low.is_finite() {
            model = model.with(constraint::geq(row(a), low));
        }
        if high.is_finite() {
            model = model.with(constraint::leq(row(a), high));
        }
    }
    match model.solve() {
        Ok(solution) => Outcome::Value(vec![x.iter().map(|&x| solution.value(x)).collect()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

#[test]
fn good_lp_matches_reference() {
    let results = [Check {
        function: "good_lp::Constraint",
        dataset: "linear_constraint",
        expected: &[],
    }
    .run(linear_constraint)];
    finish("good_lp", &results);
}
