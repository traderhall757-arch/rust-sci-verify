use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use linregress::{Error, FormulaRegressionBuilder, RegressionDataBuilder};

use crate::expected;

pub(crate) fn all_points() -> Dataset {
    Dataset::load(&workspace_root(), "linregress").unwrap_or_else(|e| panic!("{e}"))
}

/// The dataset without `rvalue`: the crate returns R squared only, which
/// has lost the digits (and the sign) of a small r.
pub(crate) fn without_rvalue() -> Dataset {
    let mut data = all_points();
    data.header.outputs.retain(|o| o != "rvalue");
    data.header.grid = format!(
        "all points, without the output rvalue, which the crate does not return. {}",
        data.header.grid
    );
    data
}

/// Slope, intercept, the slope's p-value and both standard errors of the
/// model `Y ~ X`.
fn fit(p: &Point) -> Result<Vec<Vec<f64>>, Error> {
    let columns = vec![("Y", p.inputs["y"].clone()), ("X", p.inputs["x"].clone())];
    let data = RegressionDataBuilder::new().build_from(columns)?;
    let model = FormulaRegressionBuilder::new()
        .data(&data)
        .formula("Y ~ X")
        .fit()?;
    let (b, se) = (model.parameters(), model.se());
    Ok([b[1], b[0], model.p_values()[1], se[1], se[0]]
        .map(|v| vec![v])
        .to_vec())
}

#[test]
fn linregress_matches_reference() {
    let results = [Check {
        function: "linregress::FormulaRegressionBuilder::fit",
        dataset: "linregress",
        expected: &[
            Expected {
                finding: "101-linregress-p-values",
                points: expected::OFFSET,
            },
            Expected {
                finding: "101-linregress-p-values",
                points: expected::SMALL_Y,
            },
            Expected {
                finding: "101-linregress-p-values",
                points: expected::LINES,
            },
            Expected {
                finding: "175-linregress-extreme-size",
                points: expected::SIZE,
            },
            Expected {
                finding: "176-linregress-constant-x",
                points: expected::CONSTANT,
            },
        ],
    }
    .run_on(without_rvalue(), |p| match fit(p) {
        Ok(v) => Outcome::Value(v),
        Err(e) => Outcome::Error(e.to_string()),
    })];
    finish("linregress", &results);
}
