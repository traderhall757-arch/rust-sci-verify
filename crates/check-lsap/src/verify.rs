use harness::{Check, Expected, Outcome, Point, finish};

use crate::expected;

/// The point's cost matrix: rows, columns, the entries row by row, and whether to
/// maximize.
pub(crate) fn problem(p: &Point) -> (usize, usize, &Vec<f64>, bool) {
    let cost = &p.inputs["cost"];
    // A small whole number (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let columns = p.scalar("columns") as usize;
    (
        cost.len() / columns,
        columns,
        cost,
        p.scalar("maximize") > 0.5,
    )
}

fn assignment(p: &Point) -> Outcome {
    let (rows, columns, cost, maximize) = problem(p);
    match lsap::solve(rows, columns, cost, maximize) {
        Ok((r, c)) => Outcome::Value([r, c].map(|v| v.into_iter().map(small).collect()).to_vec()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A row or column number: at most 30 on the grid, exact as a double.
pub(crate) fn small(i: usize) -> f64 {
    f64::from(u32::try_from(i).expect("a small number"))
}

/// The total cost of the crate's assignment, which must use every row or every column once.
fn total_cost(p: &Point) -> Outcome {
    let (rows, columns, cost, maximize) = problem(p);
    match lsap::solve(rows, columns, cost, maximize) {
        Ok((r, c)) if once_each(&r, &c, rows.min(columns)) => {
            Outcome::scalar(r.iter().zip(&c).map(|(r, c)| cost[r * columns + c]).sum())
        }
        Ok(_) => Outcome::Error("not an assignment".into()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `count` pairs that name no row and no column twice.
pub(crate) fn once_each(rows: &[usize], columns: &[usize], count: usize) -> bool {
    [rows, columns].iter().all(|v| {
        let mut v = v.to_vec();
        v.sort_unstable();
        v.dedup();
        v.len() == count
    })
}

#[test]
fn assignments_name_nothing_twice() {
    assert!(once_each(&[0, 1], &[2, 0], 2));
    assert!(!once_each(&[0, 1], &[2, 2], 2));
    assert!(!once_each(&[1, 1], &[2, 0], 2));
    assert!(!once_each(&[0], &[2], 2));
}

#[test]
fn lsap_matches_reference() {
    let results = [
        Check {
            function: "lsap::solve",
            dataset: "linear_sum_assignment",
            expected: &[
                Expected {
                    finding: "104-lsap-infinite-cost",
                    points: expected::FORBIDDEN,
                },
                Expected {
                    finding: "236-lsap-path-lengths",
                    points: expected::BESIDE,
                },
                Expected {
                    finding: "236-lsap-path-lengths",
                    points: expected::LARGE,
                },
            ],
        }
        .run(assignment),
        Check {
            function: "lsap::solve, total cost",
            dataset: "linear_sum_assignment_cost",
            expected: &[Expected {
                finding: "104-lsap-infinite-cost",
                points: expected::COST_FORBIDDEN,
            }],
        }
        .run(total_cost),
    ];
    finish("lsap", &results);
}
