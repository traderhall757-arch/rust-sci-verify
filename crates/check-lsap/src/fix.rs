//! The fix in `fixes/lsap/` (`lsap_fix`): on the same data as lsap, against every assignment of small matrices in exact
//! arithmetic, and against lsap itself where that is right.

use harness::{Check, Outcome, Point, finish};
use lsap_fix::{LSAPError, get_assigned_cost, solve};

use crate::verify::{once_each, problem, small};

fn assignment(p: &Point) -> Outcome {
    let (rows, columns, cost, maximize) = problem(p);
    match solve(rows, columns, cost, maximize) {
        Ok((r, c)) => Outcome::Value([r, c].map(|v| v.into_iter().map(small).collect()).to_vec()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The total cost that the crate gives, of an assignment that uses every row or every column once.
fn total_cost(p: &Point) -> Outcome {
    let (rows, columns, cost, maximize) = problem(p);
    match solve(rows, columns, cost, maximize) {
        Ok((r, c)) if once_each(&r, &c, rows.min(columns)) => {
            Outcome::scalar(get_assigned_cost(rows, columns, cost, maximize).expect("as above"))
        }
        Ok(_) => Outcome::Error("not an assignment".into()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

#[test]
fn lsap_fix_matches_reference() {
    let results = [
        Check {
            function: "lsap_fix::solve",
            dataset: "linear_sum_assignment",
            expected: &[],
        }
        .run(assignment),
        Check {
            function: "lsap_fix::get_assigned_cost",
            dataset: "linear_sum_assignment_cost",
            expected: &[],
        }
        .run(total_cost),
    ];
    finish("lsap-fix", &results);
}

/// Whole numbers below `limit` that look random (SplitMix64, Steele, Lea and Flood, OOPSLA 2014).
struct Random(u64);

impl Random {
    fn below(&mut self, limit: u32) -> u32 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        u32::try_from((z ^ (z >> 31)) % u64::from(limit)).expect("below a u32")
    }
}

/// A cost in units of 2^-60, which every finite cost of these tests is a whole multiple of.
fn exact(cost: f64) -> i128 {
    let units = cost * 2f64.powi(60);
    assert!(units.fract() == 0.0 && units.abs() < 1e37, "{cost}");
    #[expect(clippy::cast_possible_truncation)]
    let units = units as i128;
    units
}

/// The smallest total cost of a row (or column, for fewer columns than rows) for each of the other, without a pair
/// of infinite cost, by trying all.
fn best(rows: usize, columns: usize, cost: &[f64], used: &mut Vec<usize>) -> Option<i128> {
    let k = used.len();
    if k == rows.min(columns) {
        return Some(0);
    }
    let mut least = None;
    for other in 0..rows.max(columns) {
        let c = if rows <= columns {
            cost[k * columns + other]
        } else {
            cost[other * columns + k]
        };
        if c.is_infinite() || used.contains(&other) {
            continue;
        }
        used.push(other);
        if let Some(rest) = best(rows, columns, cost, used) {
            let total = rest + exact(c);
            least = Some(least.map_or(total, |l: i128| l.min(total)));
        }
        used.pop();
    }
    least
}

/// The fix finds an assignment of the smallest total cost for `cost`, and of the largest for the negated costs.
fn assert_best(rows: usize, columns: usize, cost: &[f64]) {
    let expected = best(rows, columns, cost, &mut vec![]);
    for maximize in [false, true] {
        let signed: Vec<f64> = cost
            .iter()
            .map(|&c| if maximize { -c } else { c })
            .collect();
        match solve(rows, columns, &signed, maximize) {
            Ok((r, c)) => {
                assert!(once_each(&r, &c, rows.min(columns)) && r.is_sorted());
                let total = r
                    .iter()
                    .zip(&c)
                    .map(|(r, c)| exact(cost[r * columns + c]))
                    .sum();
                assert_eq!(Some(total), expected, "{rows} {columns} {cost:?}");
            }
            Err(e) => {
                assert!(matches!(e, LSAPError::Infeasible), "{e}");
                assert_eq!(expected, None, "{rows} {columns} {cost:?}");
            }
        }
    }
}

/// Matrices of up to 5 rows and 6 columns, or the other way round: whole numbers; fractions; fractions beside row and
/// column costs that round them away in a sum; whole numbers too large for exact sums; each also with infinite costs.
#[test]
fn the_best_of_all_assignments() {
    let mut random = Random(13401);
    for round in 0..1_200_u32 {
        let (rows, columns) = (1 + random.below(5) as usize, 1 + random.below(6) as usize);
        let kind = round % 4;
        let large: Vec<f64> = (0..rows + columns)
            .map(|_| match kind {
                2 => f64::from(random.below(1 << 20)) * 2f64.powi(40),
                3 => f64::from(random.below(1 << 20)) * 2f64.powi(33),
                _ => 0.0,
            })
            .collect();
        let fraction = if kind == 0 { 1.0 } else { 2f64.powi(-10) };
        let infinite = if round % 3 == 0 { 0 } else { random.below(70) };
        let cost: Vec<f64> = (0..rows * columns)
            .map(|k| {
                if random.below(100) < infinite {
                    return f64::INFINITY;
                }
                let c = f64::from(random.below(4_000)) * fraction;
                let sum = large[k / columns] + large[rows + k % columns];
                if kind == 3 {
                    (sum + c).round()
                } else {
                    sum + c
                }
            })
            .collect();
        assert_best(rows, columns, &cost);
    }
}

/// Fractions only, in rows of different sizes: the differences in the rows of small costs are less than a unit in the
/// last place of the large ones.
#[test]
fn the_best_of_all_assignments_of_fractions() {
    let mut random = Random(13403);
    for _ in 0..1_000 {
        let (rows, columns) = (2 + random.below(3) as usize, 2 + random.below(3) as usize);
        let exponents: Vec<u32> = (0..rows).map(|_| 9 * random.below(4)).collect();
        let cost: Vec<f64> = (0..rows * columns)
            .map(|k| {
                // 53 digits, the last of which are random and odd.
                let e = exponents[k / columns];
                let last = 2f64.powi(-52) * f64::from(1 + 2 * random.below(30));
                (1.0 + last) * 2f64.powi(i32::try_from(e).expect("small"))
            })
            .collect();
        assert_best(rows, columns, &cost);
    }
}

/// Ties keep the order of the release, which is SciPy's: the identity for equal costs.
#[test]
fn whole_numbers_as_in_the_release() {
    let mut random = Random(13402);
    for round in 0..400 {
        let (rows, columns) = (1 + random.below(8) as usize, 1 + random.below(8) as usize);
        let cost: Vec<f64> = (0..rows * columns)
            .map(|_| {
                f64::from(random.below(1 + round / 20)) * if round % 2 == 0 { 1.0 } else { 0.5 }
            })
            .collect();
        for maximize in [false, true] {
            let fix = solve(rows, columns, &cost, maximize).expect("finite");
            assert_eq!(
                fix,
                lsap::solve(rows, columns, &cost, maximize).expect("finite")
            );
        }
    }
    assert!(matches!(solve(0, 3, &vec![], false), Ok((r, c)) if r.is_empty() && c.is_empty()));
    assert!(matches!(solve(3, 0, &vec![], false), Ok((r, c)) if r.is_empty() && c.is_empty()));
}

/// Costs near the largest double, whose sums overflow, and a cost far below them.
#[test]
fn costs_near_the_largest_double() {
    let m = f64::MAX;
    for (cost, expected) in [
        ([m, 0.5 * m, 0.75 * m, 0.5 * m], [1, 0]),
        ([-m, -0.5 * m, -m, 0.75 * m], [1, 0]),
        ([-m, m, -m, 0.75 * m], [0, 1]),
        ([m, 0.0, m, 1e290], [1, 0]),
        ([0.25 * m, 0.25 * m, 0.25 * m, 0.125 * m], [0, 1]),
    ] {
        let (_, columns) = solve(2, 2, &cost.to_vec(), false).expect("finite");
        assert_eq!(columns, expected, "{cost:?}");
    }
    // A chain of 40 rows, each of which can only have its own column or the next one.
    let n = 40;
    let mut cost = vec![f64::INFINITY; n * (n + 1)];
    for i in 0..n {
        cost[i * (n + 1) + i] = m;
        cost[i * (n + 1) + i + 1] = -m;
    }
    let (_, columns) = solve(n, n + 1, &cost, false).expect("finite");
    assert_eq!(columns, (1..=n).collect::<Vec<_>>());
    // The last row takes the column of the first, which takes that of the second, and so on: a path along which the
    // difference of two costs adds up. Only some of the costs, or only one, are near the largest double.
    for (low, high) in [
        (-m, m),
        (-0.3 * m, 0.3 * m),
        (0.0, 0.1 * m),
        (-1e307, 1e290),
    ] {
        for transposed in [false, true] {
            let mut cost = vec![f64::INFINITY; n * n];
            let mut set = |i: usize, j: usize, c: f64| {
                cost[if transposed { j * n + i } else { i * n + j }] = c;
            };
            for i in 0..n - 1 {
                set(i, i, low);
                set(i, i + 1, high);
            }
            set(n - 1, 0, high);
            let (_, columns) = solve(n, n, &cost, false).expect("finite");
            let expected = (0..n).map(|i| {
                if transposed {
                    (i + n - 1) % n
                } else {
                    (i + 1) % n
                }
            });
            assert_eq!(columns, expected.collect::<Vec<_>>());
        }
    }
    // Costs far below 1 are not scaled, and keep their digits.
    let (_, columns) = solve(2, 2, &vec![2e-308, 3e-308, 3e-308, 4.1e-308], false).expect("finite");
    assert_eq!(columns, [1, 0]);
    let tiny = 5e-324;
    let (_, columns) =
        solve(2, 2, &vec![2.0 * tiny, tiny, 2.0 * tiny, 2.0 * tiny], false).expect("finite");
    assert_eq!(columns, [1, 0]);
}

/// NaN and the infinity that is better than every cost are errors, and so is a row with no pair allowed.
#[test]
fn costs_that_are_none() {
    for bad in [f64::NAN, f64::NEG_INFINITY] {
        for k in 0..6 {
            let mut cost = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
            cost[k] = bad;
            for (rows, columns) in [(2, 3), (3, 2)] {
                let result = solve(rows, columns, &cost, false);
                assert!(matches!(result, Err(LSAPError::Invalid)));
                let negated = cost.iter().map(|c| -c).collect();
                let result = get_assigned_cost(rows, columns, &negated, true);
                assert!(matches!(result, Err(LSAPError::Invalid)));
            }
        }
    }
    let result = solve(1, 2, &vec![f64::INFINITY; 2], false);
    assert_eq!(
        result.expect_err("no pair").to_string(),
        lsap::LSAPError::Infeasible.to_string()
    );
}
