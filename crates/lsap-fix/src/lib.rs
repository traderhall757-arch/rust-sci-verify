//! lsap 1.0.2 with the fix in `fixes/lsap/` applied, so the harness can verify it before it is offered
//! upstream. Root causes and evidence: `findings/104-lsap-infinite-cost.md` and
//! `findings/236-lsap-path-lengths.md`.
//!
//! The patch changes:
//! - an infinite cost marks a pair that must not be chosen; the release gives an error for every matrix with one;
//! - the path lengths and the dual variables have twice the digits of a double, unless all costs are whole numbers
//!   whose sums are exact, so that a large cost does not round away the small ones;
//! - costs near the largest double are scaled down, so that no path length overflows.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from lsap 1.0.2 (<https://github.com/binh-vu/lsap>, the crates.io source) after applying the patch. lsap is licensed
//! MIT (`LICENSE-MIT-lsap`) and is a translation of SciPy's `rectangular_lsap.cpp` (BSD-3-Clause), which follows
//! D. F. Crouse, IEEE Trans. Aerosp. Electron. Syst. 52 (2016) 1679-1696. The patch itself is written here; its
//! arithmetic is Dekker's (Numer. Math. 18 (1971) 224-242).
//!
//! **Verified accuracy** (`reports/lsap-fix-0.1.0.md`): the best assignment at every point. Off the grid: finding 236,
//! "Fix". Limit: costs whose sizes differ by more than a factor of about 1e31.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip` and the allowed lints.
#![allow(
    clippy::needless_range_loop,
    clippy::needless_return,
    clippy::ptr_arg,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::manual_memcpy,
    clippy::float_cmp,
    non_snake_case
)]

use derive_more::{Display, Error};

/// Why there is no assignment.
#[derive(Debug, Display, Error)]
#[allow(missing_docs)]
pub enum LSAPError {
    Invalid,
    Infeasible,
}

/// The total cost of the assignment that [`solve`] finds.
#[rustfmt::skip]
pub fn get_assigned_cost(
    nr: usize,
    nc: usize,
    cost: &Vec<f64>,
    maximize: bool,
) -> Result<f64, LSAPError> {
    let (rows, cols) = solve(nr, nc, cost, maximize)?;
    let mut score = 0.0;
    for i in 0..rows.len() {
        score += cost[rows[i] * nc + cols[i]];
    }
    return Ok(score);
}

/// Solve the linear sum assignment problem and return a tuple of vectors containing the assigned
///
/// The implementation is translated from the C++ code from [Scipy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.linear_sum_assignment.html).
///
/// # Arguments
///
/// * `nr` - number of rows in the cost matrix
/// * `nc` - number of columns in the cost matrix
/// * `cost` - cost matrix flattened into a vector such that item at row i, column j can be accessed via cost[i * nc + j]
/// * `maximize` - if true, solve the maximization problem instead of the minimization problem
///
/// An infinite cost (`-inf` if `maximize` is true) marks a pair that must not be chosen; the result
/// is [`LSAPError::Infeasible`] if there is no assignment without such a pair. NaN and the other
/// infinity are [`LSAPError::Invalid`].
#[rustfmt::skip]
pub fn solve(
    mut nr: usize,
    mut nc: usize,
    cost: &Vec<f64>,
    maximize: bool,
) -> Result<(Vec<usize>, Vec<usize>), LSAPError> {
    // handle trivial inputs
    if nr == 0 || nc == 0 {
        return Ok((vec![], vec![]));
    }

    // tall rectangular cost matrix must be transposed
    let transpose = nc < nr;

    // make a copy of the cost matrix if we need to modify it
    let mut temp: Vec<f64>;
    // the length of a path adds up to 2 * nr costs, which must not overflow
    let scale = scale_down(cost, 4 * nr.max(nc));
    let surrogated_cost = if transpose || maximize || scale != 1.0 {
        if transpose {
            temp = vec![0.0; nc * nr];
            for i in 0..nr {
                for j in 0..nc {
                    temp[j * nr + i] = cost[i * nc + j];
                }
            }

            std::mem::swap(&mut nr, &mut nc);
        } else {
            temp = cost.clone();
        }

        // negate cost matrix for maximization
        if maximize {
            for i in 0..(nr * nc) {
                temp[i] = -temp[i];
            }
        }

        if scale != 1.0 {
            for i in 0..(nr * nc) {
                temp[i] *= scale;
            }
        }

        &temp
    } else {
        cost
    };

    // test for NaN and -inf entries
    for i in 0..(nr * nc) {
        if surrogated_cost[i].is_nan() || surrogated_cost[i] == f64::NEG_INFINITY {
            return Err(LSAPError::Invalid);
        }
    }

    let col4row = if has_exact_sums(surrogated_cost, 4 * nc) {
        assign::<f64>(nr, nc, surrogated_cost)?
    } else {
        assign::<Twofold>(nr, nc, surrogated_cost)?
    };

    let mut a = Vec::with_capacity(nr);
    let mut b = Vec::with_capacity(nr);

    if transpose {
        for v in argsort_iter(&col4row) {
            a.push(col4row[v]);
            b.push(v);
        }
    } else {
        for i in 0..nr {
            a.push(i);
            b.push(col4row[i]);
        }
    }

    return Ok((a, b));
}

/// The power of two by which to multiply the costs so that no sum of `count` of them overflows:
/// 1 unless a cost is close to the largest double.
fn scale_down(cost: &[f64], count: usize) -> f64 {
    let finite = cost.iter().filter(|c| c.is_finite());
    let largest = finite.fold(0.0_f64, |m, c| m.max(c.abs()));
    if largest < f64::MAX / count as f64 {
        1.0
    } else {
        1.0 / count.next_power_of_two() as f64
    }
}

/// Whether doubles hold every sum of up to `count` of the costs: whole numbers below 2^53 in sum.
fn has_exact_sums(cost: &[f64], count: usize) -> bool {
    let limit = 9007199254740992.0 / count as f64;
    cost.iter()
        .all(|c| c.is_infinite() || (c.fract() == 0.0 && c.abs() <= limit))
}

/// The lengths of paths and the dual variables. They are differences of costs, which can be far
/// smaller than the costs themselves, so that rounding them to a double can change the choice.
trait Length: Copy + PartialOrd {
    const ZERO: Self;
    const INFINITY: Self;
    fn plus(self, other: Self) -> Self;
    fn minus(self, other: Self) -> Self;
    fn plus_cost(self, cost: f64) -> Self;
}

impl Length for f64 {
    const ZERO: Self = 0.0;
    const INFINITY: Self = f64::INFINITY;

    #[inline]
    fn plus(self, other: Self) -> Self {
        self + other
    }

    #[inline]
    fn minus(self, other: Self) -> Self {
        self - other
    }

    #[inline]
    fn plus_cost(self, cost: f64) -> Self {
        self + cost
    }
}

/// A number with twice the digits of a double: a double and the rest that rounding to it left out
/// (Dekker, Numer. Math. 18 (1971) 224-242). Compared first by the double, then by the rest.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
struct Twofold(f64, f64);

impl Twofold {
    /// `a + b + rest`, for a `rest` that is small beside the sum of the first two.
    #[inline]
    fn sum(a: f64, b: f64, rest: f64) -> Self {
        let sum = a + b;
        let part = sum - a;
        let error = (a - (sum - part)) + (b - part) + rest;
        let rounded = sum + error;
        Twofold(rounded, error - (rounded - sum))
    }
}

impl Length for Twofold {
    const ZERO: Self = Twofold(0.0, 0.0);
    const INFINITY: Self = Twofold(f64::INFINITY, 0.0);

    #[inline]
    fn plus(self, other: Self) -> Self {
        Twofold::sum(self.0, other.0, self.1 + other.1)
    }

    #[inline]
    fn minus(self, other: Self) -> Self {
        Twofold::sum(self.0, -other.0, self.1 - other.1)
    }

    /// The rest of an infinite sum is NaN, so that it compares as not below any other.
    #[inline]
    fn plus_cost(self, cost: f64) -> Self {
        Twofold::sum(self.0, cost, self.1)
    }
}

/// The column of each row in the best assignment, for `nr <= nc`.
#[rustfmt::skip]
fn assign<T: Length>(nr: usize, nc: usize, cost: &Vec<f64>) -> Result<Vec<usize>, LSAPError> {
    // initialize variables
    let MINUS_1: usize = nr * nc; // use this to represent -1 in the C++ code, it has the same effect

    let mut u = vec![T::ZERO; nr];
    let mut v = vec![T::ZERO; nc];
    let mut shortest_path_costs: Vec<T> = vec![T::INFINITY; nc];
    let mut path: Vec<usize> = vec![MINUS_1; nc];
    let mut col4row: Vec<usize> = vec![MINUS_1; nr];
    let mut row4col: Vec<usize> = vec![MINUS_1; nc];
    let mut SR: Vec<bool> = vec![false; nr];
    let mut SC: Vec<bool> = vec![false; nc];
    let mut remaining: Vec<usize> = vec![MINUS_1; nc];

    // iteratively build the solution
    for cur_row in 0..nr {
        let (sink, min_val) = augmenting_path(
            nc,
            cost,
            &mut u,
            &mut v,
            &mut path,
            &row4col,
            &mut shortest_path_costs,
            cur_row,
            &mut SR,
            &mut SC,
            &mut remaining,
            MINUS_1,
        );

        if sink == MINUS_1 {
            return Err(LSAPError::Infeasible);
        }

        // update dual variables
        u[cur_row] = u[cur_row].plus(min_val);
        for i in 0..nr {
            if SR[i] && i != cur_row {
                u[i] = u[i].plus(min_val.minus(shortest_path_costs[col4row[i]]));
            }
        }

        for j in 0..nc {
            if SC[j] {
                v[j] = v[j].minus(min_val.minus(shortest_path_costs[j]));
            }
        }

        // augment previous solution
        let mut j = sink;
        loop {
            let i = path[j];
            row4col[j] = i;
            std::mem::swap(&mut col4row[i], &mut j);
            if i == cur_row {
                break;
            }
        }
    }

    return Ok(col4row);
}

#[rustfmt::skip]
fn augmenting_path<T: Length>(
    nc: usize,
    cost: &Vec<f64>,
    u: &mut Vec<T>,
    v: &mut Vec<T>,
    path: &mut Vec<usize>,
    row4col: &Vec<usize>,
    shortest_path_costs: &mut Vec<T>,
    mut i: usize,
    SR: &mut Vec<bool>,
    SC: &mut Vec<bool>,
    remaining: &mut Vec<usize>,
    MINUS_1: usize,
) -> (usize, T) {
    let mut min_val = T::ZERO;

    // Crouse's pseudocode uses set complements to keep track of remaining
    // nodes.  Here we use a vector, as it is more efficient in C++ (Rust?).
    let mut num_remaining = nc;
    for it in 0..nc {
        // Filling this up in reverse order ensures that the solution of a
        // constant cost matrix is the identity matrix (c.f. #11602).
        remaining[it] = nc - it - 1;
    }

    SR.fill(false);
    SC.fill(false);
    shortest_path_costs.fill(T::INFINITY);

    // find shortest augmenting path
    let mut sink = MINUS_1;
    while sink == MINUS_1 {
        let mut index = MINUS_1;
        let mut lowest = T::INFINITY;
        // the same for every column: a column's reduced cost is its cost - u[i] - v[j]
        let start = min_val.minus(u[i]);
        SR[i] = true;

        for it in 0..num_remaining {
            let j = remaining[it];

            let r = start.plus_cost(cost[i * nc + j]).minus(v[j]);
            if r < shortest_path_costs[j] {
                path[j] = i;
                shortest_path_costs[j] = r;
            }

            // When multiple nodes have the minimum cost, we select one which
            // gives us a new sink node. This is particularly important for
            // integer cost matrices with small co-efficients.
            if shortest_path_costs[j] < lowest
                || (shortest_path_costs[j] == lowest && row4col[j] == MINUS_1)
            {
                lowest = shortest_path_costs[j];
                index = it;
            }
        }

        min_val = lowest;
        if min_val == T::INFINITY {
            // infeasible cost matrix
            return (MINUS_1, min_val); // returns min_val but it won't be used
        }

        let j = remaining[index];
        if row4col[j] == MINUS_1 {
            sink = j;
        } else {
            i = row4col[j];
        }

        SC[j] = true;
        num_remaining -= 1;
        remaining[index] = remaining[num_remaining];
    }

    return (sink, min_val); // they assign p_minVal, we return instead
}

#[rustfmt::skip]
fn argsort_iter<T: Ord>(v: &Vec<T>) -> Vec<usize> {
    let mut index = (0..v.len()).collect::<Vec<_>>();
    index.sort_by_key(|&i| &v[i]);
    index
}
