//! Stand-ins for the unchanged private functions that the copied [`chisq_test`](chisq::chisq_test) calls.

pub(crate) mod chisq;

pub(crate) use anofox_statistics::categorical::ChiSquareResult;

use crate::error::Result;

/// The numbers of rows and columns, or the error for a table that the test does not take: the
/// release's, whose check the patch does not change.
pub(crate) fn validate_contingency_table(observed: &[Vec<usize>]) -> Result<(usize, usize)> {
    anofox_statistics::categorical::chisq_test(observed, false)?;
    Ok((observed.len(), observed[0].len()))
}

/// The sums of the rows and of the columns, and the total.
pub(crate) fn marginals(observed: &[Vec<usize>]) -> (Vec<usize>, Vec<usize>, usize) {
    let rows: Vec<usize> = observed.iter().map(|row| row.iter().sum()).collect();
    let columns = (0..observed[0].len()).map(|j| observed.iter().map(|row| row[j]).sum());
    let total = rows.iter().sum();
    (rows, columns.collect(), total)
}

/// The expected counts: row sum times column sum over the total.
pub(crate) fn expected_frequencies(observed: &[Vec<usize>]) -> Vec<Vec<f64>> {
    let (rows, columns, total) = marginals(observed);
    let row = |r: &usize| {
        let expected = columns.iter().map(|c| *r as f64 * *c as f64 / total as f64);
        expected.collect()
    };
    rows.iter().map(row).collect()
}
