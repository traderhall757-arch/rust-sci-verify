use harness::{Check, Outcome, Point, finish};
use numeris::DynMatrix;
use numeris::imageproc::{BorderMode, median_filter};

/// `scipy.signal.medfilt(x, kernel_size=k)` on a rows x cols array on the
/// crate's `imageproc::median_filter(src, radius, BorderMode::Zero)`: the
/// crate's square window of side 2 radius + 1 is SciPy's k x k kernel for
/// odd k, and `BorderMode::Zero` counts samples outside the array as 0, as
/// SciPy does. Input and output flattened row by row.
fn medfilt(p: &Point) -> Outcome {
    // The shape and kernel are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (rows, cols, k) = (
        p.scalar("rows") as usize,
        p.scalar("cols") as usize,
        p.scalar("k") as usize,
    );
    let src = DynMatrix::from_rows(rows, cols, &p.inputs["x"]);
    let out = median_filter(&src, k / 2, BorderMode::Zero);
    let y = (0..rows)
        .flat_map(|i| (0..cols).map(move |j| (i, j)))
        .map(|(i, j)| out[(i, j)])
        .collect();
    Outcome::Value(vec![y])
}

#[test]
fn numeris_matches_reference() {
    let results = [Check {
        function: "numeris::imageproc::median_filter(BorderMode::Zero)",
        dataset: "medfilt",
        expected: &[],
    }
    .run(medfilt)];
    finish("numeris", &results);
}
