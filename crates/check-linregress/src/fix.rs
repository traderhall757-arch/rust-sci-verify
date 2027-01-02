//! The fix in `fixes/linregress/` (`linregress_fix`): on the same data as linregress, for more regressors than one in units
//! of any size and at any distance from zero, and its tail of Student's t distribution.

use harness::{Check, Dataset, FunctionResult, Outcome, Point, finish};
use linregress::Error;
use linregress_fix::{LowLevelRegressionModel, fit_low_level_regression_model};

use crate::verify::{all_points, without_rvalue};

/// The fit of `y` to an intercept and the columns `x`.
fn fit(y: &[f64], x: &[Vec<f64>]) -> Result<LowLevelRegressionModel, Error> {
    let row = |i: usize| {
        [y[i], 1.0]
            .into_iter()
            .chain(x.iter().map(move |column| column[i]))
    };
    let rows: Vec<f64> = (0..y.len()).flat_map(row).collect();
    fit_low_level_regression_model(&rows, y.len(), x.len() + 2)
}

fn point(p: &Point) -> Result<LowLevelRegressionModel, Error> {
    fit(&p.inputs["y"], &[p.inputs["x"].clone()])
}

/// The dataset with the outputs `names` only, on the points that `keep` keeps, which `grid` describes.
fn outputs(names: &[&str], grid: &str, keep: impl Fn(&Point) -> bool) -> Dataset {
    let mut data = all_points();
    data.points.retain(keep);
    let named = |o: &String| names.contains(&o.as_str());
    data.header.outputs.retain(named);
    data.header.grid = format!(
        "{grid}, only the outputs {}. {}",
        names.join(", "),
        data.header.grid
    );
    for p in &mut data.points {
        p.mpmath.retain(|o, _| named(o));
        p.scipy.retain(|o, _| named(o));
    }
    data
}

/// The sum of the squared deviations of `v` from their mean.
#[expect(clippy::cast_precision_loss)]
fn spread(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let rest = v.iter().map(|x| x - mean).sum::<f64>() / n;
    v.iter().map(|x| (x - mean - rest).powi(2)).sum()
}

fn ordinary(p: &Point) -> bool {
    [spread(&p.inputs["x"]), spread(&p.inputs["y"])]
        .iter()
        .all(|s| (1e-100..1e100).contains(s))
}

/// What `f` makes of the model and the number of points, as scalars.
fn judge<const N: usize>(
    check: Check,
    data: Dataset,
    f: fn(&LowLevelRegressionModel, f64, &Point) -> [f64; N],
) -> FunctionResult {
    #[expect(clippy::cast_precision_loss)]
    check.run_on(data, |p| match point(p) {
        Ok(m) => Outcome::Value(
            f(&m, p.inputs["x"].len() as f64, p)
                .map(|v| vec![v])
                .to_vec(),
        ),
        Err(e) => Outcome::Error(e.to_string()),
    })
}

/// Every point passes, with the errors documented in `linregress_fix`, rounded up; the tolerance is 1e-12.
#[test]
fn linregress_fix_matches_reference() {
    macro_rules! check {
        ($(function: $function:literal, $data:expr, $f:expr;)*) => {
            [$(judge(Check { function: $function, dataset: "linregress", expected: &[] }, $data, $f)),*]
        };
    }
    let all = |names: &[&str]| outputs(names, "all points", |_| true);
    // What the dataset holds only indirectly, where no square overflows: the slope's standard error from the residuals,
    // their sum of squares and the scale, and the correlation coefficient from both values of R squared, which lose the
    // digits of a small r.
    let errors = || outputs(&["stderr"], "the samples of ordinary size", ordinary);
    let correlated = |p: &Point| ordinary(p) && p.mpmath["rvalue"][0].abs() > 0.5;
    let correlation = || {
        outputs(
            &["rvalue"],
            "the samples of ordinary size with |r| > 0.5",
            correlated,
        )
    };
    let results = check![
        function: "linregress_fix::fit_low_level_regression_model", without_rvalue(), |m, _, _| {
            let (b, se) = (m.parameters(), m.se());
            [b[1], b[0], m.p_values()[1], se[1], se[0]]
        };
        function: "linregress_fix::LowLevelRegressionModel::parameters", all(&["slope", "intercept"]), |m, _, _| {
            [m.parameters()[1], m.parameters()[0]]
        };
        function: "linregress_fix::LowLevelRegressionModel::se", all(&["stderr", "intercept_stderr"]), |m, _, _| {
            [m.se()[1], m.se()[0]]
        };
        function: "linregress_fix::LowLevelRegressionModel::p_values", all(&["pvalue"]), |m, _, _| [m.p_values()[1]];
        function: "linregress_fix::LowLevelRegressionModel::residuals", errors(), |m, n, p| {
            let sum: f64 = m.residuals().iter().map(|r| r * r).sum();
            [(sum / (n - 2.0) / spread(&p.inputs["x"])).sqrt()]
        };
        function: "linregress_fix::LowLevelRegressionModel::ssr", errors(), |m, n, p| {
            [(m.ssr() / (n - 2.0) / spread(&p.inputs["x"])).sqrt()]
        };
        function: "linregress_fix::LowLevelRegressionModel::scale", errors(), |m, _, p| {
            [(m.scale() / spread(&p.inputs["x"])).sqrt()]
        };
        function: "linregress_fix::LowLevelRegressionModel::rsquared", correlation(), |m, _, _| {
            [m.rsquared().sqrt().copysign(m.parameters()[1])]
        };
        function: "linregress_fix::LowLevelRegressionModel::rsquared_adj", correlation(), |m, n, _| {
            let unexplained = (1.0 - m.rsquared_adj()) * (n - 2.0) / (n - 1.0);
            [(1.0 - unexplained).sqrt().copysign(m.parameters()[1])]
        };
    ];
    finish("linregress-fix", &results);
    for (result, bound) in results.iter().zip([
        1e-14, 4e-16, 4e-16, 1e-14, 4e-16, 4e-16, 4e-16, 4e-16, 4e-16,
    ]) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(worst <= bound, "{}: {worst:e}", result.check.function);
    }
}

/// A fit of whole numbers to an intercept and one to four regressors (`sample`), by mpmath with 60 digits from the
/// normal equations.
struct Fit {
    rows: usize,
    seed: usize,
    parameters: &'static [f64],
    errors: &'static [f64],
    p_values: &'static [f64],
    ssr: f64,
    rsquared: f64,
    rsquared_adj: f64,
    scale: f64,
}

#[rustfmt::skip]
const FITS: [Fit; 5] = [
    Fit {
        rows: 8,
        seed: 3,
        parameters: &[9.367945823927766, -0.24040632054176073],
        errors: &[5.7580471654703995, 0.6427657059690299],
        p_values: &[0.1548761326418533, 0.7212513618174322],
        ssr: 549.0733634311513,
        rsquared: 0.022783780322756412,
        rsquared_adj: -0.14008558962345086,
        scale: 91.51222723852521,
    },
    Fit {
        rows: 9,
        seed: 5,
        parameters: &[2.098902502207401, 0.6246725384744489, 0.3572121804741716],
        errors: &[4.291421854503005, 0.27333100611256517, 0.3652858192469367],
        p_values: &[0.6421396541360515, 0.06233556888270582, 0.3658908058281734],
        ssr: 134.12438794795642,
        rsquared: 0.46540323669990796,
        rsquared_adj: 0.2872043155998773,
        scale: 22.354064657992737,
    },
    Fit {
        rows: 12,
        seed: 1,
        parameters: &[0.48689706072469663, 0.4799164211542479, 0.6399495110562897, 0.3188177591274643],
        errors: &[3.162284718185052, 0.35562161509222917, 0.27046051381439845, 0.2565395581810433],
        p_values: &[0.8814466203994281, 0.21411593923188874, 0.04551931086161146, 0.24914453134564604],
        ssr: 156.6727765206338,
        rsquared: 0.6520315901818239,
        rsquared_adj: 0.5215434365000079,
        scale: 19.584097065079224,
    },
    Fit {
        rows: 7,
        seed: 2,
        parameters: &[0.9985632857312201, 0.6712200557156762, -0.1692992213819532, 0.7136882540800625, -0.20418398225170212],
        errors: &[2.4674443058703295, 0.342783945091391, 0.36441738098927656, 0.23604614212855632, 0.22175441935045778],
        p_values: &[0.7248801976816601, 0.18932057891126586, 0.6879043885586471, 0.09418935126193825, 0.45437552222003735],
        ssr: 18.60518062429861,
        rsquared: 0.9114039017890543,
        rsquared_adj: 0.7342117053671627,
        scale: 9.302590312149306,
    },
    Fit {
        rows: 40,
        seed: 7,
        parameters: &[5.679865484788974, 0.26912126268211806, 0.29774735877166003, 0.07131224307367735, 0.017422162990993875],
        errors: &[2.858862884743717, 0.17082210829165523, 0.1609185438602156, 0.1386624923184679, 0.13637472279411805],
        p_values: &[0.05482191460172045, 0.12415026794974919, 0.07272692521172323, 0.6102839810690884, 0.8990763328739131],
        ssr: 980.839472098493,
        rsquared: 0.14523793281177075,
        rsquared_adj: 0.04755083941883026,
        scale: 28.023984917099803,
    },
];

/// Whole numbers that follow no simple pattern: the regressand and the regressors.
fn sample(rows: usize, regressors: usize, seed: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
    let small = |v: usize| f64::from(u32::try_from(v).expect("small"));
    let y = (0..rows)
        .map(|i| small((i * i * seed + 5 * i + i % 3) % 23))
        .collect();
    let x = (0..regressors).map(|j| {
        let value = |i: usize| (i * i * (j + 2) + (3 * j + seed) * i + (i * j) % 5) % (17 + j);
        (0..rows).map(|i| small(value(i))).collect()
    });
    (y, x.collect())
}

fn assert_close(got: &[f64], expected: impl IntoIterator<Item = f64>, what: &str) {
    let expected: Vec<f64> = expected.into_iter().collect();
    assert_eq!(got.len(), expected.len(), "{what}");
    for (a, b) in got.iter().zip(&expected) {
        assert!(
            (a - b).abs() <= BOUND * b.abs(),
            "{what}: {got:?} {expected:?}"
        );
    }
}

/// A unit in the last place, and what rounding the reference and the test's own products adds.
const BOUND: f64 = 6e-16;

/// An offset of a column changes the intercept only, and a unit only what has that unit. The offsets and units here
/// change no digit of the data.
#[test]
fn fits_of_any_unit_and_offset() {
    for f in &FITS {
        let p = f.parameters.len() - 1;
        let (y, x) = sample(f.rows, p, f.seed);
        for (offset, unit_x, unit_y) in [
            (0.0, 0, 0),
            (1e3, 0, 0),
            (-1e9, 0, 0),
            (1e15, 0, 0),
            (0.0, 400, -500),
            (0.0, -1060, 0),
            (0.0, 1018, 1018),
            (0.0, 0, -1060),
            (1e6, -900, 30),
            (0.0, -490, 490),
        ] {
            let what = format!("{} {p} {offset} {unit_x} {unit_y}", f.rows);
            let power = |e: i32| 2f64.powi(e / 2) * 2f64.powi(e - e / 2);
            // Every other regressor has the unit and offset.
            let moved = |j: usize| j.is_multiple_of(2);
            let x: Vec<Vec<f64>> = x
                .iter()
                .enumerate()
                .map(|(j, c)| {
                    if moved(j) {
                        c.iter().map(|v| (v + offset) * power(unit_x)).collect()
                    } else {
                        c.clone()
                    }
                })
                .collect();
            let scaled: Vec<f64> = y.iter().map(|v| (v - offset) * power(unit_y)).collect();
            let m = fit(&scaled, &x).expect("a fit");
            for (got, expected) in m
                .p_values()
                .iter()
                .zip(f.p_values)
                .skip(usize::from(offset != 0.0))
            {
                assert!(
                    (got - expected).abs() <= 2e-15 * expected,
                    "{what}: {got} {expected}"
                );
            }
            assert_close(&[m.rsquared()], [f.rsquared], &what);
            assert!((m.rsquared_adj() - f.rsquared_adj).abs() <= 4e-16, "{what}");
            let unit = |j: usize| if moved(j) { unit_y - unit_x } else { unit_y };
            if (0..p).all(|j| unit(j).abs() < 1000) {
                let slopes = |v: &[f64]| {
                    (0..p)
                        .map(|j| v[j + 1] * power(unit(j)))
                        .collect::<Vec<_>>()
                };
                assert_close(&m.parameters()[1..], slopes(f.parameters), &what);
                assert_close(&m.se()[1..], slopes(f.errors), &what);
            }
            if unit_y.abs() < 500 {
                let square = power(unit_y) * power(unit_y);
                assert_close(
                    &[m.ssr(), m.scale()],
                    [f.ssr * square, f.scale * square],
                    &what,
                );
                assert_close(
                    &[m.residuals()
                        .iter()
                        .map(|r| r / power(unit_y))
                        .map(|r| r * r)
                        .sum::<f64>()],
                    [f.ssr],
                    &what,
                );
            }
            if offset == 0.0 {
                if unit_y.abs() < 1000 {
                    assert_close(
                        &m.parameters()[..1],
                        [f.parameters[0] * power(unit_y)],
                        &what,
                    );
                    assert_close(&m.se()[..1], [f.errors[0] * power(unit_y)], &what);
                }
            } else if unit_y == 0 {
                // All regressors of a sample of one have the offset.
                let slopes: f64 = (0..p)
                    .filter(|&j| moved(j))
                    .map(|j| f.parameters[j + 1])
                    .sum();
                let intercept = f.parameters[0] - offset - offset * slopes;
                assert!(
                    (m.parameters()[0] - intercept).abs()
                        <= 1e-15 * offset.abs() * (1.0 + slopes.abs()),
                    "{what}"
                );
            }
        }
    }
}

/// Student's two-sided tail for `df` degrees of freedom (the first number) at `t = w sqrt(df)`, for each `w` of `WIDTHS`
/// (mpmath, 60 digits).
const WIDTHS: [f64; 10] = [1e-9, 0.1, 0.5, 0.99, 1.01, 2.0, 7.0, 1e5, 2e9, 1e25];
#[rustfmt::skip]
const TAILS: [(usize, [f64; 10]); 12] = [
    (1, [0.9999999993633802, 0.9365489651388929, 0.7048327646991335, 0.5031990674061899, 0.4968327635824019, 0.2951672353008665, 0.0903344706017331, 6.366197723463607e-06, 3.1830988618379065e-10, 6.366197723675813e-26]),
    (2, [0.999999999, 0.900496280979001, 0.552786404500042, 0.2964554020798948, 0.28938406910795866, 0.10557280900008412, 0.010050506338833465, 4.999999999625e-11, 1.25e-19, 4.999999999999999e-51]),
    (3, [0.9999999987267605, 0.8735173045084392, 0.45018485575210093, 0.18490525666738605, 0.1785386345337127, 0.04051932635383401, 0.0012077024702717087, 4.2441318152745796e-16, 5.305164769729845e-29, 4.2441318157838745e-76]),
    (5, [0.9999999983023473, 0.8319122479866877, 0.3143726376470169, 0.077741035756387, 0.07349626730810033, 0.006566271827563006, 1.9345561852223497e-05, 3.395305451899535e-26, 1.0610329539459689e-47, 3.395305452627099e-126]),
    (10, [0.9999999975390625, 0.7583315357111737, 0.14492760540408042, 0.010678587454008851, 0.009590448059954817, 8.630216153154251e-05, 7.941481249247107e-10, 2.4609374988720703e-51, 2.40325927734375e-94, 2.460937499999998e-251]),
    (28, [0.9999999958155126, 0.600871539576133, 0.01321922300271056, 1.4448473670890586e-05, 1.082389047567018e-05, 2.715235033442957e-11, 2.4717023245556435e-25, 1.49445980585027e-141, 5.567296623709694e-262, 0.0]),
    (29, [0.9999999957401345, 0.5943303901475345, 0.011654793675504345, 1.0102046347717442e-05, 7.492269977783925e-06, 1.1938472333990068e-11, 3.435850919914502e-26, 1.4689191236365716e-146, 2.73607508409358e-271, 0.0]),
    (30, [0.9999999956660666, 0.5879348153679487, 0.010279820529200285, 7.066777946634112e-06, 5.188824332517736e-06, 5.2520952987440086e-12, 4.778827075879587e-27, 1.4446444788444309e-151, 1.3454300173965096e-280, 0.0]),
    (31, [0.9999999955932426, 0.581677862972683, 0.009070643821156691, 4.945888270026876e-06, 3.595307450824295e-06, 2.3117639518169867e-12, 6.650298615392294e-28, 1.4215346356354519e-156, 6.61953649377479e-290, 0.0]),
    (50, [0.9999999943862413, 0.4827828437966805, 0.0008877132958062335, 5.993220843005212e-09, 3.6014737642954908e-09, 4.192027733793485e-19, 3.804085763854274e-44, 1.1227517238392696e-251, 0.0, 0.0]),
    (203, [0.9999999886458864, 0.15575616866537453, 1.789272061936202e-11, 6.088172447099045e-32, 7.91814256607104e-33, 7.081556506851326e-73, 2.025561795277994e-174, 0.0, 0.0, 0.0]),
    (1000, [0.9999999747749818, 0.0016125523948250517, 1.970576083219619e-50, 1.6238161576600195e-150, 7.300260744541026e-155, 0.0, 0.0, 0.0, 0.0, 0.0]),
];

/// The p-value of the slope of (-1, -w), (1, w), (0, 1), (0, -1) and more points at the origin, whose standard error is the
/// square root of `1 / df`, so that `t / sqrt(df)` is the slope, `w`.
#[test]
fn tails_of_the_t_distribution() {
    for (df, tails) in TAILS.into_iter().skip(1) {
        let mut x = vec![0.0; df + 2];
        (x[0], x[1]) = (-1.0, 1.0);
        for (w, expected) in WIDTHS.into_iter().zip(tails) {
            let mut y = vec![0.0; df + 2];
            (y[0], y[1], y[2], y[3]) = (-w, w, 1.0, -1.0);
            for y in [y.clone(), y.iter().map(|v| -v).collect()] {
                let m = fit(&y, std::slice::from_ref(&x)).expect("a fit");
                let got = m.p_values()[1];
                // The exponential in the tail magnifies the rounding of its argument.
                let bound = 2e-15 + 2e-16 * expected.max(1e-320).ln().abs();
                assert!(
                    (got - expected).abs() <= bound * expected,
                    "{df} {w}: {got:e} {expected:e}"
                );
                // The intercept is 0.
                assert_eq!(m.p_values()[0].to_bits(), 1f64.to_bits());
            }
        }
    }
    // At w = 1 exactly (mpmath), where the sum and the expansion meet.
    for (df, expected) in [
        (2_usize, 0.292_893_218_813_452_4),
        (30, 6.055_176_384_095_911e-6),
        (40, 1.653_098_093_639_879e-7),
    ] {
        let mut x = vec![0.0; df + 2];
        (x[0], x[1]) = (-1.0, 1.0);
        let mut y = x.clone();
        (y[2], y[3]) = (1.0, -1.0);
        let got = fit(&y, &[x]).expect("a fit").p_values()[1];
        assert!((got / expected - 1.0).abs() < 1e-14, "{df}: {got:e}");
    }
    // One degree of freedom: residuals 1, -2, 1 at -1, 0, 1, and a standard error of sqrt(3).
    for slope in [0.25, 1.0, 1.75, 2.0, 65.0, 2f64.powi(40)] {
        let m = fit(&[1.0 - slope, -2.0, 1.0 + slope], &[vec![-1.0, 0.0, 1.0]]).expect("a fit");
        let expected = (3f64.sqrt() / slope).atan() * std::f64::consts::FRAC_2_PI;
        assert!((m.p_values()[1] / expected - 1.0).abs() < 1e-14, "{slope}");
    }
}

/// Points on a line have no residuals and p-values of 0 and 1, not the rounding errors of them.
#[test]
fn points_on_a_line() {
    let line = |x: &[f64], slope: f64, intercept: f64| {
        let y: Vec<f64> = x.iter().map(|x| intercept + slope * x).collect();
        fit(&y, &[x.to_vec()]).expect("a fit")
    };
    let x = [-3.0, 1.0, 2.0, 7.0, 30.0];
    for (slope, intercept) in [(2.0, 0.0), (0.0, 3.0), (-1.5, 1e15), (0.25, -4.0)] {
        let m = line(&x, slope, intercept);
        assert_eq!(m.parameters(), [intercept, slope]);
        assert_eq!(m.se(), [0.0, 0.0]);
        assert_eq!(m.residuals(), [0.0; 5]);
        let p = [intercept, slope].map(|v| if v == 0.0 { 1.0 } else { 0.0 });
        assert_eq!(m.p_values(), p);
        assert!(m.ssr() == 0.0 && m.scale() == 0.0);
        // A constant y has no variation to explain: 0 / 0.
        assert_eq!(
            m.rsquared().to_string(),
            if slope == 0.0 { "NaN" } else { "1" }
        );
    }
    // A slope of 1/3 is no double, and neither are two of these points on the line.
    let m = fit(&[1e15, 1e15 + 1.0, 1e15 + 2.0], &[vec![-3.0, 0.0, 3.0]]).expect("a fit");
    assert_eq!(m.parameters(), [1e15 + 1.0, 1.0 / 3.0]);
}

/// Regressors that depend on each other have many best fits. This is the one with the smallest sum of squares of the
/// parameters, as in the release, with the residuals of the fit without the superfluous regressors.
#[test]
fn dependent_regressors() {
    let (y, x) = sample(12, 2, 3);
    let single = fit(&y, &x).expect("a fit");
    // mpmath, 60 digits.
    #[rustfmt::skip]
    let fits = [
        (2f64.powi(0), 8.0, [0.06565364775647548, 0.08031613642450512, 0.7836871904701763, 0.4449130456272987]),
        (2f64.powi(10), 8.0, [6.456882689579915e-08, 8.644808039351679e-05, 0.7836871904701763, 0.0004424997495368699]),
        (2f64.powi(-40), -3.0, [4.1718533765790555, -200439270559.83102, 0.7836871904701763, 200439270559.83102]),
    ];
    for (unit, offset, parameters) in fits {
        let first: Vec<f64> = x[0].iter().map(|v| v * unit).collect();
        let more: Vec<f64> = x[0].iter().map(|v| (offset - v) * unit).collect();
        let m = fit(&y, &[first, x[1].clone(), more]).expect("a fit");
        let same = |a: &[f64], b: &[f64]| {
            a.iter()
                .zip(b)
                .all(|(a, b)| (a - b).abs() <= 1e-13 * b.abs().max(1.0))
        };
        assert!(same(m.residuals(), single.residuals()));
        assert!(same(
            &[m.ssr(), m.scale(), m.rsquared()],
            &[single.ssr(), single.scale(), single.rsquared()]
        ));
        for (got, expected) in m.parameters().iter().zip(parameters) {
            assert!(
                (got - expected).abs() <= 1e-15 * expected.abs(),
                "{unit:e}: {got:e} {expected:e}"
            );
        }
        assert!((m.p_values()[2] / single.p_values()[2] - 1.0).abs() < 1e-13);
    }
    // Two superfluous ones: every slope is a quarter of what it is for the one regressor that counts twice.
    let single = fit(&y, &x[..1]).expect("a fit");
    let m = fit(&y, &[x[0].clone(), x[0].clone(), x[0].clone()]).expect("a fit");
    let third = single.parameters()[1] / 3.0;
    for (got, expected) in m
        .parameters()
        .iter()
        .zip([single.parameters()[0], third, third, third])
    {
        assert!(
            (got - expected).abs() <= 1e-15 * expected.abs(),
            "{got} {expected}"
        );
    }
}

/// The errors: a regressor without variation beside an intercept, and too few observations.
#[test]
fn fits_without_an_answer() {
    let (y, x) = sample(6, 2, 3);
    for constant in [2.0, 0.1, 0.0] {
        for columns in [
            vec![vec![constant; 6]],
            vec![x[0].clone(), vec![constant; 6]],
            vec![vec![constant; 6], x[0].clone()],
        ] {
            assert!(matches!(
                fit(&y, &columns),
                Err(Error::ModelFittingError(_))
            ));
        }
    }
    assert!(fit(&y[..4], &[x[0][..4].to_vec(), x[1][..4].to_vec()]).is_ok());
    assert!(matches!(
        fit(&y[..3], &[x[0][..3].to_vec(), x[1][..3].to_vec()]),
        Err(Error::ModelFittingError(_))
    ));
    // A matrix of another shape than said.
    for (rows, columns) in [(2, 2), (0, 3), (3, 1)] {
        assert!(fit_low_level_regression_model(&[1.0, 1.0, 2.0, 3.0, 1.0], rows, columns).is_err());
    }
}

/// Without an intercept, or with one of another value than 1, the columns are what they are.
#[test]
fn other_intercepts() {
    let (y, x) = sample(9, 1, 5);
    let y: Vec<f64> = y.iter().map(|v| v + 2.0).collect();
    let with = |first: f64, x: &[f64]| {
        let rows: Vec<f64> = y.iter().zip(x).flat_map(|(y, x)| [*y, first, *x]).collect();
        fit_low_level_regression_model(&rows, 9, 3).expect("a fit")
    };
    let moved: Vec<f64> = x[0].iter().map(|v| v + 4096.0).collect();
    let (one, two) = (with(1.0, &moved), with(-3.0, &moved));
    let near = |got: &[f64], expected: [f64; 2]| {
        let close = |(a, b): (&f64, f64)| (a - b).abs() <= 2e-15 * b.abs();
        assert!(got.iter().zip(expected).all(close), "{got:?} {expected:?}");
    };
    near(
        two.parameters(),
        [one.parameters()[0] / -3.0, one.parameters()[1]],
    );
    near(two.se(), [one.se()[0] / 3.0, one.se()[1]]);
    near(two.p_values(), [one.p_values()[0], one.p_values()[1]]);
    // y = b x in two columns: x and as often 0 as not.
    let half = |odd: usize| -> Vec<f64> {
        (0..9)
            .map(|i| if i % 2 == odd { moved[i] } else { 0.0 })
            .collect()
    };
    let (even, odd) = (half(0), half(1));
    let rows: Vec<f64> = (0..9).flat_map(|i| [y[i], even[i], odd[i]]).collect();
    let m = fit_low_level_regression_model(&rows, 9, 3).expect("a fit");
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let slopes = [&even, &odd].map(|x| dot(&y, x) / dot(x, x));
    assert_close(m.parameters(), slopes, "no intercept");
    let ssr = dot(&y, &y) - dot(&y, &even) * slopes[0] - dot(&y, &odd) * slopes[1];
    assert!((m.ssr() / ssr - 1.0).abs() < 1e-13);
    for (se, x) in m.se().iter().zip([&even, &odd]) {
        assert!((se / (ssr / 7.0 / dot(x, x)).sqrt() - 1.0).abs() < 1e-13);
    }
}

/// Whole numbers below `limit` that look random (a linear congruential generator, Lehmer 1951).
fn random(seed: u64, limit: u64) -> impl Iterator<Item = f64> {
    let next = |v: &u64| Some(v * 48_271 % 2_147_483_647);
    let long = std::iter::successors(Some(seed), next);
    #[expect(clippy::cast_precision_loss)]
    long.skip(1)
        .step_by(2)
        .zip(std::iter::successors(Some(seed + 1), next).skip(1))
        .map(move |(a, b)| ((a << 31 | b) % limit) as f64)
}

fn column(rows: usize, seed: u64, bits: u32) -> Vec<f64> {
    random(seed, 1 << bits).take(rows).collect()
}

/// `parameters` by the intercept and the columns, all of them and the result whole numbers below 2^53.
fn plane(x: &[Vec<f64>], parameters: &[f64]) -> Vec<f64> {
    let term = |i: usize| {
        x.iter()
            .zip(&parameters[1..])
            .map(move |(x, p)| p * x[i])
            .sum::<f64>()
    };
    (0..x[0].len()).map(|i| parameters[0] + term(i)).collect()
}

/// Regressors that differ from each other only in their last digits, or that are far from zero, or both. The regressand
/// is an exact combination of them, so that the parameters are known and nothing is left over.
#[test]
fn nearly_dependent_regressors() {
    for seed in 1..40 {
        let small = |k: u64| column(9, 100 * k + seed, 6);
        let sum = |a: &[f64], factor: f64, b: &[f64]| -> Vec<f64> {
            a.iter().zip(b).map(|(a, b)| a * factor + b).collect()
        };
        // The second is 2^14 times the first, and a little.
        let wide = column(9, seed, 30);
        let steep = vec![wide.clone(), sum(&wide, 16_384.0, &small(1))];
        // The two differ by a part in 10^13 or less.
        let wide = column(9, seed, 50);
        let close = vec![wide.clone(), sum(&wide, 1.0, &small(2))];
        // Three columns with digits at the end of 1e15.
        let far: Vec<Vec<f64>> = (3..6)
            .map(|k| small(k).iter().map(|v| v + 1e15).collect())
            .collect();
        for (x, parameters) in [
            (&steep, vec![7.0, 3.0, -2.0]),
            (&steep, vec![7.0, 0.0, -2.0]),
            (&steep, vec![7.0, 2.0, 0.0]),
            (&close, vec![3.0, 2.0, -1.0]),
            (&close, vec![3.0, 0.0, -1.0]),
            (&close, vec![3.0, 1.0, 0.0]),
            (&close, vec![0.0, -1.0, 1.0]),
            (&far, vec![5.0, 3.0, -2.0, -1.0]),
            (&far, vec![0.0, 3.0, -2.0, -1.0]),
            (&far, vec![1.0, 0.0, 1.0, -1.0]),
        ] {
            let m = fit(&plane(x, &parameters), x).expect("a fit");
            assert_eq!(m.parameters(), parameters, "{seed}");
            assert!(m.residuals().iter().all(|r| *r == 0.0) && m.ssr() == 0.0);
            let p: Vec<f64> = parameters
                .iter()
                .map(|p| if *p == 0.0 { 1.0 } else { 0.0 })
                .collect();
            assert_eq!(m.p_values(), p, "{seed}");
        }
    }
}

/// What rounding leaves of the residuals grows with the number of points.
#[test]
fn many_points_on_a_plane() {
    for seed in 1..5 {
        let x: Vec<Vec<f64>> = (0..3).map(|k| column(3_000, 10 * seed + k, 20)).collect();
        let m = fit(&plane(&x, &[4.0, 3.0, -7.0, 11.0]), &x).expect("a fit");
        assert_eq!(m.parameters(), [4.0, 3.0, -7.0, 11.0]);
        assert!(m.ssr() == 0.0, "{}", m.ssr());
    }
}

/// The same regressor twice, in units so large that the intercept weighs far more than the slopes in the sum of the
/// squares of the parameters: the intercept is that of the fit to one of them.
#[test]
fn the_same_regressor_twice_far_from_zero() {
    for (offset, unit) in [(1e3, 40), (1e10, 40), (1e12, 30), (-1e10, 60)] {
        let (y, x) = sample(12, 1, 3);
        let x: Vec<f64> = x[0]
            .iter()
            .map(|v| (v + offset) * 2f64.powi(unit))
            .collect();
        let one = fit(&y, std::slice::from_ref(&x)).expect("a fit");
        let two = fit(&y, &[x.clone(), x]).expect("a fit");
        let half = one.parameters()[1] / 2.0;
        assert_close(two.parameters(), [one.parameters()[0], half, half], "twice");
    }
}
