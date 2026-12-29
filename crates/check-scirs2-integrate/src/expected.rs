//! Points where scirs2-integrate is known to be wrong, one list per finding and dataset.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. A point is
//! its inputs in the header's order: the integrand's code and its parameters p
//! and q, then the limits.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// `quad` on `quad`: an error where f is infinite at 0, and 2 instead of 1 for the
/// wave with 20 whole periods.
pub(crate) const QUAD: &[&[f64]] = &[
    // power
    &[0.0, -0.1, 0.0, 0.0, 1.0],
    &[0.0, -0.25, 0.0, 0.0, 1.0],
    &[0.0, -0.5, 0.0, 0.0, 1.0],
    &[0.0, -0.75, 0.0, 0.0, 1.0],
    &[0.0, -0.9, 0.0, 0.0, 1.0],
    // log
    &[1.0, 0.0, 0.0, 0.0, 1.0],
    // wave
    &[3.0, 125.66370614359172, 0.0, 0.0, 1.0],
];

/// `quad_vec` on `quad`: everything that the first subdivisions do not resolve.
pub(crate) const QUAD_VEC: &[&[f64]] = &[
    // power
    &[0.0, 0.25, 0.0, 0.0, 1.0],
    &[0.0, 0.5, 0.0, 0.0, 1.0],
    &[0.0, 1.5, 0.0, 0.0, 1.0],
    &[0.0, -0.1, 0.0, 0.0, 1.0],
    &[0.0, -0.25, 0.0, 0.0, 1.0],
    &[0.0, -0.5, 0.0, 0.0, 1.0],
    &[0.0, -0.75, 0.0, 0.0, 1.0],
    &[0.0, -0.9, 0.0, 0.0, 1.0],
    &[0.0, -1.0, 0.0, 1.0, 100.0],
    &[0.0, -1.0, 0.0, 0.0001, 1.0],
    &[0.0, -2.0, 0.0, 1.0, 100.0],
    &[0.0, -2.0, 0.0, 1.0, 10000.0],
    // log
    &[1.0, 0.0, 0.0, 0.0, 1.0],
    // exp
    &[2.0, -1.0, 0.0, 0.0, 1000.0],
    // wave
    &[3.0, 100.0, 0.0, 0.0, 1.0],
    &[3.0, 200.0, 0.0, 0.0, 1.0],
    &[3.0, 300.0, 0.0, 0.0, 1.0],
    &[3.0, 100.53096491487338, 0.0, 0.0, 1.0],
    &[3.0, 125.66370614359172, 0.0, 0.0, 1.0],
    &[3.0, 201.06192982974676, 0.0, 0.0, 1.0],
    &[3.0, 314.1592653589793, 0.0, 0.0, 1.0],
    &[3.0, 10.0, 0.0, 0.0, 10.0],
    // lorentz
    &[4.0, 0.1, 0.0, -1.0, 1.0],
    &[4.0, 0.03, 0.0, -1.0, 1.0],
    &[4.0, 0.01, 0.0, -1.0, 1.0],
    &[4.0, 0.001, 0.0, -1.0, 1.0],
    &[4.0, 0.0001, 0.0, -1.0, 1.0],
    &[4.0, 1e-06, 0.0, -1.0, 1.0],
    &[4.0, 0.1, 0.3, 0.0, 1.0],
    &[4.0, 0.03, 0.3, 0.0, 1.0],
    &[4.0, 0.01, 0.3, 0.0, 1.0],
    &[4.0, 0.001, 0.3, 0.0, 1.0],
    &[4.0, 0.0001, 0.3, 0.0, 1.0],
    &[4.0, 1.0, 0.0, 0.0, 100.0],
    &[4.0, 1.0, 0.0, 0.0, 1000.0],
    // gauss
    &[5.0, 0.03, 0.5, 0.0, 1.0],
    &[5.0, 0.03, 0.3, 0.0, 1.0],
    &[5.0, 1.0, 0.0, -10.0, 10.0],
    &[5.0, 1.0, 0.0, -20.0, 20.0],
    // kink
    &[6.0, 0.0, 0.3, 0.0, 1.0],
    &[6.0, 0.0, 0.3333333333333333, 0.0, 1.0],
    &[6.0, 0.0, 0.0, -1.0, 2.0],
    // step
    &[7.0, 0.0, 0.3, 0.0, 1.0],
    &[7.0, 0.0, 0.3333333333333333, 0.0, 1.0],
    // circle
    &[8.0, 0.0, 0.0, -1.0, 1.0],
    &[8.0, 0.0, 0.0, 0.0, 1.0],
];

/// `tanhsinh` on `quad`: ranges whose ends matter, narrow peaks, kinks and steps.
pub(crate) const TANHSINH: &[&[f64]] = &[
    // power
    &[0.0, -0.25, 0.0, 0.0, 1.0],
    &[0.0, -0.5, 0.0, 0.0, 1.0],
    &[0.0, -0.75, 0.0, 0.0, 1.0],
    &[0.0, -0.9, 0.0, 0.0, 1.0],
    &[0.0, -1.0, 0.0, 0.0001, 1.0],
    &[0.0, -2.0, 0.0, 1.0, 100.0],
    &[0.0, -2.0, 0.0, 1.0, 10000.0],
    // log
    &[1.0, 0.0, 0.0, 0.0, 1.0],
    // exp
    &[2.0, -1.0, 0.0, 0.0, 100.0],
    &[2.0, -1.0, 0.0, 0.0, 1000.0],
    // lorentz
    &[4.0, 0.001, 0.0, -1.0, 1.0],
    &[4.0, 0.0001, 0.0, -1.0, 1.0],
    &[4.0, 1e-06, 0.0, -1.0, 1.0],
    &[4.0, 0.001, 0.3, 0.0, 1.0],
    &[4.0, 0.0001, 0.3, 0.0, 1.0],
    &[4.0, 1.0, 0.0, 0.0, 100.0],
    &[4.0, 1.0, 0.0, 0.0, 1000.0],
    // kink
    &[6.0, 0.0, 0.5, 0.0, 1.0],
    &[6.0, 0.0, 0.3, 0.0, 1.0],
    &[6.0, 0.0, 0.3333333333333333, 0.0, 1.0],
    &[6.0, 0.0, 0.0, -1.0, 1.0],
    &[6.0, 0.0, 0.0, -1.0, 2.0],
    // step
    &[7.0, 0.0, 0.5, 0.0, 1.0],
    &[7.0, 0.0, 0.3, 0.0, 1.0],
    &[7.0, 0.0, 0.3333333333333333, 0.0, 1.0],
];

/// `tanhsinh` on `quad_inf`: the slowest tail, x^-1.5.
pub(crate) const TANHSINH_INF: &[&[f64]] = &[
    // power
    &[0.0, -1.5, 0.0, 1.0, f64::INFINITY],
];

/// `cubature` in one dimension on `quad_inf`: every point.
pub(crate) const CUBATURE_INF: &[&[f64]] = &[
    // exp
    &[2.0, -1.0, 0.0, 0.0, f64::INFINITY],
    &[2.0, -0.1, 0.0, 0.0, f64::INFINITY],
    &[2.0, -5.0, 0.0, 0.0, f64::INFINITY],
    &[2.0, 1.0, 0.0, f64::NEG_INFINITY, 0.0],
    &[2.0, 1.0, 0.0, f64::NEG_INFINITY, 1.0],
    // power
    &[0.0, -1.5, 0.0, 1.0, f64::INFINITY],
    &[0.0, -2.0, 0.0, 1.0, f64::INFINITY],
    &[0.0, -4.0, 0.0, 1.0, f64::INFINITY],
    // lorentz
    &[4.0, 0.1, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[4.0, 1.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[4.0, 10.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[4.0, 1.0, 3.0, f64::NEG_INFINITY, f64::INFINITY],
    &[4.0, 0.1, 0.0, 0.0, f64::INFINITY],
    &[4.0, 1.0, 0.0, 0.0, f64::INFINITY],
    &[4.0, 10.0, 0.0, 0.0, f64::INFINITY],
    // gauss
    &[5.0, 0.1, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 1.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 10.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 1.0, 3.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 1.0, 10.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 1.0, 0.0, 0.0, f64::INFINITY],
    &[5.0, 1.0, 3.0, 0.0, f64::INFINITY],
    &[5.0, 1.0, 0.0, f64::NEG_INFINITY, 3.0],
    &[5.0, 1.0, 3.0, f64::NEG_INFINITY, 3.0],
];

/// `nquad` on `dblquad`: everything that 7 x 7 samples do not resolve.
pub(crate) const NQUAD: &[&[f64]] = &[
    // power
    &[0.0, 0.5, 0.5, 0.0, 1.0, 0.0, 1.0],
    &[0.0, 1.5, 1.0, 0.0, 1.0, 0.0, 1.0],
    &[0.0, -0.5, 0.0, 0.0, 1.0, 0.0, 1.0],
    &[0.0, -0.5, -0.5, 0.0, 1.0, 0.0, 1.0],
    // exp
    &[1.0, -1.0, 0.0, 0.0, 5.0, 0.0, 5.0],
    // wave
    &[2.0, 8.0, 8.0, 0.0, 1.0, 0.0, 1.0],
    &[2.0, 20.0, 10.0, 0.0, 1.0, 0.0, 1.0],
    &[2.0, 50.0, 50.0, 0.0, 1.0, 0.0, 1.0],
    // gauss
    &[3.0, 0.5, 0.5, 0.0, 1.0, 0.0, 1.0],
    &[3.0, 0.3, 0.5, 0.0, 1.0, 0.0, 1.0],
    &[3.0, 0.1, 0.5, 0.0, 1.0, 0.0, 1.0],
    &[3.0, 0.3, 0.3, 0.0, 1.0, 0.0, 1.0],
    &[3.0, 1.0, 0.0, -1.0, 1.0, -1.0, 1.0],
    &[3.0, 1.0, 0.0, -5.0, 5.0, -5.0, 5.0],
    // point
    &[4.0, 1.0, 0.0, -1.0, 1.0, -1.0, 1.0],
    &[4.0, 0.3, 0.0, -1.0, 1.0, -1.0, 1.0],
    &[4.0, 0.1, 0.0, -1.0, 1.0, -1.0, 1.0],
    &[4.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0],
    &[4.0, 0.1, 0.0, 0.0, 1.0, 0.0, 1.0],
    // kink
    &[5.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0],
    &[5.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0],
    // inverse
    &[6.0, 0.1, 0.0, 0.0, 1.0, 0.0, 1.0],
];

/// `trapezoid` on the dataset `trapezoid`: finding 229.
pub(crate) const TRAPEZOID: &[&[f64]] = &[
    // the sum is above the largest double: inf
    &[1e308, 1.5e308, 1.2e308, 1.0, 0.1],
    // long samples: digits lost in the plain sum
    &[0.1, 10001.0, 1.0],
    &[0.1, 100001.0, 1.0],
    &[0.1, 1000001.0, 1.0],
    &[101.3, 10001.0, 0.01],
    &[101.3, 100001.0, 0.01],
    &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 100001.0, 1.0],
    &[20.1, 20.4, 19.8, 100001.0, 1.0],
];

/// `simpson` on the dataset `simpson`: finding 229.
pub(crate) const SIMPSON: &[&[f64]] = &[
    // the sum is above the largest double: inf
    &[1e308, 1.5e308, 1.2e308, 1.0, 0.1],
    // long samples: digits lost in the plain sum
    &[0.1, 100001.0, 1.0],
    &[0.1, 1000001.0, 1.0],
    &[101.3, 100001.0, 0.01],
    &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 10001.0, 1.0],
    &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 100001.0, 1.0],
    &[20.1, 20.4, 19.8, 100001.0, 1.0],
];

/// `tanhsinh` on `quad_line`: limits from infinity down, and ripples that it takes for the bell
/// curve because they vanish at the five places where it looks.
pub(crate) const TANHSINH_LINE: &[&[f64]] = &[
    &[0.0, 1.0, f64::INFINITY, f64::NEG_INFINITY],
    &[0.0, 1.0, f64::INFINITY, 0.0],
    &[0.0, 1.0, 0.0, f64::NEG_INFINITY],
    &[1.0, PI, f64::NEG_INFINITY, f64::INFINITY],
    &[1.0, PI, f64::INFINITY, f64::NEG_INFINITY],
    &[1.0, PI, f64::INFINITY, 0.0],
    &[1.0, PI, 0.0, f64::NEG_INFINITY],
    &[-0.5, PI, f64::NEG_INFINITY, f64::INFINITY],
    &[-0.5, PI, f64::INFINITY, f64::NEG_INFINITY],
    &[-0.5, PI, f64::INFINITY, 0.0],
    &[-0.5, PI, 0.0, f64::NEG_INFINITY],
    &[1.0, 1.0, f64::INFINITY, f64::NEG_INFINITY],
    &[1.0, 1.0, f64::INFINITY, 0.0],
    &[1.0, 1.0, 0.0, f64::NEG_INFINITY],
    &[1.0, FRAC_PI_2, f64::INFINITY, f64::NEG_INFINITY],
    &[1.0, FRAC_PI_2, f64::INFINITY, 0.0],
    &[1.0, FRAC_PI_2, 0.0, f64::NEG_INFINITY],
    &[1.0, TAU, f64::NEG_INFINITY, f64::INFINITY],
    &[1.0, TAU, f64::INFINITY, f64::NEG_INFINITY],
    &[1.0, TAU, f64::INFINITY, 0.0],
    &[1.0, TAU, 0.0, f64::NEG_INFINITY],
];

/// `tanhsinh` with `log` on `quad_log`: every integral over the whole line.
pub(crate) const TANHSINH_LOG_LINE: &[&[f64]] = &[
    &[4.0, 1.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[4.0, 0.1, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[4.0, 10.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[4.0, 1.0, 3.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 1.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 0.1, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 10.0, 0.0, f64::NEG_INFINITY, f64::INFINITY],
    &[5.0, 1.0, 3.0, f64::NEG_INFINITY, f64::INFINITY],
];

/// `tanhsinh` with `log` on `quad_log`: the strips at the ends of the range that finding 227 is about.
pub(crate) const TANHSINH_LOG_ENDS: &[&[f64]] = &[
    &[0.0, -0.5, 0.0, 0.0, 1.0],
    &[0.0, 300.0, 0.0, 0.0, 1.0],
    &[2.0, -1000.0, 0.0, 0.0, 1.0],
];
