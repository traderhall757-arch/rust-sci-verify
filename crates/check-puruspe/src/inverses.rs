//! Paths of `puruspe_fix::invbetai` and `puruspe_fix::invgammp` that the
//! reference grids do not reach (the inverse part of the patch in
//! `fixes/puruspe/`).
//!
//! The quantiles below are mpmath values (50 digits, through the reference
//! generator's `_mp_betaincinv`) rounded to doubles, checked with the
//! betaincinv dataset's tolerance.

/// The betaincinv dataset's tolerance.
const TOL: f64 = 2e-13;

fn rel_error(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

#[test]
fn invbetai_upper_tail_below_the_mean() {
    // For p >= 1/2 the solver matches 1 - I, which for a, b > 3000 within 5
    // standard deviations of the mean comes from the quadrature. For a < b
    // the median lies below the mean, so at p = 1/2 the iterates evaluate
    // 1 - I at x below the mean: the quadrature's second branch. On the grid
    // only a = b = 1e4 are above 3000, where median and mean coincide.
    for (p, a, b, want) in [
        (0.5, 5000f64, 1e4, 0.333_325_925_743_034_4),
        (0.5, 4000f64, 2e4, 0.166_657_407_326_262_27),
    ] {
        let got = puruspe_fix::invbetai(p, a, b);
        assert!(
            rel_error(got, want) <= TOL,
            "invbetai({p}, {a}, {b}) = {got}, want {want}"
        );
    }
}

#[test]
#[should_panic(expected = "Bad a or b in routine invbetai")]
fn invbetai_rejects_a_zero() {
    puruspe_fix::invbetai(0.5, 0f64, 1f64);
}

#[test]
#[should_panic(expected = "Bad a or b in routine invbetai")]
fn invbetai_rejects_b_zero() {
    puruspe_fix::invbetai(0.5, 1f64, 0f64);
}

#[test]
#[should_panic(expected = "a must be positive in invgammp")]
fn invgammp_rejects_a_zero() {
    puruspe_fix::invgammp(0.5, 0f64);
}
