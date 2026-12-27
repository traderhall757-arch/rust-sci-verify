//! The densities, moments and modes of patch section 17 off the reference grids: values from mpmath
//! (the reference generator's functions, 60 digits) on both sides of every change of method, and
//! the ends of the supports.

#![expect(clippy::float_cmp, reason = "these results are exact")]

use std::f64::consts::LN_2;

use statrs::distribution::{Continuous, Discrete as _};
use statrs::statistics::{Distribution as _, Mode as _, VarianceN as _};
use statrs_fix::distribution::{
    Cauchy, Dirichlet, DiscreteCDF as _, DiscreteUniform, Gumbel, Hypergeometric, Laplace, Levy,
    NegativeBinomial, Pareto, Triangular, Uniform, Weibull,
};

use crate::watchdog::Watchdog;

const INF: f64 = f64::INFINITY;

/// Within `tolerance` of `want`, relative to it; infinities and zeros exactly.
#[track_caller]
fn assert_near(got: f64, want: f64, tolerance: f64, what: &str) {
    let near = if want == 0.0 || want.is_infinite() {
        got == want
    } else {
        // Subnormal numbers keep the spacing of the smallest normal ones.
        (got - want).abs() <= tolerance * want.abs().max(f64::MIN_POSITIVE)
    };
    assert!(near, "{what}: {got:e}, want {want:e}");
}

/// `pdf` and `ln_pdf` at the last number of each point; the others are the parameters.
#[track_caller]
fn assert_densities<const N: usize, D: Continuous<f64, f64> + std::fmt::Debug>(
    table: &[([f64; N], f64, f64)],
    make: impl Fn(&[f64; N]) -> D,
    (tolerance, ln_tolerance): (f64, f64),
) {
    for (p, pdf, ln_pdf) in table {
        let (d, x) = (make(p), p[N - 1]);
        // Below the smallest normal number the density comes from its logarithm.
        let tolerance = if pdf.is_subnormal() { 9e-14 } else { tolerance };
        assert_near(d.pdf(x), *pdf, tolerance, &format!("{d:?} pdf({x:e})"));
        assert_near(
            d.ln_pdf(x),
            *ln_pdf,
            ln_tolerance,
            &format!("{d:?} ln_pdf({x:e})"),
        );
    }
}

/// No density: `pdf` 0 and `ln_pdf` minus infinity.
#[track_caller]
fn assert_none(d: &impl Continuous<f64, f64>, points: &[f64]) {
    for &x in points {
        assert_eq!((d.pdf(x), d.ln_pdf(x)), (0.0, -INF), "x = {x:e}");
    }
}

/// shape, scale and x; pdf and ln pdf of the Weibull distribution.
#[rustfmt::skip]
const WEIBULL: &[([f64; 3], f64, f64)] = &[
    ([1.5, 2.0, 0.7], 0.3607190324635773, -1.0196559271096064),
    ([1.5, 2.0, 0.001], 0.016770322332296576, -4.08814448256271),
    ([0.5, 2.0, 1e-300], 3.5355339059327374e+149, 344.34804317826695),
    ([0.5, 2.0, 1e-310], 3.535533905932743e+154, 355.8609686432372),
    ([0.5, 1e-200, 1e-300], 5e+249, 574.9531260679515),
    ([0.001, 2.0, 1e-200], 3.3563523612324643e+196, 452.51753300433415),
    ([3.0, 2.0, 1e-120], 3.75e-241, -553.6012515715827),
    ([3.0, 2.0, 1e-90], 3.75e-181, -415.44614599193994),
    ([300.0, 0.001, 0.001001], 104896.75654648873, 11.560731874425807),
    ([300.0, 20.0, 19.0], 3.2767940795995756e-06, -12.628645028305733),
    ([300.0, 20.0, 20.47], 0.0, -1052.908297771193),
    ([1.5, 2.0, 164.0], 2.2e-322, -740.6259037760879),
    ([1.5, 2.0, 150.0], 5.370953054361733e-282, -647.6479908540126),
    ([1.5, 2.0, 200.0], 0.0, -997.9850969794577),
    ([1.5, 2.0, 500.0], 0.0, -3950.374026823995),
    ([2.0, 1e+200, 3e+200], 7.404588245200773e-204, -467.7252591295811),
    ([2.0, 1e-200, 3e-200], 7.404588245200773e+196, 453.3087780680372),
    ([100000.0, 1.0, 1.00001], 17937.38260600887, 9.794642227867815),
    ([100000.0, 1.0, 0.995], 2.042920619268183e-213, -489.73624434763485),
    ([0.001, 1e-300, 1e+300], 7.430918980800158e-305, -700.2828038269344),
    ([0.01, 1e+300, 5.0], 2.030384806807207e-06, -13.107285222871255),
    ([700.0, 1e-250, 1.001e-250], 1.8804524168858207e+252, 580.8829558296701),
    ([1e+200, 1.0, 1.0], 3.678794411714423e+199, 459.51701859880916),
    ([2.0, 3.0, 1e+308], 0.0, -INF),
    ([1.5, 2.0, 1e-210], 5.303300858899106e-106, -242.40569042710655),
    ([0.7, 1e+160, 1e-160], 7.000000000000229e-65, -147.72212089555762),
    ([300.0, 1e-100, 1.0222e-100], 1.4341291662750461e-210, -483.1823117165177),
    ([2.0, 1e-307, 1e-306], 7.440151952041497e+264, 609.889355822726),
    ([300.0, 0.001, 10000000000.0], 0.0, -INF),
];

/// shape, scale and x; pdf and ln pdf of the Pareto distribution.
#[rustfmt::skip]
const PARETO: &[([f64; 3], f64, f64)] = &[
    ([4.0, 1.0, 1.5], 0.5267489711934157, -0.6410311794209312),
    ([4.0, 1.0, 50.0], 1.28e-08, -18.17382066602084),
    ([400.0, 10.0, 10.0], 40.0, 3.6888794541139363),
    ([400.0, 10.0, 10.5], 1.273946131297486e-07, -15.875976377828296),
    ([400.0, 10.0, 60.0], 3.6593890776726e-311, -714.8066677063362),
    ([400.0, 0.001, 0.0011], 1.0083080695311032e-11, -25.320162275444165),
    ([4.0, 1e-100, 3e-100], 1.646090534979424e+98, 226.1517422171839),
    ([4.0, 1e+100, 3e+100], 1.6460905349794245e-102, -234.36527638162522),
    ([2.5, 1e-130, 1.0], 0.0, -747.4238644911907),
    ([100.0, 10.0, 10000.0], 1e-302, -695.3806980842018),
    ([100.0, 10.0, 12000.0], 1.0062227893678e-310, -713.7951753203912),
    ([100.0, 10.0, 100000.0], 0.0, -927.9417924766004),
    ([3.0, 1e-200, 1e+200], 0.0, -3222.520517902996),
    ([3.0, 1e+200, 2e+200], 1.875e-201, -462.1909950323808),
    ([0.01, 1e-300, 1e+300], 1e-308, -709.1962086421661),
    ([1e+200, 1.0, 1.0], 1e+200, 460.51701859880916),
    ([100000.0, 3.0, 3.0001], 1189.1595362331557, 7.08100206450498),
    ([0.5, 1e-310, 1e-300], 4.999999999999992e+294, 678.5694552526835),
];

/// location, scale and x; pdf and ln pdf of the Gumbel distribution.
#[rustfmt::skip]
const GUMBEL: &[([f64; 3], f64, f64)] = &[
    ([0.0, 1.0, 0.3], 0.35316559631200717, -1.0408182206817178),
    ([1.5, 0.1, 1.45], 3.170419210779421, 1.1538638222939173),
    ([1.5, 0.1, 0.9], 2.5053478702011214e-172, -395.12620839974085),
    ([1.5, 0.1, 0.85], 9.027618899817879e-286, -656.3390479513677),
    ([1.5, 0.1, -0.5], 0.0, -485165173.1072047),
    ([0.0, 1.0, -6.4], 2.5206106998545384e-259, -595.4450378720823),
    ([0.0, 1.0, -6.7], 0.0, -805.7058251675433),
    ([0.0, 1.0, -300.0], 0.0, -1.9424263952412558e+130),
    ([0.0, 1.0, -800.0], 0.0, -INF),
    ([0.0, 1.0, 700.0], 9.85967654375977e-305, -700.0),
    ([0.0, 1.0, 720.0], 2.0322308024e-313, -720.0),
    ([0.0, 1.0, 760.0], 0.0, -760.0),
    ([100.0, 8.0, 6020.0], 5.4e-323, -742.0794415416798),
    ([1e+160, 1e+155, 1.0001e+160], 4.539786865536094e-160, -366.9007348140132),
    ([0.0, 1e-310, 1e-310], INF, 712.4334993869827),
    ([0.1, 0.001, 0.12], 2.061153618190225e-06, -13.092244723079006),
    ([1e+308, 1e+300, -1e+308], 0.0, -INF),
    ([-1e+308, 1e+300, 1e+308], 0.0, -200000690.7755279),
];

/// location, scale and x; pdf and ln pdf of the Laplace distribution.
#[rustfmt::skip]
const LAPLACE: &[([f64; 3], f64, f64)] = &[
    ([0.0, 1.0, 0.3], 0.37040911034085894, -0.9931471805599453),
    ([1.5, 0.1, 1.45], 3.0326532985631656, 1.1094379124340998),
    ([1.5, 0.1, 76.0], 1.5e-323, -743.3905620875659),
    ([1.5, 0.1, -74.0], 0.0, -753.3905620875659),
    ([0.0, 1.0, -720.0], 1.01611540123e-313, -720.6931471805599),
    ([0.0, 1.0, 800.0], 0.0, -800.6931471805599),
    ([0.0, 1.0, -10000000000.0], 0.0, -10000000000.693148),
    ([0.1, 0.001, 0.12], 1.0305768112192896e-06, -13.785391901577798),
    ([0.1, 0.001, -0.23], 2.4087458324715168e-141, -323.78539190157784),
    ([1e+160, 1e+155, 1.0001e+160], 2.269996488109797e-160, -367.5938365946434),
    ([0.0, 1e-310, 0.0], INF, 713.1082316475943),
    ([0.0, 1e-310, 1e-310], INF, 712.1082316475943),
    ([-1e+308, 1e+306, 1e+308], 0.0, -905.2841856367379),
];

/// location, scale and x; pdf and ln pdf of the Cauchy distribution.
#[rustfmt::skip]
const CAUCHY: &[([f64; 3], f64, f64)] = &[
    ([0.0, 1.0, 0.3], 0.2920274185172391, -1.2309075820904525),
    ([1.5, 0.1, 1.45], 2.546479089470324, 0.9347116558304354),
    ([0.0, 1.0, 1e+150], 3.183098861837907e-301, -691.9202577840631),
    ([0.0, 1.0, 1e+153], 3.1830988618379065e-307, -705.7357683420274),
    ([0.0, 1.0, 1e+155], 3.183098861838e-311, -714.9461087140036),
    ([0.0, 1.0, 1e+161], 3e-323, -742.5771298299321),
    ([0.0, 1.0, -1e+170], 0.0, -784.0236615038249),
    ([1e+160, 1e+155, 1.0001e+160], 3.1515830315187084e-158, -362.660539816769),
    ([0.0, 1e+200, 1e+150], 3.1830988618379067e-201, -461.6617484846585),
    ([0.0, 1e-200, 1e-150], 3.1830988618379064e+99, 229.11377941355516),
    ([0.0, 1e-200, 1e-10], 3.1830988618379066e-181, -415.6100466247776),
    ([0.0, 1e-200, 1e-201], 3.15158303152268e+199, 459.36233838210654),
    ([0.0, 1e-310, 0.0], INF, 712.6566489423047),
    ([0.0, 1e+308, 0.0], 3.183098861837906e-309, -710.3409385280155),
    ([-1e+308, 1e+308, 1e+308], 6.36619772367583e-310, -711.9503764404495),
    ([-1e+308, 1.0, 1e+308], 0.0, -1420.9234415313015),
];

/// location, scale and x; pdf and ln pdf of the Levy distribution.
#[rustfmt::skip]
const LEVY: &[([f64; 3], f64, f64)] = &[
    ([0.0, 1.0, 0.3], 0.4585683187940245, -0.7796459933824355),
    ([0.0, 1.0, 0.001], 8.988125218733328e-214, -490.55730561473143),
    ([0.0, 1.0, 0.00072], 5.266488140978909e-298, -684.5089939587178),
    ([0.0, 1.0, 0.00069], 4.3300222002625e-311, -714.6383912520655),
    ([0.0, 1.0, 1e-300], 0.0, -4.9999999999999995e+299),
    ([1.5, 0.1, 1.6], 2.4197072451914314, 0.883646559789372),
    ([10000000000.0, 0.001, 10000000000.1], 0.3969502836783432, -0.9239442361662437),
    ([-10.0, 0.25, -9.9998], 2.595875661002825e-267, -613.8362959280934),
    ([0.0, 1.0, 1e+205], 1.26156626101008e-308, -708.9638546288737),
    ([0.0, 1.0, 1e+250], 0.0, -864.3883484059718),
    ([0.0, 1e+200, 1e+199], 8.500366602520346e-202, -462.98207949252276),
    ([0.0, 1e-200, 1e-201], 8.500366602520341e+198, 458.05195770509556),
    ([0.0, 1e-300, 1e+300], 0.0, -1382.469994329632),
    ([0.0, 1e+300, 1e-05], 0.0, -5e+304),
    ([-1e+308, 1e+300, 1e+308], 1.41047395533e-313, -720.3652083206869),
    ([0.1, 3.0, 0.7], 0.12204152134938738, -2.103393953221632),
    ([0.0, 1e-310, 1e-310], INF, 712.3824402949494),
    ([0.3, 1000.0, 1.1], 6.489689161937844e-271, -622.1303455667422),
    ([0.3, 1000.0, 1.05], 5.736718882166571e-289, -663.7002044517026),
    ([0.1, 3.0, 0.10213], 1.0132505522393758e-302, -695.3675345526577),
];

/// min, max, mode and x; pdf and ln pdf of the Triangular distribution.
#[rustfmt::skip]
const TRIANGULAR: &[([f64; 4], f64, f64)] = &[
    ([0.0, 5.0, 0.0, 1.0], 0.32, -1.1394342831883648),
    ([0.0, 5.0, 0.0, 0.0], 0.4, -0.9162907318741551),
    ([0.0, 5.0, 5.0, 5.0], 0.4, -0.9162907318741551),
    ([0.0, 5.0, 5.0, 1.0], 0.08, -2.5257286443082556),
    ([-1.0, 2.0, 0.5, 0.5], 0.6666666666666666, -0.4054651081081644),
    ([-1.0, 2.0, 0.5, 0.4], 0.6222222222222222, -0.4744579795951158),
    ([-1.0, 2.0, 0.5, 1.4], 0.2666666666666667, -1.3217558399823193),
    ([-1.0, 2.0, 0.5, -1.0], 0.0, -INF),
    ([-1.0, 2.0, 0.5, 2.0], 0.0, -INF),
    ([-1.0, 2.0, 0.5, 2.1], 0.0, -INF),
    ([-1.0, 2.0, 0.5, -1.1], 0.0, -INF),
    ([0.0, 1e+200, 5e+199, 1e+190], 4.000000000000001e-210, -482.1565751676297),
    ([0.0, 1e-200, 5e-201, 1e-201], 3.9999999999999995e+199, 459.60072786693496),
    ([-1e+308, 1e+308, 0.0, 5e+307], 5e-309, -709.889355822726),
    ([-1e+308, 1e+308, 5e+307, -5e+307], 3.33333333333333e-309, -710.2948209308341),
    ([-1e+308, 1e+308, 5e+307, -9.99999999999999e+307], 5e-324, -744.1425321562994),
    ([0.0, 1e+308, 1e+307, 1e-10], 0.0, -1438.4225359407187),
    ([0.0, 2e-10, 1e-10, 1e-320], 9.99988867182683e-301, -690.775539031093),
];

/// min, max and x; pdf and ln pdf of the Uniform distribution.
#[rustfmt::skip]
const UNIFORM: &[([f64; 3], f64, f64)] = &[
    ([0.0, 5.0, 1.0], 0.2, -1.6094379124341003),
    ([0.0, 5.0, 0.0], 0.2, -1.6094379124341003),
    ([0.0, 5.0, 5.0], 0.2, -1.6094379124341003),
    ([0.0, 5.0, 5.1], 0.0, -INF),
    ([0.0, 5.0, -0.1], 0.0, -INF),
    ([-1e+308, 1e+308, 3.0], 5e-309, -709.889355822726),
    ([-1.5e+308, 1.7e+308, 3.0], 3.125e-309, -710.3593594519717),
    ([0.1, 0.3, 0.2], 5.0, 1.6094379124341005),
    ([0.0, 1e-309, 0.0], INF, 711.4987937351601),
    ([-0.001, 1.0, 0.5], 0.999000999000999, -0.0009995003330835331),
    ([1e+16, 1.0000000000000002e+16, 1e+16], 0.5, -LN_2),
];

#[test]
fn densities_beyond_the_grid() {
    let _dog = Watchdog::start("densities_beyond_the_grid");
    assert_densities(
        WEIBULL,
        |p| Weibull::new(p[0], p[1]).expect("valid"),
        (9e-14, 5e-15),
    );
    assert_densities(
        PARETO,
        |p| Pareto::new(p[1], p[0]).expect("valid"),
        (9e-14, 5e-15),
    );
    assert_densities(
        GUMBEL,
        |p| Gumbel::new(p[0], p[1]).expect("valid"),
        (9e-14, 5e-15),
    );
    assert_densities(
        LAPLACE,
        |p| Laplace::new(p[0], p[1]).expect("valid"),
        (5e-16, 5e-16),
    );
    assert_densities(
        CAUCHY,
        |p| Cauchy::new(p[0], p[1]).expect("valid"),
        (5e-16, 5e-16),
    );
    assert_densities(
        LEVY,
        |p| Levy::new(p[0], p[1]).expect("valid"),
        (8e-16, 5e-16),
    );
    assert_densities(
        TRIANGULAR,
        |p| Triangular::new(p[0], p[1], p[2]).expect("valid"),
        (4e-16, 4e-16),
    );
    assert_densities(
        UNIFORM,
        |p| Uniform::new(p[0], p[1]).expect("valid"),
        (3e-16, 3e-16),
    );
}

/// The ends of the supports, no number and the infinite scales that `new` accepts.
#[test]
fn densities_at_the_ends() {
    let at_zero = |shape| {
        let d = Weibull::new(shape, 4.0).expect("valid");
        [0.0, -0.0].map(|x| (d.pdf(x), d.ln_pdf(x)))
    };
    assert_eq!(at_zero(0.5), [(INF, INF); 2]);
    assert_eq!(at_zero(1.0), [(0.25, -4f64.ln()); 2]);
    assert_eq!(at_zero(2.0), [(0.0, -INF); 2]);

    macro_rules! no_density {
        ($($d:expr => $points:expr;)*) => {$(
            let d = $d.expect("valid");
            assert_none(&d, &$points);
            assert!(d.pdf(f64::NAN).is_nan() && d.ln_pdf(f64::NAN).is_nan(), "{d:?}");
        )*};
    }
    no_density! {
        Weibull::new(0.5, 2.0) => [-INF, -1.0, INF];
        Weibull::new(1.0, INF) => [-1.0, 0.0, 5.0, INF];
        Weibull::new(INF, 2.0) => [-1.0, 0.0, 5.0, INF];
        Pareto::new(1.0, 2.0) => [-INF, 0.0, 0.9, INF];
        Gumbel::new(0.0, 2.0) => [-INF, INF];
        Gumbel::new(0.0, 1e-310) => [-INF, -8e-308, INF];
        Gumbel::new(0.0, INF) => [0.0, 5.0];
        Laplace::new(0.0, 2.0) => [-INF, INF];
        Laplace::new(0.0, INF) => [0.0, 5.0];
        Cauchy::new(0.0, 2.0) => [-INF, INF];
        Cauchy::new(0.0, INF) => [0.0, 5.0];
        Levy::new(1.0, 2.0) => [-INF, 0.0, 1.0, INF];
    }
    let bounded = Triangular::new(0.0, 5.0, 2.0).expect("valid");
    assert_none(&bounded, &[-INF, -1.0, 0.0, 5.0, 6.0, INF, f64::NAN]);
    assert_none(
        &Uniform::new(0.0, 5.0).expect("valid"),
        &[-INF, -1.0, 6.0, INF],
    );
}

/// Every entry of the covariance matrix against exact fractions, for
/// sizes from the smallest double to 1e300.
#[test]
fn dirichlet_covariance() {
    let _dog = Watchdog::start("dirichlet_covariance");
    let covariance = |alpha: &[f64]| {
        let d = Dirichlet::new(alpha.to_vec()).expect("valid");
        d.variance().expect("always given")
    };
    let cases: [(&[f64], &[f64]); 9] = [
        (
            &[10000000000.0, 1e-05],
            &[
                9.99999999899997e-26,
                -9.99999999899997e-26,
                9.99999999899997e-26,
            ],
        ),
        (
            &[1e-170, 2e-170],
            &[0.2222222222222222, -0.2222222222222222, 0.2222222222222222],
        ),
        (
            &[1.0, 2.0, 1e+103],
            &[1e-206, -2e-309, 2e-206, -1e-206, -2e-206, 3e-206],
        ),
        (
            &[1000.0, 0.001],
            &[
                9.98998003001995e-10,
                -9.98998003001995e-10,
                9.98998003001995e-10,
            ],
        ),
        (
            &[0.3, 0.5, 2.0, 7.0],
            &[
                0.0027476977185431997,
                -0.0001446156693970105,
                0.004483085751307326,
                -0.000578462677588042,
                -0.0009641044626467367,
                0.015040029617289093,
                -0.002024619371558147,
                -0.0033743656192635786,
                -0.013497462477054314,
                0.01889644746787604,
            ],
        ),
        (
            &[1e+300, 1e+300, 1e+300],
            &[
                7.407407407407407e-302,
                -3.7037037037037036e-302,
                7.407407407407407e-302,
                -3.7037037037037036e-302,
                -3.7037037037037036e-302,
                7.407407407407407e-302,
            ],
        ),
        (&[1e-300, 1.0], &[5e-301, -5e-301, 5e-301]),
        (&[5e-324, 5e-324], &[0.25, -0.25, 0.25]),
        (
            &[1e308; 4],
            &[
                4.6875e-310,
                -1.5625e-310,
                4.6875e-310,
                -1.5625e-310,
                -1.5625e-310,
                4.6875e-310,
                -1.5625e-310,
                -1.5625e-310,
                -1.5625e-310,
                4.6875e-310,
            ],
        ),
    ];
    for (alpha, lower) in cases {
        let got = covariance(alpha);
        let mut want = lower.iter();
        for i in 0..alpha.len() {
            for j in 0..=i {
                let want = *want.next().expect("one per pair");
                assert_near(got[(i, j)], want, 9e-16, &format!("{alpha:?} ({i}, {j})"));
                assert_eq!(got[(i, j)], got[(j, i)]);
            }
        }
    }
}

/// The mean, variance and mode for bounds near both ends of `i64`, and the nearest whole number
/// where the middle is none.
#[test]
fn discrete_uniform_moments() {
    let moments = |min, max| {
        let d = DiscreteUniform::new(min, max).expect("valid");
        [d.mean(), d.variance(), d.mode().map(|m| m as f64)].map(|v| v.expect("always given"))
    };
    let half = 2f64.powi(62);
    assert_eq!(moments(-3, 2), [-0.5, 5.0 * (7.0 / 12.0), -1.0]);
    assert_eq!(
        moments(i64::MIN, i64::MAX),
        [-0.5, 4.0 * half * (4.0 * half / 12.0), -1.0]
    );
    assert_eq!(
        moments(i64::MAX - 2, i64::MAX),
        [2.0 * half, 2.0 / 3.0, 2.0 * half]
    );
    assert_eq!(moments(i64::MIN, i64::MIN), [-2.0 * half, 0.0, -2.0 * half]);
    let mode = |min, max| DiscreteUniform::new(min, max).expect("valid").mode();
    assert_eq!(mode(i64::MAX - 2, i64::MAX), Some(i64::MAX - 1));
    assert_eq!(mode(i64::MAX - 1, i64::MAX), Some(i64::MAX - 1));
    assert_eq!(mode(i64::MIN, i64::MIN + 1), Some(i64::MIN));
    assert_eq!(
        mode(9_007_199_254_740_993, 9_007_199_254_740_993),
        Some(9_007_199_254_740_993)
    );
}

/// The mode is the largest whole number up to `(n + 1) (K + 1) / (N + 2)`, whose product need not
/// fit in 64 bits.
#[test]
fn hypergeometric_mode() {
    let mode = |population, successes, draws| {
        let d = Hypergeometric::new(population, successes, draws).expect("valid");
        d.mode().expect("always given")
    };
    assert_eq!(mode(50, 25, 10), 5);
    assert_eq!(
        mode(4_000_000_000, 3_000_000_000, 2_000_000_000),
        1_500_000_000
    );
    assert_eq!(
        mode(10_000_000_000, 8_000_000_000, 6_000_000_000),
        4_800_000_000
    );
    assert_eq!(mode(u64::MAX, 5, 5), 0);
    assert_eq!(mode(u64::MAX, u64::MAX, u64::MAX), u64::MAX);
    assert_eq!(mode(u64::MAX - 1, u64::MAX - 1, 7), 7);
}

/// No failure comes before no success, whatever `p` is.
#[test]
fn negative_binomial_without_successes() {
    for p in [0.0, 1e-300, 0.3, 1.0] {
        let d = NegativeBinomial::new(0.0, p).expect("valid");
        for x in [0, 1, 7, u64::MAX] {
            let here = if x == 0 { (1.0, 0.0) } else { (0.0, -INF) };
            assert_eq!((d.pmf(x), d.ln_pmf(x)), here, "p = {p}, x = {x}");
            assert_eq!((d.cdf(x), d.sf(x)), (1.0, 0.0), "p = {p}, x = {x}");
        }
        for q in [0.0, 0.5, 1.0] {
            assert_eq!(d.inverse_cdf(q), 0, "p = {p}, q = {q}");
        }
    }
}

/// The rounding errors of both quotients count: here the densities `a m^a / x^(a + 1)` are the
/// nearest doubles, by exact fractions.
#[test]
fn pareto_densities_without_the_rounding_of_the_quotients() {
    for (scale, shape, x, want) in [
        (1.0, 1.0, 5.0, 0.04),
        (0.6, 3.0, 4.9, 0.0011240630856121482),
        (1.9, 2.0, 9.8, 0.007671123426463461),
        (0.7, 2.0, 5.2, 0.0069697314519799715),
        (2.6, 4.0, 7.2, 0.009446934431573777),
        (1.5, 3.0, 6.4, 0.006034970283508299),
        (1.3, 1.0, 7.8, 0.021367521367521368),
        (2.5, 4.0, 10.6, 0.0011675908951032145),
    ] {
        let d = Pareto::new(scale, shape).expect("valid");
        assert_eq!(d.pdf(x), want, "scale {scale}, shape {shape}, x = {x}");
    }
}

/// The rounding error of the width counts in proportion to the width: here `-ln(max - min)` is
/// the nearest double.
#[test]
fn uniform_log_densities_without_the_rounding_of_the_width() {
    for (min, max, want) in [
        (-0.11, 1.37, -0.3920420877760238),
        (-0.98, 1.34, -0.8415671856782186),
        (-1.18, 1.56, -1.007957920399979),
        (-1.08, 1.39, -0.9042181506398859),
        (-0.92, 1.55, -0.9042181506398859),
    ] {
        let d = Uniform::new(min, max).expect("valid");
        assert_eq!(d.ln_pdf(1.0), want, "min {min}, max {max}");
    }
}
