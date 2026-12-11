//! Paths of `puruspe_fix::betai` for small b below the mean that the
//! reference grids do not reach (the `betai_small_b` part of the patch in
//! `fixes/puruspe/`).
//!
//! The values below are mpmath values (50 digits, through the reference
//! generator's `_mp_betainc_cf`) rounded to doubles, checked with the
//! betainc dataset's tolerance. Both points come from the random checks
//! described in `findings/001-puruspe-betai.md`.

/// The betainc dataset's tolerance.
const TOL: f64 = 1e-12;

fn rel_error(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

#[test]
fn betai_small_b_sum_alone_when_bgrat_fails() {
    // Here a is far above b and x lies below the mean, where bgrat's H
    // underflows, so the BUP sum carries the whole result. The continued
    // fraction, the fallback, loses about 1e-10 at this point.
    let (a, b, x, want) = (
        44_526_851.149_986_95,
        1_939.227_055_919_986,
        0.999_953_953_607_376_6,
        0.006_473_248_052_015_128,
    );
    let got = puruspe_fix::betai(a, b, x);
    assert!(
        rel_error(got, want) <= TOL,
        "betai({a}, {b}, {x}) = {got}, want {want}"
    );
}

#[test]
fn betai_small_b_tiny_sum_falls_back() {
    // Here the BUP sum is below 1e-290, so a failed bgrat must not be
    // replaced by the sum alone; betai then falls back to the continued
    // fraction, which is accurate near the bottom of the double range.
    let (a, b, x, want) = (
        1_263.422_130_304_799,
        3.647_865_557_021_197,
        0.565_241_620_820_686_1,
        4.271_822_500_476_869e-307,
    );
    let got = puruspe_fix::betai(a, b, x);
    assert!(
        rel_error(got, want) <= TOL,
        "betai({a}, {b}, {x}) = {got}, want {want}"
    );
}
