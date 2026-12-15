//! Points where spec_math is known to be wrong, one list per finding and dataset.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. The
//! lists were produced from the harness output for the pinned version;
//! the findings files explain them.

/// `fresnel` on `fresnel_s_large` and `fresnel_c_large` (the same 32 points):
/// NaN for |x| above sqrt(DBL_MAX / pi) = 7.56e153, finding 149.
pub(crate) const FRESNEL_LARGE: &[&[f64]] = &[
    &[-1.7976931348623157e308],
    &[-3.141592653589793e300],
    &[-1e300],
    &[-3.141592653589793e275],
    &[-1e275],
    &[-3.141592653589793e250],
    &[-1e250],
    &[-3.1415926535897926e225],
    &[-1e225],
    &[-3.141592653589793e200],
    &[-1e200],
    &[-3.141592653589793e175],
    &[-1e175],
    &[-1.3407807929942597e154],
    &[-1.3407807929942596e154],
    &[-1.3407807929942594e154],
    &[1.3407807929942594e154],
    &[1.3407807929942596e154],
    &[1.3407807929942597e154],
    &[1e175],
    &[3.141592653589793e175],
    &[1e200],
    &[3.141592653589793e200],
    &[1e225],
    &[3.1415926535897926e225],
    &[1e250],
    &[3.141592653589793e250],
    &[1e275],
    &[3.141592653589793e275],
    &[1e300],
    &[3.141592653589793e300],
    &[1.7976931348623157e308],
];
