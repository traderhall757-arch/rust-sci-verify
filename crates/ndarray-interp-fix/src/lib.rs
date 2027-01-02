//! `CubicSpline` of ndarray-interp 0.6.0 with the fix in `fixes/ndarray-interp/` applied, so the harness can verify it
//! before it is offered upstream. Root causes and evidence: `findings/096-ndarray-interp-cubic-spline-not-a-knot.md` and
//! `findings/230-ndarray-interp-cubic-spline-size.md`.
//!
//! The patch changes:
//! - the last equation of a spline with a not-a-knot end on the right has the right coefficient;
//! - the slopes are found for x in units of a power of two near its range, and products of steps are taken as ratios, so
//!   that no step, however small or large, overflows or underflows.
//!
//! The strategy here builds interpolators of the released `ndarray_interp::interp1d::Interp1DBuilder`.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from ndarray-interp 0.6.0 (<https://github.com/jonasBoss/ndarray-interp>, the crates.io source) after applying the
//! patch. One function is not verbatim: `interp_into` reads the private field `x` of `Interp1D`, and here asks
//! `index_point` for the first value and keeps the rest. ndarray-interp is licensed MIT (`LICENSE-MIT-ndarray-interp`).
//! The patch itself is written here from the equations in the module's own documentation.
//!
//! **Verified accuracy** (`reports/ndarray-interp-fix-0.1.0.md`): every point, worst error 1.8e-16 between the data points, 4.2e-15 outside. Off the grid: finding 096, "Fix". Limit:
//! not-a-knot ends with steps that differ by factors near 1e12, where the equations themselves lose the digits.

/// ndarray's `s!` for one range of one axis. That macro has an `unsafe` block, which this workspace forbids.
macro_rules! s {
    [$range:expr] => {
        ndarray::SliceInfo::<_, ndarray::Ix1, ndarray::Ix1>::try_from([ndarray::SliceInfoElem::from($range)])
            .expect("one range for one axis")
    };
}

// Upstream's idioms: `unimplemented!()` where the number type cannot hold 0, 1, 2 or 3, which no float does, and ndarray's
// ranges that count from the end.
#[rustfmt::skip]
#[allow(
    clippy::derivable_impls,
    clippy::reversed_empty_ranges,
    clippy::type_complexity,
    clippy::unimplemented
)]
pub mod cubic_spline;
