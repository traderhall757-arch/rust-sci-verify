//! Glue, not copied: statrs's crate-private `prec::relative_eq!` macro, which
//! the copied `chisquare` calls, with statrs's default tolerances.

/// `approx::relative_eq!` with statrs's `DEFAULT_EPS` and
/// `DEFAULT_RELATIVE_ACC`, as `statrs::prec::relative_eq!` is.
macro_rules! relative_eq {
    ($a:expr, $b:expr) => {
        approx::relative_eq!(
            $a,
            $b,
            epsilon = statrs::prec::DEFAULT_EPS,
            max_relative = statrs::prec::DEFAULT_RELATIVE_ACC
        )
    };
}
pub(crate) use relative_eq;
