//! Glue, not copied: statrs's crate-private macros `prec::relative_eq!`, which
//! the copied `chisquare` calls, with statrs's default tolerances, and
//! `prec::abs_diff_eq!`, which the copied `Dirichlet` calls.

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

/// `approx::abs_diff_eq!`, as `statrs::prec::abs_diff_eq!` is with an `epsilon`.
macro_rules! abs_diff_eq {
    ($a:expr, $b:expr, epsilon = $epsilon:expr) => {
        approx::abs_diff_eq!($a, $b, epsilon = $epsilon)
    };
}
pub(crate) use abs_diff_eq;
