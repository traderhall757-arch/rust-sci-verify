//! `Trapezoid` and `Simpson` of gauss-quad 0.3.2 with the fix in `fixes/gauss-quad/` applied, so the harness can verify them
//! before they are offered upstream. Root cause and evidence: `findings/107-gauss-quad-simpson-summation.md`.
//!
//! The patch keeps the rounding errors of the sums, which add up in a long sum of nearly equal values, and takes values near
//! the largest double in a smaller unit, so that only the result can overflow. It does the same for `Midpoint` and for the
//! parallel versions, `par_integrate`, which are not copied here.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from gauss-quad 0.3.2 (<https://github.com/domidre/gauss-quad>, the crates.io source) after applying the patch.
//! gauss-quad is licensed MIT or Apache-2.0 (`LICENSE-MIT-gauss-quad`, and the repository's `LICENSE-APACHE`). The patch
//! itself is written here; the sum is that of T. Ogita, S. M. Rump and S. Oishi (SIAM J. Sci. Comput. 26 (2005) 1955-1988).
//!
//! **Verified accuracy** (`reports/gauss-quad-fix-0.1.0.md`): every point, worst error 1e-15 for samples. Off the grid:
//! finding 107, "Fix".
//!
//! The copies keep upstream formatting, hence the `rustfmt::skip`.
#![allow(clippy::float_cmp)]

mod summation;

use core::num::NonZeroU32;
use summation::CompensatedSum;

/// A trapezoid rule.
///
/// This rule does not allocate anything on the heap.
///
/// # Example
///
/// ```
/// use gauss_quad_fix::Trapezoid;
///
/// // initialize a trapezoid rule with 1000 grid points.
/// let rule = Trapezoid::new(1000.try_into().unwrap());
///
/// // numerically integrate a function from -1.0 to 1.0 using the rule.
/// let integral = rule.integrate(-1.0, 1.0, |x| x * x - 1.0);
///
/// assert!((integral - (-4.0 / 3.0)).abs() < 1e-5);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Trapezoid {
    degree: NonZeroU32,
}

impl Trapezoid {
    /// Create a new instance of the Trapezoid rule with the given degree.
    pub const fn new(degree: NonZeroU32) -> Self {
        Self { degree }
    }

    /// Integrate a function using the trapezoidal rule.
    ///
    /// # Example
    ///
    /// ```
    /// use gauss_quad_fix::Trapezoid;
    ///
    /// let rule = Trapezoid::new(1000.try_into().unwrap());
    ///
    /// assert!((rule.integrate(1.0, 2.0, |x| x * x) - (7.0 / 3.0)).abs() < 1e-6);
    /// ```
    #[rustfmt::skip]
    pub fn integrate<F>(&self, a: f64, b: f64, mut integrand: F) -> f64
    where
        F: FnMut(f64) -> f64,
    {
        let degree = self.degree.get();
        let delta_x = (b - a) / f64::from(degree);
        let edge_points = [integrand(a) / 2.0, integrand(b) / 2.0];
        let sum: CompensatedSum = edge_points
            .into_iter()
            .chain((1..degree).map(|x| integrand(a + f64::from(x) * delta_x)))
            .sum();
        sum.times(delta_x)
    }
}

/// A Simpson's rule.
///
/// ```
/// # use gauss_quad_fix::Simpson;
/// // initialize a Simpson rule with 100 subintervals
/// let quad: Simpson = Simpson::new(100.try_into().unwrap());
///
/// // numerically integrate a function from -1.0 to 1.0 using the Simpson rule
/// let approx = quad.integrate(-1.0, 1.0, |x| x * x);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Simpson {
    degree: NonZeroU32,
}

impl Simpson {
    /// Initialize a new Simpson rule with `degree` being the number of intervals.
    pub const fn new(degree: NonZeroU32) -> Self {
        Self { degree }
    }

    /// Integrate over the domain [a, b].
    #[rustfmt::skip]
    pub fn integrate<F>(&self, a: f64, b: f64, mut integrand: F) -> f64
    where
        F: FnMut(f64) -> f64,
    {
        let degree = self.degree.get();
        let n = f64::from(degree);

        let h = (b - a) / n;

        // The interval edges but the first and last, and the midpoints f( (x_{k-1} + x_k)/2 ). The
        // weights 1, 2 and 4 are divided by 4, so that no value overflows.
        let edges = (1..degree).map(|node| (0.5, a + f64::from(node) * h));
        let midpoints = (1..=degree).map(|node| (1.0, a + (2.0 * f64::from(node) - 1.0) * h / 2.0));
        let sum: CompensatedSum = [(0.25, a), (0.25, b)]
            .into_iter()
            .chain(edges)
            .chain(midpoints)
            .map(|(weight, x)| weight * integrand(x))
            .sum();

        sum.times(2.0 * h / 3.0)
    }
}
