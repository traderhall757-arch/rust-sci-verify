//! `quad::adaptive_simpson`, `trapezoid` and `simpson` of numeris 0.7.1 with the fix in `fixes/numeris/` applied, so the
//! harness can verify them before they are offered upstream. Root causes and evidence:
//! `findings/224-numeris-adaptive-simpson.md` and `findings/228-numeris-trapezoid-simpson-summation.md`.
//!
//! The patch changes:
//! - `adaptive_simpson` splits the range at an uneven place first and checks every piece at one more place, so that a wave
//!   whose period fits into the steps is no constant; the tolerance is shared out by the errors of the pieces, so that
//!   jumps and steep ends converge; an infinite value at an end is left out;
//! - `trapezoid` and `simpson` keep the rounding errors of their sums, and do not overflow before the product with the step.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from numeris 0.7.1 (<https://github.com/ssmichael1/numeris>, the crates.io source) after applying the patch. numeris is
//! licensed MIT (`LICENSE-MIT-numeris`). The patch itself is written here; the compensated sum is that of T. Ogita, S. M.
//! Rump and S. Oishi (SIAM J. Sci. Comput. 26 (2005) 1955-1988).
//!
//! **Verified accuracy** (`reports/numeris-fix-0.1.0.md`): `adaptive_simpson` at a requested 1e-10 every point, worst error
//! 4.6e-11; the two others every point, worst 1e-15 for samples. Off the grid: findings 224 and 228, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip` and the allowed lints.
#![allow(clippy::assign_op_pattern, clippy::too_many_arguments)]

use numeris::FloatScalar;
use numeris::quad::QuadError;

/// A sum with the rounding error of every addition added back at the end (Ogita, Rump and Oishi,
/// SIAM J. Sci. Comput. 26 (2005) 1955-1988). In a plain sum of a long run of nearly equal values
/// every addition rounds the same way, so that the errors add up.
#[rustfmt::skip]
struct CompensatedSum<T> {
    sum: T,
    correction: T,
    /// What the values are multiplied by: 1, or 2^-64 once they are so large that their sum could
    /// overflow, although its product with the step does not.
    unit: T,
}

impl<T: FloatScalar> CompensatedSum<T> {
    #[rustfmt::skip]
    fn new() -> Self {
        Self {
            sum: T::zero(),
            correction: T::zero(),
            unit: T::one(),
        }
    }

    /// Adds `value * weight`, for a weight of at most 4.
    #[rustfmt::skip]
    fn add(&mut self, value: T, weight: T) {
        let limit = T::max_value() / T::from(16.0).unwrap();
        if self.unit == T::one() && (value.abs() > limit || self.sum.abs() > limit) {
            self.unit = T::from(1.0 / 18_446_744_073_709_551_616.0).unwrap();
            self.sum = self.sum * self.unit;
            self.correction = self.correction * self.unit;
        }
        let term = value * self.unit * weight;
        let sum = self.sum + term;
        let added = sum - self.sum;
        self.correction = self.correction + (self.sum - (sum - added)) + (term - added);
        self.sum = sum;
    }

    /// The sum times `step` divided by `divisor`.
    #[rustfmt::skip]
    fn times(&self, step: T, divisor: T) -> T {
        // An infinite or undefined sum has no correction.
        let sum = if self.sum.is_finite() {
            self.sum + self.correction
        } else {
            self.sum
        };
        sum * step / divisor / self.unit
    }
}

/// Composite trapezoidal rule for `f` over `[a, b]` with `n` subintervals.
///
/// # Panics
///
/// Panics if `n` is zero.
///
/// # Examples
///
/// ```
/// use numeris_fix::trapezoid;
///
/// let result = trapezoid(|x: f64| x * x, 0.0, 1.0, 10000);
/// assert!((result - 1.0 / 3.0).abs() < 1e-7);
/// ```
#[rustfmt::skip]
pub fn trapezoid<T: FloatScalar>(f: impl Fn(T) -> T, a: T, b: T, n: usize) -> T {
    assert!(n > 0, "trapezoid: n must be > 0");
    let n_t = T::from(n).unwrap();
    let h = (b - a) / n_t;
    let half = T::from(0.5).unwrap();
    let mut sum = CompensatedSum::new();
    sum.add(f(a), half);
    sum.add(f(b), half);
    for i in 1..n {
        let x = a + T::from(i).unwrap() * h;
        sum.add(f(x), T::one());
    }
    sum.times(h, T::one())
}

/// Composite Simpson's 1/3 rule for `f` over `[a, b]` with `n` subintervals.
///
/// `n` must be even and positive.
///
/// # Panics
///
/// Panics if `n` is zero or odd.
///
/// # Examples
///
/// ```
/// use numeris_fix::simpson;
///
/// let result = simpson(|x: f64| x * x, 0.0, 1.0, 100);
/// assert!((result - 1.0 / 3.0).abs() < 1e-14);
/// ```
#[rustfmt::skip]
pub fn simpson<T: FloatScalar>(f: impl Fn(T) -> T, a: T, b: T, n: usize) -> T {
    assert!(
        n > 0 && n.is_multiple_of(2),
        "simpson: n must be even and > 0"
    );
    let n_t = T::from(n).unwrap();
    let h = (b - a) / n_t;
    let mut sum = CompensatedSum::new();
    sum.add(f(a), T::one());
    sum.add(f(b), T::one());
    for i in 1..n {
        let x = a + T::from(i).unwrap() * h;
        let coeff = if i % 2 == 0 {
            T::from(2.0).unwrap()
        } else {
            T::from(4.0).unwrap()
        };
        sum.add(f(x), coeff);
    }
    sum.times(h, T::from(3.0).unwrap())
}

/// The largest number of pieces that wait to be looked at.
const MAX_WAITING: usize = 50;

/// The largest number of pieces that are looked at, each with about 3 values of the function.
const MAX_PIECES: usize = 500_000;

/// A piece of the range with two Simpson sums: over the piece, and over its two halves.
#[derive(Clone, Copy)]
#[rustfmt::skip]
struct Piece<T> {
    a: T,
    b: T,
    /// `f` at the ends, in the middle, and in the middle of both halves, in order.
    values: [T; 5],
    /// The sum over the left and over the right half.
    halves: [T; 2],
    /// What the two halves add to the sum over the piece.
    change: T,
    /// The estimate of the error of the two halves.
    error: T,
    /// What the error may be.
    tol: T,
}

impl<T: FloatScalar> Piece<T> {
    /// `whole` is Simpson's rule for the values at the ends and in the middle, and `previous` the
    /// change of the piece that this one is a half of.
    #[rustfmt::skip]
    fn new(
        f: &impl Fn(T) -> T,
        a: T,
        b: T,
        ends_and_middle: [T; 3],
        whole: T,
        previous: T,
    ) -> Self {
        let number = |x: f64| T::from(x).unwrap();
        let [fa, fm, fb] = ends_and_middle;
        let middle = midpoint(a, b);
        let (f1, f2) = (f(midpoint(a, middle)), f(midpoint(middle, b)));
        // The middle is rounded, so the halves are not equally wide.
        let sixth = number(6.0);
        let halves = [
            (middle - a) * (fa + number(4.0) * f1 + fm) / sixth,
            (b - middle) * (fm + number(4.0) * f2 + fb) / sixth,
        ];
        let change = halves[0] + halves[1] - whole;
        // For a smooth function the change falls by a factor of about 32 from a piece to its half,
        // and the error is a fifteenth of the change. Next to a jump, a kink or a pole the change
        // falls by a smaller factor r, and every further halving adds r times the change before.
        let ratio = change.abs() / previous.abs();
        let error = if ratio <= number(0.1) {
            change.abs() / number(15.0)
        } else {
            change.abs() / (T::one() - ratio.min(number(0.95)))
        };
        Piece {
            a,
            b,
            values: [fa, f1, fm, f2, fb],
            halves,
            change,
            error,
            tol: T::zero(),
        }
    }

    /// The two halves with their shares of the tolerance, the one with the larger error first, or
    /// `None` if there are no numbers between the samples any more.
    #[rustfmt::skip]
    fn split(&self, f: &impl Fn(T) -> T) -> Option<[Self; 2]> {
        let middle = midpoint(self.a, self.b);
        let (x1, x2) = (midpoint(self.a, middle), midpoint(middle, self.b));
        if x1 == self.a || x1 == middle || x2 == middle || x2 == self.b {
            return None;
        }
        let [fa, f1, fm, f2, fb] = self.values;
        let left = Piece::new(f, self.a, middle, [fa, f1, fm], self.halves[0], self.change);
        let right = Piece::new(f, middle, self.b, [fm, f2, fb], self.halves[1], self.change);
        // An error that is NaN counts as the larger one.
        let [mut hard, mut easy] = if left.error <= right.error {
            [right, left]
        } else {
            [left, right]
        };
        // Half and half where both are as difficult. Next to a difficult point most of the
        // tolerance goes to that side, where the error can fall by less than a half.
        let share = easy.error / (easy.error + hard.error);
        easy.tol = self.tol
            * share
                .max(T::from(0.0625).unwrap())
                .min(T::from(0.5).unwrap());
        hard.tol = self.tol - easy.tol;
        Some([hard, easy])
    }

    /// What rounding makes of an integral over the piece: the values have rounding errors of their
    /// own, and each place has one that the slope of the function turns into another.
    #[rustfmt::skip]
    fn rounding(&self) -> T {
        let [v0, v1, v2, v3, v4] = self.values;
        let size = v0.abs() + v1.abs() + v2.abs() + v3.abs() + v4.abs();
        let rise = (v1 - v0).abs() + (v2 - v1).abs() + (v3 - v2).abs() + (v4 - v3).abs();
        let width = (self.b - self.a).abs();
        let place = self.a.abs().max(self.b.abs());
        T::from(2.0).unwrap() * T::epsilon() * (size * width + rise * place)
    }

    /// Whether the function looks like the polynomial through the samples at one more place, which
    /// is none of the even steps: a wave whose period fits into the steps looks like a constant.
    #[rustfmt::skip]
    fn is_as_expected(&self, f: &impl Fn(T) -> T, rounding: T) -> bool {
        let place = T::from(CHECK_PLACE).unwrap();
        let mut rest = f(self.a + (self.b - self.a) * place);
        for (&value, &weight) in self.values.iter().zip(&CHECK_WEIGHTS) {
            rest = rest - value * T::from(weight).unwrap();
        }
        let four = T::from(4.0).unwrap();
        rest.abs() * (self.b - self.a).abs() <= self.tol.max(four * rounding)
    }

    /// The sum over the halves with the next term of its error removed (Richardson extrapolation).
    #[rustfmt::skip]
    fn integral(&self) -> T {
        self.halves[0] + self.halves[1] + self.change / T::from(15.0).unwrap()
    }
}

/// The additional place, as a share of the piece, and the values there of the polynomials that are
/// 1 at one of the samples and 0 at the others.
const CHECK_PLACE: f64 = 0.1381969451904297;

const CHECK_WEIGHTS: [f64; 5] = [
    0.22749627677146203,
    1.1248097127779506,
    -0.5213768663489063,
    0.2055517065163942,
    -0.03648082971690045,
];

/// The point between `a` and `b`, whose sum can overflow.
#[rustfmt::skip]
fn midpoint<T: FloatScalar>(a: T, b: T) -> T {
    let half = T::from(0.5).unwrap();
    a * half + b * half
}

/// Adaptive Simpson's rule for `f` over `[a, b]` with tolerance `tol`.
///
/// Uses an explicit stack (no recursion) for no-std compatibility.
/// Subdivides intervals until the local error estimate (comparing the
/// whole-interval Simpson approximation with the two-half-interval sum)
/// is small enough for the sum of all of them to stay below `tol`, or as small as rounding allows.
///
/// The first split is at an uneven place, and every piece is checked at one place that is none of
/// its even steps, because samples at even steps can all have the same value for a periodic
/// function. `f` may be infinite at `a` and `b`, if the integral is finite, and may jump anywhere.
///
/// Returns [`QuadError::MaxDepthExceeded`] if the pieces get as small as rounding allows, or too
/// many (about 1.3 million values of `f`), without meeting the tolerance.
///
/// Returns [`QuadError::InvalidInput`] if `tol` is not positive.
///
/// # Examples
///
/// ```
/// use numeris_fix::adaptive_simpson;
///
/// // Integrate ln(x) from 1 to 2 (exact: 2*ln(2) - 1)
/// let exact = 2.0 * 2.0_f64.ln() - 1.0;
/// let result = adaptive_simpson(|x: f64| x.ln(), 1.0, 2.0, 1e-12).unwrap();
/// assert!((result - exact).abs() < 1e-12);
/// ```
#[rustfmt::skip]
pub fn adaptive_simpson<T: FloatScalar>(
    f: impl Fn(T) -> T,
    a: T,
    b: T,
    tol: T,
) -> Result<T, QuadError> {
    // `!(tol > 0)` intentionally also rejects NaN — `tol <= 0` would let NaN
    // pass, since every comparison with NaN is false.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    if !(tol > T::zero()) {
        return Err(QuadError::InvalidInput);
    }
    if a == b {
        return Ok(T::zero());
    }

    let start = |a: T, b: T, fa: T, fb: T| {
        let fm = f(midpoint(a, b));
        let whole = (b - a) * (fa + T::from(4.0).unwrap() * fm + fb) / T::from(6.0).unwrap();
        Piece::new(&f, a, b, [fa, fm, fb], whole, T::zero())
    };
    // The value at an end where f is infinite does not matter: its weight goes to 0.
    let at_end = |x: T| {
        let value = f(x);
        if value.is_infinite() {
            T::zero()
        } else {
            value
        }
    };
    // The golden ratio is further from all fractions than any other number, so a period that fits
    // evenly into one of the two pieces does not fit into the other.
    let place = a + (b - a) * T::from(0.381_966_011_250_105_1).unwrap();
    let (fa, fp, fb) = (at_end(a), f(place), at_end(b));
    let mut first = start(a, place, fa, fp);
    let mut second = start(place, b, fp, fb);
    first.tol = tol * T::from(0.5).unwrap();
    second.tol = first.tol;

    // Fixed-size stack (no heap). The piece with the smaller error is looked at first, so that few
    // pieces wait, however small they get next to a difficult point.
    let mut waiting = [first; MAX_WAITING];
    waiting[1] = second;
    let mut count = 2;
    // What the last piece has left of its tolerance, for the next one.
    let mut spare = T::zero();

    let mut total = CompensatedSum::new();
    // The sum of the absolute values, and the errors that rounding keeps above the tolerance.
    let (mut size, mut unresolved) = (T::zero(), T::zero());
    for _ in 0..MAX_PIECES {
        if count == 0 {
            let allowed = tol + T::from(1000.0).unwrap() * T::epsilon() * size;
            return if unresolved <= allowed {
                Ok(total.times(T::one(), T::one()))
            } else {
                Err(QuadError::MaxDepthExceeded)
            };
        }
        count -= 1;
        let mut piece = waiting[count];
        piece.tol = piece.tol + spare;
        spare = T::zero();
        let rounding = piece.rounding();
        // An infinite value, next to a pole, is not explained by rounding.
        let is_rounded = piece.change.abs() <= rounding && rounding.is_finite();
        let is_small = is_rounded || piece.error <= piece.tol;
        if is_small && piece.is_as_expected(&f, rounding) {
            let integral = piece.integral();
            total.add(integral, T::one());
            size = size + integral.abs();
            if piece.error > piece.tol {
                unresolved = unresolved + piece.change.abs();
            }
            spare = piece.tol - piece.error.min(piece.tol);
        } else {
            let halves = piece.split(&f).ok_or(QuadError::MaxDepthExceeded)?;
            if count + 2 > MAX_WAITING {
                return Err(QuadError::MaxDepthExceeded);
            }
            waiting[count] = halves[0];
            waiting[count + 1] = halves[1];
            count += 2;
        }
    }

    Err(QuadError::MaxDepthExceeded)
}
