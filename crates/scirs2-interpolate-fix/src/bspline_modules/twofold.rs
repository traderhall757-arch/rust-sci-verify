//! Numbers of twice the working precision, for the few sums whose rounding errors matter.
//!
//! A [`Twofold`] is the unevaluated sum of two floating-point numbers.  The operations are those
//! of T. J. Dekker, "A floating-point technique for extending the available precision",
//! Numerische Mathematik 18 (1971), with the exact product formed by a fused multiply-add; their
//! relative errors are a few units of `u^2` (`u` the unit roundoff).

use scirs2_core::numeric::Float;

/// `hi + lo` with `|lo| <= u |hi|`.
#[derive(Debug, Clone, Copy, PartialEq)]
#[rustfmt::skip]
pub(crate) struct Twofold<T> {
    hi: T,
    lo: T,
}

#[rustfmt::skip]
impl<T: Float> Twofold<T> {
    pub(crate) fn new(v: T) -> Self {
        Self {
            hi: v,
            lo: T::zero(),
        }
    }

    /// `a + b` for `|a| >= |b|`, without error.
    fn ordered(a: T, b: T) -> Self {
        let hi = a + b;
        Self {
            hi,
            lo: b - (hi - a),
        }
    }

    pub(crate) fn round(self) -> T {
        self.hi
    }

    pub(crate) fn is_zero(self) -> bool {
        self.hi == T::zero()
    }

    pub(crate) fn add(self, other: Self) -> Self {
        let sum = self.hi + other.hi;
        let part = sum - self.hi;
        let error = (self.hi - (sum - part)) + (other.hi - part);
        Self::ordered(sum, error + (self.lo + other.lo))
    }

    pub(crate) fn sub(self, other: Self) -> Self {
        self.add(Self {
            hi: -other.hi,
            lo: -other.lo,
        })
    }

    pub(crate) fn mul(self, other: Self) -> Self {
        let product = self.hi * other.hi;
        let error = self.hi.mul_add(other.hi, -product);
        Self::ordered(product, error + (self.hi * other.lo + self.lo * other.hi))
    }

    pub(crate) fn div(self, other: Self) -> Self {
        let first = self.hi / other.hi;
        let rest = self.sub(other.mul(Self::new(first)));
        Self::ordered(first, rest.hi / other.hi)
    }

    fn sqrt(self) -> Self {
        let first = self.hi.sqrt();
        let rest = self.sub(Self::new(first).mul(Self::new(first)));
        Self::ordered(first, rest.hi / (first + first))
    }

    /// `sqrt(self^2 + other^2)` or its negative, for numbers not both zero, without the squares of
    /// the numbers themselves, which may leave the range.
    pub(crate) fn hypot(self, other: Self) -> Self {
        let (large, small) = if self.hi.abs() >= other.hi.abs() {
            (self, other)
        } else {
            (other, self)
        };
        let ratio = small.div(large);
        let factor = Self::new(T::one()).add(ratio.mul(ratio)).sqrt();
        large.mul(factor)
    }
}
