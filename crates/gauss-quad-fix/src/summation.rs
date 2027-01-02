//! Sums that do not lose digits when they are long, and do not overflow before their product with
//! the step does.

/// A sum with the rounding error of every addition added back at the end (Ogita, Rump and Oishi,
/// SIAM J. Sci. Comput. 26 (2005) 1955-1988). Plain sums of a long run of nearly equal values
/// round the same way every time, so that the errors add up.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CompensatedSum {
    sum: f64,
    correction: f64,
    /// What the values are multiplied by: 1, or 2^-64 once they are so large that their sum could
    /// overflow.
    unit: f64,
}

/// 2^-64
const SMALL_UNIT: f64 = 1.0 / 18_446_744_073_709_551_616.0;

impl CompensatedSum {
    pub(crate) const ZERO: Self = Self {
        sum: 0.0,
        correction: 0.0,
        unit: 1.0,
    };

    /// The sum with `value` added.
    #[inline]
    pub(crate) fn plus(mut self, value: f64) -> Self {
        const LIMIT: f64 = f64::MAX / 4.0;
        if self.unit == 1.0 && (value.abs() > LIMIT || self.sum.abs() > LIMIT) {
            self = self.in_small_unit();
        }
        self.add(value * self.unit);
        self
    }

    /// Adds a term that is in the unit of the sum.
    #[inline]
    fn add(&mut self, term: f64) {
        let sum = self.sum + term;
        let added = sum - self.sum;
        self.correction += (self.sum - (sum - added)) + (term - added);
        self.sum = sum;
    }

    fn in_small_unit(self) -> Self {
        let factor = SMALL_UNIT / self.unit;
        Self {
            sum: self.sum * factor,
            correction: self.correction * factor,
            unit: SMALL_UNIT,
        }
    }

    /// The sum multiplied by `factor`.
    pub(crate) fn times(self, factor: f64) -> f64 {
        // An infinite or undefined sum has no correction.
        let sum = if self.sum.is_finite() {
            self.sum + self.correction
        } else {
            self.sum
        };
        sum * factor / self.unit
    }
}

impl core::iter::Sum<f64> for CompensatedSum {
    fn sum<I: Iterator<Item = f64>>(values: I) -> Self {
        values.fold(Self::ZERO, Self::plus)
    }
}
