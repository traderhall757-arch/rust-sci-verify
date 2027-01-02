//! `frexp` and `ldexp` of `puruspe::utils`, and its evaluation of polynomials.

/// Pure Rust implementation of frexp
#[rustfmt::skip]
pub fn frexp(x: f64) -> (f64, i32) {
    // Zeros, infinities and NaN are their own mantissa
    if x == 0.0 || !x.is_finite() {
        return (x, 0);
    }

    // A subnormal number has no implicit leading bit: make it a normal one first
    if x.abs() <= f64::MIN_POSITIVE {
        let (mantissa, exponent) = frexp(x * 18014398509481984.0); // 2^54
        return (mantissa, exponent - 54);
    }

    // Convert the input to its IEEE 754 binary representation
    let bits = x.to_bits();

    // Determine the sign of the input
    // If the most significant bit (bit 63) is 1, the input is negative
    let sign = if (bits >> 63) != 0 { -1.0 } else { 1.0 };

    // Extract the exponent from the binary representation
    // Bits 52 to 62 represent the exponent in IEEE 754 format
    // Subtract 1023 to obtain the actual exponent value
    let exponent = ((bits >> 52) & 0x7ff) as i32 - 1023;

    // Extract the mantissa (significand) from the binary representation
    // Bits 0 to 51 represent the mantissa
    // Set the implicit leading bit (bit 52) to 1 to normalize the mantissa
    // Multiply the mantissa by the sign to handle negative inputs correctly
    let mantissa = sign * f64::from_bits((bits & 0xfffffffffffff) | 0x3fe0000000000000);

    // Return the normalized mantissa and the exponent incremented by 1
    (mantissa, exponent + 1)
}

/// Pure Rust implementation of ldexp: x 2^exp, rounded once. An infinity if that is too
/// large for a double, and a subnormal number or a zero, with the sign of x, if it is too small.
#[rustfmt::skip]
pub fn ldexp(x: f64, exp: i32) -> f64 {
    let (mantissa, exponent) = frexp(x);
    // Two powers of two that are both in range; with these limits the result is already
    // an infinity or a zero. The first product is exact.
    let exponent = exponent.saturating_add(exp).clamp(-1100, 1100);
    let half = exponent / 2;
    mantissa * 2f64.powi(half) * 2f64.powi(exponent - half)
}

/// Evaluate a polynomial at x using [Horner's method](https://en.wikipedia.org/wiki/Horner%27s_method).
///
/// The iterator is assumed to give the coefficients in decreasing order by the degree of the associated x-term.
///
/// For example, to evaluate 4x^2 + 3x + 2, the iterator should give 4.0 then 3.0, and finally 2.0.
#[rustfmt::skip]
pub(crate) fn polynomial<I>(x: f64, coefficients: I) -> f64
where
    I: IntoIterator<Item = f64>,
{
    coefficients
        .into_iter()
        .fold(0.0, |acc, coeff| mul_add(acc, x, coeff))
}

/// Multiplies `x` by `mul` and adds `add`.
/// If the target CPU supports fused multiply-add instructions this function will use those.
#[rustfmt::skip]
fn mul_add(x: f64, mul: f64, add: f64) -> f64 {
    #[cfg(not(target_feature = "fma"))]
    {
        x * mul + add
    }

    #[cfg(target_feature = "fma")]
    {
        x.mul_add(mul, add)
    }
}
