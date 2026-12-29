//! The Faddeeva function w(z) = e^(−z²) erfc(−iz) in double precision.
//!
//! `w(z) = (i/π) ∫ e^(−t²) / (z − t) dt` for z above the real axis (DLMF 7.7.2). The trapezoidal
//! rule with step h is off by about e^(−π²/h²) only, once the residue of the pole at t = z is taken
//! into account (Chiarella and Reichel, Math. Comp. 22 (1968) 137-143; Hunter and Regan, Math. Comp. 26
//! (1972) 539-541; Al Azah and Chandler-Wilde, SIAM J. Numer. Anal. 59 (2021) 2346-2367). With h = √(π/12) and 12 nodes
//! on each side that is 4e-17. The nodes are the multiples of h or the points between them, whichever lie further from
//! the pole. The real and the imaginary part are formed by themselves, so that neither loses digits next to an axis.

use scirs2_core::numeric::Complex64;
use std::f64::consts::PI;

/// The step √(π/12) and the number of nodes for t > 0
#[rustfmt::skip]
const STEP: f64 = 0.511_663_353_973_244_2;

#[rustfmt::skip]
const NODES: usize = 12;

/// e^(−t²) at the nodes: the multiples of the step from the first one on, and the points half a step before them
#[rustfmt::skip]
const WEIGHTS: [[f64; NODES]; 2] = [
    [
        0.7696654124932398,
        0.350919807178411,
        0.09478022484215484,
        0.015164619864546569,
        0.0014373060804075315,
        8.069951757030457e-05,
        2.6840867930967427e-06,
        5.288422116944155e-08,
        6.172478865224307e-10,
        4.267731135455222e-12,
        1.7479879405655e-14,
        4.241151183016074e-17,
    ],
    [
        0.9366460212365959,
        0.5548549101598534,
        0.1947095780852903,
        0.04047614460380574,
        0.0049844231324685856,
        0.0003636089863893044,
        1.5712969017800474e-05,
        4.022405421564812e-07,
        6.099824915912157e-09,
        5.479650239757524e-11,
        2.916031755179497e-13,
        9.192541525134364e-16,
    ],
];

/// 1 / √π
#[rustfmt::skip]
const FRAC_1_SQRT_PI: f64 = 0.564_189_583_547_756_3;

/// From this size on the first term of the asymptotic series is exact in double precision.
#[rustfmt::skip]
const FAR: f64 = 1e8;

/// `x²` as a sum of two numbers
#[rustfmt::skip]
fn square(x: f64) -> (f64, f64) {
    let high = x * x;
    (high, x.mul_add(x, -high))
}

/// `e^(−z²)`, with the digits that z² loses when it is rounded
#[rustfmt::skip]
fn gauss(z: Complex64) -> Complex64 {
    let ((x2, x2_rest), (y2, y2_rest)) = (square(z.re), square(z.im));
    let mut real = y2 - x2;
    // The rounding errors of the difference and of the squares
    let part = real - y2;
    let mut rest = (y2 - (real - part)) - (x2 + part) + (y2_rest - x2_rest);
    if !(x2 + y2).is_finite() {
        (real, rest) = ((z.im - z.re) * (z.im + z.re), 0.0);
    }
    let size = real.exp() * (1.0 + rest);
    let twice = 2.0 * z.re * z.im;
    if twice == 0.0 || !twice.is_finite() {
        return Complex64::new(size, 0.0);
    }
    let phase = Complex64::new(0.0, -twice).exp();
    let phase_rest = Complex64::new(0.0, -(2.0 * z.re).mul_add(z.im, -twice)).exp();
    phase * phase_rest * size
}

/// w(x + iy) for x ≥ 0 and y ≥ 0
#[rustfmt::skip]
fn first_quadrant(x: f64, y: f64) -> Complex64 {
    let distance = x.hypot(y);
    if distance >= FAR {
        // i / (√π z), with a smaller z where |z| or the product with √π would overflow
        let shrink = if distance > 1e300 { 0.25 } else { 1.0 };
        let (x, y) = (x * shrink, y * shrink);
        let distance = x.hypot(y);
        if distance.is_infinite() {
            return Complex64::new(0.0, 0.0);
        }
        let size = FRAC_1_SQRT_PI / distance * shrink;
        return Complex64::new(y / distance * size, x / distance * size);
    }
    // The place of x between two multiples of the step, from −1/2 to 1/2
    let place = x / STEP - (x / STEP).round();
    let between = place.abs() <= 0.25;
    let (first, weights) = if between {
        (0.5, &WEIGHTS[1])
    } else {
        (1.0, &WEIGHTS[0])
    };
    // The node t = 0, one of the multiples
    let (mut real, mut imaginary) = if between {
        (0.0, 0.0)
    } else {
        let size = x * x + y * y;
        (0.5 * y / size, 0.5 * x / size)
    };
    let mut t = first * STEP;
    for weight in weights {
        // The nodes t and −t together; their imaginary parts are proportional to x.
        let (difference, sum) = (x - t, x + t);
        let minus = difference * difference + y * y;
        let plus = sum * sum + y * y;
        real += weight * y * 0.5 * (1.0 / minus + 1.0 / plus);
        imaginary += weight * x * (difference * sum + y * y) / minus / plus;
        t += STEP;
    }
    let integral = Complex64::new(real, imaginary) * (2.0 * STEP / PI);
    if y >= PI / STEP {
        // The pole lies too far from the axis to matter.
        return integral;
    }
    // Its residue: 2 e^(−z²) / (1 ± e^(−2πiz/h)), with + for the nodes in between, and both sides
    // multiplied by e^(−2πy/h)
    let decay = (-2.0 * PI * y / STEP).exp();
    let turn = Complex64::new(0.0, -2.0 * PI * place).exp();
    let turn = if between { turn } else { -turn };
    integral + gauss(Complex64::new(x, y)) * (2.0 * decay) / (turn + decay)
}

/// w(z) for every z
#[rustfmt::skip]
pub(crate) fn faddeeva(z: Complex64) -> Complex64 {
    if z.re.is_nan() || z.im.is_nan() {
        return Complex64::new(f64::NAN, f64::NAN);
    }
    let above = first_quadrant(z.re.abs(), z.im.abs());
    if z.im >= 0.0 {
        // w(−x + iy) is the conjugate of w(x + iy).
        Complex64::new(above.re, above.im.copysign(z.re))
    } else {
        // DLMF 7.4.3
        let w = Complex64::new(above.re, -above.im.copysign(z.re));
        gauss(z) * 2.0 - w
    }
}
