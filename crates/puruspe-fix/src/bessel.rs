//! puruspe's Bessel functions. J_0, J_1, K_0 and K_1 are the release's: the patch does not change them.

use crate::utils::{frexp, ldexp};
use puruspe::gamma;

fn j0(x: f64) -> f64 {
    puruspe::Jn(0, x)
}

fn j1(x: f64) -> f64 {
    puruspe::Jn(1, x)
}

fn k0(x: f64) -> f64 {
    puruspe::Kn(0, x)
}

fn k1(x: f64) -> f64 {
    puruspe::Kn(1, x)
}

/// Calculates the Bessel function of the first kind of order n.
///
/// The Bessel function of the first kind is defined as the solution to the differential equation:
///
/// $$ x^2 \frac{d^2y}{dx^2} + x \frac{dy}{dx} + (x^2 - n^2)y = 0 $$
///
/// # Arguments
///
/// * `n` - The order of the Bessel function (non-negative integer)
/// * `x` - The input value (non-negative real number)
///
/// # Returns
///
/// The value of $J_n(x)$
#[allow(non_snake_case)]
#[rustfmt::skip]
pub fn Jn(n: u32, x: f64) -> f64 {
    let n_f64 = n as f64;
    let acc = 160f64;
    let iexp = f64::MAX_EXP / 2;

    if n == 0 {
        j0(x)
    } else if n == 1 {
        j1(x)
    } else if x.abs() < 2.0 {
        with_parity(n, x, power_series(n_f64, 0.5 * x.abs(), -1f64))
    } else {
        let mut ans = 0f64;
        let ax = x.abs();
        if ax > n_f64 {
            let tox = 2.0 / ax;
            let mut bjm = j0(ax);
            let mut bj = j1(ax);
            for j in 1..n {
                let bjp = j as f64 * tox * bj - bjm;
                bjm = bj;
                bj = bjp;
            }
            ans = bj;
        } else {
            let tox = 2.0 / ax;
            let m = 2 * ((n + (acc * n_f64).sqrt() as u32) / 2);
            let mut jsum = false;
            let mut bjp = 0f64;
            let mut sum = 0f64;
            let mut bj = 1f64;
            for j in (1..=m).rev() {
                let bjm = j as f64 * tox * bj - bjp;
                bjp = bj;
                bj = bjm;
                let (_, k) = frexp(bj);
                if k > iexp {
                    bj = ldexp(bj, -iexp);
                    bjp = ldexp(bjp, -iexp);
                    ans = ldexp(ans, -iexp);
                    sum = ldexp(sum, -iexp);
                }
                if jsum {
                    sum += bj;
                }
                jsum = !jsum;
                if j == n {
                    ans = bjp;
                }
            }
            sum = 2f64 * sum - bj;
            ans /= sum;
        }
        with_parity(n, x, ans)
    }
}

/// Calculates the modified Bessel function of the first kind of order n.
///
/// The modified Bessel function of the first kind is defined as:
///
/// $$ I_n(x) = i^{-n} J_n(ix) $$
///
/// where J_n is the Bessel function of the first kind.
///
/// # Arguments
///
/// * `n` - The order of the Bessel function (non-negative integer)
/// * `x` - The input value (non-negative real number)
///
/// # Returns
///
/// The value of I_n(x)
#[allow(non_snake_case)]
#[rustfmt::skip]
pub fn In(n: u32, x: f64) -> f64 {
    let n_f64 = n as f64;
    let ax = x.abs();
    if n == 0 {
        i0(x)
    } else if n == 1 {
        i1(x)
    } else if ax >= 2.0 {
        with_parity(n, x, besselik(n_f64, ax).0)
    } else {
        with_parity(n, x, power_series(n_f64, 0.5 * ax, 1f64))
    }
}

/// Calculates the modified Bessel function of the second kind of order n.
///
/// The modified Bessel function of the second kind is defined as:
///
/// $$ K_n(x) = \frac{\pi}{2} \frac{I_{-n}(x) - I_n(x)}{\sin(n\pi)} $$
///
/// where I_n is the modified Bessel function of the first kind.
///
/// # Arguments
///
/// * `n` - The order of the Bessel function (non-negative integer)
/// * `x` - The input value (positive real number)
///
/// # Returns
///
/// The value of $K_n(x)$
#[allow(non_snake_case)]
#[rustfmt::skip]
pub fn Kn(n: u32, x: f64) -> f64 {
    if n == 0 {
        k0(x)
    } else if n == 1 {
        k1(x)
    } else if x > 700.0 {
        // e^(-x) underflows long before K_n(x) does for large n
        besselik(n as f64, x).1
    } else {
        let tox = 2.0 / x;
        let mut bkm = k0(x);
        let mut bk = k1(x);
        for j in 1..n {
            let bkp = j as f64 * tox * bk + bkm;
            bkm = bk;
            bk = bkp;
        }
        bk
    }
}

/// J_n(x) or I_n(x) from its value at |x|: (-1)^n times that for x < 0 (DLMF 10.11.1, 10.34.1)
#[rustfmt::skip]
fn with_parity(n: u32, x: f64, value: f64) -> f64 {
    if x < 0f64 && n % 2 == 1 {
        -value
    } else {
        value
    }
}

/// Keeps a recurrence in the range of a double: once the newest of its two values reaches
/// 2^512, divides both by 2^512. Returns the power of two taken out.
#[rustfmt::skip]
fn rescale(newest: &mut f64, other: &mut f64) -> f64 {
    const BIG: f64 = 1.3407807929942597e154; // 2^512
    if newest.abs() < BIG {
        return 0f64;
    }
    *newest /= BIG;
    *other /= BIG;
    512f64
}

/// value e^x 2^exponent where e^x alone may overflow or underflow
#[rustfmt::skip]
fn times_exp(value: f64, x: f64, exponent: f64) -> f64 {
    // ln 2 in two parts, the first with few enough digits that its multiples are exact
    const LN_2_HI: f64 = 0.693_147_180_369_123_8;
    const LN_2_LO: f64 = 1.908_214_929_270_587_7e-10;
    let n = (x / std::f64::consts::LN_2).round();
    let rest = (x - n * LN_2_HI) - n * LN_2_LO;
    ldexp(value * rest.exp(), (n + exponent) as i32)
}

/// J_nu(2h) for `sign` = -1 and I_nu(2h) for `sign` = 1, for 0 <= h < 1, from the power
/// series (DLMF 10.2.2 and 10.25.2)
///
/// $$ \frac{h^\nu}{\Gamma(\nu + 1)} \sum_k \frac{(\pm h^2)^k}{k! (\nu + 1)_k} $$
///
/// No term exceeds the first, and the 14 used leave less than 1e-20.
#[rustfmt::skip]
fn power_series(nu: f64, h: f64, sign: f64) -> f64 {
    // Gamma(nu + 1) from Gamma(z + 1) = z Gamma(z), so that nu + 1 is not rounded and the
    // gamma function does not overflow
    let mut front = h.powf(nu);
    let mut z = nu;
    while z > 100f64 && front > 0f64 {
        front /= z;
        z -= 1f64;
    }
    front /= if z < 1f64 {
        gamma(1f64 + z)
    } else {
        z * gamma(z)
    };
    let mut term = 1f64;
    let mut sum = 1f64;
    for k in 1..15 {
        let k = k as f64;
        term *= sign * h * h / (k * (nu + k));
        sum += term;
    }
    front * sum
}

/// J_mu(x) and Y_mu(x) for x >= 25 with mu < 2 or mu^2 about x or less, from Hankel's
/// expansions (DLMF 10.17.3 and 10.17.4). Each term is at most about half the one before
/// there, and the 20 used leave less than 1e-17.
#[rustfmt::skip]
fn hankel(mu: f64, x: f64) -> (f64, f64) {
    let mut term = 1f64;
    let mut p = 1f64;
    let mut q = 0f64;
    for k in 1..=20 {
        let odd = (2 * k - 1) as f64;
        term *= (2f64 * mu - odd) * (2f64 * mu + odd) / (8 * k) as f64 / x;
        match k % 4 {
            1 => q += term,
            2 => p -= term,
            3 => q -= term,
            _ => p += term,
        }
    }
    // The sine and the cosine of x - (mu / 2 + 1 / 4) pi, without rounding that difference
    let (sin_x, cos_x) = x.sin_cos();
    let (sin_mu, cos_mu) = (std::f64::consts::PI * ((0.5 * mu + 0.25) % 2f64)).sin_cos();
    let cos = cos_x * cos_mu + sin_x * sin_mu;
    let sin = sin_x * cos_mu - cos_x * sin_mu;
    let size = (TWOOPI / x).sqrt();
    (size * (p * cos - q * sin), size * (p * sin + q * cos))
}

/// `besseljy` for x >= 25 and orders up to x. Hankel's expansions give the functions at the
/// order itself if nu^2 <= x, and otherwise at the two smallest orders that differ from nu
/// by a whole number. From there the recurrence DLMF 10.6.1 leads up; it loses no digits
/// below the order x, for either function.
#[rustfmt::skip]
fn besseljy_large(nu: f64, x: f64) -> (f64, f64, f64, f64) {
    let steps = if nu * nu <= x { 0f64 } else { nu.floor() };
    let mu = nu - steps;
    let (mut j, mut y) = hankel(mu, x);
    let (mut j1, mut y1) = hankel(mu + 1f64, x);
    for k in 1..=steps as usize {
        let factor = 2f64 * (mu + k as f64) / x;
        let (j2, y2) = (factor * j1 - j, factor * y1 - y);
        j = j1;
        y = y1;
        j1 = j2;
        y1 = y2;
    }
    // DLMF 10.6.2
    (j, y, nu / x * j - j1, nu / x * y - y1)
}

/// J_nu'(x) / J_nu(x) and the sign of J_nu(x), by the continued fraction DLMF 10.10.1 with
/// Lentz's method. None if it does not converge: it takes about x - nu steps.
#[rustfmt::skip]
fn j_log_derivative(nu: f64, x: f64) -> Option<(f64, f64)> {
    const MAXIT: usize = 10000;
    const EPS: f64 = f64::EPSILON;
    const FPMIN: f64 = f64::MIN_POSITIVE / EPS;

    let xi = 1.0 / x;
    let xi2 = 2.0 * xi;
    let mut sign = 1f64;
    let mut h = (nu * xi).max(FPMIN);
    let mut b = xi2 * nu;
    let mut d = 0f64;
    let mut c = h;
    for _ in 0..MAXIT {
        b += xi2;
        d = b - d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = b - 1.0 / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = c * d;
        h *= del;
        if d < 0f64 {
            sign = -sign;
        }
        if (del - 1f64).abs() <= EPS {
            return Some((h, sign));
        }
    }
    None
}

/// I_nu'(x) / I_nu(x) by the continued fraction DLMF 10.33.1 with Lentz's method. None if it
/// does not converge.
#[rustfmt::skip]
fn i_log_derivative(nu: f64, x: f64) -> Option<f64> {
    const MAXIT: usize = 10000;
    const EPS: f64 = f64::EPSILON;
    const FPMIN: f64 = f64::MIN_POSITIVE / EPS;

    let xi = 1.0 / x;
    let xi2 = 2.0 * xi;
    let mut h = (nu * xi).max(FPMIN);
    let mut b = xi2 * nu;
    let mut d = 0f64;
    let mut c = h;
    for _ in 0..MAXIT {
        b += xi2;
        d = 1.0 / (b + d);
        c = b + 1.0 / c;
        let del = c * d;
        h *= del;
        if (del - 1f64).abs() <= EPS {
            return Some(h);
        }
    }
    None
}

/// Calculates the Bessel functions of the first and second kind for non-integer order
///
/// # Arguments
///
/// - `nu` - The order of the Bessel function (non-negative real number)
/// - `x` - The input value (positive real number)
///
/// # Returns
///
/// - `J_nu(x)` - Bessel function of the first kind
/// - `Y_nu(x)` - Bessel function of the second kind
/// - `J_nu'(x)` - Derivative of the Bessel function of the first kind
/// - `Y_nu'(x)` - Derivative of the Bessel function of the second kind
///
/// # Panics
///
/// Panics if `x` ≤ 0 or if `nu` < 0.
/// Also panics if `x` is above `nu` + 9800 for an order above 10^7, or if the function fails to converge.
#[rustfmt::skip]
pub fn besseljy(nu: f64, x: f64) -> (f64, f64, f64, f64) {
    const MAXIT: usize = 10000;
    const EPS: f64 = f64::EPSILON;
    const FPMIN: f64 = f64::MIN_POSITIVE / EPS;
    const XMIN: f64 = 2.0;
    const PI: f64 = std::f64::consts::PI;

    if x <= 0f64 || nu < 0f64 {
        panic!("bad arguments in besseljy");
    }
    if x >= 25.0 && (nu * nu <= x || (nu <= x && nu <= 1e7)) {
        return besseljy_large(nu, x);
    }
    let nl = if x < XMIN {
        (nu + 0.5) as usize
    } else {
        0usize.max((nu - x + 1.5) as usize)
    };
    let xmu = nu - nl as f64;
    let xmu2 = xmu.powi(2);
    let xi = 1.0 / x;
    let xi2 = 2.0 * xi;
    let w = xi2 / PI;

    let jo: f64;
    let jpo: f64;
    let mut rymu: f64;
    let mut ry1: f64;
    if x < XMIN {
        let x2 = 0.5 * x;
        jo = power_series(nu, x2, -1f64);
        jpo = nu * (jo / x) - power_series(nu + 1f64, x2, -1f64);
        let pimu = PI * xmu;
        let fact = if pimu.abs() < EPS {
            1f64
        } else {
            pimu / pimu.sin()
        };
        let d = -x2.ln();
        let e = xmu * d;
        let fact2 = if e.abs() < EPS { 1f64 } else { e.sinh() / e };
        let xx = 8.0 * xmu.powi(2) - 1f64;
        let gam1 = chebev(xx, &C1, 7);
        let gam2 = chebev(xx, &C2, 8);
        let gampl = gam2 - xmu * gam1;
        let gammi = gam2 + xmu * gam1;
        let mut ff = TWOOPI * fact * (gam1 * e.cosh() + gam2 * fact2 * d);
        let e = e.exp();
        let mut p = e / (gampl * PI);
        let mut q = 1f64 / (e * PI * gammi);
        let pimu2 = 0.5 * pimu;
        let fact3 = if pimu2.abs() < EPS {
            1f64
        } else {
            pimu2.sin() / pimu2
        };
        let r = PI * pimu2 * fact3 * fact3;
        let mut c = 1f64;
        let d = -x2.powi(2);
        let mut sum = ff + r * q;
        let mut sum1 = p;
        let mut i = 1usize;
        while i <= MAXIT {
            let i_f64 = i as f64;
            ff = (i_f64 * ff + p + q) / (i_f64 * i_f64 - xmu2);
            c *= d / i_f64;
            p /= i_f64 - xmu;
            q /= i_f64 + xmu;
            let del = c * (ff + r * q);
            sum += del;
            let del1 = c * p - i_f64 * del;
            sum1 += del1;
            if del.abs() < (1f64 + sum.abs()) * EPS {
                break;
            }
            i += 1;
        }
        if i > MAXIT {
            panic!("besseljy: failure to converge in cf1");
        }
        rymu = -sum;
        ry1 = -sum1 / x2;
    } else {
        let (h, isign) = match j_log_derivative(nu, x) {
            Some(res) => res,
            None => panic!("x too large in besseljy; try asymptotic expansion"),
        };
        // J and J' at the order nu, up to a common factor, and from there down to xmu
        // (DLMF 10.6.2)
        let mut rjl = isign;
        let mut rjpl = h * rjl;
        let mut exponent = 0f64;
        for k in 0..nl {
            let order = nu - k as f64;
            let rjtemp = order * xi * rjl + rjpl;
            rjpl = (order - 1f64) * xi * rjtemp - rjl;
            rjl = rjtemp;
            exponent += rescale(&mut rjl, &mut rjpl);
            if exponent > 1024f64 {
                // |J| <= 1 at the lower order, so J_nu(x) < 2^-1536
                return (0f64, f64::NEG_INFINITY, 0f64, f64::INFINITY);
            }
        }
        if rjl == 0f64 {
            rjl = EPS;
        }
        let f = rjpl / rjl;
        let mut a = 0.25 - xmu2;
        let mut p = -0.5 * xi;
        let mut q = 1f64;
        let br = 2f64 * x;
        let mut bi = 2f64;
        let mut fact = a * xi / (p * p + q * q);
        let mut cr = br + q * fact;
        let mut ci = bi + p * fact;
        let mut den = br * br + bi * bi;
        let mut dr = br / den;
        let mut di = -bi / den;
        let dlr = cr * dr - ci * di;
        let dli = cr * di + ci * dr;
        let temp = p * dlr - q * dli;
        q = p * dli + q * dlr;
        p = temp;
        let mut i = 1usize;
        while i < MAXIT {
            let i_f64 = i as f64;
            a += 2f64 * i_f64;
            bi += 2f64;
            dr = a * dr + br;
            di = a * di + bi;
            if dr.abs() + di.abs() < FPMIN {
                dr = FPMIN;
            }
            fact = a / (cr * cr + ci * ci);
            cr = br + cr * fact;
            ci = bi - ci * fact;
            if cr.abs() + ci.abs() < FPMIN {
                cr = FPMIN;
            }
            den = dr * dr + di * di;
            dr /= den;
            di /= -den;
            let dlr = cr * dr - ci * di;
            let dli = cr * di + ci * dr;
            let temp = p * dlr - q * dli;
            q = p * dli + q * dlr;
            p = temp;
            if (dlr - 1f64).abs() + dli.abs() < EPS {
                break;
            }
            i += 1;
        }
        if i >= MAXIT {
            panic!("besseljy: failure to converge in cf2");
        }
        let gam = (p - f) / q;
        let rjmu_temp = (w / ((p - f) * gam + q)).sqrt();
        let rjmu = if rjl < 0f64 { -rjmu_temp } else { rjmu_temp };
        rymu = gam * rjmu;
        let rymup = rymu * (p + q / gam);
        ry1 = xmu * xi * rymu - rymup;
        jo = ldexp(isign * (rjmu / rjl), -exponent as i32);
        jpo = h * jo;
    }
    let mut exponent = 0f64;
    for i in 1..=nl {
        if ry1.is_infinite() || exponent > 512f64 {
            return (jo, f64::NEG_INFINITY, jpo, f64::INFINITY);
        }
        let rytemp = (xmu + i as f64) * xi2 * ry1 - rymu;
        rymu = ry1;
        ry1 = rytemp;
        exponent += rescale(&mut ry1, &mut rymu);
    }
    let yo = ldexp(rymu, exponent as i32);
    let ypo = ldexp(nu * xi * rymu - ry1, exponent as i32);

    (jo, yo, jpo, if ypo.is_nan() { f64::INFINITY } else { ypo })
}

/// Calculate the modified Bessel functions of the first and second kind for non-integer order
///
/// # Arguments
///
/// * `nu` - The order of the Bessel function (non-negative real number)
/// * `x` - The input value (positive real number)
///
/// # Returns
///
/// * `I_nu(x)` - Modified Bessel function of the first kind
/// * `K_nu(x)` - Modified Bessel function of the second kind
/// * `I_nu'(x)` - Derivative of the modified Bessel function of the first kind
/// * `K_nu'(x)` - Derivative of the modified Bessel function of the second kind
///
/// # Panics
///
/// Panics if `x` ≤ 0 or if `nu` < 0.
/// Also panics if `x` is too large or if the function fails to converge.
#[rustfmt::skip]
pub fn besselik(nu: f64, x: f64) -> (f64, f64, f64, f64) {
    const MAXIT: usize = 10000;
    const EPS: f64 = f64::EPSILON;
    const XMIN: f64 = 2.0;
    const PI: f64 = std::f64::consts::PI;

    if x <= 0f64 || nu < 0f64 {
        panic!("bad arguments in besselik");
    }
    if x > 2.0 * nu + 1000.0 {
        // I_nu(x) > e^1000 and K_nu(x) < e^-1000
        return (f64::INFINITY, 0f64, f64::INFINITY, 0f64);
    }
    let nl = (nu + 0.5) as usize;
    let xmu = nu - nl as f64;
    let xmu2 = xmu.powi(2);
    let xi = 1.0 / x;
    let xi2 = 2.0 * xi;
    // More than the power of two that keeps e^x I_nu(x) from underflowing
    let limit = 1.5 * x + 1600.0;

    let io: f64;
    let ipo: f64;
    // K is formed without the factor e^(-decay)
    let decay: f64;
    let mut rkmu: f64;
    let mut rk1: f64;
    if x < XMIN {
        let x2 = 0.5 * x;
        io = power_series(nu, x2, 1f64);
        ipo = nu * (io / x) + power_series(nu + 1f64, x2, 1f64);
        decay = 0f64;
        let pimu = PI * xmu;
        let fact = if pimu.abs() < EPS {
            1f64
        } else {
            pimu / pimu.sin()
        };
        let d = -x2.ln();
        let e = xmu * d;
        let fact2 = if e.abs() < EPS { 1f64 } else { e.sinh() / e };
        let xx = 8.0 * xmu.powi(2) - 1f64;
        let gam1 = chebev(xx, &C1, 7);
        let gam2 = chebev(xx, &C2, 8);
        let gampl = gam2 - xmu * gam1;
        let gammi = gam2 + xmu * gam1;
        let mut ff = fact * (gam1 * e.cosh() + gam2 * fact2 * d);
        let mut sum = ff;
        let e = e.exp();
        let mut p = 0.5 * e / gampl;
        let mut q = 0.5 / (e * gammi);
        let mut c = 1f64;
        let d = x2.powi(2);
        let mut sum1 = p;
        let mut i = 1usize;
        while i <= MAXIT {
            let i_f64 = i as f64;
            ff = (i_f64 * ff + p + q) / (i_f64 * i_f64 - xmu2);
            c *= d / i_f64;
            p /= i_f64 - xmu;
            q /= i_f64 + xmu;
            let del = c * ff;
            sum += del;
            let del1 = c * (p - i_f64 * ff);
            sum1 += del1;
            if del.abs() < sum.abs() * EPS {
                break;
            }
            i += 1;
        }
        if i > MAXIT {
            panic!("besselik: failure to converge in cf1");
        }
        rkmu = sum;
        rk1 = sum1 / x2;
    } else {
        let log_derivative = match i_log_derivative(nu, x) {
            Some(res) => res,
            None => panic!("x too large in besselik; try asymptotic expansion"),
        };
        // I and I' at the order nu, up to a common factor, and from there down to xmu
        // (DLMF 10.29.2)
        let mut ril = 1f64;
        let mut ripl = log_derivative;
        let mut exponent = 0f64;
        for k in 0..nl {
            let order = nu - k as f64;
            let ritemp = order * xi * ril + ripl;
            ripl = (order - 1f64) * xi * ritemp + ril;
            ril = ritemp;
            exponent += rescale(&mut ril, &mut ripl);
            if exponent > limit {
                return (0f64, f64::INFINITY, 0f64, f64::NEG_INFINITY);
            }
        }
        let f = ripl / ril;
        let mut b = 2.0 * (1.0 + x);
        let mut d = 1f64 / b;
        let mut h = d;
        let mut delh = d;
        let mut q1 = 0f64;
        let mut q2 = 1f64;
        let a1 = 0.25 - xmu2;
        let mut q = a1;
        let mut c = a1;
        let mut a = -a1;
        let mut s = 1.0 + q * delh;
        let mut i = 1usize;
        while i < MAXIT {
            let i_f64 = i as f64;
            a -= 2.0 * i_f64;
            c = -a * c / (i_f64 + 1.0);
            let q_new = (q1 - b * q2) / a;
            q1 = q2;
            q2 = q_new;
            q += c * q_new;
            b += 2.0;
            d = 1.0 / (b + a * d);
            delh *= b * d - 1.0;
            h += delh;
            let dels = q * delh;
            s += dels;
            if (dels / s).abs() <= EPS {
                break;
            }
            i += 1;
        }
        if i >= MAXIT {
            panic!("besselik: failure to converge in cf2");
        }
        h *= a1;
        rkmu = (PI / (2.0 * x)).sqrt() / s;
        rk1 = rkmu * (xmu + x + 0.5 - h) * xi;
        decay = x;
        // The Wronskian (DLMF 10.28.2) for I at the order xmu
        let rkmup = xmu * xi * rkmu - rk1;
        let rimu = xi / (f * rkmu - rkmup);
        io = times_exp(rimu / ril, x, -exponent);
        ipo = log_derivative * io;
    }
    let mut exponent = 0f64;
    for i in 1..=nl {
        if rk1.is_infinite() || exponent > limit {
            return (io, f64::INFINITY, ipo, f64::NEG_INFINITY);
        }
        let i_f64 = i as f64;
        let rktemp = (xmu + i_f64) * xi2 * rk1 + rkmu;
        rkmu = rk1;
        rk1 = rktemp;
        exponent += rescale(&mut rk1, &mut rkmu);
    }
    let ko = times_exp(rkmu, -decay, exponent);
    let kpo = times_exp(nu * xi * rkmu - rk1, -decay, exponent);

    (
        io,
        ko,
        ipo,
        if kpo.is_nan() { f64::NEG_INFINITY } else { kpo },
    )
}

/// Calculates the Bessel functions of the first and second kind for non-integer order.
///
/// # Arguments
///
/// - `nu` - The order of the Bessel function (non-negative real number)
/// - `x` - The input value (positive real number)
///
/// # Returns
///
/// A tuple (J_nu(x), Y_nu(x)) containing the values of the Bessel functions of the first and second kind
#[allow(non_snake_case)]
#[rustfmt::skip]
pub fn Jnu_Ynu(nu: f64, x: f64) -> (f64, f64) {
    let (jo, yo, _, _) = besseljy(nu, x);
    (jo, yo)
}

/// Calculates the modified Bessel functions of the first and second kind for non-integer order.
///
/// # Arguments
///
/// - `nu` - The order of the Bessel function (non-negative real number)
/// - `x` - The input value (positive real number)
///
/// # Returns
///
/// A tuple (I_nu(x), K_nu(x)) containing the values of the modified Bessel functions of the first and second kind
#[allow(non_snake_case)]
#[rustfmt::skip]
pub fn Inu_Knu(nu: f64, x: f64) -> (f64, f64) {
    let (io, ko, _, _) = besselik(nu, x);
    (io, ko)
}

#[rustfmt::skip]
fn chebev(x: f64, c: &[f64], m: usize) -> f64 {
    let mut d = 0f64;
    let mut dd = 0f64;
    for j in (1..m).rev() {
        let sv = d;
        d = 2f64 * x * d - dd + c[j];
        dd = sv;
    }
    x * d - dd + 0.5 * c[0]
}

#[rustfmt::skip]
const C1: [f64; 7] = [
    -1.142022680371168e0,
    6.5165112670737e-3,
    3.087090173086e-4,
    -3.4706269649e-6,
    6.9437664e-9,
    3.67795e-11,
    -1.356e-13,
];

#[rustfmt::skip]
const C2: [f64; 8] = [
    1.843740587300905e0,
    -7.68528408447867e-2,
    1.2719271366546e-3,
    -4.9717367042e-6,
    -3.31261198e-8,
    2.423096e-10,
    -1.702e-13,
    -1.49e-15,
];

#[rustfmt::skip]
fn poly(x: f64, coef: &[f64], n: usize) -> f64 {
    let mut ans = coef[n];
    for i in (0..n).rev() {
        ans = ans * x + coef[i];
    }
    ans
}

/// Modified Bessel function of the first kind (n=0)
#[rustfmt::skip]
fn i0(x: f64) -> f64 {
    let ax = x.abs();
    if ax < 15f64 {
        let y = x.powi(2);
        poly(y, &I0P, 13) / poly(225f64 - y, &I0Q, 4)
    } else {
        let z = 1f64 - 15f64 / ax;
        // In two steps, because e^x overflows before I_0(x) does
        let root = (0.5 * ax).exp();
        root * poly(z, &I0PP, 4) / (ax.sqrt() * poly(z, &I0QQ, 5)) * root
    }
}

/// Modified Bessel function of the first kind (n=1)
#[rustfmt::skip]
fn i1(x: f64) -> f64 {
    let ax = x.abs();
    if ax < 15f64 {
        let y = x.powi(2);
        x * poly(y, &I1P, 13) / poly(225f64 - y, &I1Q, 4)
    } else {
        let z = 1f64 - 15f64 / ax;
        let root = (0.5 * ax).exp();
        with_parity(
            1,
            x,
            root * poly(z, &I1PP, 4) / (ax.sqrt() * poly(z, &I1QQ, 5)) * root,
        )
    }
}

#[rustfmt::skip]
const TWOOPI: f64 = core::f64::consts::FRAC_2_PI;

#[rustfmt::skip]
const I0P: [f64; 14] = [
    9.999999999999997e-1,
    2.466405579426905e-1,
    1.478980363444585e-2,
    3.826_993_559_940_36e-4,
    5.395676869878828e-6,
    4.700912200921704e-8,
    2.733894920915608e-10,
    1.115830108455192e-12,
    3.301093025084127e-15,
    7.209167098020555e-18,
    1.166898488777214e-20,
    1.378948246502109e-23,
    1.124884061857506e-26,
    5.498556929587117e-30,
];

#[rustfmt::skip]
const I0Q: [f64; 5] = [
    4.463598170691436e-1,
    1.702205745042606e-3,
    2.792125684538934e-6,
    2.369902034785866e-9,
    8.965900179621208e-13,
];

#[rustfmt::skip]
const I0PP: [f64; 5] = [
    1.192_273_748_120_67e-1,
    1.947452015979746e-1,
    7.629241821600588e-2,
    8.474_903_580_801_55e-3,
    2.023821945835647e-4,
];

#[rustfmt::skip]
const I0QQ: [f64; 6] = [
    2.962898424533095e-1,
    4.866115913196384e-1,
    1.938352806477617e-1,
    2.261671093400046e-2,
    6.450448095075585e-4,
    1.529_835_782_400_45e-6,
];

#[rustfmt::skip]
const I1P: [f64; 14] = [
    5e-1,
    6.090824836578078e-2,
    2.407_288_574_545_34e-3,
    4.622311145544158e-5,
    5.161743818147913e-7,
    3.712362374847555e-9,
    1.833983433811517e-11,
    6.493125133990706e-14,
    1.693074927497696e-16,
    3.299609473102338e-19,
    4.813071975603122e-22,
    5.164_275_442_089_09e-25,
    3.846870021788629e-28,
    1.712948291408736e-31,
];

#[rustfmt::skip]
const I1Q: [f64; 5] = [
    4.665973211630446e-1,
    1.677754477613006e-3,
    2.583049634689725e-6,
    2.045930934253556e-9,
    7.166133240195285e-13,
];

#[rustfmt::skip]
const I1PP: [f64; 5] = [
    1.286515211317124e-1,
    1.930915272916783e-1,
    6.965689298161343e-2,
    7.345978783504595e-3,
    1.963602129240502e-4,
];

#[rustfmt::skip]
const I1QQ: [f64; 6] = [
    3.309385098860755e-1,
    4.878218424097628e-1,
    1.663088501568696e-1,
    1.473541892809522e-2,
    1.964131438571051e-4,
    -1.034524660214173e-6,
];
