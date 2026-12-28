//! `scirs2_signal::filter::application` with the fix.

use scirs2_core::ndarray::Array2;
use scirs2_core::numeric::{Complex64, Zero};
use scirs2_signal::error::{SignalError, SignalResult};

/// The response of the digital filter `b` / `a` at the frequency `w` in radians per sample:
/// `scipy.signal.freqz(b, a, worN=[w])`. Where only the denominator is 0 it is infinite, where
/// both are 0 it is NaN.
///
/// Within 1e-15 of the reference on `freqz`, relative to max(|h|, scale).
#[rustfmt::skip]
pub fn evaluate_transfer_function(b: &[f64], a: &[f64], w: f64) -> Complex64 {
    let evaluate = |coeffs: &[f64]| -> Complex64 {
        coeffs
            .iter()
            .enumerate()
            .map(|(k, &coeff)| Complex64::from_polar(1.0, -w * k as f64) * coeff)
            .sum()
    };

    let num_val = evaluate(b);
    let den_val = evaluate(a);

    if den_val.is_zero() && !num_val.is_zero() {
        Complex64::new(f64::INFINITY, 0.0)
    } else {
        num_val / den_val
    }
}

/// All roots of the polynomial with the coefficients `coeffs`, highest power first, as
/// `numpy.roots`: the eigenvalues of the companion matrix, refined by Newton's method where the
/// coefficients differ in size so much that small roots lose digits. Complex roots come in exact
/// pairs, side by side.
///
/// Within 1e-15 of the reference on `tf2zpk`, relative to the root's condition, and within 7e-15 on
/// 1,500 pairs of random polynomials up to degree 15 (finding 125, "Fix").
///
/// # Errors
///
/// If a coefficient is not finite, or the eigenvalues are not found (never seen: 44,489 random and
/// special polynomials up to degree 23, and 256 up to degree 298).
#[rustfmt::skip]
pub fn find_polynomial_roots(coeffs: &[f64]) -> SignalResult<Vec<Complex64>> {
    if coeffs.iter().any(|c| !c.is_finite()) {
        return Err(SignalError::ValueError(
            "Polynomial coefficients must be finite".to_string(),
        ));
    }
    let (Some(first), Some(last)) = (
        coeffs.iter().position(|&c| c != 0.0),
        coeffs.iter().rposition(|&c| c != 0.0),
    ) else {
        return Ok(Vec::new());
    };

    // The companion matrix, whose first row holds the coefficients
    let nonzero = &coeffs[first..=last];
    let n = nonzero.len() - 1;
    let mut companion = Array2::from_shape_fn((n, n), |(i, j)| {
        if i == 0 {
            -nonzero[j + 1] / nonzero[0]
        } else if i == j + 1 {
            1.0
        } else {
            0.0
        }
    });
    balance(&mut companion);
    let mut roots = hessenberg_eigenvalues(companion)
        .filter(|roots| roots.iter().all(|z| z.is_finite()))
        .ok_or_else(|| {
            SignalError::ComputationError("The roots of the polynomial were not found".to_string())
        })?;
    refine_roots(nonzero, &mut roots);

    // Each trailing zero coefficient is a root at 0
    roots.resize(coeffs.len() - 1 - first, Complex64::zero());
    Ok(roots)
}

/// Scales rows and columns to similar sizes (Parlett and Reinsch 1969).
#[rustfmt::skip]
fn balance(matrix: &mut Array2<f64>) {
    let n = matrix.nrows();
    let mut changed = true;
    while changed {
        changed = false;
        for k in 0..n {
            let others = || (0..n).filter(|&i| i != k);
            let column: f64 = others().map(|i| matrix[[i, k]].abs()).sum();
            let row: f64 = others().map(|i| matrix[[k, i]].abs()).sum();
            let factor = ((row / column).log2() / 2.0).round().exp2();
            if column * factor + row / factor < 0.95 * (column + row) {
                for i in 0..n {
                    matrix[[i, k]] *= factor;
                }
                for i in 0..n {
                    matrix[[k, i]] /= factor;
                }
                changed = true;
            }
        }
    }
}

/// The limit of steps for one eigenvalue or pair.
#[rustfmt::skip]
const MAX_QR_STEPS: usize = 100;

/// The double-shifted QR algorithm (Francis 1961 and 1962).
#[rustfmt::skip]
fn hessenberg_eigenvalues(mut h: Array2<f64>) -> Option<Vec<Complex64>> {
    let mut eigenvalues = Vec::with_capacity(h.nrows());
    // Rows and columns from `end` on are done.
    let mut end = h.nrows();
    let mut steps = 0;
    while end > 0 {
        let block = |k: usize| [h[[k, k]], h[[k, k + 1]], h[[k + 1, k]], h[[k + 1, k + 1]]];
        // The last block that a negligible subdiagonal element separates from the rest
        let negligible = |k: usize| {
            h[[k, k - 1]].abs() <= f64::EPSILON * (h[[k - 1, k - 1]].abs() + h[[k, k]].abs())
        };
        let start = (1..end).rev().find(|&k| negligible(k)).unwrap_or(0);
        if end - start == 1 {
            eigenvalues.push(Complex64::new(h[[start, start]], 0.0));
        } else if end - start == 2 {
            eigenvalues.extend(eigenvalues_of_two(block(start)));
        }
        if end - start <= 2 {
            end = start;
            steps = 0;
            continue;
        }

        if steps == MAX_QR_STEPS {
            return None;
        }
        steps += 1;

        // The two shifts are x +- sqrt(w). They are the eigenvalues of the last 2 x 2 block if
        // those are complex, and otherwise twice the one closer to its last element. Every tenth
        // step takes others, because there are matrices (of z^n - 1, for example) that a step
        // with those leaves as they are.
        let (x, w) = if steps % 10 == 0 {
            let size = h[[end - 1, end - 2]].abs() + h[[end - 2, end - 3]].abs();
            (0.75 * size, -0.4375 * size * size)
        } else {
            let [_, closer] = eigenvalues_of_two(block(end - 2));
            (closer.re, -closer.im * closer.im)
        };

        // First column of (H - shift 1)(H - shift 2), divided by the first subdiagonal element
        let corner = h[[start, start]];
        let mut column = [
            ((corner - x) * (corner - x) - w) / h[[start + 1, start]] + h[[start, start + 1]],
            (corner - x) + (h[[start + 1, start + 1]] - x),
            h[[start + 2, start + 1]],
        ];
        // Reflections of three (at the end two) rows and columns make the matrix similar to one
        // that starts with this column, and push what they leave below the subdiagonal out at
        // the end.
        for k in start..end - 1 {
            let count = (end - k).min(3);
            let largest = column[..count].iter().fold(0.0f64, |m, c| m.max(c.abs()));
            if largest > 0.0 {
                let mut v = column.map(|c| c / largest);
                v[count..].fill(0.0);
                let length = v.iter().map(|c| c * c).sum::<f64>().sqrt();
                v[0] += length.copysign(v[0]);
                let scale = 2.0 / v.iter().map(|c| c * c).sum::<f64>();
                for j in k.saturating_sub(1).max(start)..end {
                    let sum: f64 = (0..count).map(|i| v[i] * h[[k + i, j]]).sum();
                    for i in 0..count {
                        h[[k + i, j]] -= scale * sum * v[i];
                    }
                }
                for i in start..(k + 4).min(end) {
                    let sum: f64 = (0..count).map(|j| h[[i, k + j]] * v[j]).sum();
                    for j in 0..count {
                        h[[i, k + j]] -= scale * sum * v[j];
                    }
                }
            }
            for i in 0..(end - k - 1).min(3) {
                column[i] = h[[k + 1 + i, k]];
            }
        }
    }
    Some(eigenvalues)
}

/// The eigenvalues of the matrix [a, b; c, d].
#[rustfmt::skip]
fn eigenvalues_of_two([a, b, c, d]: [f64; 4]) -> [Complex64; 2] {
    let half = (a - d) / 2.0;
    let discriminant = half * half + b * c;
    if discriminant < 0.0 {
        let z = Complex64::new(d + half, (-discriminant).sqrt());
        return [z, z.conj()];
    }
    // Their differences to d, the larger one first; the product of the two is -b c
    let larger = half + discriminant.sqrt().copysign(half);
    let other = if larger == 0.0 { 0.0 } else { -b * c / larger };
    [d + larger, d + other].map(|x| Complex64::new(x, 0.0))
}

/// Newton's method for the roots that are well apart and off by more than rounding.
#[rustfmt::skip]
fn refine_roots(coeffs: &[f64], roots: &mut [Complex64]) {
    for i in 0..roots.len() {
        if roots[i].im < 0.0 {
            // The first of the pair is refined already.
            roots[i] = roots[i - 1].conj();
            continue;
        }
        for _ in 0..10 {
            let z = roots[i];
            let nearest = roots
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != i)
                .map(|(_, other)| (z - other).norm())
                .fold(f64::INFINITY, f64::min);
            match logarithmic_derivative(coeffs, z).map(|derivative| derivative.finv()) {
                Some(step) if step.norm() < 0.01 * nearest => roots[i] = z - step,
                _ => break,
            }
        }
    }
}

/// p'(z) / p(z), or None if p(z) is close to its rounding error (Adams 1967).
#[rustfmt::skip]
fn logarithmic_derivative(coeffs: &[f64], z: Complex64) -> Option<Complex64> {
    // q'(x) / q(x) by Horner's rule
    fn horner<'a>(coeffs: impl Iterator<Item = &'a f64>, x: Complex64) -> Option<Complex64> {
        let size = x.norm();
        let (mut value, mut slope, mut bound) = (Complex64::zero(), Complex64::zero(), 0.0);
        for &c in coeffs {
            slope = slope * x + value;
            value = value * x + c;
            bound = bound * size + value.norm();
        }
        (value.norm() > 32.0 * f64::EPSILON * bound).then(|| slope.fdiv(value))
    }

    if z.norm() <= 1.0 {
        horner(coeffs.iter(), z)
    } else {
        // Outside the unit circle powers of z can overflow: with q(x) = x^n p(1/x), whose
        // coefficients are those of p in reverse, p'(z) / p(z) = x (n - x q'(x) / q(x)).
        let x = z.finv();
        let degree = (coeffs.len() - 1) as f64;
        horner(coeffs.iter().rev(), x).map(|ratio| x * (degree - x * ratio))
    }
}

/// The monic polynomial with the given roots (the release's code).
#[rustfmt::skip]
pub(crate) fn polynomial_from_roots(roots: &[Complex64]) -> Vec<f64> {
    if roots.is_empty() {
        return vec![1.0];
    }

    // Start with polynomial: 1
    let mut poly = vec![Complex64::new(1.0, 0.0)];

    // Multiply by (z - root) for each root
    for root in leja_order(roots.to_vec()) {
        let mut new_poly = vec![Complex64::zero(); poly.len() + 1];

        // Multiply existing polynomial by z
        for (i, &coeff) in poly.iter().enumerate() {
            new_poly[i] += coeff;
        }

        // Subtract root times existing polynomial
        for (i, &coeff) in poly.iter().enumerate() {
            new_poly[i + 1] -= coeff * root;
        }

        poly = new_poly;
    }

    // Convert to real coefficients (imaginary parts should be small for conjugate pairs)
    poly.iter().map(|c| c.re).collect()
}

/// The filter with the magnitude response of `b` whose zeros are all inside the unit circle (or, for
/// `discretetime` false, in the left half plane).
///
/// Within 2e-12 of the largest coefficient on 600 random filters of degrees 1 to 10 (finding 249,
/// "Fix"); on the polynomials of `tf2zpk`, whose roots are all inside, the zeros stay.
///
/// # Errors
///
/// If `b` is empty, or as [`find_polynomial_roots`].
#[rustfmt::skip]
pub fn minimum_phase(b: &[f64], discretetime: bool) -> SignalResult<Vec<f64>> {
    if b.is_empty() {
        return Err(SignalError::ValueError(
            "Filter coefficients cannot be empty".to_string(),
        ));
    }

    // For constant filters, return as-is
    if b.len() == 1 {
        return Ok(b.to_vec());
    }

    // Find the roots (zeros) of the polynomial
    let zeros = find_polynomial_roots(b)?;

    // Convert non-minimum phase zeros to minimum phase
    let mut min_phase_zeros = Vec::new();
    let mut gain_adjustment = 1.0;

    for zero in zeros {
        if discretetime {
            // For discrete-_time: zeros inside unit circle are minimum phase
            if zero.norm() > 1.0 {
                // Reflect zero to its conjugate reciprocal: 1/conj(zero)
                let min_zero = 1.0 / zero.conj();
                min_phase_zeros.push(min_zero);
                // Adjust gain to preserve magnitude response
                gain_adjustment *= zero.norm();
            } else {
                min_phase_zeros.push(zero);
            }
        } else {
            // For continuous-_time: zeros with negative real parts are minimum phase
            if zero.re > 0.0 {
                // Reflect zero to negative real part: -conj(zero)
                let min_zero = -zero.conj();
                min_phase_zeros.push(min_zero);
                // Adjust gain to preserve magnitude response at s=0
                gain_adjustment *= -zero.re / min_zero.re;
            } else {
                min_phase_zeros.push(zero);
            }
        }
    }

    // Reconstruct polynomial from minimum phase zeros
    let mut min_phase_b = polynomial_from_roots(&min_phase_zeros);

    // Apply the gain: the leading coefficient of `b`, which the zeros don't hold, and the
    // adjustment for the reflected zeros
    let leading = b.iter().copied().find(|&coeff| coeff != 0.0);
    let gain = leading.unwrap_or(0.0) * gain_adjustment;
    for coeff in &mut min_phase_b {
        *coeff *= gain;
    }

    Ok(min_phase_b)
}

/// Orders points so that each is as far as possible from those before it (Leja's sequence).
#[rustfmt::skip]
fn leja_order(mut points: Vec<Complex64>) -> Vec<Complex64> {
    // The logarithm of the product, and for the first point its size
    let mut products: Vec<f64> = points.iter().map(|z| z.norm().ln()).collect();
    for done in 0..points.len() {
        // Two conjugate roots follow each other, so that the product stays real
        let conjugate = |i: usize| done > 0 && points[i] == points[done - 1].conj();
        let next = (done..points.len())
            .max_by(|&i, &j| {
                (conjugate(i).cmp(&conjugate(j))).then(products[i].total_cmp(&products[j]))
            })
            .unwrap_or(done);
        points.swap(done, next);
        products.swap(done, next);
        if done == 0 {
            products.fill(0.0);
        }
        for i in done + 1..points.len() {
            products[i] += (points[i] - points[done]).norm().ln();
        }
    }
    points
}
