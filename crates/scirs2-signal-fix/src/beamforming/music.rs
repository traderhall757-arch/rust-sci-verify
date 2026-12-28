//! `scirs2_signal::beamforming::music`'s root-MUSIC with the fix. `MUSICEstimator` and `TlsESPRIT`, which
//! take their eigenvectors from the same function, have no copy here; unit tests in the patch check them.

use scirs2_core::numeric::Complex64;
use scirs2_signal::beamforming::music::RootMUSICResult;
use scirs2_signal::error::{SignalError, SignalResult};
use std::f64::consts::PI;

/// Root-MUSIC (Barabell 1983): directions of arrival at a uniform line of sensors.
#[rustfmt::skip]
pub struct RootMUSIC {
    /// Number of array elements
    n_elements: usize,
    /// Number of sources
    n_sources: usize,
    /// Element spacing in wavelengths
    element_spacing: f64,
}

impl RootMUSIC {
    /// An estimator for `n_elements` sensors `element_spacing` wavelengths apart.
    ///
    /// # Errors
    ///
    /// If there are fewer than 2 sensors, no source or as many as sensors, or the spacing is not positive.
    #[rustfmt::skip]
    pub fn new(n_elements: usize, n_sources: usize, element_spacing: f64) -> SignalResult<Self> {
        if n_elements < 2 {
            return Err(SignalError::ValueError(
                "Root-MUSIC requires at least 2 elements".to_string(),
            ));
        }
        if n_sources == 0 || n_sources >= n_elements {
            return Err(SignalError::ValueError(format!(
                "n_sources ({}) must be in [1, {})",
                n_sources, n_elements
            )));
        }
        if element_spacing <= 0.0 {
            return Err(SignalError::ValueError(
                "element_spacing must be positive".to_string(),
            ));
        }
        Ok(Self {
            n_elements,
            n_sources,
            element_spacing,
        })
    }

    /// The directions in radians, from the covariance matrix of the sensors: the angles of the roots
    /// inside the unit circle and nearest to it of the polynomial that the noise's eigenvectors give.
    ///
    /// Within 2e-15 of the reference on `root_music`, relative to max(|value|, scale).
    ///
    /// # Errors
    ///
    /// If the matrix has the wrong size, or its eigenvalues or the roots are not found.
    #[rustfmt::skip]
    pub fn estimate_from_covariance(
        &self,
        covariance: &[Vec<Complex64>],
    ) -> SignalResult<RootMUSICResult> {
        let m = self.n_elements;
        if covariance.len() != m {
            return Err(SignalError::DimensionMismatch(format!(
                "Covariance size {} does not match n_elements {}",
                covariance.len(),
                m
            )));
        }

        let mut cov_flat = vec![Complex64::new(0.0, 0.0); m * m];
        for i in 0..m {
            for j in 0..m {
                cov_flat[i * m + j] = covariance[i][j];
            }
        }

        let (eigenvalues, eigenvectors) = hermitian_eig_flat(&cov_flat, m)?;
        let noise_evecs = &eigenvectors[self.n_sources..];

        // Build noise subspace projection matrix C = E_n E_n^H (m x m)
        let mut c_mat = vec![Complex64::new(0.0, 0.0); m * m];
        for ev in noise_evecs {
            for i in 0..m {
                for j in 0..m {
                    c_mat[i * m + j] += ev[i] * ev[j].conj();
                }
            }
        }

        // Build polynomial coefficients
        // C(z) = sum_{k=-(m-1)}^{m-1} c_k z^k
        let poly_len = 2 * m - 1;
        let mut poly = vec![Complex64::new(0.0, 0.0); poly_len];
        for i in 0..m {
            for j in 0..m {
                let k = (i as isize) - (j as isize) + (m as isize - 1);
                poly[k as usize] += c_mat[i * m + j];
            }
        }

        // Find roots via companion matrix
        let roots = find_polynomial_roots(&poly)?;

        // With z also 1 / conj(z) is a root, since C is Hermitian. Take the pairs closest to the
        // unit circle, and of each the root inside (or on) it.
        let distance = |z: &Complex64| z.norm().ln().abs();
        let mut left = roots;
        let mut selected = Vec::with_capacity(self.n_sources);
        while selected.len() < self.n_sources {
            let Some(root) = take_smallest(&mut left, distance) else {
                break;
            };
            let mirrored = root.conj().inv();
            let partner = take_smallest(&mut left, |z| (z - mirrored).norm()).unwrap_or(root);
            selected.push(if partner.norm() < root.norm() {
                partner
            } else {
                root
            });
        }

        // Convert roots to DOA angles. C(z) is 0 at the conjugate of the steering vector's
        // exp(-2 pi i d sin(theta)), since C[i][j] is multiplied by z^(i - j).
        let doa_estimates: Vec<f64> = selected
            .iter()
            .filter(|z| z.norm() > 0.0) // 0 has no angle
            .filter_map(|&z| {
                let phase = z.arg();
                let sin_theta = phase / (2.0 * PI * self.element_spacing);
                if sin_theta.abs() <= 1.0 {
                    Some(sin_theta.asin())
                } else {
                    None
                }
            })
            .collect();

        Ok(RootMUSICResult {
            doa_estimates,
            roots: selected,
            eigenvalues,
        })
    }
}

/// The sweeps after which `hermitian_eig_flat` gives up.
#[rustfmt::skip]
const MAX_JACOBI_SWEEPS: usize = 60;

/// The eigenvalues of a Hermitian matrix, falling, and orthonormal eigenvectors, by Jacobi's method
/// (Forsythe and Henrici 1960).
#[rustfmt::skip]
pub(super) fn hermitian_eig_flat(
    matrix: &[Complex64],
    n: usize,
) -> SignalResult<(Vec<f64>, Vec<Vec<Complex64>>)> {
    if matrix.len() != n * n {
        return Err(SignalError::DimensionMismatch(format!(
            "Matrix length {} does not match n={} (expected {})",
            matrix.len(),
            n,
            n * n
        )));
    }

    let mut a = matrix.to_vec();
    let mut v = vec![Complex64::new(0.0, 0.0); n * n];
    for i in 0..n {
        v[i * n + i] = Complex64::new(1.0, 0.0);
    }
    let largest = a.iter().map(|x| x.norm()).fold(0.0, f64::max);

    let mut converged = false;
    for _ in 0..MAX_JACOBI_SWEEPS {
        converged = true;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                let size = apq.norm();
                if size <= f64::EPSILON * largest {
                    continue;
                }
                converged = false;

                // The rotation of the columns p and q that makes this element 0
                let phase = apq / size;
                let tau = (a[q * n + q].re - a[p * n + p].re) / (2.0 * size);
                let tangent = tau.signum() / (tau.abs() + tau.hypot(1.0));
                let cosine = 1.0 / tangent.hypot(1.0);
                let sine = phase * (tangent * cosine);
                for m in [&mut a, &mut v] {
                    for r in 0..n {
                        let (x, y) = (m[r * n + p], m[r * n + q]);
                        m[r * n + p] = x * cosine - y * sine.conj();
                        m[r * n + q] = x * sine + y * cosine;
                    }
                }
                for r in 0..n {
                    let (x, y) = (a[p * n + r], a[q * n + r]);
                    a[p * n + r] = x * cosine - y * sine;
                    a[q * n + r] = x * sine.conj() + y * cosine;
                }
            }
        }
        if converged {
            break;
        }
    }
    if !converged {
        return Err(SignalError::ComputationError(
            "The eigenvalues of the covariance matrix were not found".to_string(),
        ));
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| a[j * n + j].re.total_cmp(&a[i * n + i].re));
    let eigenvalues = order.iter().map(|&k| a[k * n + k].re).collect();
    let eigenvectors = order
        .iter()
        .map(|&k| (0..n).map(|row| v[row * n + k]).collect())
        .collect();

    Ok((eigenvalues, eigenvectors))
}

/// Takes the element with the smallest key out of a list.
#[rustfmt::skip]
fn take_smallest(list: &mut Vec<Complex64>, key: impl Fn(&Complex64) -> f64) -> Option<Complex64> {
    let smallest = (0..list.len()).min_by(|&a, &b| key(&list[a]).total_cmp(&key(&list[b])))?;
    Some(list.remove(smallest))
}

/// The steps after which `find_polynomial_roots` gives up.
#[rustfmt::skip]
const MAX_ROOT_STEPS: usize = 500;

/// The roots of a polynomial with complex coefficients, lowest power first (Aberth 1973).
#[rustfmt::skip]
fn find_polynomial_roots(coeffs: &[Complex64]) -> SignalResult<Vec<Complex64>> {
    let size = coeffs.iter().map(|c| c.norm()).fold(0.0, f64::max);
    let counts = |c: &Complex64| c.norm() > 1e-15 * size;
    let (Some(at_zero), Some(last)) = (
        coeffs.iter().position(counts),
        coeffs.iter().rposition(counts),
    ) else {
        return Ok(Vec::new());
    };
    let coeffs = &coeffs[at_zero..=last];
    let degree = coeffs.len() - 1;

    // Start on the unit circle, where the roots of interest are, at angles without symmetry
    let mut roots: Vec<Complex64> = (0..degree)
        .map(|k| Complex64::from_polar(1.0, (2.0 * PI * k as f64 + 0.7) / degree as f64))
        .collect();
    let mut done = vec![false; degree];

    for _ in 0..MAX_ROOT_STEPS {
        for i in 0..degree {
            if done[i] {
                continue;
            }
            let z = roots[i];
            let Some(derivative) = logarithmic_derivative(coeffs, z) else {
                done[i] = true;
                continue;
            };
            let others: Complex64 = (0..degree)
                .filter(|&j| j != i)
                .map(|j| (z - roots[j]).inv())
                .sum();
            let step = (derivative - others).inv();
            roots[i] = z - step;
            done[i] = step.norm() <= f64::EPSILON * z.norm();
        }
        if done.iter().all(|&d| d) {
            roots.resize(degree + at_zero, Complex64::new(0.0, 0.0));
            return Ok(roots);
        }
    }

    Err(SignalError::ComputationError(
        "The roots of the polynomial were not found".to_string(),
    ))
}

/// p'(z) / p(z), or None where p(z) is within its rounding error.
#[rustfmt::skip]
fn logarithmic_derivative(coeffs: &[Complex64], z: Complex64) -> Option<Complex64> {
    fn horner<'a>(coeffs: impl Iterator<Item = &'a Complex64>, x: Complex64) -> Option<Complex64> {
        let size = x.norm();
        let zero = Complex64::new(0.0, 0.0);
        let (mut value, mut slope, mut bound) = (zero, zero, 0.0);
        for &c in coeffs {
            slope = slope * x + value;
            value = value * x + c;
            bound = bound * size + value.norm();
        }
        (value.norm() > 4.0 * f64::EPSILON * bound).then(|| slope / value)
    }

    if z.norm() <= 1.0 {
        horner(coeffs.iter().rev(), z)
    } else {
        // Outside the unit circle powers of z can overflow: with q(x) = x^n p(1/x), whose
        // coefficients are those of p in reverse, p'(z) / p(z) = x (n - x q'(x) / q(x)).
        let x = z.inv();
        let degree = (coeffs.len() - 1) as f64;
        horner(coeffs.iter(), x).map(|ratio| x * (degree - x * ratio))
    }
}
