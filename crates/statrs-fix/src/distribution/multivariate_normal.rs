//! The multivariate normal density from the Cholesky factor of the covariance
//! (findings 137 and 211): the determinant as a product with its exponent kept
//! apart, and the quadratic form by a triangular solve.

use super::internal::SplitDensity;
use core::f64::consts::{LN_2, PI};
use nalgebra::{Cholesky, DMatrix, DVector, Dim, DimMin, Dyn, OMatrix, OVector};
use statrs::distribution::{Continuous, MultivariateNormalError};

/// The multivariate normal distribution, as
/// `statrs::distribution::MultivariateNormal` but with the patched density.
#[derive(Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct MultivariateNormal<D>
where
    D: Dim,
    nalgebra::DefaultAllocator:
        nalgebra::allocator::Allocator<D> + nalgebra::allocator::Allocator<D, D>,
{
    cov_chol_decomp: OMatrix<f64, D, D>,
    mu: OVector<f64, D>,
    cov: OMatrix<f64, D, D>,
    precision: OMatrix<f64, D, D>,
    /// The normalization and its logarithm.
    pdf_const: (f64, f64),
}

type NormalizedConstructorArguments<D> = (OVector<f64, D>, OMatrix<f64, D, D>, Cholesky<f64, D>);

#[rustfmt::skip]
impl MultivariateNormal<Dyn> {
    /// A multivariate normal distribution with mean `mean` and covariance matrix `cov`, column by
    /// column; an error unless the matrix is symmetric and positive definite.
    pub fn new(mean: Vec<f64>, cov: Vec<f64>) -> Result<Self, MultivariateNormalError> {
        let mean = DVector::from_vec(mean);
        let cov = DMatrix::from_vec(mean.len(), mean.len(), cov);
        MultivariateNormal::new_from_nalgebra(mean, cov)
    }
}

/// An error unless `cov` is square, symmetric and without NaN.
#[rustfmt::skip]
fn check_cov<D>(cov: &OMatrix<f64, D, D>) -> Result<(), MultivariateNormalError>
where
    D: DimMin<D, Output = D>,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>
        + nalgebra::allocator::Allocator<D, D>
        + nalgebra::allocator::Allocator<D>,
{
    if !cov.is_square()
        || cov.lower_triangle() != cov.upper_triangle().transpose()
        || cov.iter().any(|f| f.is_nan())
    {
        Err(MultivariateNormalError::CovInvalid)
    } else {
        Ok(())
    }
}

/// Checks the arguments of the constructors and fills in the missing one.
#[rustfmt::skip]
fn normalize_constructor_arguments<D>(
    mean: OVector<f64, D>,
    covariance: Option<OMatrix<f64, D, D>>,
    cholesky: Option<Cholesky<f64, D>>,
) -> Result<NormalizedConstructorArguments<D>, MultivariateNormalError>
where
    D: DimMin<D, Output = D>,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>
        + nalgebra::allocator::Allocator<D, D>
        + nalgebra::allocator::Allocator<D>,
{
    // Check that mean is valid
    if mean.iter().any(|f| f.is_nan()) {
        return Err(MultivariateNormalError::MeanInvalid);
    }
    let n = mean.shape_generic().0;

    let cov: OMatrix<f64, D, D>;
    let chol: Cholesky<f64, D>;

    match (covariance, cholesky) {
        (None, None) => {
            panic!("Must pass either cov or cholesky to normalize_constructor_arguments")
        }
        (Some(c), None) => {
            // Check covariance and compute Cholesky
            check_cov(&c)?;
            if c.shape_generic().0 != n {
                return Err(MultivariateNormalError::DimensionMismatch);
            }
            chol = Cholesky::new(c.clone()).ok_or(MultivariateNormalError::CholeskyFailed)?;
            cov = c;
        }
        (None, Some(ch)) => {
            // Check cholesky and compute covariance
            let ch_inner = ch.unpack_dirty();
            if ch_inner.shape_generic().0 != n {
                return Err(MultivariateNormalError::DimensionMismatch);
            }
            chol = Cholesky::pack_dirty(ch_inner);

            let l = chol.l();
            cov = l.clone() * l.transpose();
        }
        (Some(c), Some(ch)) => {
            // Check both covariance and cholesky
            check_cov(&c)?;
            if c.shape_generic().0 != n {
                return Err(MultivariateNormalError::DimensionMismatch);
            }
            cov = c;

            let ch_inner = ch.unpack_dirty();
            if ch_inner.shape_generic().0 != n {
                return Err(MultivariateNormalError::DimensionMismatch);
            }
            chol = Cholesky::pack_dirty(ch_inner);
        }
    }

    Ok((mean, cov, chol))
}

#[rustfmt::skip]
impl<D> MultivariateNormal<D>
where
    D: DimMin<D, Output = D>,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>
        + nalgebra::allocator::Allocator<D, D>
        + nalgebra::allocator::Allocator<D>,
{
    /// As `new`, from nalgebra's types.
    pub fn new_from_nalgebra(
        mean: OVector<f64, D>,
        cov: OMatrix<f64, D, D>,
    ) -> Result<Self, MultivariateNormalError> {
        let (mean, cov, cholesky) = normalize_constructor_arguments(mean, Some(cov), None)?;
        Ok(Self::new_unchecked(mean, cov, cholesky))
    }

    /// From the mean and the Cholesky decomposition of the covariance matrix.
    pub fn new_from_cholesky(
        mean: OVector<f64, D>,
        cholesky: Cholesky<f64, D>,
    ) -> Result<Self, MultivariateNormalError> {
        let (mean, cov, cholesky) = normalize_constructor_arguments(mean, None, Some(cholesky))?;
        Ok(Self::new_unchecked(mean, cov, cholesky))
    }

    fn new_unchecked(
        mean: OVector<f64, D>,
        cov: OMatrix<f64, D, D>,
        cholesky: Cholesky<f64, D>,
    ) -> MultivariateNormal<D> {
        // Grab precision
        let precision = cholesky.inverse();
        let cov_chol_decomp = cholesky.unpack();

        MultivariateNormal {
            pdf_const: density_normalization(&cov_chol_decomp),
            cov_chol_decomp,
            mu: mean,
            cov,
            precision,
        }
    }
}

/// Verified accuracy: against mpmath, for up to 200 variables and standard deviations from
/// 1e-150 to 1e150, a relative error within what a careful method may lose (`mvn_rounding_bound`),
/// 1e-13 where the correlations are not next to 1; there `ln_pdf` loses about 2^-53 / (1 - r).
#[rustfmt::skip]
impl<D> Continuous<&OVector<f64, D>, f64> for MultivariateNormal<D>
where
    D: Dim,
    nalgebra::DefaultAllocator:
        nalgebra::allocator::Allocator<D> + nalgebra::allocator::Allocator<D, D>,
{
    fn pdf(&self, x: &OVector<f64, D>) -> f64 {
        density_split(&self.mu, &self.cov_chol_decomp, self.pdf_const, x).value()
    }

    fn ln_pdf(&self, x: &OVector<f64, D>) -> f64 {
        density_split(&self.mu, &self.cov_chol_decomp, self.pdf_const, x).ln()
    }
}

/// The normal density at `x` from the Cholesky factor `L` of the covariance,
/// `Σ = L Lᵀ`, and the result of [`density_normalization`]. Panics if `x` has
/// another dimension than `mu`.
///
/// The exponent is `(x - μ)ᵀ inv(Σ) (x - μ) / 2 = |inv(L) (x - μ)|² / 2`. The
/// triangular solve costs no more than a product with `inv(Σ)`, whose entries
/// can overflow or underflow, and loses fewer digits for correlations next to 1.
#[rustfmt::skip]
pub(super) fn density_split<D>(
    mu: &OVector<f64, D>,
    cov_chol: &OMatrix<f64, D, D>,
    (factor, ln_factor): (f64, f64),
    x: &OVector<f64, D>,
) -> SplitDensity
where
    D: Dim,
    nalgebra::DefaultAllocator:
        nalgebra::allocator::Allocator<D> + nalgebra::allocator::Allocator<D, D>,
{
    let mut z = x - mu;
    cov_chol.solve_lower_triangular_unchecked_mut(&mut z);
    SplitDensity {
        factor,
        ln_factor,
        exponent: (0.5 * z.dot(&z), 0.0),
    }
}

/// The normalization `((2 π)^d det(Σ))^(-1/2)` and its logarithm.
///
/// The determinant is the product of the squares of the diagonal of `L`: for
/// three strongly correlated variables an expansion of `det(Σ)` along a row
/// cancels, and the diagonal does not. The product is kept as `p 2^e` with `p`
/// in [1, 2), because `(2 π)^d det(Σ)` overflows or underflows in many
/// dimensions where the logarithm of the density is an ordinary number.
#[rustfmt::skip]
pub(super) fn density_normalization<D>(cov_chol: &OMatrix<f64, D, D>) -> (f64, f64)
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D, D>,
{
    let (mut p, mut e) = (1.0, 0);
    for i in 0..cov_chol.nrows() {
        for factor in [2. * PI, cov_chol[(i, i)], cov_chol[(i, i)]] {
            let (mantissa, exponent) = split_exponent(factor);
            let (product, carry) = split_exponent(p * mantissa);
            p = product;
            e += exponent + carry;
        }
    }
    // The root of 1 / (p 2^e), with an even exponent.
    if e % 2 != 0 {
        p *= 2.0;
        e -= 1;
    }
    let root = p.recip().sqrt();
    let normalization = root * 2f64.powi(-e / 2);
    if normalization.is_normal() {
        (normalization, normalization.ln())
    } else {
        (normalization, root.ln() - f64::from(e / 2) * LN_2)
    }
}

/// `x = m 2^e` with `m` in [1, 2) for a normal `x > 0`, and `(x, 0)` for 0 and
/// infinity. The diagonal of a Cholesky factor holds no subnormal number, as
/// it is made of square roots.
#[rustfmt::skip]
fn split_exponent(x: f64) -> (f64, i32) {
    if !x.is_normal() {
        return (x, 0);
    }
    let e = ((x.to_bits() >> 52) & 0x7ff) as i32 - 1023;
    let mantissa = f64::from_bits((x.to_bits() & ((1 << 52) - 1)) + (1023 << 52));
    (mantissa, e)
}
