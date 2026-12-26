//! The multivariate Student's t density for infinite degrees of freedom, which
//! is the patched normal density (findings 137 and 211). For finite degrees of freedom
//! it is statrs's own code, unchanged.

use super::internal::SplitDensity;
use super::multivariate_normal::{density_normalization, density_split};
use core::f64::consts::PI;
use nalgebra::{Cholesky, DMatrix, Dim, DimMin, Dyn, OMatrix, OVector};
use statrs::distribution::{Continuous, MultivariateStudentError};
use statrs::function::gamma;

/// The multivariate Student's t distribution, as
/// `statrs::distribution::MultivariateStudent`.
#[derive(Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct MultivariateStudent<D>
where
    D: Dim,
    nalgebra::DefaultAllocator:
        nalgebra::allocator::Allocator<D> + nalgebra::allocator::Allocator<D, D>,
{
    scale_chol_decomp: OMatrix<f64, D, D>,
    location: OVector<f64, D>,
    scale: OMatrix<f64, D, D>,
    freedom: f64,
    precision: OMatrix<f64, D, D>,
    ln_pdf_const: f64,
}

#[rustfmt::skip]
impl MultivariateStudent<Dyn> {
    /// The distribution with location `location`, scale matrix `scale`, column by column, and
    /// `freedom` degrees of freedom.
    pub fn new(
        location: Vec<f64>,
        scale: Vec<f64>,
        freedom: f64,
    ) -> Result<Self, MultivariateStudentError> {
        let dim = location.len();
        Self::new_from_nalgebra(location.into(), DMatrix::from_vec(dim, dim, scale), freedom)
    }
}

#[rustfmt::skip]
impl<D> MultivariateStudent<D>
where
    D: DimMin<D, Output = D>,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>
        + nalgebra::allocator::Allocator<D, D>
        + nalgebra::allocator::Allocator<D>,
{
    /// As `new`, from nalgebra's types.
    pub fn new_from_nalgebra(
        location: OVector<f64, D>,
        scale: OMatrix<f64, D, D>,
        freedom: f64,
    ) -> Result<Self, MultivariateStudentError> {
        let dim = location.len();

        if location.iter().any(|f| f.is_nan()) {
            return Err(MultivariateStudentError::LocationInvalid);
        }

        if !scale.is_square()
            || scale.lower_triangle() != scale.upper_triangle().transpose()
            || scale.iter().any(|f| f.is_nan())
        {
            return Err(MultivariateStudentError::ScaleInvalid);
        }

        if freedom.is_nan() || freedom <= 0.0 {
            return Err(MultivariateStudentError::FreedomInvalid);
        }

        if location.nrows() != scale.nrows() {
            return Err(MultivariateStudentError::DimensionMismatch);
        }

        let scale_det = scale.determinant();
        let ln_pdf_const = gamma::ln_gamma(0.5 * (freedom + dim as f64))
            - gamma::ln_gamma(0.5 * freedom)
            - 0.5 * (dim as f64) * (freedom * PI).ln()
            - 0.5 * scale_det.ln();

        match Cholesky::new(scale.clone()) {
            None => Err(MultivariateStudentError::CholeskyFailed),
            Some(cholesky_decomp) => {
                let precision = cholesky_decomp.inverse();
                Ok(MultivariateStudent {
                    scale_chol_decomp: cholesky_decomp.unpack(),
                    location,
                    scale,
                    freedom,
                    precision,
                    ln_pdf_const,
                })
            }
        }
    }
}

#[rustfmt::skip]
impl<D> MultivariateStudent<D>
where
    D: Dim,
    nalgebra::DefaultAllocator:
        nalgebra::allocator::Allocator<D> + nalgebra::allocator::Allocator<D, D>,
{
    /// The density at `x` for infinite degrees of freedom.
    fn normal_density(&self, x: &OVector<f64, D>) -> SplitDensity {
        let normalization = density_normalization(&self.scale_chol_decomp);
        density_split(&self.location, &self.scale_chol_decomp, normalization, x)
    }
}

/// Verified accuracy: that of `MultivariateNormal` for infinite degrees of freedom; not
/// checked for finite ones.
#[rustfmt::skip]
impl<D> Continuous<&OVector<f64, D>, f64> for MultivariateStudent<D>
where
    D: Dim + DimMin<D, Output = D>,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>
        + nalgebra::allocator::Allocator<D, D>
        + nalgebra::allocator::Allocator<D>,
{
    fn pdf(&self, x: &OVector<f64, D>) -> f64 {
        if self.freedom.is_infinite() {
            return self.normal_density(x).value();
        }

        let dv = x - &self.location;
        let exp_arg: f64 = (&self.precision * &dv).dot(&dv);
        let base_term = 1. + exp_arg / self.freedom;
        self.ln_pdf_const.exp() * base_term.powf(-(self.freedom + self.location.len() as f64) / 2.)
    }

    fn ln_pdf(&self, x: &OVector<f64, D>) -> f64 {
        if self.freedom.is_infinite() {
            return self.normal_density(x).ln();
        }

        let dv = x - &self.location;
        let exp_arg: f64 = (&self.precision * &dv).dot(&dv);
        let base_term = 1. + exp_arg / self.freedom;
        self.ln_pdf_const - (self.freedom + self.location.len() as f64) / 2. * base_term.ln()
    }
}
