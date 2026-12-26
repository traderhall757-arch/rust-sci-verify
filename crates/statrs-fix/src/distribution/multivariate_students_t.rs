//! The multivariate Student's t density (findings 137, 211 and 284) and variance
//! (finding 285), from the Cholesky factor and without large terms that cancel.

use super::internal::{self, SplitDensity};
use super::multivariate_normal::{density_normalization, density_split};
use crate::function::beta;
use core::f64::consts::PI;
use nalgebra::{Cholesky, DMatrix, Dim, DimMin, Dyn, OMatrix, OVector};
use statrs::distribution::{Continuous, MultivariateStudentError};
use statrs::statistics::VarianceN;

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
    /// The factor whose logarithm is `ln_pdf_const`, unless it is no normal `f64`.
    pdf_const: f64,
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

        match Cholesky::new(scale.clone()) {
            None => Err(MultivariateStudentError::CholeskyFailed),
            Some(cholesky_decomp) => {
                let precision = cholesky_decomp.inverse();
                let scale_chol_decomp = cholesky_decomp.unpack();
                let (normal, ln_normal) = density_normalization(&scale_chol_decomp);
                let (ratio, ln_ratio) = gamma_ratio(freedom, dim);
                Ok(MultivariateStudent {
                    scale_chol_decomp,
                    location,
                    scale,
                    freedom,
                    precision,
                    ln_pdf_const: ln_normal + ln_ratio,
                    pdf_const: normal * ratio,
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
    /// The density at `x`, `c exp(-e)` with `c` from the constructor and
    ///
    /// `e = (v + p) / 2 ln(1 + q / v)`, `q = |inv(L) (x - μ)|²`
    ///
    /// for `v` degrees of freedom, `p` variables and `Σ = L Lᵀ`; `e = q / 2` for an
    /// infinite `v`. `ln_1p` keeps the digits of a small `q / v`. `e` magnifies the
    /// rounding errors of `q / v` and `v + p`, so they are put back.
    fn density_split(&self, x: &OVector<f64, D>) -> SplitDensity {
        let constant = (self.pdf_const, self.ln_pdf_const);
        let v = self.freedom;
        if v.is_infinite() {
            return density_split(&self.location, &self.scale_chol_decomp, constant, x);
        }
        let mut z = x - &self.location;
        self.scale_chol_decomp
            .solve_lower_triangular_unchecked_mut(&mut z);
        let q = z.dot(&z);
        let u = q / v;
        let w = if ((1e-290..=1e300).contains(&q) && u.is_finite()) || q.is_nan() {
            u.ln_1p()
        } else {
            ln_1p_square(z.amax(), &z, v)
        };
        SplitDensity {
            factor: constant.0,
            ln_factor: constant.1,
            exponent: internal::two_product(0.5 * (v + x.len() as f64), w),
        }
    }
}

/// Verified accuracy: relative error of at most 5.9e-13 for `pdf`, and 5.7e-15 for `ln_pdf`
/// (absolute where the density is close to 1), for 1 to 12 variables with correlations up to
/// 0.9 and any degrees of freedom.
#[rustfmt::skip]
impl<D> Continuous<&OVector<f64, D>, f64> for MultivariateStudent<D>
where
    D: Dim + DimMin<D, Output = D>,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>
        + nalgebra::allocator::Allocator<D, D>
        + nalgebra::allocator::Allocator<D>,
{
    fn pdf(&self, x: &OVector<f64, D>) -> f64 {
        self.density_split(x).value()
    }

    fn ln_pdf(&self, x: &OVector<f64, D>) -> f64 {
        self.density_split(x).ln()
    }
}

/// `ln(1 + |z|² / v)`, where the square may leave the range of `f64`, from the
/// largest entry of `z` by size.
#[rustfmt::skip]
fn ln_1p_square<D>(largest: f64, z: &OVector<f64, D>, v: f64) -> f64
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>,
{
    if largest == 0.0 {
        return 0.0;
    }
    let size = z
        .iter()
        .map(|z_i| (z_i / largest) * (z_i / largest))
        .sum::<f64>()
        .sqrt();
    let root = largest * size / v.sqrt();
    let u = root * root;
    if u.is_finite() {
        u.ln_1p()
    } else {
        // ln(1 + u) = ln u to rounding.
        2.0 * (largest.ln() + size.ln()) - v.ln()
    }
}

/// `Γ((v + p) / 2) (2 / v)^(p / 2) / Γ(v / 2)` for `v` degrees of freedom and `p`
/// variables, by which the constant of the density differs from that of the normal
/// distribution, and its logarithm. 1 for an infinite `v`.
///
/// A difference of `ln_gamma` values loses about `v ln(v)` units in the last place. By
/// `Γ(z + 1) = z Γ(z)` the ratio is the product of `1 + 2 j / v` for `j < p / 2` and, for
/// an odd `p`, of the ratio for one variable and `v + p - 1` degrees of freedom, which
/// the beta function gives (DLMF 5.12.1) as for Student's t distribution.
#[rustfmt::skip]
fn gamma_ratio(v: f64, p: usize) -> (f64, f64) {
    if v.is_infinite() {
        return (1.0, 0.0);
    }
    let (mut product, mut sum) = (1.0, 0.0);
    if p % 2 == 1 {
        let w = v + (p - 1) as f64;
        let factor = if w.is_normal() {
            (2.0 * PI).sqrt() / (v.sqrt() * beta::beta(0.5 * w, 0.5))
        } else {
            // B(w / 2, 1 / 2) is 2 / w to rounding, and can overflow.
            (0.5 * PI * v).sqrt()
        };
        (product, sum) = (factor, factor.ln());
    }
    for j in 1..p / 2 {
        let u = (2 * j) as f64 / v;
        let ln = if u.is_finite() {
            u.ln_1p()
        } else {
            ((2 * j) as f64).ln() - v.ln()
        };
        sum += ln;
        product *= 1.0 + u;
    }
    (product, sum)
}

/// Verified accuracy: relative error of at most 2.5e-16.
#[rustfmt::skip]
impl<D> VarianceN<OMatrix<f64, D, D>> for MultivariateStudent<D>
where
    D: Dim,
    nalgebra::DefaultAllocator:
        nalgebra::allocator::Allocator<D> + nalgebra::allocator::Allocator<D, D>,
{
    fn variance(&self) -> Option<OMatrix<f64, D, D>> {
        if self.freedom > 2. {
            // The quotient first: scale * freedom can overflow.
            let factor = if self.freedom.is_infinite() {
                1.0
            } else {
                self.freedom / (self.freedom - 2.)
            };
            Some(self.scale.clone() * factor)
        } else {
            None
        }
    }
}
