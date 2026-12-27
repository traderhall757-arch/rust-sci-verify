//! The Dirichlet distribution's density without large terms that cancel (finding 283), and its
//! covariances without products that leave the range of `f64` (finding 297).

use super::internal::{product_deviance, two_product, two_sum};
use crate::function::gamma;
use crate::prec;
use nalgebra::{Dim, Dyn, OMatrix, OVector};
use statrs::distribution::{Continuous, DirichletError};
use statrs::statistics::VarianceN;

/// The Dirichlet distribution, as `statrs::distribution::Dirichlet` but with a density
/// in Loader's form.
#[derive(Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Dirichlet<D>
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>,
{
    alpha: OVector<f64, D>,
}

#[rustfmt::skip]
impl Dirichlet<Dyn> {
    /// The distribution with the parameters `alpha`; an error if there are fewer than two or one
    /// is not finite and positive.
    pub fn new(alpha: Vec<f64>) -> Result<Self, DirichletError> {
        Self::new_from_nalgebra(alpha.into())
    }
}

#[rustfmt::skip]
impl<D> Dirichlet<D>
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>,
{
    /// As `new`, from nalgebra's vector.
    pub fn new_from_nalgebra(alpha: OVector<f64, D>) -> Result<Self, DirichletError> {
        if alpha.len() < 2 {
            return Err(DirichletError::AlphaTooShort);
        }

        if alpha.iter().any(|&a_i| !a_i.is_finite() || a_i <= 0.0) {
            return Err(DirichletError::AlphaHasInvalidElements);
        }

        Ok(Self { alpha })
    }

    /// The logarithm of the density as an unevaluated sum.
    ///
    /// `ln Γ(Σ α_i) - Σ ln Γ(α_i)` and `Σ (α_i - 1) ln x_i` are of the size of `Σ α_i` and
    /// cancel. With `A = Σ α_i`, `R(z) = z^z e^-z / Γ(z)` (`gamma::rgamma_scaled`) and the
    /// deviances `D` of Loader ("Fast and Accurate Computation of Binomial
    /// Probabilities", 2000; `internal::deviance`) the same number is
    ///
    /// `Σ (ln R(α_i) - ln x_i - D(α_i, A x_i)) - ln R(A) + A (Σ x_i - 1)`,
    ///
    /// where no large terms cancel. The last one is not 0, as `Σ x_i` is only close to 1.
    ///
    /// # Panics
    ///
    /// As `pdf` and `ln_pdf` say.
    fn ln_density(&self, x: &OVector<f64, D>) -> (f64, f64) {
        if self.alpha.len() != x.len() {
            panic!("Arguments must have correct dimensions.");
        }

        let add = |sum: (f64, f64), term: (f64, f64)| {
            let (hi, lo) = two_sum(sum.0, term.0);
            (hi, sum.1 + (lo + term.1))
        };
        let total = self
            .alpha
            .iter()
            .fold((0.0, 0.0), |sum, &alpha_i| add(sum, (alpha_i, 0.0)));
        let mut excess = (-1.0, 0.0);
        let mut sum = (-gamma::rgamma_scaled(total.0).ln(), 0.0);
        for (&x_i, &alpha_i) in x.iter().zip(self.alpha.iter()) {
            assert!(
                (f64::MIN_POSITIVE..1.0).contains(&x_i),
                "Arguments must be in (0, 1)"
            );

            excess = add(excess, (x_i, 0.0));
            let (dev, _) = product_deviance((alpha_i, 0.0), total, x_i);
            sum = add(sum, (gamma::rgamma_scaled(alpha_i).ln(), 0.0));
            sum = add(sum, (-x_i.ln(), 0.0));
            sum = add(sum, (-dev.0, -dev.1));
        }

        assert!(
            prec::abs_diff_eq!(excess.0, 0.0, epsilon = 1e-4),
            "Arguments must sum up to 1"
        );
        let (hi, lo) = two_product(total.0, excess.0);
        let sum = add(sum, (hi, lo + total.0 * excess.1));
        two_sum(sum.0, sum.1)
    }
}

/// Verified accuracy: relative error of at most 2.5e-13 for `pdf`, and 9.4e-14 for `ln_pdf`
/// (absolute where the density is close to 1), for parameters from 1e-300 to 1e15.
#[rustfmt::skip]
impl<D> Continuous<&OVector<f64, D>, f64> for Dirichlet<D>
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>
        + nalgebra::allocator::Allocator<D, D>
        + nalgebra::allocator::Allocator<nalgebra::Const<1>, D>,
{
    fn pdf(&self, x: &OVector<f64, D>) -> f64 {
        let (hi, lo) = self.ln_density(x);
        hi.exp() * (1.0 + lo)
    }

    fn ln_pdf(&self, x: &OVector<f64, D>) -> f64 {
        self.ln_density(x).0
    }
}

#[rustfmt::skip]
impl<D> VarianceN<OMatrix<f64, D, D>> for Dirichlet<D>
where
    D: Dim,
    nalgebra::DefaultAllocator:
        nalgebra::allocator::Allocator<D> + nalgebra::allocator::Allocator<D, D>,
{
    fn variance(&self) -> Option<OMatrix<f64, D, D>> {
        let n = self.alpha.len();
        // The mean of one entry, and what all the others take, as a sum without a
        // difference that cancels. Where the sum overflows, that of small parts does not.
        let unit = if self.alpha.sum().is_finite() {
            1.0
        } else {
            0.5 / n as f64
        };
        let part = self.alpha.map(|x| unit * x);
        let sum = part.sum();
        let share = part.map(|x| x / sum);
        let spread = |x: f64| x * (unit / (sum + unit));
        let mut cov = OMatrix::from_diagonal(&share);
        for i in 0..n {
            let rest: f64 = (0..n).filter(|&j| j != i).map(|j| share[j]).sum();
            cov[(i, i)] = spread(share[i] * rest);
            for j in 0..i {
                let elt = -spread(share[i] * share[j]);
                cov[(i, j)] = elt;
                cov[(j, i)] = elt;
            }
        }
        Some(cov)
    }
}
