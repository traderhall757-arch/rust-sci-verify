//! Written here, not copied: what the patch leaves as it is of the spline surface comes from the release.

use super::fit_in_units;
use scirs2_core::ndarray::{Array1, ArrayView1, ArrayView2, arr1};
use scirs2_core::numeric::Float;
use scirs2_interpolate::bivariate as release;
use scirs2_interpolate::error::{InterpolateError, InterpolateResult};

/// A spline surface from its knots, coefficients and degrees
#[derive(Debug, Clone)]
pub(super) struct BivariateSpline<F> {
    tx: Vec<f64>,
    ty: Vec<f64>,
    pub(super) c: Array1<F>,
    /// The coefficients less a constant
    pub(super) varying: Option<Array1<F>>,
    pub(super) kx: usize,
    pub(super) ky: usize,
}

impl<F: Float> BivariateSpline<F> {
    pub(super) fn parts(&self) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let c = to_f64_vec(self.c.iter().copied());
        (self.tx.clone(), self.ty.clone(), c)
    }
}

/// scirs2-interpolate's `RectBivariateSpline`
#[derive(Debug, Clone)]
pub struct RectBivariateSpline {
    spline: BivariateSpline<f64>,
    /// The sum of the squares of what the spline leaves of the values
    pub residual: f64,
}

impl RectBivariateSpline {
    /// `scipy.interpolate.RectBivariateSpline(x, y, z, kx=kx, ky=ky, s=s)`
    ///
    /// # Errors
    ///
    /// The values are so large that a coefficient is not representable, or what scirs2-interpolate refuses.
    pub fn new(
        x: &ArrayView1<f64>,
        y: &ArrayView1<f64>,
        z: &ArrayView2<f64>,
        kx: usize,
        ky: usize,
        s: f64,
    ) -> InterpolateResult<Self> {
        // The release refuses what is no grid; the size of the values makes no difference to that.
        release::RectBivariateSpline::new(
            x,
            y,
            &z.mapv(|v| v * 0.0).view(),
            None,
            kx,
            ky,
            Some(s),
        )?;
        let (xs, ys) = (x.to_vec(), y.to_vec());
        let bbox = [xs[0], xs[xs.len() - 1], ys[0], ys[ys.len() - 1]];
        let values = z.iter().copied().collect();
        let (fit, varying) = fit_in_units(&xs, &ys, values, bbox, kx, ky, s, 20);
        if fit.c.iter().any(|v| !v.is_finite()) {
            return Err(InterpolateError::overflow("a coefficient of the spline"));
        }
        let spline = BivariateSpline {
            tx: fit.tx,
            ty: fit.ty,
            c: arr1(&fit.c),
            varying: Some(arr1(&varying)),
            kx,
            ky,
        };
        Ok(Self {
            spline,
            residual: fit.fp,
        })
    }

    /// The derivative of order `dx` in x and `dy` in y at the points (x\[i\], y\[i\]).
    ///
    /// # Errors
    ///
    /// The lengths of `x` and `y` differ.
    pub fn ev(
        &self,
        x: &ArrayView1<f64>,
        y: &ArrayView1<f64>,
        dx: usize,
        dy: usize,
    ) -> InterpolateResult<Array1<f64>> {
        let spline = &self.spline;
        if dx > spline.kx || dy > spline.ky {
            return Ok(Array1::zeros(x.len()));
        }
        let (tx, ty, c, unit) = if dx == 0 && dy == 0 {
            let (tx, ty, c) = spline.parts();
            (tx, ty, c, 1.0)
        } else {
            spline.derivative_parts(dx, dy)
        };
        let values = surface(&tx, &ty, &c, spline.kx - dx, spline.ky - dy).ev(x, y, 0, 0)?;
        Ok(values * unit)
    }
}

fn surface(
    tx: &[f64],
    ty: &[f64],
    c: &[f64],
    kx: usize,
    ky: usize,
) -> release::BivariateSpline<f64> {
    release::BivariateSpline::from_tck(arr1(tx), arr1(ty), arr1(c), kx, ky, None)
        .expect("knots and coefficients that belong together")
}

pub(super) fn to_f64_vec<F: Float>(values: impl Iterator<Item = F>) -> Vec<f64> {
    let number = |v: F| v.to_f64().expect("a floating-point number");
    values.map(number).collect()
}

/// The knots and coefficients of a derivative.
pub(super) fn derivative_tck(
    tx: &[f64],
    ty: &[f64],
    c: &[f64],
    kx: usize,
    ky: usize,
    dx: usize,
    dy: usize,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let derivative = surface(tx, ty, c, kx, ky)
        .partial_derivative(dx, dy)
        .expect("orders up to the degrees");
    let (tx, ty) = derivative.get_knots();
    (tx.to_vec(), ty.to_vec(), derivative.get_coeffs().to_vec())
}

/// The fit of the release
pub(super) mod regrid {
    use super::release;
    use scirs2_core::ndarray::{ArrayView2, aview1};

    pub(crate) struct RegridFit {
        pub(crate) tx: Vec<f64>,
        pub(crate) ty: Vec<f64>,
        pub(crate) c: Vec<f64>,
        /// The sum of the squares of what is left of the values
        pub(crate) fp: f64,
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn regrid(
        x: &[f64],
        y: &[f64],
        z: &[f64],
        bbox: [f64; 4],
        kx: usize,
        ky: usize,
        s: f64,
        maxit: usize,
    ) -> RegridFit {
        let z = ArrayView2::from_shape((x.len(), y.len()), z).expect("one value for each node");
        let (x, y) = (aview1(x), aview1(y));
        let fit = release::RectBivariateSpline::new_with_maxit(
            &x,
            &y,
            &z,
            Some(bbox),
            kx,
            ky,
            Some(s),
            maxit,
        )
        .expect("a grid that the release takes");
        let (tx, ty) = fit.get_knots();
        RegridFit {
            tx: tx.to_vec(),
            ty: ty.to_vec(),
            c: fit.get_coeffs().to_vec(),
            fp: fit.get_residual().expect("a fit"),
        }
    }
}
