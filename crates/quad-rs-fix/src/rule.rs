//! The nodes of the Gauss-Kronrod rule with 21 points, and their places in a piece.

use nalgebra::ComplexField;
use num_traits::{Float, FromPrimitive};
use quad_rs::ContourMap;

#[rustfmt::skip]
pub(crate) const XGK_10_F64: [f64; 11] = [
    0.9956571630258081,
    0.9739065285171717,
    0.9301574913557082,
    0.8650633666889845,
    0.7808177265864169,
    0.6794095682990244,
    0.5627571346686047,
    0.43339539412924727,
    0.2943928627014602,
    0.14887433898163133,
    0.0,
];
#[rustfmt::skip]
pub(crate) const WGK_10_F64: [f64; 11] = [
    0.011694638867371864,
    0.03255816230796547,
    0.05475589657435199,
    0.07503967481092005,
    0.09312545458369766,
    0.10938715880229771,
    0.12349197626206582,
    0.13470921731147342,
    0.14277593857706009,
    0.14773910490133846,
    0.1494455540029169,
];
#[rustfmt::skip]
pub(crate) const WG_10_F64: [f64; 5] = [
    0.06667134430868879,
    0.1494513491505807,
    0.2190863625159821,
    0.2692667193099964,
    0.29552422471475276,
];

/// A node in a piece. Upstream's is public, with an identity and a parameter that nothing here reads.
pub(crate) struct QuadratureNode<I, F> {
    #[allow(dead_code)]
    id: NodeId,
    #[allow(dead_code)]
    parameter: F,
    point: I,
    weight: I,
    embedded_weight: Option<I>,
}

struct NodeId(#[allow(dead_code)] usize);

impl<I: Copy, F: Copy> QuadratureNode<I, F> {
    pub(crate) fn point(&self) -> I {
        self.point
    }

    pub(crate) fn weight(&self) -> I {
        self.weight
    }

    pub(crate) fn embedded_weight(&self) -> Option<I> {
        self.embedded_weight
    }
}

/// Borrowed coefficients used by both the public rule and the adaptive driver.
pub(crate) struct GaussKronrodView<'a, F> {
    xgk: &'a [F],
    wg: &'a [F],
    wgk: &'a [F],
}
pub(crate) struct MappedNode<I, F> {
    pub(crate) node: QuadratureNode<I, F>,
    pub(crate) jacobian: I,
}
impl<'a, F: Float + FromPrimitive> GaussKronrodView<'a, F> {
    #[rustfmt::skip]
    pub(crate) fn new(xgk: &'a [F], wg: &'a [F], wgk: &'a [F]) -> Self {
        Self { xgk, wg, wgk }
    }

    #[inline(always)]
    #[rustfmt::skip]
    pub(crate) fn center<P>(&self, map: &P) -> MappedNode<P::Input, F>
    where
        P: ContourMap<Float = F>,
        P::Input: ComplexField<RealField = F> + Copy,
    {
        let half = F::one() / (F::one() + F::one());
        let n = self.xgk.len();
        let point = map.point(half);
        let jacobian = map.derivative(half);
        let weight = jacobian * (P::Input::from_real(self.wgk[n - 1]) * P::Input::from_real(half));
        let embedded_weight = if n.is_multiple_of(2) {
            Some(jacobian * P::Input::from_real(self.wg[n / 2 - 1] * half))
        } else {
            None
        };
        MappedNode {
            node: QuadratureNode {
                id: NodeId(0),
                parameter: half,
                point,
                weight,
                embedded_weight,
            },
            jacobian,
        }
    }

    #[inline(always)]
    #[rustfmt::skip]
    pub(crate) fn pair<P>(
        &self,
        map: &P,
        j: usize,
    ) -> (MappedNode<P::Input, F>, MappedNode<P::Input, F>)
    where
        P: ContourMap<Float = F>,
        P::Input: ComplexField<RealField = F> + Copy,
    {
        let half = F::one() / (F::one() + F::one());
        let tl = (F::one() - self.xgk[j]) * half;
        let tr = (F::one() + self.xgk[j]) * half;
        let pl = map.point(tl);
        let pr = map.point(tr);
        let jl = map.derivative(tl);
        let jr = map.derivative(tr);
        let wk = self.wgk[j];
        let wl = jl * P::Input::from_real(wk * half);
        let wr = jr * P::Input::from_real(wk * half);
        let (gl, gr) = if j % 2 == 1 {
            let wg = self.wg[j / 2];
            (
                Some(jl * P::Input::from_real(wg * half)),
                Some(jr * P::Input::from_real(wg * half)),
            )
        } else {
            (None, None)
        };
        (
            MappedNode {
                node: QuadratureNode {
                    id: NodeId(2 * j + 1),
                    parameter: tl,
                    point: pl,
                    weight: wl,
                    embedded_weight: gl,
                },
                jacobian: jl,
            },
            MappedNode {
                node: QuadratureNode {
                    id: NodeId(2 * j + 2),
                    parameter: tr,
                    point: pr,
                    weight: wr,
                    embedded_weight: gr,
                },
                jacobian: jr,
            },
        )
    }
}
