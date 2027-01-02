//! `integrate_interval` of quad-rs 0.7.0 with the fix in `fixes/quad-rs/` applied, so the harness can verify it before it
//! is offered upstream. Root cause and evidence: `findings/242-quad-rs-kinks.md`.
//!
//! The patch changes the error of a piece:
//! - it is the difference between the Kronrod and the Gauss sum as it is, without QUADPACK's power of 1.5;
//! - one more sample next to each end is compared with the polynomial through the nodes;
//! - the change that a split makes counts as an error of the two halves.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from quad-rs 0.7.0 (<https://github.com/cgubbin/quad-rs>, the crates.io source) after applying the patch. quad-rs is
//! licensed MIT or Apache-2.0 (its `Cargo.toml`; `LICENSE-quad-rs` is the release's file). The patch itself is written
//! here; the polynomial next to an end is taken by the barycentric formula (J.-P. Berrut and L. N. Trefethen, SIAM Rev. 46
//! (2004) 501-517).
//!
//! [`integrate_interval`] itself is not a copy. Upstream's runs on an engine with its own types; here the same steps are a
//! loop: split the piece with the largest error until the sum of the errors was below the tolerance `window` times in a row.
//! On 4,800 random integrals it takes exactly as many evaluations as the patched crate, and the results differ only by the
//! rounding of the last sum, which adds the pieces in another order (at most 1e-14).
//!
//! **Verified accuracy** (`reports/quad-rs-fix-0.1.0.md`): at a requested 1e-10 every point, in one variable and in two.
//! Off the grid: finding 242, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip` and the allowed lints.
#![allow(clippy::too_many_lines, clippy::type_complexity, clippy::float_cmp)]

mod rule;

use std::convert::Infallible;
use std::ops::Range;

use nalgebra::ComplexField;
use num_traits::{Float, FromPrimitive};
use quad_rs::{
    ContourMap, ErrorNorm, FallibleIntegrable, Integrable, IntegrationOutput, IntegratorError,
    LineSegment,
};

use rule::GaussKronrodView;

/// What `quad_rs::IntegratorConfig` holds of these, and its defaults.
#[derive(Debug, Clone, Copy)]
pub struct Options {
    /// The largest sum of the errors of all pieces, by itself and divided by the integral.
    pub absolute_tolerance: f64,
    #[allow(missing_docs)]
    pub relative_tolerance: f64,
    /// The evaluations after which no piece is split any more.
    pub max_function_evaluations: usize,
    /// The shortest piece.
    pub minimum_segment_width: f64,
    /// How often in a row a tolerance must be met.
    pub window: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            absolute_tolerance: 1.49e-8,
            relative_tolerance: 1.49e-8,
            max_function_evaluations: 5000,
            minimum_segment_width: 1e-8,
            window: 10,
        }
    }
}

/// The result of [`integrate_interval`].
#[derive(Debug, Clone, Copy)]
pub struct Integral {
    /// The integral.
    pub integral: f64,
    /// The sum of the errors of all pieces.
    pub error: f64,
    /// The number of evaluations.
    pub evaluations: usize,
}

/// An integrand that cannot fail.
struct Certain<P>(P);

impl<P: Integrable> FallibleIntegrable for Certain<P> {
    type Float = P::Float;
    type Input = P::Input;
    type Output = P::Output;
    type Error = Infallible;

    fn fallible_integrand(&self, x: &P::Input) -> Result<P::Output, Infallible> {
        Ok(self.0.integrand(x))
    }
}

/// Integrates over an interval.
///
/// # Errors
/// As `quad_rs::integrate_interval`: an empty interval, a value that is not finite, a piece that is too short, or too many
/// evaluations.
///
/// # Examples
/// ```
/// use quad_rs::Integrable;
/// use quad_rs_fix::{Options, integrate_interval};
///
/// struct Kink;
/// impl Integrable for Kink {
///     type Float = f64;
///     type Input = f64;
///     type Output = f64;
///     fn integrand(&self, x: &f64) -> f64 {
///         (x - 0.001).abs()
///     }
/// }
/// let result = integrate_interval(Kink, 0.0..2.0, Options::default()).unwrap();
/// assert!((result.integral - 1.998001).abs() < 1e-8);
/// ```
pub fn integrate_interval<P>(
    problem: P,
    interval: Range<f64>,
    options: Options,
) -> Result<Integral, IntegratorError<f64, Infallible>>
where
    P: Integrable<Float = f64, Input = f64, Output = f64>,
{
    let rule = GaussKronrod {
        n: rule::XGK_10_F64.len(),
        xgk: rule::XGK_10_F64.to_vec(),
        wg: rule::WG_10_F64.to_vec(),
        wgk: rule::WGK_10_F64.to_vec(),
        end_weights: polynomials_next_to_end(&rule::XGK_10_F64),
        minimum_segment_width: options.minimum_segment_width,
        error_norm: ErrorNorm::default(),
    };
    let problem = Certain(problem);
    let mut scratch = PanelScratch::default();
    let whole = LineSegment::new(interval.start, interval.end);
    let mut segments =
        rule.integrate_piece_with_policy(&problem, &whole, PathKey, false, &mut scratch)?;
    let mut evaluations = rule.evaluations_per_segment();
    let (mut absolute, mut relative) = (0, 0);
    loop {
        if evaluations >= options.max_function_evaluations {
            return Err(IntegratorError::ExceededMaxFunctionEvaluations);
        }
        // The first one of the largest.
        let worst = (1..segments.len()).fold(0, |worst, i| {
            if segments[i].error > segments[worst].error {
                i
            } else {
                worst
            }
        });
        let worst = segments.remove(worst);
        let halves = rule.refine_segment(&problem, worst, false, &mut scratch)?;
        evaluations += halves.len() * rule.evaluations_per_segment();
        segments.extend(halves);

        let integral: f64 = segments.iter().map(|s| s.result).sum();
        let error: f64 = segments.iter().map(|s| s.error).sum();
        let count = |met: bool, before: usize| if met { before + 1 } else { 0 };
        absolute = count(error < options.absolute_tolerance, absolute);
        relative = count(
            error < options.relative_tolerance * integral.abs(),
            relative,
        );
        if absolute.max(relative) >= options.window {
            return Ok(Integral {
                integral,
                error,
                evaluations,
            });
        }
    }
}

/// The parts of upstream's private trait that the copies need, for straight pieces.
trait ContourPiece: ContourMap + Clone {
    fn length_scale(&self) -> Self::Float;
    fn is_degenerate(&self) -> bool;
    fn split(&self) -> [Self; 2];
}

impl<F> ContourPiece for LineSegment<F>
where
    F: ComplexField<RealField = F> + Float,
{
    fn length_scale(&self) -> F {
        Float::abs(self.end() - self.start())
    }

    fn is_degenerate(&self) -> bool {
        self.length_scale() == F::zero()
    }

    fn split(&self) -> [Self; 2] {
        let middle = self.point(F::one() / (F::one() + F::one()));
        [
            LineSegment::new(self.start(), middle),
            LineSegment::new(middle, self.end()),
        ]
    }
}

/// Upstream's key is the path of splits to a piece, which nothing here reads.
#[derive(Debug, Clone, Copy)]
struct PathKey;

impl PathKey {
    fn left_child(self) -> Self {
        self
    }

    fn right_child(self) -> Self {
        self
    }
}

/// A piece with its integral and its error.
struct Segment<P, O, F> {
    piece: P,
    result: O,
    error: F,
    key: PathKey,
    #[allow(dead_code)]
    samples: Option<QuadratureSamples>,
}

/// Upstream can keep the samples of a piece. Nothing asks for them here.
struct QuadratureSample<I, O> {
    #[allow(dead_code)]
    point: I,
    #[allow(dead_code)]
    weight: I,
    #[allow(dead_code)]
    value: O,
}

struct QuadratureSamples;

impl QuadratureSamples {
    fn from_parts<I, O>(
        _: Vec<QuadratureSample<I, O>>,
        _: QuadratureSample<I, O>,
        _: Vec<QuadratureSample<I, O>>,
    ) -> Self {
        QuadratureSamples
    }
}

// Reuse buffers within one integration; nested integrations own separate storage.
#[derive(Clone, Debug)]
pub(crate) struct PanelScratch<O> {
    values_left: Vec<O>,
    values_right: Vec<O>,
}
impl<O> Default for PanelScratch<O> {
    fn default() -> Self {
        Self {
            values_left: Vec::new(),
            values_right: Vec::new(),
        }
    }
}
impl<O> PanelScratch<O> {
    fn clear(&mut self) {
        self.values_left.clear();
        self.values_right.clear();
    }
    fn prepare(&mut self, n: usize) {
        self.clear();
        self.values_left.reserve(n);
        self.values_right.reserve(n);
    }
}
struct ScratchUse<'a, O>(&'a mut PanelScratch<O>);
impl<O> Drop for ScratchUse<'_, O> {
    fn drop(&mut self) {
        self.0.clear();
    }
}

/// The rule, and what of the options a piece needs. Upstream's has the order and how to go on at a pole as well.
struct GaussKronrod<F> {
    n: usize,
    xgk: Vec<F>,
    wg: Vec<F>,
    wgk: Vec<F>,
    end_weights: Vec<[F; 2]>,
    minimum_segment_width: F,
    error_norm: ErrorNorm,
}

/// The place of the additional samples on [-1, 1], 2^-20 from an end.
const NEXT_TO_END: f64 = 1.0 - 1.0 / 1_048_576.0;

/// The values at [`NEXT_TO_END`] of the polynomials that are 1 at one node and 0 at
/// all others, by the barycentric formula (Berrut and Trefethen, SIAM Rev. 46 (2004)
/// 501-517), for the positive nodes and their mirror images. 0 is the last node.
#[rustfmt::skip]
fn polynomials_next_to_end(nodes: &[f64]) -> Vec<[f64; 2]> {
    let all = || {
        nodes
            .iter()
            .flat_map(|&x| [x, -x])
            .take(2 * nodes.len() - 1)
    };
    // Each factor is doubled: the product of the differences is about 2^-n.
    let term = |x: f64| {
        let others = all().filter(|&other| other != x);
        1.0 / others.fold(NEXT_TO_END - x, |product, other| {
            product * 2.0 * (x - other)
        })
    };
    let sum: f64 = all().map(term).sum();
    let value = |x: f64| term(x) / sum;
    nodes.iter().map(|&x| [value(x), value(-x)]).collect()
}

#[rustfmt::skip]
fn checked_integrand<Y, S>(
    integrand: &Y,
    input: &Y::Input,
) -> Result<Y::Output, IntegratorError<Y::Input, Y::Error>>
where
    Y: FallibleIntegrable,
    Y::Output: IntegrationOutput<S, Float = Y::Float>,
{
    let value = integrand
        .fallible_integrand(input)
        .map_err(IntegratorError::User)?;

    if !value.is_finite() {
        return Err(IntegratorError::NonFiniteIntegrand { point: *input });
    }

    Ok(value)
}

impl<F> GaussKronrod<F> {
    #[rustfmt::skip]
    pub(crate) fn evaluations_per_segment(&self) -> usize {
        // The nodes, and a sample next to each end.
        2 * self.n + 1
    }

    /// Upstream's can split a piece around a value that is not finite, if it is told to.
    fn integrate_piece_with_policy<Y, P>(
        &self,
        integrand: &Y,
        piece: &P,
        key: PathKey,
        store_segment_samples: bool,
        scratch: &mut PanelScratch<Y::Output>,
    ) -> Result<Vec<Segment<P, Y::Output, F>>, IntegratorError<Y::Input, Y::Error>>
    where
        F: Float + FromPrimitive,
        Y: FallibleIntegrable<Float = F>,
        <Y as FallibleIntegrable>::Output: IntegrationOutput<Y::Input, Float = F>,
        P: ContourPiece<Input = Y::Input, Float = F>,
    {
        self.integrate_piece(integrand, piece, key, store_segment_samples, scratch)
            .map(|segment| vec![segment])
    }

    /// Applies one Gauss–Kronrod rule to a single integration segment.
    ///
    /// This method evaluates the integrand at the symmetric Gauss–Kronrod nodes
    /// mapped from the reference interval `[-1, 1]` onto `range`. It computes:
    ///
    /// - the Kronrod integral estimate,
    /// - the embedded Gauss integral estimate,
    /// - a scalar local error estimate,
    /// - optional quadrature sample samples.
    ///
    /// This method does **not** perform adaptive subdivision. It evaluates exactly
    /// one segment and returns either a completed [`Segment`] or an error if the
    /// integrand cannot be evaluated safely on the segment.
    ///
    /// # Type parameters
    ///
    /// - `Y`: Integrand type.
    /// - `Y::Input`: Scalar input type. This may be real or complex. Complex inputs
    ///   are used for contour integration.
    /// - `Y::Output`: Integrand output type. This may be scalar, vector, matrix, or
    ///   another type implementing [`IntegrationOutput`].
    ///
    /// # Parameters
    ///
    /// - `integrand`: Integrand to evaluate.
    /// - `range`: Segment in the input domain.
    /// - `store_segment_samples`: If `true`, stores the mapped quadrature points,
    ///   weights, and values in the returned segment.
    ///
    /// # Errors
    ///
    /// Returns:
    ///
    /// - [`IntegratorError::EmptySegment`] if `range.start == range.end`.
    /// - An integrand/evaluation error if the integrand fails at any quadrature node.
    /// - A non-finite/singularity error if the integrand returns `NaN` or infinity.
    ///
    /// # Notes
    ///
    /// The quadrature rule is evaluated on the affine map
    ///
    /// ```text
    /// x = center + half_length * t,    t ∈ [-1, 1]
    /// ```
    ///
    /// where
    ///
    /// ```text
    /// center = (range.start + range.end) / 2
    /// half_length = (range.end - range.start) / 2
    /// ```
    ///
    /// For complex ranges, `half_length` is complex. Therefore the final integral
    /// estimate is multiplied by the complex segment half-length, preserving contour
    /// orientation.
    #[rustfmt::skip]
    pub(crate) fn integrate_piece<Y, P>(
        &self,
        integrand: &Y,
        piece: &P,
        path_key: PathKey,
        store_segment_samples: bool,
        scratch: &mut PanelScratch<Y::Output>,
    ) -> Result<Segment<P, Y::Output, F>, IntegratorError<Y::Input, Y::Error>>
    where
        F: Float + FromPrimitive,
        Y: FallibleIntegrable<Float = F>,
        <Y as FallibleIntegrable>::Output: IntegrationOutput<Y::Input, Float = F>,
        P: ContourPiece<Input = Y::Input, Float = F>,
    {
        if piece.is_degenerate() {
            return Err(IntegratorError::EmptySegment);
        }

        let mut left_samples = if store_segment_samples {
            Some(Vec::with_capacity(self.n - 1))
        } else {
            None
        };

        let mut right_samples = if store_segment_samples {
            Some(Vec::with_capacity(self.n - 1))
        } else {
            None
        };

        let two_f = F::one() + F::one();
        let half_f = F::one() / two_f;

        let rule = GaussKronrodView::new(&self.xgk, &self.wg, &self.wgk);
        let center = rule.center(piece);
        let point_center = center.node.point();
        let jac_center = center.jacobian;
        let f_center = checked_integrand(integrand, &point_center)?;
        let center_weight = self.wgk[self.n - 1];
        let center_physical_weight = center.node.weight();
        let center_abs_weight = jac_center.modulus() * center_weight * half_f;

        let centre_sample = if store_segment_samples {
            Some(QuadratureSample {
                point: point_center,
                weight: center_physical_weight,
                value: f_center.clone(),
            })
        } else {
            None
        };

        let mut result_kronrod = f_center.mul_scalar(&center_physical_weight);
        let mut result_abs = f_center.reduce_error(self.error_norm) * center_abs_weight;

        let mut result_gauss = center
            .node
            .embedded_weight()
            .map(|physical_weight| f_center.mul_scalar(&physical_weight));

        scratch.prepare(self.n - 1);
        let scratch_use = ScratchUse(scratch);
        let scratch = &mut *scratch_use.0;
        let fv1 = &mut scratch.values_left;
        let fv2 = &mut scratch.values_right;

        for j in 0..self.n - 1 {
            let (left, right) = rule.pair(piece, j);
            let point_left = left.node.point();
            let point_right = right.node.point();
            let jac_left = left.jacobian;
            let jac_right = right.jacobian;
            let f_left = checked_integrand(integrand, &point_left)?;
            let f_right = checked_integrand(integrand, &point_right)?;
            let wk = self.wgk[j];
            let weight_left = left.node.weight();
            let weight_right = right.node.weight();

            result_kronrod.accumulate_scaled(&f_left, &weight_left);
            result_kronrod.accumulate_scaled(&f_right, &weight_right);

            result_abs = result_abs
                + f_left.reduce_error(self.error_norm) * jac_left.modulus() * wk * half_f
                + f_right.reduce_error(self.error_norm) * jac_right.modulus() * wk * half_f;

            if let (Some(gauss_weight_left), Some(gauss_weight_right)) =
                (left.node.embedded_weight(), right.node.embedded_weight())
            {
                let mut contribution = f_left.mul_scalar(&gauss_weight_left);
                contribution.accumulate_scaled(&f_right, &gauss_weight_right);

                result_gauss = Some(match result_gauss {
                    Some(mut current) => {
                        IntegrationOutput::<Y::Input>::accumulate(&mut current, &contribution);
                        current
                    }
                    None => contribution,
                });
            }

            if let Some(samples) = &mut left_samples {
                samples.push(QuadratureSample {
                    point: point_left,
                    weight: weight_left,
                    value: f_left.clone(),
                });
            }

            if let Some(samples) = &mut right_samples {
                samples.push(QuadratureSample {
                    point: point_right,
                    weight: weight_right,
                    value: f_right.clone(),
                });
            }

            fv1.push(f_left.mul_scalar(&jac_left));
            fv2.push(f_right.mul_scalar(&jac_right));
        }

        let raw_error_output = result_gauss.map_or_else(
            || result_kronrod.clone(),
            |result_gauss| result_kronrod.sub(&result_gauss),
        );

        let raw_error = raw_error_output.reduce_error(self.error_norm);
        let rounding = F::from_f64(50.0).unwrap() * F::epsilon() * result_abs;
        let mut error = raw_error.max(rounding);

        let gap = (F::one() - self.xgk[0]) * half_f;
        for (parameter, same_side, other_side) in
            [(F::zero(), &*fv1, &*fv2), (F::one(), &*fv2, &*fv1)]
        {
            let inwards = half_f - parameter;
            let parameter = parameter + inwards * F::from_f64(1.0 - NEXT_TO_END).unwrap();
            let point = piece.point(parameter);
            // Rounded to the end, where the integrand may be infinite, there is nothing to compare.
            if point == piece.point(F::zero()) || point == piece.point(F::one()) {
                continue;
            }
            let value =
                checked_integrand(integrand, &point)?.mul_scalar(&piece.derivative(parameter));
            let real = |weight: F| <Y::Input as ComplexField>::from_real(weight);
            let centre_weight = real(self.end_weights[self.n - 1][0]);
            let mut polynomial = f_center.mul_scalar(&(jac_center * centre_weight));
            for (j, &[near, far]) in self.end_weights[..self.n - 1].iter().enumerate() {
                polynomial.accumulate_scaled(&same_side[j], &real(near));
                polynomial.accumulate_scaled(&other_side[j], &real(far));
            }
            error = error + gap * value.difference_error(&polynomial, self.error_norm);
        }

        Ok(Segment {
            piece: piece.clone(),
            result: result_kronrod,
            error,
            key: path_key,
            samples: match (left_samples, centre_sample, right_samples) {
                (Some(left), Some(centre), Some(right)) => {
                    Some(QuadratureSamples::from_parts(left, centre, right))
                }
                _ => None,
            },
        })
    }

    /// Bisects a segment and integrates each half.
    ///
    /// The input segment is split at its midpoint. Each half is then integrated
    /// using the Gauss–Kronrod rule. If either half encounters a suspected
    /// singularity, the singularity-handling path is allowed to further split that
    /// half.
    ///
    /// This method is used by the adaptive loop after selecting the segment with
    /// the largest local error estimate.
    #[rustfmt::skip]
    pub(crate) fn refine_segment<Y, P>(
        &self,
        integrand: &Y,
        segment: Segment<P, Y::Output, F>,
        store_segment_samples: bool,
        scratch: &mut PanelScratch<Y::Output>,
    ) -> Result<Vec<Segment<P, Y::Output, F>>, IntegratorError<Y::Input, Y::Error>>
    where
        F: Float + FromPrimitive,
        Y: FallibleIntegrable<Float = F>,
        <Y as FallibleIntegrable>::Output: IntegrationOutput<Y::Input, Float = F>,
        P: ContourPiece<Input = Y::Input, Float = F>,
    {
        let [first_piece, second_piece] = segment.piece.split();

        if (first_piece.length_scale() < self.minimum_segment_width)
            || (second_piece.length_scale() < self.minimum_segment_width)
        {
            return Err(IntegratorError::PieceTooSmall);
        }

        let first = self.integrate_piece_with_policy(
            integrand,
            &first_piece,
            segment.key.left_child(),
            store_segment_samples,
            scratch,
        )?;
        let second = self.integrate_piece_with_policy(
            integrand,
            &second_piece,
            segment.key.right_child(),
            store_segment_samples,
            scratch,
        )?;

        // Reject catastrophic loss of parent response without guessing missing mass.
        // Sum child magnitudes, not the magnitude of their sum, so resolved
        // cancellation between children does not trigger this condition.
        let parent_scale = segment.result.reduce_error(self.error_norm);
        let child_scale = first
            .iter()
            .chain(second.iter())
            .fold(F::zero(), |total, child| {
                total + child.result.reduce_error(self.error_norm) + child.error
            });
        let rounding_scale = F::from_f64(50.0).unwrap() * F::epsilon() * parent_scale;
        if parent_scale > F::zero() && child_scale <= rounding_scale {
            return Err(IntegratorError::UnresolvedRefinement {
                point: segment.piece.point(F::from_f64(0.5).unwrap()),
            });
        }

        // The change that the split makes counts as an error of the parts, in proportion to theirs:
        // the estimates of the two sums can agree by chance where the integrand jumps or has a kink.
        let mut parts: Vec<_> = first.into_iter().chain(second).collect();
        let mut change = segment.result;
        for part in &parts {
            change = change.sub(&part.result);
        }
        let change = change.reduce_error(self.error_norm);
        let together = parts.iter().fold(F::zero(), |sum, part| sum + part.error);
        if together > F::zero() {
            for part in &mut parts {
                part.error = part.error + change * (part.error / together);
            }
        }
        Ok(parts)
    }
}
