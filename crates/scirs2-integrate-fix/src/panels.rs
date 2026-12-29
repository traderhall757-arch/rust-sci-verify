//! Adaptive Gauss-Kronrod integration over the panels of a range, shared by `quad`,
//! `quad_vec` and `cubature`.
//!
//! The panel with the largest error is split next, whatever its place, until the sum of the
//! errors is small enough (Piessens, de Doncker-Kapenga, Überhuber and Kahaner, QUADPACK,
//! Springer 1983). The error of a panel is the difference between its Kronrod sum and
//! the Gauss sum on every other node of the same samples, as in Boost.Math. For a smooth function
//! it is far above the true error; at jumps, kinks and poles it is of its size. The two sums are blind only
//! to what happens between an end of the panel and the outermost node, so that part is looked at by
//! itself: one more sample next to each end is compared with the polynomial through the others.
//! Next to a jump or a kink the difference can also be small by chance; the change
//! that splitting a panel makes to its integral therefore counts as an error of the two parts.
//!
//! Where the splits run towards one point, as they do next to a pole such as `x^-0.9` at 0, a panel
//! is not halved any more: the part next to the point shrinks by factors that grow
//! from split to split, and the rest is integrated in the variable `s` of
//! `x = point + width e^-s`, in which any power of the distance is a plain exponential.

use crate::IntegrateFloat;
use scirs2_core::ndarray::Array1;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// `value` in the type of the integral.
#[rustfmt::skip]
pub(crate) fn real<F: IntegrateFloat>(value: f64) -> F {
    F::from_f64(value).expect("a constant within the range of f32")
}

/// A node of a rule on [-1, 1], which stands for its mirror image too.
#[rustfmt::skip]
pub(crate) struct Node {
    place: f64,
    /// Its weight, and that in the coarser rule that shows the error, 0 if that lacks it.
    weight: f64,
    coarse: f64,
    /// What the function there adds to the polynomial through all nodes at [`NEXT_TO_END`], for
    /// the end on the same side and for the other one.
    near: f64,
    far: f64,
}

/// The nodes from 0 outwards.
#[rustfmt::skip]
pub(crate) type Rule = [Node];

/// The place of the additional samples, 2^-20 from an end.
#[rustfmt::skip]
const NEXT_TO_END: f64 = 1.0 - 1.0 / 1_048_576.0;

/// The 7 nodes of Gauss-Legendre, for functions of many variables, which leave few samples for one: the
/// other rule is that through all nodes but 0, exact to degree 5, and the ends are not looked at.
#[rustfmt::skip]
pub(crate) const G7: &Rule = &[
    Node {
        place: 0.0,
        weight: 0.4179591836734694,
        coarse: 0.0,
        near: 0.0,
        far: 0.0,
    },
    Node {
        place: 0.4058451513773972,
        weight: 0.3818300505051189,
        coarse: 0.7469373830386432,
        near: 0.0,
        far: 0.0,
    },
    Node {
        place: 0.7415311855993945,
        weight: 0.27970539148927664,
        coarse: 0.05030874842371885,
        near: 0.0,
        far: 0.0,
    },
    Node {
        place: 0.9491079123427585,
        weight: 0.1294849661688697,
        coarse: 0.202753868537638,
        near: 0.0,
        far: 0.0,
    },
];

/// 15 nodes with the 7 of Gauss-Legendre (Kronrod 1965; computed to 60 digits).
#[rustfmt::skip]
pub(crate) const GK15: &Rule = &[
    Node {
        place: 0.0,
        weight: 0.20948214108472782,
        coarse: 0.4179591836734694,
        near: -0.11291219949515169,
        far: -0.11291219949515169,
    },
    Node {
        place: 0.20778495500789848,
        weight: 0.20443294007529889,
        coarse: 0.0,
        near: 0.13976245708299495,
        far: 0.09167350106980358,
    },
    Node {
        place: 0.4058451513773972,
        weight: 0.19035057806478542,
        coarse: 0.3818300505051189,
        near: -0.1745442270785723,
        far: -0.07376787024402189,
    },
    Node {
        place: 0.5860872354676911,
        weight: 0.1690047266392679,
        coarse: 0.0,
        near: 0.22114302577100825,
        far: 0.05771042301179057,
    },
    Node {
        place: 0.7415311855993945,
        weight: 0.14065325971552592,
        coarse: 0.27970539148927664,
        near: -0.29137569246783673,
        far: -0.043244297755631975,
    },
    Node {
        place: 0.8648644233597691,
        weight: 0.10479001032225019,
        coarse: 0.0,
        near: 0.4199866293853535,
        far: 0.03043372114650724,
    },
    Node {
        place: 0.9491079123427585,
        weight: 0.06309209262997856,
        coarse: 0.1294849661688697,
        near: -0.7065803461224357,
        far: -0.018448795179913616,
    },
    Node {
        place: 0.9914553711208126,
        weight: 0.022935322010529224,
        coarse: 0.0,
        near: 1.4539260828525196,
        far: 0.006237588023586264,
    },
];

/// 21 nodes with the 10 of Gauss-Legendre.
#[rustfmt::skip]
pub(crate) const GK21: &Rule = &[
    Node {
        place: 0.0,
        weight: 0.1494455540029169,
        coarse: 0.0,
        near: 0.08055312101425774,
        far: 0.08055312101425774,
    },
    Node {
        place: 0.14887433898163122,
        weight: 0.14773910490133849,
        coarse: 0.29552422471475287,
        near: -0.093591513055302,
        far: -0.0693357946818248,
    },
    Node {
        place: 0.2943928627014602,
        weight: 0.14277593857706009,
        coarse: 0.0,
        near: 0.10906655708137929,
        far: 0.059454973850282096,
    },
    Node {
        place: 0.4333953941292472,
        weight: 0.13470921731147334,
        coarse: 0.26926671930999635,
        near: -0.12800516822927754,
        far: -0.05059890967325708,
    },
    Node {
        place: 0.5627571346686047,
        weight: 0.12349197626206584,
        coarse: 0.0,
        near: 0.15223549180882842,
        far: 0.042593808471259535,
    },
    Node {
        place: 0.6794095682990244,
        weight: 0.10938715880229764,
        coarse: 0.21908636251598204,
        near: -0.18443917415263633,
        far: -0.03520838112556377,
    },
    Node {
        place: 0.7808177265864169,
        weight: 0.0931254545836976,
        coarse: 0.0,
        near: 0.22901494606842707,
        far: 0.028186952685318428,
    },
    Node {
        place: 0.8650633666889845,
        weight: 0.07503967481091996,
        coarse: 0.1494513491505806,
        near: -0.29724409388260287,
        far: -0.021505357432629987,
    },
    Node {
        place: 0.9301574913557082,
        weight: 0.054755896574351995,
        coarse: 0.0,
        near: 0.4225868247724838,
        far: 0.015291050428163061,
    },
    Node {
        place: 0.9739065285171717,
        weight: 0.032558162307964725,
        coarse: 0.06667134430868814,
        near: -0.7047015082131572,
        far: -0.009315256457594647,
    },
    Node {
        place: 0.9956571630258081,
        weight: 0.011694638867371874,
        coarse: 0.0,
        near: 1.451802791342123,
        far: 0.003158639381323811,
    },
];

/// Whether a rule looks at the ends.
#[rustfmt::skip]
fn has_ends(rule: &Rule) -> bool {
    rule[0].near != 0.0
}

/// The number of samples a rule takes, with the two next to the ends.
#[rustfmt::skip]
pub(crate) fn samples(rule: &Rule) -> usize {
    2 * rule.len() - 1 + if has_ends(rule) { 2 } else { 0 }
}

/// The splits towards one point after which a panel is not halved any more.
#[rustfmt::skip]
const HALVINGS: i32 = 3;

/// A part of the range.
#[derive(Clone, Copy, Debug)]
#[rustfmt::skip]
pub(crate) struct Panel<F> {
    /// The ends, in x or in s.
    from: F,
    to: F,
    /// Point, signed width and weight of `x = point + width e^-s`, if the ends are in s.
    graded: Option<(F, F, F)>,
    /// How many splits in a row left an end where it is: `from` if positive, `to` if negative.
    runs: i32,
    /// The splits that led to this panel.
    depth: usize,
}

#[rustfmt::skip]
impl<F: IntegrateFloat> Panel<F> {
    /// The range itself. `from` may be the larger end; the integral then has the other sign.
    pub(crate) fn new(from: F, to: F) -> Self {
        Self {
            from,
            to,
            graded: None,
            runs: 0,
            depth: 0,
        }
    }

    /// The place of `node` in [-1, 1], and the length that a weight of the rule is to be multiplied by.
    pub(crate) fn at(&self, node: F) -> (F, F) {
        let half = (self.to - self.from) / real(2.0);
        let place = self.from + half * (F::one() + node);
        match self.graded {
            None => (place, half),
            Some((point, width, weight)) => {
                let share = (-place).exp();
                (point + width * share, half * weight * share)
            }
        }
    }

    /// The two parts of the panel, or `None` if the numbers next to its ends are too far apart for
    /// smaller parts: the nodes would fall on the ends, where the function can be infinite.
    fn split(&self) -> Option<[Self; 2]> {
        let width = self.to - self.from;
        let spacing =
            (F::epsilon() * self.from.abs().max(self.to.abs())).max(F::min_positive_value());
        let least = (real::<F>(1000.0) * spacing / width).abs();
        if least.is_nan() || least >= real(0.5) {
            return None;
        }
        let part = |from, to, runs| Self {
            from,
            to,
            graded: self.graded,
            runs,
            depth: self.depth + 1,
        };
        let halvings = self.runs.abs() - HALVINGS;
        if self.graded.is_some() || halvings < 0 {
            let middle = self.from + width / real(2.0);
            return Some([
                part(self.from, middle, self.runs.max(0) + 1),
                part(middle, self.to, self.runs.min(0) - 1),
            ]);
        }
        let (point, far) = if self.runs > 0 {
            (self.from, self.to)
        } else {
            (self.to, self.from)
        };
        let decay = real::<F>(-2.0_f64.powi(halvings.min(6)));
        let near = point + (far - point) * decay.exp().max(least);
        let next = if self.runs > 0 {
            part(point, near, self.runs + 1)
        } else {
            part(near, point, self.runs - 1)
        };
        let rest = Self {
            graded: Some((point, far - point, width)),
            ..part(F::zero(), -((near - point) / (far - point)).ln(), 0)
        };
        Some([next, rest])
    }
}

/// A panel with its integral and the error of that.
#[derive(Clone, Debug)]
#[rustfmt::skip]
pub(crate) struct Part<F> {
    pub(crate) panel: Panel<F>,
    pub(crate) integral: Array1<F>,
    pub(crate) error: Array1<F>,
    /// The norm of the error, which [`integrate`] sets.
    pub(crate) size: F,
    /// The error that rounding leaves: below it, splitting the panel is of no use.
    pub(crate) rounding: F,
}

#[rustfmt::skip]
impl<F: IntegrateFloat> Part<F> {
    /// The place in the queue: a panel with an infinite sample or a NaN goes first.
    fn urgency(&self) -> F {
        if self.size.is_nan() {
            F::infinity()
        } else {
            self.size
        }
    }
}

#[rustfmt::skip]
impl<F: IntegrateFloat> PartialEq for Part<F> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

#[rustfmt::skip]
impl<F: IntegrateFloat> Eq for Part<F> {}

#[rustfmt::skip]
impl<F: IntegrateFloat> PartialOrd for Part<F> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[rustfmt::skip]
impl<F: IntegrateFloat> Ord for Part<F> {
    /// `BinaryHeap` hands out its largest element first, here the largest error.
    fn cmp(&self, other: &Self) -> Ordering {
        self.urgency()
            .partial_cmp(&other.urgency())
            .unwrap_or(Ordering::Equal)
    }
}

/// What [`integrate`] found.
#[rustfmt::skip]
pub(crate) struct Total<F> {
    pub(crate) integral: Array1<F>,
    pub(crate) error: Array1<F>,
    /// The number of panels.
    pub(crate) panels: usize,
    /// Whether the error is small enough.
    pub(crate) met: bool,
}

/// Splits the panel with the largest error until `enough(norm(error), integral)`, or until the function
/// may not be sampled any more (`may_split` gets the number of panels), or every panel is too
/// small to be split or at `max_depth`.
#[rustfmt::skip]
pub(crate) fn integrate<F: IntegrateFloat>(
    panels: &[Panel<F>],
    max_depth: usize,
    mut evaluate: impl FnMut(Panel<F>) -> Part<F>,
    norm: impl Fn(&Array1<F>) -> F,
    enough: impl Fn(F, &Array1<F>) -> bool,
    mut may_split: impl FnMut(usize) -> bool,
) -> Total<F> {
    let mut queue: BinaryHeap<Part<F>> = panels
        .iter()
        .map(|&panel| {
            let part = evaluate(panel);
            Part {
                size: norm(&part.error),
                ..part
            }
        })
        .collect();
    let mut finished: Vec<Part<F>> = Vec::new();
    let sums = |queue: &BinaryHeap<Part<F>>, finished: &[Part<F>]| {
        let mut parts = queue.iter().chain(finished);
        let first = parts.next().expect("at least one panel");
        let (mut integral, mut error, mut size) =
            (first.integral.clone(), first.error.clone(), first.size);
        for part in parts {
            integral += &part.integral;
            error += &part.error;
            size += part.size;
        }
        (integral, error, size)
    };
    // The sums are carried along, and formed anew before their rounding errors matter.
    let (mut integral, mut error, mut size) = sums(&queue, &finished);
    let mut fresh = size;
    loop {
        if size.is_nan() || size <= fresh * real(1e-3) || enough(norm(&error), &integral) {
            (integral, error, size) = sums(&queue, &finished);
            fresh = size;
        }
        let met = enough(norm(&error), &integral);
        let count = queue.len() + finished.len();
        if met || queue.is_empty() || !may_split(count) {
            return Total {
                integral,
                error,
                panels: count,
                met,
            };
        }
        let worst = queue.pop().expect("the queue is not empty");
        let parts = if worst.size <= worst.rounding || worst.panel.depth >= max_depth {
            None
        } else {
            worst.panel.split()
        };
        let Some(parts) = parts else {
            finished.push(worst);
            continue;
        };
        integral -= &worst.integral;
        error -= &worst.error;
        size -= worst.size;
        let mut parts = parts.map(&mut evaluate);
        let mut change = worst.integral;
        for part in &mut parts {
            part.size = norm(&part.error);
            change -= &part.integral;
        }
        change.mapv_inplace(F::abs);
        let together = parts[0].size + parts[1].size;
        // Two parts with errors of about the same size: the difficulty is not at one point.
        if together < real::<F>(11.0) * parts[0].size.min(parts[1].size) {
            for part in &mut parts {
                part.panel.runs = 0;
            }
        }
        for mut part in parts {
            if together > F::zero() {
                part.error.scaled_add(part.size / together, &change);
                part.size = norm(&part.error);
            }
            integral += &part.integral;
            error += &part.error;
            size += part.size;
            queue.push(part);
        }
    }
}

/// The integral by a rule over a panel of a function with `components` values, which `sample` adds
/// to the list.
#[rustfmt::skip]
pub(crate) fn apply<F: IntegrateFloat>(
    rule: &Rule,
    panel: Panel<F>,
    components: usize,
    mut sample: impl FnMut(F, &mut Vec<F>),
) -> Part<F> {
    let mut take = |place: f64, values: &mut Vec<F>| {
        let (x, length) = panel.at(real(place));
        let start = values.len();
        sample(x, values);
        for value in &mut values[start..] {
            *value *= length;
        }
    };
    let mut values = Vec::with_capacity(samples(rule) * components);
    for node in rule {
        take(node.place, &mut values);
        if node.place != 0.0 {
            take(-node.place, &mut values);
        }
    }
    let ends = [NEXT_TO_END, -NEXT_TO_END].map(|place| {
        let mut values = Vec::new();
        let (x, _) = panel.at(real(place));
        // Rounded to the end, where the function may be infinite, there is nothing to compare.
        if has_ends(rule) && x != panel.from && x != panel.to {
            take(place, &mut values);
        }
        values
    });

    let outermost = rule[rule.len() - 1].place;
    let mut part = Part {
        panel,
        integral: Array1::zeros(components),
        error: Array1::zeros(components),
        size: F::zero(),
        rounding: F::zero(),
    };
    for component in 0..components {
        let mut of_component = values.iter().skip(component).step_by(components);
        let [mut integral, mut coarse, mut size] = [F::zero(); 3];
        let mut polynomials = [F::zero(); 2];
        for node in rule {
            // At the place itself, and at its mirror image.
            for end_weights in [[node.near, node.far], [node.far, node.near]] {
                let value = *of_component.next().expect("a value for every node");
                integral += real::<F>(node.weight) * value;
                coarse += real::<F>(node.coarse) * value;
                size += real::<F>(node.weight) * value.abs();
                for (polynomial, weight) in polynomials.iter_mut().zip(end_weights) {
                    *polynomial += real::<F>(weight) * value;
                }
                if node.place == 0.0 {
                    break;
                }
            }
        }
        let mut error = (integral - coarse).abs();
        for (end, polynomial) in ends.iter().zip(polynomials) {
            if let Some(&value) = end.get(component) {
                error += real::<F>(1.0 - outermost) * (value - polynomial).abs();
            }
        }
        part.integral[component] = integral;
        part.error[component] = error;
        part.rounding += real::<F>(10.0) * F::epsilon() * size;
    }
    part
}
