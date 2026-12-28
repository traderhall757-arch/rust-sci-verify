//! The checks of the functions that depend on the crate's further root finders, on its further copies of
//! the Bessel function I0, and on its further reassignment formulas (findings 324 to 331).

use harness::{Check, Expected, FunctionResult, Outcome, Point};
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_core::numeric::Complex64;
use scirs2_signal::beamforming::music::RootMUSICResult;
use scirs2_signal::error::SignalResult;
use scirs2_signal::filter_banks::{
    CosineModulatedFilterBank, FilterBankWindow, IirStabilizer, StabilizationMethod,
};
use scirs2_signal::lti::systems::{LtiSystem, TransferFunction};
use scirs2_signal::parametric::arma_spectrum_enhanced;
use scirs2_signal::tf_analysis::PoleZeroResult;
use scirs2_signal::window::optimization::{BatchWindowType, batch_generate_windows};
use scirs2_signal_fix as fix;

use crate::expected;
use crate::verify::{parts, zeros_poles_gain};

/// The covariance matrix, the number of sources and the spacing of a point of `root_music`.
pub(crate) fn sensors(p: &Point) -> (Vec<Vec<Complex64>>, usize, f64) {
    let (re, im) = (&p.inputs["re"], &p.inputs["im"]);
    let m = (1..).find(|m| m * m == re.len()).expect("a square");
    let flat: Vec<Complex64> = re
        .iter()
        .zip(im)
        .map(|(&re, &im)| Complex64::new(re, im))
        .collect();
    let rows = flat.chunks(m).map(<[Complex64]>::to_vec).collect();
    (rows, whole(p, "sources"), p.scalar("spacing"))
}

/// An input that is a small whole number (checked by the generator).
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn whole(p: &Point, name: &str) -> usize {
    p.scalar(name) as usize
}

fn directions(result: SignalResult<RootMUSICResult>) -> Outcome {
    match result {
        Ok(mut found) => {
            found.doa_estimates.sort_by(f64::total_cmp);
            Outcome::Value(vec![found.doa_estimates, found.eigenvalues])
        }
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.signal.tf2zpk(b, a)` by the crate's analysis of a transfer function.
fn poles_and_zeros(
    p: &Point,
    analysis: fn(&TransferFunction) -> SignalResult<PoleZeroResult>,
) -> Outcome {
    zeros_poles_gain(p, |b, a| {
        let tf = TransferFunction::new(b.to_vec(), a.to_vec(), Some(true))?;
        let result = analysis(&tf)?;
        Ok((result.zeros, result.poles, tf.num[0]))
    })
}

/// A coefficient list as the output of a function.
fn coefficients(result: SignalResult<Vec<f64>>) -> Outcome {
    match result {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// One output of a function that a dataset has several of; the others are the reference's.
fn one_output(p: &Point, names: &[&str], name: &str, value: SignalResult<Vec<f64>>) -> Outcome {
    match value {
        Ok(value) => Outcome::Value(
            names
                .iter()
                .map(|n| {
                    if *n == name {
                        value.clone()
                    } else {
                        p.mpmath[*n].clone()
                    }
                })
                .collect(),
        ),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

const WINDOW: [&str; 2] = ["w", "unit"];
const MUSIC: [&str; 2] = ["doa", "values"];
const SQUEEZED: [&str; 3] = ["moved", "height", "sst"];

type Binned<T> = SignalResult<(Array2<T>, Vec<f64>, Vec<f64>)>;

/// The reassigned spectrogram with a Hann window.
fn moved(p: &Point, function: fn(&[f64], usize, usize, f64) -> Binned<f64>) -> Outcome {
    let (size, hop) = (whole(p, "size"), whole(p, "hop"));
    let result = function(&p.inputs["x"], size, hop, p.scalar("fs"));
    one_output(
        p,
        &SQUEEZED,
        "moved",
        result.map(|r| r.0.into_iter().collect()),
    )
}

/// The synchrosqueezed transform with a Hann window.
fn squeezed(p: &Point, function: fn(&[f64], usize, usize, f64) -> Binned<Complex64>) -> Outcome {
    let (size, hop) = (whole(p, "size"), whole(p, "hop"));
    let result = function(&p.inputs["x"], size, hop, p.scalar("fs"));
    let value = result.map(|r| parts(&r.0.into_iter().collect::<Vec<_>>()));
    one_output(p, &SQUEEZED, "sst", value)
}

/// The symmetric Hann window, as the crate has it.
fn hann(size: usize) -> Vec<f64> {
    let last = f64::from(u32::try_from(size - 1).expect("a small number"));
    (0..u32::try_from(size).expect("a small number"))
        .map(|k| 0.5 * (1.0 - (std::f64::consts::TAU * f64::from(k) / last).cos()))
        .collect()
}

type Squeeze =
    fn(&[f64], &[f64], usize, Option<usize>, f64, Option<f64>) -> SignalResult<Array2<f64>>;

/// The synchrosqueezed transform of the moduli.
fn height(p: &Point, function: Squeeze) -> Outcome {
    let window = hann(whole(p, "size"));
    let hop = whole(p, "hop");
    let result = function(&p.inputs["x"], &window, hop, None, p.scalar("fs"), None);
    one_output(
        p,
        &SQUEEZED,
        "height",
        result.map(|r| r.into_iter().collect()),
    )
}

/// The directions, rising, and the eigenvalues by the fix.
fn root_music(p: &Point) -> SignalResult<(Vec<f64>, Vec<f64>)> {
    let (covariance, sources, spacing) = sensors(p);
    let found = fix::beamforming::music::RootMUSIC::new(covariance.len(), sources, spacing)?
        .estimate_from_covariance(&covariance)?;
    let mut doa = found.doa_estimates;
    doa.sort_by(f64::total_cmp);
    Ok((doa, found.eigenvalues))
}

/// The checks of scirs2-signal 0.6.6.
#[allow(clippy::too_many_lines)] // One entry per function.
pub(crate) fn of_the_release() -> Vec<FunctionResult> {
    let check = |function, dataset, finding, points| Check {
        function,
        dataset,
        expected: Vec::leak(vec![Expected { finding, points }]),
    };
    vec![
        check(
            "scirs2_signal::lti::TransferFunction::to_zpk",
            "tf2zpk",
            "324-scirs2-signal-to-zpk",
            expected::TO_ZPK,
        )
        .run(|p| {
            zeros_poles_gain(p, |b, a| {
                let zpk = TransferFunction::new(b.to_vec(), a.to_vec(), Some(true))?.to_zpk()?;
                Ok((zpk.zeros, zpk.poles, zpk.gain))
            })
        }),
        check(
            "scirs2_signal::tf_analysis::pole_zero_analysis",
            "tf2zpk",
            "325-scirs2-signal-pole-zero-analysis",
            expected::POLE_ZERO_ANALYSIS,
        )
        .run(|p| poles_and_zeros(p, scirs2_signal::tf_analysis::pole_zero_analysis)),
        check(
            "scirs2_signal::parametric::arma_spectrum_enhanced",
            "tf2zpk",
            "328-scirs2-signal-arma-poles",
            expected::ARMA_POLES,
        )
        .run(|p| {
            // The model's polynomials start with 1.
            zeros_poles_gain(p, |b, a| {
                let monic = |c: &[f64]| c.iter().map(|v| v / c[0]).collect::<Array1<f64>>();
                let f = Array1::from_vec(vec![0.1, 0.2, 0.3]);
                let result = arma_spectrum_enhanced(&monic(a), &monic(b), 1.0, &f, 1.0, None)?;
                let found = result.pole_zero_analysis;
                Ok((found.zeros, found.poles, b[0] / a[0]))
            })
        }),
        check(
            "scirs2_signal::filter::application::minimum_phase",
            "minimum_phase",
            "249-scirs2-signal-find-polynomial-roots",
            expected::MINIMUM_PHASE,
        )
        .run(|p| {
            coefficients(scirs2_signal::filter::application::minimum_phase(
                &p.inputs["b"],
                true,
            ))
        }),
        check(
            "scirs2_signal::filter::parallel::parallel_minimum_phase",
            "minimum_phase",
            "327-scirs2-signal-parallel-minimum-phase",
            expected::PARALLEL_MINIMUM_PHASE,
        )
        .run(|p| {
            coefficients(scirs2_signal::filter::parallel::parallel_minimum_phase(
                &p.inputs["b"],
                true,
                None,
            ))
        }),
        check(
            "scirs2_signal::filter_banks::IirStabilizer::stabilize_filter",
            "stabilized_filter",
            "326-scirs2-signal-stabilize-filter",
            expected::STABILIZED_FILTER,
        )
        .run(|p| {
            let a = Array1::from(p.inputs["a"].clone());
            let method = StabilizationMethod::RadialProjection;
            coefficients(
                IirStabilizer::stabilize_filter(&Array1::ones(1), &a, method)
                    .map(|(_, a)| a.to_vec()),
            )
        }),
        check(
            "scirs2_signal::beamforming::RootMUSIC",
            "root_music",
            "329-scirs2-signal-root-music",
            expected::ROOT_MUSIC,
        )
        .run(|p| {
            let (covariance, sources, spacing) = sensors(p);
            directions(
                scirs2_signal::beamforming::RootMUSIC::new(covariance.len(), sources, spacing)
                    .and_then(|e| e.estimate_from_covariance(&covariance)),
            )
        }),
        check(
            "scirs2_signal::window::batch_generate_windows",
            "kaiser_prototype",
            "330-scirs2-signal-kaiser-copies",
            expected::BATCH_KAISER,
        )
        .run(|p| {
            let window = BatchWindowType::Kaiser(p.scalar("beta"));
            let result = batch_generate_windows(window, &[whole(p, "m")], true);
            one_output(p, &WINDOW, "w", result.map(|w| w[0].clone()))
        }),
        check(
            "scirs2_signal::filter_banks::CosineModulatedFilterBank",
            "kaiser_prototype",
            "330-scirs2-signal-kaiser-copies",
            expected::KAISER_PROTOTYPE,
        )
        .run(|p| {
            let window = FilterBankWindow::Kaiser(p.scalar("beta"));
            let result = CosineModulatedFilterBank::new(whole(p, "m"), 1, window);
            one_output(p, &WINDOW, "unit", result.map(|b| b.prototype.to_vec()))
        }),
        check(
            "scirs2_signal::spectral::reassignment::reassigned_spectrogram",
            "squeezed_transform",
            "331-scirs2-signal-synchrosqueezing",
            expected::SQUEEZED_TRANSFORM,
        )
        .run(|p| {
            moved(
                p,
                scirs2_signal::spectral::reassignment::reassigned_spectrogram,
            )
        }),
        check(
            "scirs2_signal::spectral::reassignment::synchrosqueezed_stft",
            "squeezed_transform",
            "331-scirs2-signal-synchrosqueezing",
            expected::SQUEEZED_TRANSFORM,
        )
        .run(|p| {
            squeezed(
                p,
                scirs2_signal::spectral::reassignment::synchrosqueezed_stft,
            )
        }),
        check(
            "scirs2_signal::synchrosqueezing::stft_synchrosqueeze",
            "squeezed_transform",
            "331-scirs2-signal-synchrosqueezing",
            expected::SQUEEZED_TRANSFORM,
        )
        .run(|p| height(p, scirs2_signal::synchrosqueezing::stft_synchrosqueeze)),
    ]
}

/// The checks of the fix.
pub(crate) fn of_the_fix() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_signal_fix::tf_analysis::pole_zero_analysis",
            dataset: "tf2zpk",
            expected: &[],
        }
        .run(|p| poles_and_zeros(p, fix::tf_analysis::pole_zero_analysis)),
        Check {
            function: "scirs2_signal_fix::filter::parallel::specialized::parallel_minimum_phase",
            dataset: "minimum_phase",
            expected: &[],
        }
        .run(|p| {
            let minimum = fix::filter::parallel::specialized::parallel_minimum_phase;
            coefficients(minimum(&p.inputs["b"], true, None))
        }),
        Check {
            function: "scirs2_signal_fix::filter_banks::IirStabilizer::stabilize_filter",
            dataset: "stabilized_filter",
            expected: &[],
        }
        .run(|p| {
            let a = Array1::from(p.inputs["a"].clone());
            let method = StabilizationMethod::RadialProjection;
            coefficients(
                fix::filter_banks::IirStabilizer::stabilize_filter(&Array1::ones(1), &a, method)
                    .map(|(_, a)| a.to_vec()),
            )
        }),
        Check {
            function: "scirs2_signal_fix::beamforming::music::RootMUSIC::new",
            dataset: "root_music",
            expected: &[],
        }
        .run(|p| one_output(p, &MUSIC, "doa", root_music(p).map(|(doa, _)| doa))),
        Check {
            function: "scirs2_signal_fix::beamforming::music::RootMUSIC::estimate_from_covariance",
            dataset: "root_music",
            expected: &[],
        }
        .run(|p| one_output(p, &MUSIC, "values", root_music(p).map(|(_, values)| values))),
        Check {
            function: "scirs2_signal_fix::window::families::exponential::kaiser",
            dataset: "kaiser_prototype",
            expected: &[],
        }
        .run(|p| {
            let window =
                fix::window::families::exponential::kaiser(whole(p, "m"), p.scalar("beta"), true);
            one_output(p, &WINDOW, "w", window)
        }),
        Check {
            function: "scirs2_signal_fix::spectral::reassignment::reassigned_spectrogram",
            dataset: "squeezed_transform",
            expected: &[],
        }
        .run(|p| moved(p, fix::spectral::reassignment::reassigned_spectrogram)),
        Check {
            function: "scirs2_signal_fix::spectral::reassignment::synchrosqueezed_stft",
            dataset: "squeezed_transform",
            expected: &[],
        }
        .run(|p| squeezed(p, fix::spectral::reassignment::synchrosqueezed_stft)),
        Check {
            function: "scirs2_signal_fix::synchrosqueezing::stft_synchrosqueeze",
            dataset: "squeezed_transform",
            expected: &[],
        }
        .run(|p| height(p, fix::synchrosqueezing::stft_synchrosqueeze)),
    ]
}
