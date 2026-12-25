use harness::{Check, Expected, Outcome, Point, finish};
use rubato::audioadapter_buffers::direct::SequentialSliceOfVecs;
use rubato::{Fft, FixedSync, Resampler};

use crate::expected;

/// An input that is a whole number (checked by the generator).
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn whole(p: &Point, name: &str) -> usize {
    p.scalar(name) as usize
}

/// `Fft::new(fs_in, fs_out, chunk, 1, fixed)` with `process_all`, the way the
/// README gives for resampling a whole clip: all output frames of the clip `x`.
fn resample(
    p: &Point,
    chunk: usize,
    fixed: FixedSync,
    x: Vec<f64>,
) -> Result<Vec<f64>, Box<dyn std::error::Error>> {
    let n = x.len();
    let clip = [x];
    let input = SequentialSliceOfVecs::new(&clip, 1, n)?;
    let mut resampler = Fft::<f64>::new(whole(p, "fs_in"), whole(p, "fs_out"), chunk, 1, fixed)?;
    Ok(resampler.process_all(&input, n, None)?.take_data())
}

/// The clip of `resample_bandlimited`: a tone under a Gaussian, sampled at the
/// input rate.
fn clip(p: &Point) -> Vec<f64> {
    let (freq, center, width) = (p.scalar("freq"), p.scalar("center"), p.scalar("width"));
    (0..whole(p, "n"))
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let t = i as f64 - center;
            (std::f64::consts::TAU * freq * t).cos() * (-0.5 * (t / width).powi(2)).exp()
        })
        .collect()
}

/// The frames of the resampled clip that the point asks for.
fn band_limited(p: &Point) -> Outcome {
    let fixed = match whole(p, "fixed") {
        0 => FixedSync::Input,
        1 => FixedSync::Output,
        _ => FixedSync::Both,
    };
    match resample(p, whole(p, "chunk"), fixed, clip(p)) {
        Ok(y) => {
            let frames = y.into_iter().skip(whole(p, "first"));
            let frames = frames.step_by(whole(p, "step")).take(whole(p, "count"));
            Outcome::Value(vec![frames.collect()])
        }
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// How many frames the resampled clip has. The number does not depend on the
/// samples or the chunk: silence, in chunks of 1024.
fn length(p: &Point) -> Outcome {
    match resample(p, 1024, FixedSync::Both, vec![0.0; whole(p, "n")]) {
        #[allow(clippy::cast_precision_loss)]
        Ok(y) => Outcome::scalar(y.len() as f64),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

#[test]
fn rubato_matches_reference() {
    let results = [
        Check {
            function: "rubato::Fft::new, Resampler::process_all",
            dataset: "resample_bandlimited",
            expected: &[
                Expected {
                    finding: "098-rubato-fft-delay",
                    points: expected::DELAY,
                },
                Expected {
                    finding: "271-rubato-process-all-lost-end",
                    points: expected::TAIL,
                },
            ],
        }
        .run(band_limited),
        Check {
            function: "rubato::Fft::new, Resampler::process_all (number of frames)",
            dataset: "resample_length",
            expected: &[Expected {
                finding: "270-rubato-output-length",
                points: expected::LENGTH,
            }],
        }
        .run(length),
    ];
    finish("rubato", &results);
}
