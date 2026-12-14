use harness::{Check, Outcome, Point, finish};
use ndarray::{Array1, Array2};
use ndarray_conv::{ConvExt, ConvFFTExt, ConvMode, PaddingMode, ReverseKernel};

/// Which of the crate's functions a dataset is checked on.
#[derive(Clone, Copy)]
enum Method {
    /// `conv`: the direct sum, kernel reversed (convolution).
    Direct,
    /// `conv` with `no_reverse()`: the direct sum, kernel as given
    /// (cross-correlation).
    Correlate,
    /// `conv_fft`: the FFT route, kernel reversed (convolution).
    Fft,
}

/// The dataset's mode code (0 full, 1 same, 2 valid) as the crate's mode.
/// The crate centres "same" as SciPy does, also for even kernels.
fn mode<const N: usize>(p: &Point) -> ConvMode<N> {
    match p.scalar("mode") {
        m if m < 0.5 => ConvMode::Full,
        m if m < 1.5 => ConvMode::Same,
        _ => ConvMode::Valid,
    }
}

/// An input's shape (a list of small whole numbers, checked by the
/// generator).
fn shape(p: &Point, name: &str) -> Vec<usize> {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    p.inputs[name].iter().map(|&v| v as usize).collect()
}

fn outcome<E: std::fmt::Display>(r: Result<Vec<f64>, E>) -> Outcome {
    match r {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.signal.convolve`, `correlate` or `fftconvolve(x, h, mode)` on 1-D
/// or 2-D arrays, with zero padding (SciPy's boundary). The inputs and the
/// output are flattened row by row.
fn convolution(p: &Point, method: Method) -> Outcome {
    let (xs, hs) = (shape(p, "x_shape"), shape(p, "h_shape"));
    let (x, h) = (p.inputs["x"].clone(), p.inputs["h"].clone());
    if xs.len() == 1 {
        let (x, h) = (Array1::from(x), Array1::from(h));
        let m = mode::<1>(p);
        let r = match method {
            Method::Direct => x.conv(&h, m, PaddingMode::Zeros),
            Method::Correlate => x.conv(h.no_reverse(), m, PaddingMode::Zeros),
            Method::Fft => x.conv_fft(&h, m, PaddingMode::Zeros),
        };
        outcome(r.map(|a| a.iter().copied().collect()))
    } else {
        let (Ok(x), Ok(h)) = (
            Array2::from_shape_vec((xs[0], xs[1]), x),
            Array2::from_shape_vec((hs[0], hs[1]), h),
        ) else {
            return Outcome::Error("shapes do not fit the values".into());
        };
        let m = mode::<2>(p);
        let r = match method {
            Method::Direct => x.conv(&h, m, PaddingMode::Zeros),
            Method::Correlate => x.conv(h.no_reverse(), m, PaddingMode::Zeros),
            Method::Fft => x.conv_fft(&h, m, PaddingMode::Zeros),
        };
        // Row by row: the arrays are in standard (C) order.
        outcome(r.map(|a| a.iter().copied().collect()))
    }
}

#[test]
fn ndarray_conv_matches_reference() {
    let results = [
        Check {
            function: "ndarray_conv::ConvExt::conv(PaddingMode::Zeros)",
            dataset: "convolve",
            expected: &[],
        }
        .run(|p| convolution(p, Method::Direct)),
        Check {
            function: "ndarray_conv::ConvExt::conv(kernel.no_reverse(), PaddingMode::Zeros)",
            dataset: "correlate",
            expected: &[],
        }
        .run(|p| convolution(p, Method::Correlate)),
        Check {
            function: "ndarray_conv::ConvFFTExt::conv_fft(PaddingMode::Zeros)",
            dataset: "fftconvolve",
            expected: &[],
        }
        .run(|p| convolution(p, Method::Fft)),
    ];
    finish("ndarray-conv", &results);
}
