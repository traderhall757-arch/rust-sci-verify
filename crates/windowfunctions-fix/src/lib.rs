//! Items of windowfunctions 0.1.1 with the fix in `fixes/windowfunctions/`
//! applied, so the harness can verify them before they are offered upstream. Root
//! cause and evidence: `findings/129-windowfunctions-hann-short.md`.
//!
//! The patch changes two things. [`window`]: a symmetric window of length 1 is [1] and one of
//! length 0 is empty, for every window function. The release divides by `length - 1`,
//! which gives NaN for length 1 and overflows for length 0. Every other window is the
//! release's, bit for bit. And `len` of its iterator counts the values that are left, not those of
//! the whole window (finding 129, "Fix").
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from windowfunctions 0.1.1
//! (<https://github.com/HEnquist/windowfunctions-rs>, the crates.io source, by Henrik
//! Enquist) after applying the patch. windowfunctions is licensed MIT; its text is in
//! `LICENSE-MIT-windowfunctions`. The patch itself is written here from the convention of
//! `scipy.signal.windows` and `numpy.hanning`, and copies no code.
//!
//! **Verified accuracy** (`reports/windowfunctions-fix-0.1.0.md`): the Hann window is
//! within 5e-16 of mpmath on the dataset `hann`, relative to the scale of its header.
//! Off the grid: finding 129, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`.

use num_traits::{Float, FloatConst};

/// The window functions.
#[derive(Debug, Clone, Copy)]
#[allow(missing_docs)]
#[rustfmt::skip]
pub enum WindowFunction {
    /// Blackman window: A taper formed by using the first three terms
    /// of a summation of cosines. Good for low sidelobe level.
    Blackman,
    /// Blackman-Harris window: A generalization of the Blackman window,
    /// offering improved spectral leakage performance.
    BlackmanHarris,
    /// Hamming window: A raised cosine window,
    /// minimizing the nearest side lobe, widely used for spectrum analysis.
    Hamming,
    /// Hann window: A window function that represents a single cosine taper,
    /// minimizing the width of the main lobe.
    Hann,
    /// Nuttall window: A window function with very low side lobes,
    /// good for applications requiring high dynamic range.
    Nuttall,
    /// Blackman-Nuttall window: A window function combining Blackman and Nuttall,
    /// providing low side lobes.
    BlackmanNuttall,
    /// Flat top window: A window designed for accurate amplitude measurements
    /// with very low ripple in the passband.
    /// [More Info](https://www.mathworks.com/help/signal/ref/flattopwin.html)
    FlatTop,
    /// Bartlett window: A triangular window that is zero at each end,
    /// tapering linearly to a peak in the middle.
    Bartlett,
    /// Triangular window: Similar to the Bartlett window but not necessarily zero at the edges,
    /// useful for simple applications.
    Triangular,
    /// Rectangular window: A simple window function with no tapering,
    /// equivalent to not windowing at all.
    Rectangular,
    /// Kaiser window: A parameterized window function that provides a trade-off
    /// between main lobe width and side lobe level.
    /// The `beta` parameter controls the shape of the window.
    Kaiser { beta: f32 },
}

#[rustfmt::skip]
enum WindowFamily {
    Cosine,
    Triangular,
    Rectangular,
    Kaiser,
}

/// Whether a window is symmetric, or a period of a repeating one (the symmetric window with
/// one more value, without its last).
#[derive(Debug, Clone, Copy)]
#[rustfmt::skip]
pub enum Symmetry {
    /// Generate a periodic window:
    /// This window is designed to repeat itself, making it ideal for spectral analysis where the window must seamlessly align with the periodic signal.
    Periodic,
    /// Generate a symmetric window:
    /// This window is symmetric around its center, making it suitable for filter design where a zero-phase response is desired.
    Symmetric,
}

/// The values of a window, made by [`window`].
#[rustfmt::skip]
pub struct GenericWindowIter<T> {
    /// Length of the window to generate.
    length: usize,
    /// Current iteration index.
    index: usize,
    /// Window length as a float.
    /// Generally equal to length for a periodic window, or length-1 for a symmetric.
    len_float: T,
    /// Constant, meaning varies depending on window family.
    const_a: T,
    /// Constant, meaning varies depending on window family.
    const_b: T,
    /// Constant, meaning varies depending on window family.
    const_c: T,
    /// Constant, meaning varies depending on window family.
    const_d: T,
    /// Constant, meaning varies depending on window family.
    const_e: T,
    /// Window family, used to pick which function to call to calculate values.
    family: WindowFamily,
}

#[rustfmt::skip]
impl<T> Iterator for GenericWindowIter<T>
where
    T: Float + FloatConst,
{
    type Item = T;

    #[inline]
    fn next(&mut self) -> Option<T> {
        if self.index == self.length {
            return None;
        }
        let val = self.calc_at_index();
        self.index += 1;
        Some(val)
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.length - self.index;
        (remaining, Some(remaining))
    }
}

#[rustfmt::skip]
impl<T> ExactSizeIterator for GenericWindowIter<T>
where
    T: Float + FloatConst,
{
    #[inline]
    fn len(&self) -> usize {
        self.length - self.index
    }
}

#[rustfmt::skip]
impl<T> GenericWindowIter<T>
where
    T: Float + FloatConst,
{
    fn new_cosine(
        length: usize,
        symmetry: Symmetry,
        const_a: T,
        const_b: T,
        const_c: T,
        const_d: T,
        const_e: T,
    ) -> Self {
        let len_float = match symmetry {
            Symmetry::Periodic => T::from(length).unwrap(),
            Symmetry::Symmetric => T::from(length - 1).unwrap(),
        };
        GenericWindowIter {
            const_a,
            const_b,
            const_c,
            const_d,
            const_e,
            index: 0,
            length,
            len_float,
            family: WindowFamily::Cosine,
        }
    }

    fn new_triangular(length: usize, symmetry: Symmetry, len_offset: usize) -> Self {
        let len_adjusted = match symmetry {
            Symmetry::Periodic => length,
            Symmetry::Symmetric => length - 1,
        };
        let len_float = T::from(len_adjusted).unwrap();
        let const_a = len_float / T::from(2).unwrap();
        let const_b = if len_offset > 0 {
            (len_float + T::from(len_offset + 1 - len_adjusted % 2).unwrap()) / T::from(2).unwrap()
        } else {
            const_a
        };
        GenericWindowIter {
            const_a,
            const_b,
            const_c: T::zero(),
            const_d: T::zero(),
            const_e: T::zero(),
            index: 0,
            length,
            len_float,
            family: WindowFamily::Triangular,
        }
    }

    fn new_rectangular(length: usize) -> Self {
        GenericWindowIter {
            const_a: T::zero(),
            const_b: T::zero(),
            const_c: T::zero(),
            const_d: T::zero(),
            const_e: T::zero(),
            index: 0,
            length,
            len_float: T::zero(),
            family: WindowFamily::Rectangular,
        }
    }

    fn new_kaiser(length: usize, beta: f32, symmetry: Symmetry) -> Self {
        let len_adjusted = match symmetry {
            Symmetry::Periodic => length,
            Symmetry::Symmetric => length - 1,
        };
        let len_float = T::from(len_adjusted).unwrap();
        let const_b = len_float / T::from(2).unwrap();
        GenericWindowIter {
            const_a: T::from(beta).unwrap(),
            const_b,
            const_c: T::zero(),
            const_d: T::zero(),
            const_e: T::zero(),
            index: 0,
            length,
            len_float: T::zero(),
            family: WindowFamily::Kaiser,
        }
    }
    fn calc_at_index(&self) -> T { // x
        let x_float = T::from(self.index).unwrap();
        match self.family {
            WindowFamily::Cosine => {
                self.const_a
                    - self.const_b // x
                        * (T::from(2.0).unwrap() * T::PI() * x_float / self.len_float).cos() // x
                    + self.const_c // x
                        * (T::from(4.0).unwrap() * T::PI() * x_float / self.len_float).cos() // x
                    - self.const_d // x
                        * (T::from(6.0).unwrap() * T::PI() * x_float / self.len_float).cos() // x
                    + self.const_e // x
                        * (T::from(8.0).unwrap() * T::PI() * x_float / self.len_float).cos() // x
            }
            WindowFamily::Triangular => T::one() - ((x_float - self.const_a) / self.const_b).abs(), // x
            WindowFamily::Rectangular => T::one(),
            WindowFamily::Kaiser => {
                bessel_i0(
                    self.const_a * T::sqrt(T::one() - (x_float / self.const_b - T::one()).powi(2)), // x
                ) / bessel_i0(self.const_a) // x
            }
        }
    }
}

/// The modified Bessel function of order 0, by its power series.
#[rustfmt::skip]
fn bessel_i0<T: Float>(x: T) -> T {
    let base = x * x / T::from(4).unwrap();
    let mut term = T::one();
    let mut result = T::one();
    for idx in 1..1000 {
        term = term * base / T::from(idx * idx).unwrap();
        let previous = result;
        result = result + term;
        if result == previous {
            break;
        }
    }
    result
}

/// The `length` values of a window function, as `scipy.signal.windows` for a symmetric window;
/// a symmetric window of length 1 is [1].
#[rustfmt::skip]
pub fn window<T>(
    length: usize,
    windowfunc: WindowFunction,
    symmetry: Symmetry,
) -> GenericWindowIter<T>
where
    T: Float + FloatConst,
{
    // The formulas of the symmetric windows divide by `length - 1`.
    if length <= 1 && matches!(symmetry, Symmetry::Symmetric) {
        return GenericWindowIter::new_rectangular(length);
    }
    match windowfunc {
        WindowFunction::BlackmanHarris => GenericWindowIter::new_cosine(
            length,
            symmetry,
            T::from(0.35875).unwrap(),
            T::from(0.48829).unwrap(),
            T::from(0.14128).unwrap(),
            T::from(0.01168).unwrap(),
            T::zero(),
        ),
        WindowFunction::Blackman => GenericWindowIter::new_cosine(
            length,
            symmetry,
            T::from(0.42).unwrap(),
            T::from(0.5).unwrap(),
            T::from(0.08).unwrap(),
            T::zero(),
            T::zero(),
        ),
        WindowFunction::Hamming => GenericWindowIter::new_cosine(
            length,
            symmetry,
            T::from(0.53836).unwrap(),
            T::from(0.46164).unwrap(),
            T::zero(),
            T::zero(),
            T::zero(),
        ),
        WindowFunction::Hann => GenericWindowIter::new_cosine(
            length,
            symmetry,
            T::from(0.5).unwrap(),
            T::from(0.5).unwrap(),
            T::zero(),
            T::zero(),
            T::zero(),
        ),
        WindowFunction::Nuttall => GenericWindowIter::new_cosine(
            length,
            symmetry,
            T::from(0.3635819).unwrap(),
            T::from(0.4891775).unwrap(),
            T::from(0.1365995).unwrap(),
            T::from(0.0106411).unwrap(),
            T::zero(),
        ),
        WindowFunction::BlackmanNuttall => GenericWindowIter::new_cosine(
            length,
            symmetry,
            T::from(0.3635819).unwrap(),
            T::from(0.4891775).unwrap(),
            T::from(0.1365995).unwrap(),
            T::from(0.0106411).unwrap(),
            T::zero(),
        ),
        WindowFunction::FlatTop => GenericWindowIter::new_cosine(
            length,
            symmetry,
            T::from(0.21557895).unwrap(),
            T::from(0.41663158).unwrap(),
            T::from(0.277263158).unwrap(),
            T::from(0.083578947).unwrap(),
            T::from(0.006947368).unwrap(),
        ),
        WindowFunction::Bartlett => GenericWindowIter::new_triangular(length, symmetry, 0),
        WindowFunction::Triangular => GenericWindowIter::new_triangular(length, symmetry, 1),
        WindowFunction::Rectangular => GenericWindowIter::new_rectangular(length),
        WindowFunction::Kaiser { beta } => GenericWindowIter::new_kaiser(length, beta, symmetry),
    }
}
// cancel2
