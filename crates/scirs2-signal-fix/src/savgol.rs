//! `scirs2_signal::savgol` with the fix.

use std::fmt::Debug;

use scirs2_core::ndarray::Array1;
use scirs2_core::numeric::{Float, NumCast};
use scirs2_signal::error::{SignalError, SignalResult};

/// The weights of a Savitzky-Golay filter, as `scipy.signal.savgol_coeffs(window_length,
/// polyorder, deriv, delta, pos, use="conv" or "dot")` for an odd window: the weights with
/// which the samples of a window add up to the derivative of order `deriv` (0), at `pos` (the
/// middle), of the polynomial of degree `polyorder` fitted to them by least squares, the
/// samples `delta` (1) apart. They are in the order for a convolution, or in the samples' order
/// if `use_conv` is false.
///
/// Within 3e-15 of exact fractions, relative to the largest weight, on 300 random windows
/// of up to 299 samples, orders up to 11 and derivatives up to 6 (finding 099, "Fix").
///
/// # Errors
///
/// If the window is even, `polyorder` is not below it, or `pos` is outside it.
#[rustfmt::skip]
pub fn savgol_coeffs(
    window_length: usize,
    polyorder: usize,
    deriv: Option<usize>,
    delta: Option<f64>,
    pos: Option<f64>,
    use_conv: Option<bool>,
) -> SignalResult<Array1<f64>> {
    // Validate parameters
    if polyorder >= window_length {
        return Err(SignalError::ValueError(
            "polyorder must be less than window_length".to_string(),
        ));
    }

    if window_length % 2 == 0 {
        return Err(SignalError::ValueError(
            "window_length must be odd".to_string(),
        ));
    }

    // Default parameters
    let deriv_val = deriv.unwrap_or(0);
    let delta_val = delta.unwrap_or(1.0);
    let use_conv_val = use_conv.unwrap_or(true);

    // Calculate position if not specified
    let halflen = window_length / 2;
    let pos_val = pos.unwrap_or(halflen as f64);

    if !(0.0 <= pos_val && pos_val < window_length as f64) {
        return Err(SignalError::ValueError(
            "pos must be nonnegative and less than window_length".to_string(),
        ));
    }

    // If the derivative order is greater than the polynomial order, return zeros
    if deriv_val > polyorder {
        return Ok(Array1::zeros(window_length));
    }

    // The least-squares polynomial is the sum of <p_k, x> p_k over the orthonormal
    // polynomials p_k, so sample j has the weight sum_k p_k(j) p_k^(deriv)(pos)
    let mut coeffs = vec![0.0; window_length];
    for row in orthonormal_polynomials(window_length, polyorder, deriv_val, &[pos_val]) {
        let (samples, derivative) = row.split_at(window_length);
        for (c, &v) in coeffs.iter_mut().zip(samples) {
            *c += v * derivative[0];
        }
    }
    let step = derivative_step(window_length, deriv_val, delta_val);
    coeffs.iter_mut().for_each(|c| *c /= step);

    if use_conv_val {
        // Reverse so that result can be used in a convolution
        coeffs.reverse();
    }

    Ok(Array1::from_vec(coeffs))
}

/// What a derivative in the coordinate of [`orthonormal_polynomials`] is divided by.
#[rustfmt::skip]
fn derivative_step(window_length: usize, deriv: usize, delta: f64) -> f64 {
    ((window_length / 2).max(1) as f64 * delta).powi(deriv as i32)
}

/// The orthonormal polynomials on the samples of a window, by Gram-Schmidt done twice
/// (G. E. Forsythe, J. SIAM 5 (1957), 74-88), and their derivatives of one order at other
/// points, by the same steps (P. D. Brubeck, Y. Nakatsukasa and L. N. Trefethen, SIAM
/// Review 63 (2021), 405-415).
#[rustfmt::skip]
fn orthonormal_polynomials(
    window_length: usize,
    polyorder: usize,
    deriv: usize,
    positions: &[f64],
) -> Vec<Vec<f64>> {
    let halflen = (window_length / 2) as f64;
    let coordinate = |position: f64| (position - halflen) / halflen.max(1.0);

    // A row while it is computed: the values at the samples, then the derivatives of
    // the orders 0 to deriv at the positions, one order after the other
    let width = positions.len();
    let x: Vec<f64> = (0..window_length)
        .map(|j| coordinate(j as f64))
        .chain((0..=deriv).flat_map(|_| positions.iter().map(|&p| coordinate(p))))
        .collect();
    let mut rows: Vec<Vec<f64>> = Vec::with_capacity(polyorder + 1);

    for k in 0..=polyorder {
        let mut row = match rows.last() {
            // The constant 1, whose derivatives are 0
            None => {
                let mut one = vec![0.0; x.len()];
                one[..window_length + width].fill(1.0);
                one
            }
            // x p, whose derivative of order m is x p^(m) + m p^(m - 1)
            Some(p) => {
                let mut next: Vec<f64> = x.iter().zip(p).map(|(&x, &p)| x * p).collect();
                for m in 1..=deriv {
                    let start = window_length + m * width;
                    for i in start..start + width {
                        next[i] += m as f64 * p[i - width];
                    }
                }
                next
            }
        };
        // Even and odd polynomials are orthogonal already, as the samples lie
        // symmetrically about 0. Leaving them out keeps every row exactly even or odd
        for _ in 0..2 {
            for p in rows[k % 2..].iter().step_by(2) {
                let c = dot(&row[..window_length], &p[..window_length]);
                row.iter_mut().zip(p).for_each(|(r, &p)| *r -= c * p);
            }
        }
        let norm = dot(&row[..window_length], &row[..window_length]).sqrt();
        row.iter_mut().for_each(|r| *r /= norm);
        rows.push(row);
    }

    // Keep the derivatives of order deriv only
    for row in &mut rows {
        row.drain(window_length..window_length + deriv * width);
    }
    rows
}

#[rustfmt::skip]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(&a, &b)| a * b).sum()
}

/// The edges of the mode "interp", from the polynomials fitted to the first and to the last
/// window.
#[rustfmt::skip]
fn fit_edges(
    x: &[f64],
    window_length: usize,
    polyorder: usize,
    deriv: usize,
    delta: f64,
    output: &mut [f64],
) {
    let halflen = window_length / 2;
    let last = x.len() - window_length;
    let positions: Vec<f64> = (0..halflen)
        .chain(window_length - halflen..window_length)
        .map(|i| i as f64)
        .collect();

    // The fitted polynomial is the sum of <p_k, x> p_k over the orthonormal
    // polynomials p_k
    let mut edges = vec![0.0; 2 * halflen];
    for row in orthonormal_polynomials(window_length, polyorder, deriv, &positions) {
        let (samples, derivatives) = row.split_at(window_length);
        let left = dot(samples, &x[..window_length]);
        let right = dot(samples, &x[last..]);
        for (i, (y, &p)) in edges.iter_mut().zip(derivatives).enumerate() {
            *y += p * if i < halflen { left } else { right };
        }
    }

    let step = derivative_step(window_length, deriv, delta);
    edges.iter_mut().for_each(|y| *y /= step);
    output[..halflen].copy_from_slice(&edges[..halflen]);
    output[x.len() - halflen..].copy_from_slice(&edges[halflen..]);
}

/// The extension of a signal beyond its ends by `scipy.ndimage.convolve1d`.
#[rustfmt::skip]
fn extended_index(i: isize, n: usize, mode: &str) -> Option<usize> {
    let last = n as isize - 1;
    let index = match mode {
        "nearest" => i.clamp(0, last),
        // a b c d | a b c d | a b c d
        "wrap" => i.rem_euclid(n as isize),
        // d c b | a b c d | c b a
        "mirror" => {
            let i = i.rem_euclid((2 * last).max(1));
            i.min(2 * last - i)
        }
        _ => i,
    };
    (0..=last).contains(&index).then_some(index as usize)
}

/// The Savitzky-Golay filter, as `scipy.signal.savgol_filter(x, window_length, polyorder,
/// deriv, delta, mode=mode, cval=cval)` for an odd window: each value from the polynomial of
/// degree `polyorder` fitted to the window around it, the signal extended by `mode`: "mirror",
/// "constant", "nearest" or "wrap", or the first and last windows' own polynomials ("interp",
/// the default).
///
/// Within 1e-15 of the reference on `savgol_filter`, relative to max(|value|, scale), and
/// within 3e-14 on 1,800 random signals with orders up to 24.
///
/// # Errors
///
/// If `x` is empty, the window is even, `polyorder` is not below it, the mode is not one of the
/// five, or the window is longer than `x` in the mode "interp".
#[allow(clippy::too_many_arguments)]
#[rustfmt::skip]
pub fn savgol_filter<T>(
    x: &[T],
    window_length: usize,
    polyorder: usize,
    deriv: Option<usize>,
    delta: Option<f64>,
    mode: Option<&str>,
    cval: Option<f64>,
) -> SignalResult<Vec<f64>>
where
    T: Float + NumCast + Debug,
{
    // Validate parameters
    if x.is_empty() {
        return Err(SignalError::ValueError("Input array is empty".to_string()));
    }

    if window_length % 2 == 0 {
        return Err(SignalError::ValueError(
            "window_length must be odd".to_string(),
        ));
    }

    if polyorder >= window_length {
        return Err(SignalError::ValueError(
            "polyorder must be less than window_length".to_string(),
        ));
    }

    // Default parameters
    let deriv_val = deriv.unwrap_or(0);
    let delta_val = delta.unwrap_or(1.0);
    let mode_val = mode.unwrap_or("interp");
    let cval_val = cval.unwrap_or(0.0);

    // Convert input to f64
    let x_f64: Vec<f64> = x
        .iter()
        .map(|&val| {
            NumCast::from(val).ok_or_else(|| {
                SignalError::ValueError(format!("Could not convert {:?} to f64", val))
            })
        })
        .collect::<SignalResult<Vec<_>>>()?;

    // A polynomial of the highest order goes through every sample of its window
    let interpolates = deriv_val == 0 && polyorder + 1 == window_length;

    // Handle different modes
    match mode_val {
        "interp" => {
            // Check if window_length is valid for interp mode
            if window_length > x.len() {
                return Err(SignalError::ValueError(
                    "If mode is 'interp', window_length must be less than or equal to the size of x".to_string(),
                ));
            }

            if interpolates {
                return Ok(x_f64);
            }

            // Get filter coefficients
            let coeffs = savgol_coeffs(
                window_length,
                polyorder,
                Some(deriv_val),
                Some(delta_val),
                None,
                Some(true),
            )?;

            // Apply the filter to the interior points (convolution)
            let halflen = window_length / 2;
            let n = x.len();
            let mut output = vec![0.0f64; n];

            // Apply the filter to the interior points.
            // coeffs are in convolution-ready order (use_conv=true means reversed),
            // so the proper application is: output[i] = sum_j coeffs[j] * x[i + halflen - j]
            for i in halflen..n - halflen {
                let mut sum = 0.0;
                for j in 0..window_length {
                    sum += coeffs[j] * x_f64[i + halflen - j];
                }
                output[i] = sum;
            }

            // Handle the edges using polynomial interpolation (fits edges into output)
            if deriv_val <= polyorder {
                fit_edges(
                    &x_f64,
                    window_length,
                    polyorder,
                    deriv_val,
                    delta_val,
                    &mut output,
                );
            }

            Ok(output)
        }
        "mirror" | "constant" | "nearest" | "wrap" => {
            if interpolates {
                return Ok(x_f64);
            }

            // Get filter coefficients
            let coeffs = savgol_coeffs(
                window_length,
                polyorder,
                Some(deriv_val),
                Some(delta_val),
                None,
                Some(true),
            )?;

            // Create padded signal
            let halflen = window_length / 2;
            let padded_x: Vec<f64> = (0..x.len() + 2 * halflen)
                .map(|i| extended_index(i as isize - halflen as isize, x.len(), mode_val))
                .map(|index| index.map_or(cval_val, |i| x_f64[i]))
                .collect();

            // Apply the convolution, as for the interior points above
            let mut y = Vec::with_capacity(x.len());
            for i in halflen..padded_x.len() - halflen {
                let mut sum = 0.0;
                for j in 0..window_length {
                    sum += coeffs[j] * padded_x[i + halflen - j];
                }
                y.push(sum);
            }

            Ok(y)
        }
        _ => Err(SignalError::ValueError(format!(
            "mode must be 'mirror', 'constant', 'nearest', 'wrap', or 'interp', got '{}'",
            mode_val
        ))),
    }
}
