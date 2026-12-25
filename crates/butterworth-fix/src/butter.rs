//! `butterworth::butter` with the fix.

use num_complex::{Complex, ComplexFloat};
use num_traits::identities::{One, Zero};

use crate::error::{FilterError, check_cutoff, check_sample_rate};
use crate::filter::Cutoff;

/// The coefficients b, a of `scipy.signal.butter(order, cutoff, btype, fs=sample_rate)`.
#[rustfmt::skip]
pub(crate) fn transfer_from_frequency(order: usize, sample_rate: f64, filter_type: Cutoff) ->
                                    Result<(Vec<f64>, Vec<f64>), FilterError> {
    check_sample_rate(sample_rate)?;
    match filter_type {
        Cutoff::LowPass(f) | Cutoff::HighPass(f) => {
            check_cutoff(f, sample_rate)?;
        }
        Cutoff::BandPass(f1, f2) | Cutoff::BandStop(f1, f2) => {
            check_cutoff(f1, sample_rate)?;
            check_cutoff(f2, sample_rate)?;
        }
    }
    let pi = std::f64::consts::PI;
    let m = (-(order as isize) + 1..order as isize).map(|e| e as f64)
        .collect::<Vec<f64>>().iter().enumerate().filter(|&(i, _)| i % 2 == 0)
        .map(|(_, e)| *e).collect::<Vec<f64>>();
    let mut p: Vec<Complex<f64>> = m.iter()
        .map(|m| -(Complex::i() * pi * m / (2. * order as f64)).exp()).collect();
    let mut z: Vec<Complex<f64>>;
    let mut k: f64;

    match filter_type {
        Cutoff::LowPass(mut f) => {
            f = 2. * f / sample_rate;
            let warped = 4. * (pi * f / 2.).tan();
            z = vec![];
            p = p.iter().map(|e| e * warped).collect();
            k = warped.powi(order as i32);
        }
        Cutoff::HighPass(mut f) => {
            f = 2. * f / sample_rate;
            let warped = 4. * (pi * f / 2.).tan();
            z = vec![Complex::from(0.); order];
            k = (1. / p.iter().map(|e| -e).reduce(|a, b| a * b)
                .expect("Could not take product of p vector")).re();
            p = p.iter().map(|e| warped / e).collect();
        }
        Cutoff::BandPass(mut f1, mut f2) => {
            f1 = 2. * f1 / sample_rate;
            let warped1 = 4. * (pi * f1 / 2.).tan();
            f2 = 2. * f2 / sample_rate;
            let warped2 = 4. * (pi * f2 / 2.).tan();
            let band_width = warped1.max(warped2) - warped1.min(warped2);
            let band_center = (warped1 * warped2).sqrt();

            z = vec![Complex::from(0.); order];
            p = p.iter().map(|e| e * band_width / 2.).collect();
            let p2 = p.clone().iter().map(|e| *e - (e.powi(2) - band_center
                .powi(2)).sqrt()).collect::<Vec<Complex<f64>>>();
            p = p.iter().map(|e| *e + (e.powi(2) - band_center.powi(2)).sqrt())
                .collect::<Vec<Complex<f64>>>();
            for i in 0..p2.len() {
                p.push(p2[i]);
            }
            k = band_width.powi(order as i32);
        }
        Cutoff::BandStop(mut f1, mut f2) => {
            f1 = 2. * f1 / sample_rate;
            let warped1 = 4. * (pi * f1 / 2.).tan();
            f2 = 2. * f2 / sample_rate;
            let warped2 = 4. * (pi * f2 / 2.).tan();
            let band_width = warped1.max(warped2) - warped1.min(warped2);
            let band_center = (warped1 * warped2).sqrt();

            z = vec![Complex::i() * band_center; order];
            for _i in 0..z.len() {
                z.push(-Complex::i() * band_center);
            }
            k = (1. / p.iter().map(|e| -e).reduce(|a, b| a * b)
                .expect("Could not take product of p vector")).re();
            p = p.iter().map(|e| (band_width / 2.) / e).collect();
            let p2 = p.clone().iter().map(|e| *e - (e.powi(2) - band_center
                .powi(2)).sqrt()).collect::<Vec<Complex<f64>>>();
            p = p.iter().map(|e| *e + (e.powi(2) - band_center.powi(2)).sqrt())
                .collect::<Vec<Complex<f64>>>();
            for i in 0..p2.len() {
                p.push(p2[i]);
            }
        }
    }

    let mut num = 1.;
    let mut denom = 1.;
    if z.len() != 0 {
        let num_vec: Vec<Complex<f64>> = z.iter().copied().map(|e| 4. - e).collect();
        num = num_vec.into_iter().reduce(|a, b| a * b).expect("Could not multiply z vector").re();
    }
    if p.len() != 0 {
        let denom_vec: Vec<Complex<f64>> = p.iter().copied().map(|e| 4. - e).collect();
        denom = denom_vec.into_iter().reduce(|a, b| a * b).expect("Could not multiply p vector").re();
    }

    k = k * (num / denom);

    z = z.iter().map(|e| (4. + e) / (4. - e)).collect();
    match filter_type {
        Cutoff::LowPass(_) | Cutoff::BandPass(_, _) => {
            for _i in 0..order {
                z.push(Complex::from(-1.));
            }
        }
        _ => {}
    }
    p = p.iter().map(|e| (4. + e) / (4. - e)).collect();

    Ok(convert_zeros_poles_gain_to_transfer_function(&z, &p, k))
}

/// The coefficients of the polynomial with the given roots, the highest power first.
#[rustfmt::skip]
fn polynomial_from_roots(roots: &Vec<Complex<f64>>) -> Vec<Complex<f64>> {
    let mut coefficients = vec![Complex::<f64>::zero(); roots.len()];
    coefficients.push(Complex::<f64>::one());

    for root in roots {
        for idx in 0..coefficients.len() {
            if idx == 0 {
                coefficients[idx] = coefficients[idx + 1];
            } else if idx == coefficients.len() - 1 {
                coefficients[idx] = -root * coefficients[idx];
            } else {
                coefficients[idx] = coefficients[idx + 1] - root * coefficients[idx];
            }
        }
    }

    coefficients
}

#[rustfmt::skip]
fn convert_zeros_poles_gain_to_transfer_function(zeros: &Vec<Complex<f64>>, poles: &Vec<Complex<f64>>,
                                                 gain: f64) -> (Vec<f64>, Vec<f64>) {
    let numerator: Vec<f64> = polynomial_from_roots(zeros).iter().map(|x| x.re * gain).collect();
    let denominator = polynomial_from_roots(poles).iter().map(|x| x.re).collect();

    (numerator, denominator)
}
