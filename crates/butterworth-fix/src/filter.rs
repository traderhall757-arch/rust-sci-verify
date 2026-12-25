//! `butterworth::filter` with the fix.

use crate::butter::transfer_from_frequency;
use crate::error::{FilterError, check_data_length};

/// A digital Butterworth filter as a transfer function.
#[derive(Clone, Debug, PartialEq)]
#[rustfmt::skip]
pub struct Filter {
    numerator: Vec<f64>,
    denominator: Vec<f64>,
    order: usize,
    sample_rate: f64,
    cutoff: Cutoff,
    initial_state: Vec<f64>
}

/// The type of a filter and its cutoff frequencies, in the units of the sample rate.
#[derive(Clone, Debug, PartialEq)]
#[allow(missing_docs)]
#[rustfmt::skip]
pub enum Cutoff {
    LowPass(f64),
    HighPass(f64),
    BandPass(f64, f64),
    BandStop(f64, f64),
}

#[rustfmt::skip]
impl Filter {
    /// The filter `scipy.signal.butter(order, cutoff, btype, fs=sample_rate)`.
    ///
    /// # Errors
    ///
    /// If the sample rate or a cutoff is not positive, or a cutoff is not below half the
    /// sample rate.
    ///
    /// # Panics
    ///
    /// If the order is 0.
    pub fn new(mut order: usize, sample_rate: f64, cutoff: Cutoff) -> Result<Self, FilterError> {
        let (numerator, denominator) = transfer_from_frequency(order, sample_rate, cutoff.clone())?;
        match cutoff {
            Cutoff::BandPass(_, _) | Cutoff::BandStop(_, _) => {
                order = order * 2;
            }
            _ => {}
        }
        let initial_state = create_initial_state(&numerator, &denominator, order);
        Ok(Filter {
            numerator,
            denominator,
            order,
            sample_rate,
            cutoff,
            initial_state
        })
    }

    fn initial_state(&self) -> Vec<f64> {
        self.initial_state.clone()
    }

    /// The filter applied forward and backward, with a padding of 3 times its order (twice
    /// that for band filters), as MATLAB's `filtfilt`.
    ///
    /// # Errors
    ///
    /// If the data are not longer than the padding.
    pub fn bidirectional(&self, data: &Vec<f64>) -> Result<Vec<f64>, FilterError> {
        let padding_length = self.order * 3;
        self.bidirectional_with_padding(data, padding_length)
    }

    /// The filter applied forward and backward to the data with their odd extension over
    /// `padding_length` samples, as `scipy.signal.filtfilt` with that `padlen`.
    ///
    /// # Errors
    ///
    /// If the data are not longer than the padding.
    pub fn bidirectional_with_padding(&self, data: &Vec<f64>, padding_length: usize)
        -> Result<Vec<f64>, FilterError> {
        check_data_length(data, padding_length)?;

        let mut padded_data = vec![0.; padding_length * 2 + data.len()];
        for i in 0..padding_length {
            padded_data[i] = 2. * data[0] - data[padding_length - i];
            padded_data[i + data.len() + padding_length] = 2. * data[data.len() - 1] - data[data.len() - 2 - i];
        }
        for i in 0..data.len() {
            padded_data[i + padding_length] = data[i];
        }

        let forward = self.forward(&padded_data);
        let reverse = self.forward(&forward.iter().rev().map(|x| *x).collect());

        let mut output = vec![0.; data.len()];
        for i in 0..data.len() {
            output[i] = reverse[reverse.len() - padding_length - i - 1];
        }

        Ok(output)
    }

    /// The filter applied forward, from the steady state of its step response scaled by the
    /// first sample: `scipy.signal.lfilter(b, a, data, zi=lfilter_zi(b, a) * data[0])`.
    pub fn forward(&self, data: &Vec<f64>) -> Vec<f64> {
        if data.is_empty() {
            return vec![];
        }
        let mut output = vec![0.; data.len()];
        let mut state = self.initial_state();
        // Scale state with first data value
        for i in 0..self.order {
            state[i] *= data[0];
        }

        let mut dot = vec![0.; self.order];
        for i in 0..data.len() {
            output[i] = self.numerator[0] * data[i] + state[0];
            for j in 0..self.order - 1 {
                dot[j] = -self.denominator[j + 1] * state[0] + state[j + 1];
            }
            dot[self.order - 1] = -self.denominator[self.order] * state[0];
            for j in 0..self.order {
                state[j] = dot[j] + (self.numerator[j + 1] - self.numerator[0] * self.denominator[j + 1]) * data[i];
            }
        }

        output
    }
}

/// The state of the filter in the steady state of its step response
/// (`scipy.signal.lfilter_zi`).
#[rustfmt::skip]
fn create_initial_state(numerator: &Vec<f64>, denominator: &Vec<f64>, order: usize) -> Vec<f64> {
    let mut initial_state = vec![0.; order];
    let mut solution = vec![0.; order];
    for i in 0..order {
        solution[i] = numerator[i + 1] - numerator[0] * denominator[i + 1];
    }

    // Solve sparse system of equations for initial state
    let solution_sum: f64 = solution.iter().sum();
    let denominator_sum: f64 = denominator.iter().skip(1).sum();
    initial_state[0] = solution_sum / (denominator_sum + 1.);
    // Solve remaining states
    for i in 0..(order - 1) {
        initial_state[i + 1] = denominator[i + 1] * initial_state[0]
            + initial_state[i] - solution[i];
    }
    initial_state
}
