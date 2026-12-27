//! `scirs2_stats::survival::LogRankTest` with the fix.

use crate::error::{StatsError, StatsResult as Result};
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::gammainc::chi2_sf;
use scirs2_core::validation::checkarray_finite;

/// Log-rank test for comparing survival curves
///
/// Tests the null hypothesis that two or more survival curves are identical.
#[rustfmt::skip]
pub struct LogRankTest;

#[rustfmt::skip]
impl LogRankTest {
    /// Perform log-rank test comparing two survival curves
    ///
    /// # Arguments
    /// * `durations1` - Time to event or censoring for group 1
    /// * `events1` - Whether event was observed for group 1
    /// * `durations2` - Time to event or censoring for group 2
    /// * `events2` - Whether event was observed for group 2
    ///
    /// # Returns
    /// * Tuple of (test statistic, p-value)
    pub fn compare_two_groups(
        durations1: ArrayView1<f64>,
        events1: ArrayView1<bool>,
        durations2: ArrayView1<f64>,
        events2: ArrayView1<bool>,
    ) -> Result<(f64, f64)> {
        checkarray_finite(&durations1, "durations1")?;
        checkarray_finite(&durations2, "durations2")?;

        if durations1.len() != events1.len() || durations2.len() != events2.len() {
            return Err(StatsError::DimensionMismatch(
                "Durations and events arrays must have same length".to_string(),
            ));
        }

        // Combine all observations with group labels
        let mut combineddata = Vec::new();

        for i in 0..durations1.len() {
            combineddata.push((durations1[i], events1[i], 0)); // Group 0
        }
        for i in 0..durations2.len() {
            combineddata.push((durations2[i], events2[i], 1)); // Group 1
        }

        // Sort by time
        combineddata.sort_by(|a, b| a.0.partial_cmp(&b.0).expect("Operation failed"));

        // Calculate log-rank statistic
        let mut observed_group1 = 0.0;
        let mut expected_group1 = 0.0;
        let mut variance = 0.0;

        let n1 = durations1.len() as f64;
        let n2 = durations2.len() as f64;
        let mut at_risk1 = n1;
        let mut at_risk2 = n2;

        let mut i = 0;
        while i < combineddata.len() {
            let current_time = combineddata[i].0;
            let mut events_group1 = 0.0;
            let mut events_group2 = 0.0;
            let mut censored_group1 = 0.0;
            let mut censored_group2 = 0.0;

            // Count events and censoring at current time
            while i < combineddata.len() && combineddata[i].0 == current_time {
                let (_, is_event, group) = combineddata[i];
                if group == 0 {
                    if is_event {
                        events_group1 += 1.0;
                    } else {
                        censored_group1 += 1.0;
                    }
                } else if is_event {
                    events_group2 += 1.0;
                } else {
                    censored_group2 += 1.0;
                }
                i += 1;
            }

            let total_events = events_group1 + events_group2;
            let total_at_risk = at_risk1 + at_risk2;

            if total_events > 0.0 && total_at_risk > 0.0 {
                // Expected events in group 1
                let expected_events1 = (at_risk1 / total_at_risk) * total_events;

                // Variance contribution
                let var_contrib =
                    (at_risk1 * at_risk2 * total_events * (total_at_risk - total_events))
                        / (total_at_risk.powi(2) * (total_at_risk - 1.0).max(1.0));

                observed_group1 += events_group1;
                expected_group1 += expected_events1;
                variance += var_contrib;
            }

            // Update at-risk counts
            at_risk1 -= events_group1 + censored_group1;
            at_risk2 -= events_group2 + censored_group2;
        }

        // Calculate test statistic
        if variance <= 0.0 {
            return Ok((0.0, 1.0)); // No variance, no difference
        }

        let test_statistic = (observed_group1 - expected_group1).powi(2) / variance;

        // Calculate p-value using chi-square distribution with 1 df
        let p_value = chi2_sf(test_statistic, 1.0);

        Ok((test_statistic, p_value))
    }
}
