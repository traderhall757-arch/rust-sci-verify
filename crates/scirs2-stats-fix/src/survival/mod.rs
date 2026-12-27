//! `scirs2_stats::survival::KaplanMeier::log_rank_test` with the fix.

use crate::error::{StatsError, StatsResult};
use scirs2_core::numeric::gammainc::chi2_sf;

pub mod legacy;

/// Kaplan-Meier non-parametric survival estimator.
///
/// Computed at each unique event time using the product-limit formula.
/// Confidence intervals use Greenwood's variance formula with the
/// complementary log-log (log-log) transformation for better coverage
/// near the boundaries of [0, 1].
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub struct KaplanMeier {
    /// Unique event times (sorted ascending).
    pub times: Vec<f64>,
    /// Survival probability S(t) at each event time.
    pub survival: Vec<f64>,
    /// 95% CI lower bound (complementary log-log scale).
    pub lower_ci: Vec<f64>,
    /// 95% CI upper bound (complementary log-log scale).
    pub upper_ci: Vec<f64>,
    /// Number of subjects at risk just before each event time.
    pub n_at_risk: Vec<usize>,
    /// Number of events at each event time.
    pub n_events: Vec<usize>,
}

#[rustfmt::skip]
impl KaplanMeier {
    /// Log-rank test comparing two Kaplan-Meier fitted groups.
    ///
    /// Returns `(chi2_statistic, p_value)` under H₀: the two survival
    /// functions are identical.  The test statistic follows a χ²(1)
    /// distribution under the null.
    ///
    /// This static method works with the *raw* data (not the KM structs)
    /// so that it can properly enumerate the joint risk sets.
    pub fn log_rank_test(
        times1: &[f64],
        events1: &[bool],
        times2: &[f64],
        events2: &[bool],
    ) -> StatsResult<(f64, f64)> {
        if times1.is_empty() || times2.is_empty() {
            return Err(StatsError::InvalidArgument(
                "Both groups must have at least one observation".into(),
            ));
        }
        if times1.len() != events1.len() || times2.len() != events2.len() {
            return Err(StatsError::DimensionMismatch(
                "times and events must have equal length in each group".into(),
            ));
        }

        // Merge all observations with a group label (0 or 1)
        let mut all: Vec<(f64, bool, u8)> = times1
            .iter()
            .copied()
            .zip(events1.iter().copied())
            .map(|(t, e)| (t, e, 0_u8))
            .chain(
                times2
                    .iter()
                    .copied()
                    .zip(events2.iter().copied())
                    .map(|(t, e)| (t, e, 1_u8)),
            )
            .collect();
        all.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

        let mut observed_minus_expected = 0.0_f64;
        let mut variance = 0.0_f64;
        let mut r1 = times1.len() as f64;
        let mut r2 = times2.len() as f64;

        let mut idx = 0;
        while idx < all.len() {
            let t = all[idx].0;
            let mut d1 = 0.0_f64;
            let mut d2 = 0.0_f64;
            let mut c1 = 0.0_f64;
            let mut c2 = 0.0_f64;
            while idx < all.len() && all[idx].0 == t {
                match (all[idx].1, all[idx].2) {
                    (true, 0) => d1 += 1.0,
                    (false, 0) => c1 += 1.0,
                    (true, _) => d2 += 1.0,
                    (false, _) => c2 += 1.0,
                }
                idx += 1;
            }
            let d = d1 + d2;
            let r = r1 + r2;
            if d > 0.0 && r > 0.0 {
                let e1 = (r1 / r) * d;
                observed_minus_expected += d1 - e1;
                if r > 1.0 {
                    variance += r1 * r2 * d * (r - d) / (r * r * (r - 1.0));
                }
            }
            r1 -= d1 + c1;
            r2 -= d2 + c2;
        }

        if variance <= 0.0 {
            return Ok((0.0, 1.0));
        }
        let chi2 = (observed_minus_expected * observed_minus_expected) / variance;
        let pval = chi2_sf(chi2, 1.0);
        Ok((chi2, pval))
    }
}
