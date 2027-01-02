use crate::error::{Result, StatError};
use crate::nonparametric::{
    ensure_finite_param, ensure_no_nan, mann_whitney_estimate_ci, mann_whitney_exact_feasible,
    mann_whitney_exact_p, rank_with_ties, wilcoxon_estimate_ci, wilcoxon_exact_feasible,
    wilcoxon_exact_p, MannWhitneyResult, WilcoxonResult,
};
use crate::parametric::Alternative;
use crate::utils::dist::Normal;
use statrs::distribution::ContinuousCDF;

/// Compute tie correction factor: sum(t^3 - t) for all tie groups.
fn tie_correction(tie_sizes: &[usize]) -> f64 {
    tie_sizes
        .iter()
        .map(|&t| {
            let t = t as f64;
            t * t * t - t
        })
        .sum()
}

/// Compute p-value from z-score using standard normal based on alternative hypothesis.
///
/// Uses the survival function (`sf`) directly instead of `1 - cdf(...)` so that
/// extremely small p-values do not underflow to 0 for large |z|.
fn compute_p_value(z: f64, alternative: &Alternative) -> f64 {
    let normal = Normal::new(0.0, 1.0).unwrap();
    match alternative {
        Alternative::TwoSided => 2.0 * normal.sf(z.abs()),
        Alternative::Less => normal.cdf(z),
        Alternative::Greater => normal.sf(z),
    }
}

/// Perform Mann-Whitney U test (Wilcoxon rank-sum test) for two independent samples.
///
/// # Arguments
/// * `x` - First sample
/// * `y` - Second sample
/// * `alternative` - Alternative hypothesis (TwoSided, Less, Greater)
/// * `continuity_correction` - Whether to apply continuity correction (only for normal approximation)
/// * `exact` - Whether to compute exact p-value (recommended for small samples without ties).
///   The exact null distribution is only used without ties and for
///   `n1 * n2 <= 10_000`; larger samples always use the normal approximation
///   (R's automatic rule is `n1 < 50 && n2 < 50`).
/// * `conf_level` - If Some, compute confidence interval at this level (e.g., 0.95)
/// * `mu` - If Some, test for location shift equal to this value instead of 0
///
/// # Estimate and confidence interval
/// As R's `wilcox.test(x, y, conf.int = TRUE)`: with the exact distribution
/// the estimate is the median of the pairwise differences `x_i - y_j` and the
/// interval their order statistics; otherwise (normal approximation) the
/// estimate and limits are the shifts at which the standardised rank-sum
/// statistic crosses 0 and the normal quantiles, found with R's root finder
/// (tolerance 1e-4). One-sided alternatives give one-sided intervals.
///
/// # Complexity
/// `O(n log n)` time and `O(n)` memory with `n = n1 + n2` (the pairwise
/// differences are not materialised on the normal-approximation path; the
/// exact path is limited to small samples).
///
/// # Returns
/// * `MannWhitneyResult` containing U statistic, p-value, and optionally estimate/CI
pub fn mann_whitney_u(
    x: &[f64],
    y: &[f64],
    alternative: Alternative,
    continuity_correction: bool,
    exact: bool,
    conf_level: Option<f64>,
    mu: Option<f64>,
) -> Result<MannWhitneyResult> {
    if x.is_empty() {
        return Err(StatError::EmptyData);
    }
    if y.is_empty() {
        return Err(StatError::EmptyData);
    }
    // ±Inf ranks as an extreme value (as in R); NaN cannot be ranked.
    ensure_no_nan("x", x)?;
    ensure_no_nan("y", y)?;
    if let Some(m) = mu {
        ensure_finite_param("mu", m)?;
    }

    let nx = x.len();
    let ny = y.len();
    let n = nx + ny;

    // Apply location shift if mu is specified
    let mu_shift = mu.unwrap_or(0.0);
    let y_shifted: Vec<f64> = y.iter().map(|yi| yi + mu_shift).collect();
    let y_use = if mu.is_some() { &y_shifted } else { y };

    // Combine samples and rank
    let mut combined: Vec<f64> = Vec::with_capacity(n);
    combined.extend_from_slice(x);
    combined.extend_from_slice(y_use);

    let (ranks, tie_sizes) = rank_with_ties(&combined)?;

    // Sum of ranks for first sample
    let r1: f64 = ranks[..nx].iter().sum();

    // U statistic for first sample
    // U1 = R1 - n1(n1+1)/2
    let u1 = r1 - nx as f64 * (nx as f64 + 1.0) / 2.0;

    // Expected value and variance under null
    let nx_f = nx as f64;
    let ny_f = ny as f64;
    let n_f = n as f64;

    let mu = nx_f * ny_f / 2.0;

    // Variance with tie correction: Var(U) = (n1*n2/12) * (n + 1 - sum(t^3 - t)/(n*(n-1)))
    let tc = tie_correction(&tie_sizes);
    let sigma_sq = (nx_f * ny_f / 12.0) * ((n_f + 1.0) - tc / (n_f * (n_f - 1.0)));
    let sigma = sigma_sq.sqrt();

    // Compute p-value
    let has_ties = tie_sizes.iter().any(|&t| t > 1);
    // Exact distribution only without ties and for small samples; larger
    // samples always use the normal approximation (bounded cost).
    let use_exact = exact && !has_ties && mann_whitney_exact_feasible(nx, ny);
    let p_value = if use_exact {
        mann_whitney_exact_p(nx, ny, u1, &alternative)
    } else if tie_sizes == [n] {
        // Every observation is tied: U equals its null expectation and
        // Var(U) = 0, so z is 0/0, as in R and SciPy, unless the continuity
        // correction of a one-sided test makes it infinite, with p = 1.
        if continuity_correction && alternative != Alternative::TwoSided {
            1.0
        } else {
            f64::NAN
        }
    } else {
        // Normal approximation with optional continuity correction
        let correction = if continuity_correction { 0.5 } else { 0.0 };
        let z = match alternative {
            Alternative::TwoSided => {
                // R: CORRECTION = sign(z) * 0.5, i.e. no correction when the
                // statistic equals its null expectation (z = 0, p = 1).
                if u1 > mu {
                    (u1 - mu - correction) / sigma
                } else if u1 < mu {
                    (u1 - mu + correction) / sigma
                } else {
                    0.0
                }
            }
            Alternative::Less => (u1 - mu + correction) / sigma,
            Alternative::Greater => (u1 - mu - correction) / sigma,
        };
        compute_p_value(z, &alternative)
    };

    // Compute Hodges-Lehmann estimate and confidence interval if requested
    let (estimate, conf_int) = if let Some(level) = conf_level {
        if !(0.0 < level && level < 1.0) {
            return Err(StatError::InvalidParameter(
                "conf_level must be between 0 and 1".to_string(),
            ));
        }
        let (est, ci) =
            mann_whitney_estimate_ci(x, y, level, alternative, continuity_correction, use_exact);
        (Some(est), Some(ci))
    } else {
        (None, None)
    };

    Ok(MannWhitneyResult {
        statistic: u1,
        p_value,
        estimate,
        conf_int,
        null_value: mu_shift,
    })
}

/// Perform Wilcoxon Signed-Rank test for paired samples.
///
/// # Arguments
/// * `x` - First sample
/// * `y` - Second sample (must be same length as x)
/// * `alternative` - Alternative hypothesis (TwoSided, Less, Greater)
/// * `continuity_correction` - Whether to apply continuity correction (only for normal approximation)
/// * `exact` - Whether to compute exact p-value (recommended for small samples without ties).
///   The exact null distribution is only used without ties and for at most
///   300 non-zero differences; larger samples always use the normal
///   approximation (R's automatic rule is `n < 50`).
/// * `conf_level` - If Some, compute confidence interval at this level (e.g., 0.95)
/// * `mu` - If Some, test if median difference equals this value instead of 0
///
/// # Estimate and confidence interval
/// As R's `wilcox.test(x, y, paired = TRUE, conf.int = TRUE)`, computed on the
/// differences `x - y` (not shifted by `mu`, zeros kept): with the exact
/// distribution (no ties, no zero differences) the (pseudo)median of the Walsh
/// averages and their order statistics; otherwise the shifts at which the
/// standardised signed-rank statistic crosses 0 and the normal quantiles
/// (R's root finder, tolerance 1e-4). One-sided alternatives give one-sided
/// intervals.
///
/// # Complexity
/// `O(n log n)` time and `O(n)` memory (the `n(n+1)/2` Walsh averages are not
/// materialised on the normal-approximation path; the exact path is limited to
/// small samples).
///
/// # Returns
/// * `WilcoxonResult` containing V statistic, p-value, and optionally estimate/CI
pub fn wilcoxon_signed_rank(
    x: &[f64],
    y: &[f64],
    alternative: Alternative,
    continuity_correction: bool,
    exact: bool,
    conf_level: Option<f64>,
    mu: Option<f64>,
) -> Result<WilcoxonResult> {
    let n = x.len();

    if n == 0 {
        return Err(StatError::EmptyData);
    }

    if n != y.len() {
        return Err(StatError::InvalidParameter(format!(
            "Wilcoxon signed-rank test requires equal length samples, got {} and {}",
            n,
            y.len()
        )));
    }

    // ±Inf ranks as an extreme value (as in R); NaN cannot be ranked.
    ensure_no_nan("x", x)?;
    ensure_no_nan("y", y)?;
    if let Some(m) = mu {
        ensure_finite_param("mu", m)?;
    }

    // Apply mu shift if specified (null hypothesis: median difference = mu)
    let mu_shift = mu.unwrap_or(0.0);

    // Compute differences. Like R, drop undefined differences (Inf - Inf =
    // NaN) and then the zeros.
    let defined: Vec<f64> = x
        .iter()
        .zip(y.iter())
        .map(|(xi, yi)| xi - yi - mu_shift)
        .filter(|d| !d.is_nan())
        .collect();
    if defined.is_empty() {
        return Err(StatError::InsufficientData { needed: 1, got: 0 });
    }
    let n_defined = defined.len();
    let diffs: Vec<f64> = defined.into_iter().filter(|&d| d != 0.0).collect();

    let n_nonzero = diffs.len();

    if n_nonzero == 0 {
        // All differences are zero. 0 is the only value the statistic can have, so the exact
        // p-value is 1; the normal approximation of the statistic is 0/0.
        let (statistic, p_value) = if exact {
            (0.0, 1.0)
        } else {
            (f64::NAN, f64::NAN)
        };
        return Ok(WilcoxonResult {
            statistic,
            p_value,
            estimate: None,
            conf_int: None,
            null_value: mu_shift,
        });
    }

    // Rank absolute differences
    let abs_diffs: Vec<f64> = diffs.iter().map(|d| d.abs()).collect();
    let (ranks, tie_sizes) = rank_with_ties(&abs_diffs)?;

    // V = sum of ranks where difference is positive
    let v: f64 = diffs
        .iter()
        .zip(ranks.iter())
        .filter(|(&d, _)| d > 0.0)
        .map(|(_, &r)| r)
        .sum();

    // Normal approximation
    let n_f = n_nonzero as f64;

    // Expected value under null: E(V) = n(n+1)/4
    let mu = n_f * (n_f + 1.0) / 4.0;

    // Variance with tie correction: Var(V) = n(n+1)(2n+1)/24 - sum(t^3 - t)/48
    let tc = tie_correction(&tie_sizes);
    let sigma_sq = n_f * (n_f + 1.0) * (2.0 * n_f + 1.0) / 24.0 - tc / 48.0;
    let sigma = sigma_sq.sqrt();

    // Compute p-value
    let has_ties = tie_sizes.iter().any(|&t| t > 1);
    // Exact distribution only without ties and for small samples; larger
    // samples always use the normal approximation (bounded cost).
    let use_exact = exact && !has_ties && wilcoxon_exact_feasible(n_nonzero);
    let p_value = if use_exact {
        wilcoxon_exact_p(n_nonzero, v, &alternative)
    } else {
        // Normal approximation with optional continuity correction
        let correction = if continuity_correction { 0.5 } else { 0.0 };
        let z = match alternative {
            Alternative::TwoSided => {
                // R: CORRECTION = sign(z) * 0.5, i.e. no correction when the
                // statistic equals its null expectation (z = 0, p = 1).
                if v > mu {
                    (v - mu - correction) / sigma
                } else if v < mu {
                    (v - mu + correction) / sigma
                } else {
                    0.0
                }
            }
            Alternative::Less => (v - mu + correction) / sigma,
            Alternative::Greater => (v - mu - correction) / sigma,
        };
        compute_p_value(z, &alternative)
    };

    // Compute Hodges-Lehmann estimate and confidence interval if requested
    let (estimate, conf_int) = if let Some(level) = conf_level {
        if !(0.0 < level && level < 1.0) {
            return Err(StatError::InvalidParameter(
                "conf_level must be between 0 and 1".to_string(),
            ));
        }
        // As in R, the interval is computed on the unshifted differences
        // x - y (including zeros); the exact interval requires no zeros.
        let raw: Vec<f64> = x
            .iter()
            .zip(y.iter())
            .map(|(xi, yi)| xi - yi)
            .filter(|d| !d.is_nan())
            .collect();
        let no_zeros = n_nonzero == n_defined;
        let (est, ci) = wilcoxon_estimate_ci(
            &raw,
            level,
            alternative,
            continuity_correction,
            use_exact && no_zeros,
        );
        (Some(est), Some(ci))
    } else {
        (None, None)
    };

    Ok(WilcoxonResult {
        statistic: v,
        p_value,
        estimate,
        conf_int,
        null_value: mu_shift,
    })
}
