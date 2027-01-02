use crate::error::{Result, StatError};
use crate::parametric::{Alternative, TTestConfInt, TTestKind, TTestResult};
use crate::utils::centered::{center, exact, exact_differences, headroom, Sample};
use crate::utils::dist::StudentsT;
use statrs::distribution::ContinuousCDF;

/// Perform a t-test comparing two samples.
///
/// # Arguments
/// * `x` - First sample
/// * `y` - Second sample
/// * `kind` - Type of t-test (Welch, Student, or Paired)
/// * `alternative` - Alternative hypothesis direction
/// * `mu` - Null hypothesis value for the true difference in means (default: 0.0)
/// * `conf_level` - If Some, compute confidence interval at this level (e.g., 0.95)
///
/// # Returns
/// * `TTestResult` containing statistic, df, p-value, and optionally CI
pub fn t_test(
    x: &[f64],
    y: &[f64],
    kind: TTestKind,
    alternative: Alternative,
    mu: f64,
    conf_level: Option<f64>,
) -> Result<TTestResult> {
    match kind {
        TTestKind::Welch => two_sample_t_test(x, y, false, alternative, mu, conf_level),
        TTestKind::Student => two_sample_t_test(x, y, true, alternative, mu, conf_level),
        TTestKind::Paired => paired_t_test(x, y, alternative, mu, conf_level),
    }
}

/// One-sample t-test of `H0: mean(x) = mu`.
///
/// Matches R's `t.test(x, mu = mu, alternative = ..., conf.level = ...)`:
/// `t = (mean(x) - mu) / (sd(x) / sqrt(n))` with `n - 1` degrees of freedom.
/// The confidence interval (if `conf_level` is given) is for the mean of `x`
/// and one-sided for one-sided alternatives (an infinite bound, as in R).
/// `mean_x` is the sample mean and `mean_y` is `None`. The matching effect
/// size is [`cohens_d_one_sample`](crate::cohens_d_one_sample).
///
/// # Errors
/// Fewer than 2 observations, or `conf_level` outside (0, 1).
///
/// # Examples
/// ```
/// use anofox_statistics::{t_test_one_sample, Alternative};
///
/// let x = [5.1, 4.9, 6.2, 5.8, 6.05, 5.5, 5.3, 6.1];
/// let r = t_test_one_sample(&x, Alternative::Greater, 5.0, Some(0.95)).unwrap();
/// let ci = r.conf_int.unwrap();
/// assert!(ci.upper.is_infinite() && ci.lower < r.mean_x);
/// ```
pub fn t_test_one_sample(
    x: &[f64],
    alternative: Alternative,
    mu: f64,
    conf_level: Option<f64>,
) -> Result<TTestResult> {
    let n = x.len();
    if n < 2 {
        return Err(StatError::InsufficientData { needed: 2, got: n });
    }
    let factor = headroom(&[x, &[mu]]);
    let sample = center(&[exact(x, factor)]).remove(0);
    one_sample_result(&sample, factor, alternative, mu, conf_level)
}

/// The test of `H0: mean = mu` for one sample, of values or of differences, which are taken times
/// `factor`.
fn one_sample_result(
    sample: &Sample,
    factor: f64,
    alternative: Alternative,
    mu: f64,
    conf_level: Option<f64>,
) -> Result<TTestResult> {
    // Distances and standard errors in the sample's units; `unit` turns them into the caller's.
    let unit = |v: f64| v * sample.unit / factor;
    let se = (sample.variance() / sample.n).sqrt();
    let t_stat = sample.mean_minus(mu * factor).hi / se;
    let df = sample.n - 1.0;
    let mean_x = sample.mean() / factor;
    Ok(TTestResult {
        statistic: t_stat,
        df,
        p_value: compute_p_value(t_stat, df, alternative),
        mean_x,
        mean_y: None,
        conf_int: compute_conf_int(mean_x, unit(se), df, conf_level, alternative)?,
        null_value: mu,
    })
}

/// Student's t-test, for samples with equal variances, or Welch's, for any
fn two_sample_t_test(
    x: &[f64],
    y: &[f64],
    equal_variances: bool,
    alternative: Alternative,
    mu: f64,
    conf_level: Option<f64>,
) -> Result<TTestResult> {
    let nx = x.len();
    let ny = y.len();

    if nx < 2 {
        return Err(StatError::InsufficientData { needed: 2, got: nx });
    }
    if ny < 2 {
        return Err(StatError::InsufficientData { needed: 2, got: ny });
    }

    let factor = headroom(&[x, y, &[mu]]);
    let samples = center(&[exact(x, factor), exact(y, factor)]);
    let (sample_x, sample_y) = (&samples[0], &samples[1]);
    let (nx_f, ny_f) = (sample_x.n, sample_y.n);
    let (var_x, var_y) = (sample_x.variance(), sample_y.variance());

    // Distances and standard errors are in the samples' units, a power of two next to the
    // spread, so that no square leaves the range of a double.
    let (se, df) = if equal_variances {
        let df = nx_f + ny_f - 2.0;
        let pooled_var = ((nx_f - 1.0) * var_x + (ny_f - 1.0) * var_y) / df;
        ((pooled_var * (1.0 / nx_f + 1.0 / ny_f)).sqrt(), df)
    } else {
        // Welch-Satterthwaite degrees of freedom, from the shares of the squared error
        let (se_x, se_y) = (var_x / nx_f, var_y / ny_f);
        let sum = se_x + se_y;
        let shares = (se_x / sum).powi(2) / (nx_f - 1.0) + (se_y / sum).powi(2) / (ny_f - 1.0);
        (sum.sqrt(), 1.0 / shares)
    };

    // t-statistic (testing H0: mean_x - mean_y = mu)
    let t_stat = sample_x.mean_difference(sample_y, mu * factor).hi / se;

    // Confidence interval for the difference in means
    let unit = |v: f64| v * sample_x.unit / factor;
    let difference = unit(sample_x.mean_difference(sample_y, 0.0).hi);
    let conf_int = compute_conf_int(difference, unit(se), df, conf_level, alternative)?;

    Ok(TTestResult {
        statistic: t_stat,
        df,
        p_value: compute_p_value(t_stat, df, alternative),
        mean_x: sample_x.mean() / factor,
        mean_y: Some(sample_y.mean() / factor),
        conf_int,
        null_value: mu,
    })
}

/// Paired t-test for dependent samples
fn paired_t_test(
    x: &[f64],
    y: &[f64],
    alternative: Alternative,
    mu: f64,
    conf_level: Option<f64>,
) -> Result<TTestResult> {
    let n = x.len();

    if n != y.len() {
        return Err(StatError::InvalidParameter(format!(
            "paired t-test requires equal length samples, got {} and {}",
            n,
            y.len()
        )));
    }

    if n < 2 {
        return Err(StatError::InsufficientData { needed: 2, got: n });
    }

    // The differences, which are not rounded
    let factor = headroom(&[x, y, &[mu]]);
    let sample = center(&[exact_differences(x, y, factor)]).remove(0);
    one_sample_result(&sample, factor, alternative, mu, conf_level)
}

/// Compute p-value from t-statistic and degrees of freedom
///
/// Returns NaN when the statistic or the degrees of freedom are undefined
/// (e.g. constant samples give `0/0`).
fn compute_p_value(t_stat: f64, df: f64, alternative: Alternative) -> f64 {
    if t_stat.is_nan() {
        return f64::NAN;
    }
    let Ok(t_dist) = StudentsT::new(0.0, 1.0, df) else {
        return f64::NAN;
    };

    match alternative {
        Alternative::TwoSided => {
            // Two-tailed: P(|T| > |t|) = 2 * P(T > |t|)
            2.0 * t_dist.sf(t_stat.abs())
        }
        Alternative::Less => {
            // Left-tailed: P(T < t)
            t_dist.cdf(t_stat)
        }
        Alternative::Greater => {
            // Right-tailed: P(T > t)
            t_dist.sf(t_stat)
        }
    }
}

/// Compute the confidence interval for the mean (difference), as R's
/// `t.test`: two-sided `estimate ± t_{1-α/2} se`; for `Less`
/// `(-inf, estimate + t_{1-α} se]`; for `Greater` `[estimate - t_{1-α} se, inf)`.
fn compute_conf_int(
    estimate: f64,
    se: f64,
    df: f64,
    conf_level: Option<f64>,
    alternative: Alternative,
) -> Result<Option<TTestConfInt>> {
    match conf_level {
        Some(level) => {
            if !(0.0 < level && level < 1.0) {
                return Err(StatError::InvalidParameter(
                    "conf_level must be between 0 and 1".to_string(),
                ));
            }
            let alpha = 1.0 - level;
            let q = match alternative {
                Alternative::TwoSided => 1.0 - alpha / 2.0,
                Alternative::Less | Alternative::Greater => level,
            };
            let t_crit = match StudentsT::new(0.0, 1.0, df) {
                Ok(t_dist) => t_dist.inverse_cdf(q),
                Err(_) => f64::NAN,
            };
            let margin = t_crit * se;
            let (lower, upper) = match alternative {
                Alternative::TwoSided => (estimate - margin, estimate + margin),
                Alternative::Less => (f64::NEG_INFINITY, estimate + margin),
                Alternative::Greater => (estimate - margin, f64::INFINITY),
            };
            Ok(Some(TTestConfInt {
                lower,
                upper,
                conf_level: level,
            }))
        }
        None => Ok(None),
    }
}
