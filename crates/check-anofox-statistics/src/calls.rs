//! The calls of the functions that `fixes/anofox-statistics/` changes, for the release and for
//! `anofox_statistics_fix` with the patch, and the points of the datasets that the crate's interface reaches.

use anofox_statistics::categorical::ChiSquareResult;
use anofox_statistics::correlation::{CorrelationResult, KendallVariant};
use anofox_statistics::{
    Alternative, MannWhitneyResult, Result, TTestKind, TTestResult, WilcoxonResult,
};
use harness::{Dataset, Outcome, Point, workspace_root};

type Correlation = fn(&[f64], &[f64], Option<f64>) -> Result<CorrelationResult>;
/// A rank test of two samples: the alternative, the continuity correction, the exact
/// distribution, a confidence level and a shift.
type RankTest<R> =
    fn(&[f64], &[f64], Alternative, bool, bool, Option<f64>, Option<f64>) -> Result<R>;
type TTest = fn(&[f64], &[f64], TTestKind, Alternative, f64, Option<f64>) -> Result<TTestResult>;

/// The functions of one of the two crates.
pub(crate) struct Calls {
    pub(crate) pearson: Correlation,
    pub(crate) spearman: Correlation,
    pub(crate) kendall: fn(&[f64], &[f64], KendallVariant) -> Result<CorrelationResult>,
    pub(crate) chisq_test: fn(&[Vec<usize>], bool) -> Result<ChiSquareResult>,
    pub(crate) t_test: TTest,
    pub(crate) t_test_one_sample: fn(&[f64], Alternative, f64, Option<f64>) -> Result<TTestResult>,
    pub(crate) mann_whitney_u: RankTest<MannWhitneyResult>,
    pub(crate) wilcoxon_signed_rank: RankTest<WilcoxonResult>,
    pub(crate) ptukey: fn(f64, f64, f64, f64, bool) -> f64,
    pub(crate) qtukey: fn(f64, f64, f64, f64, bool) -> f64,
}

pub(crate) const RELEASE: Calls = Calls {
    pearson: anofox_statistics::correlation::pearson,
    spearman: anofox_statistics::correlation::spearman,
    kendall: anofox_statistics::correlation::kendall,
    chisq_test: anofox_statistics::categorical::chisq_test,
    t_test: anofox_statistics::t_test,
    t_test_one_sample: anofox_statistics::t_test_one_sample,
    mann_whitney_u: anofox_statistics::mann_whitney_u,
    wilcoxon_signed_rank: anofox_statistics::wilcoxon_signed_rank,
    ptukey: anofox_statistics::ptukey,
    qtukey: anofox_statistics::qtukey,
};

pub(crate) const FIX: Calls = Calls {
    pearson: anofox_statistics_fix::pearson,
    spearman: anofox_statistics_fix::spearman,
    kendall: anofox_statistics_fix::kendall,
    chisq_test: anofox_statistics_fix::chisq_test,
    t_test: anofox_statistics_fix::t_test,
    t_test_one_sample: anofox_statistics_fix::t_test_one_sample,
    mann_whitney_u: anofox_statistics_fix::mann_whitney_u,
    wilcoxon_signed_rank: anofox_statistics_fix::wilcoxon_signed_rank,
    ptukey: anofox_statistics_fix::ptukey,
    qtukey: anofox_statistics_fix::qtukey,
};

/// The two-sided points of a dataset: the crate's correlation tests take no
/// alternative. The report counts only these points, and its grid line says so.
pub(crate) fn two_sided(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{name}: {e}"));
    data.points.retain(|p| p.scalar("alternative") == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the two-sided points of the {name} grid (alternative 0), {} of its points: the crate \
         has no one-sided test. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The wilcoxon points without zeros or with zeros left out (`zero_method` 0), the only way the
/// crate treats them, and without the output `w_min`: the crate returns W+, as R does.
pub(crate) fn signed_rank_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "wilcoxon").unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("zero_method") == 0.0);
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "w_min");
    for point in &mut data.points {
        point.mpmath.remove("w_min");
        point.scipy.remove("w_min");
    }
    data.header.grid = format!(
        "the points with zero_method 0, {} of them, without the output w_min: the crate always \
         leaves zeros out and returns W+. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The mannwhitneyu points whose method is chosen (1 to 3): the crate has no automatic choice.
pub(crate) fn chosen_method() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "mannwhitneyu").unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("method") > 0.5);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points with methods 1 to 3, {} of them: the crate does not choose the method itself. \
         The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

fn alternative(p: &Point) -> Alternative {
    match p.scalar("alternative") {
        a if a < 0.0 => Alternative::Less,
        a if a > 0.0 => Alternative::Greater,
        _ => Alternative::TwoSided,
    }
}

fn coefficient_and_pvalue(r: Result<CorrelationResult>) -> Outcome {
    match r {
        Ok(r) => Outcome::Value(vec![vec![r.estimate], vec![r.p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A statistic and its p-value, or the test's error.
pub(crate) fn statistic_and_p_value(r: Result<(f64, f64)>) -> Outcome {
    match r {
        Ok((statistic, p_value)) => Outcome::Value(vec![vec![statistic], vec![p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The outcome of a t-test without its second output, the degrees of freedom.
pub(crate) fn without_df(outcome: Outcome) -> Outcome {
    match outcome {
        Outcome::Value(mut v) => {
            v.remove(1);
            Outcome::Value(v)
        }
        other => other,
    }
}

/// The outcome of a test that gives one number.
fn p_value(r: Result<f64>) -> Outcome {
    match r {
        Ok(p) => Outcome::scalar(p),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The limits of an interval.
fn limits(r: Result<Option<(f64, f64)>>) -> Outcome {
    match r {
        Ok(Some((low, high))) => Outcome::Value(vec![vec![low], vec![high]]),
        Ok(None) => Outcome::Error("no interval".to_string()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The samples x and y of a point, each repeated `repeats` times.
pub(crate) fn repeated(p: &Point) -> [Vec<f64>; 2] {
    // A whole number.
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    ["x", "y"].map(|k| p.inputs[k].repeat(p.scalar("repeats") as usize))
}

/// The continuity correction, and whether the distribution is exact, for the method of a rank test.
// 1: exact, 2: normal approximation with the continuity correction, 3: without it.
fn method(p: &Point) -> (bool, bool) {
    let method = p.scalar("method");
    ((1.5..2.5).contains(&method), method < 1.5)
}

impl Calls {
    pub(crate) fn pearson(&self, p: &Point) -> Outcome {
        coefficient_and_pvalue((self.pearson)(&p.inputs["x"], &p.inputs["y"], None))
    }

    pub(crate) fn pearson_p_value(&self, p: &Point) -> Outcome {
        p_value((self.pearson)(&p.inputs["x"], &p.inputs["y"], None).map(|r| r.p_value))
    }

    pub(crate) fn pearson_interval(&self, p: &Point) -> Outcome {
        let level = Some(p.scalar("level"));
        let r = (self.pearson)(&p.inputs["x"], &p.inputs["y"], level);
        limits(r.map(|r| r.conf_int.map(|ci| (ci.lower, ci.upper))))
    }

    pub(crate) fn spearman(&self, p: &Point) -> Outcome {
        coefficient_and_pvalue((self.spearman)(&p.inputs["x"], &p.inputs["y"], None))
    }

    pub(crate) fn kendall(&self, p: &Point) -> Outcome {
        let variant = if p.scalar("variant") > 0.5 {
            KendallVariant::TauC
        } else {
            KendallVariant::TauB
        };
        coefficient_and_pvalue((self.kendall)(&p.inputs["x"], &p.inputs["y"], variant))
    }

    pub(crate) fn kendall_long(&self, p: &Point) -> Outcome {
        let [x, y] = repeated(p);
        coefficient_and_pvalue((self.kendall)(&x, &y, KendallVariant::TauB))
    }

    /// The test of independence on the point's table of counts.
    pub(crate) fn chisq(&self, p: &Point) -> Outcome {
        // Counts and the number of columns are whole numbers below 2^53 (the generator's grid).
        #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let table: Vec<Vec<usize>> = p.inputs["table"]
            .chunks(p.scalar("columns") as usize)
            .map(|row| row.iter().map(|v| *v as usize).collect())
            .collect();
        let r = (self.chisq_test)(&table, p.scalar("correction") > 0.5);
        statistic_and_p_value(r.map(|r| (r.statistic, r.p_value)))
    }

    /// The two-sample t-test on the point's patterns, each repeated `repeats` times.
    fn two_samples(
        &self,
        p: &Point,
        alternative: Alternative,
        level: Option<f64>,
    ) -> Result<TTestResult> {
        let [x, y] = repeated(p);
        let kind = if p.scalar("equal_var") > 0.5 {
            TTestKind::Student
        } else {
            TTestKind::Welch
        };
        (self.t_test)(&x, &y, kind, alternative, 0.0, level)
    }

    pub(crate) fn two_sample_t(&self, p: &Point) -> Outcome {
        match self.two_samples(p, alternative(p), None) {
            Ok(r) => Outcome::Value([r.statistic, r.df, r.p_value].map(|v| vec![v]).to_vec()),
            Err(e) => Outcome::Error(e.to_string()),
        }
    }

    pub(crate) fn two_sample_interval(&self, p: &Point) -> Outcome {
        let r = self.two_samples(p, Alternative::TwoSided, Some(p.scalar("level")));
        limits(r.map(|r| r.conf_int.map(|ci| (ci.lower, ci.upper))))
    }

    pub(crate) fn one_sample_t(&self, p: &Point) -> Outcome {
        let r = (self.t_test_one_sample)(&p.inputs["x"], alternative(p), p.scalar("mu"), None);
        statistic_and_p_value(r.map(|r| (r.statistic, r.p_value)))
    }

    /// The two-sided one-sample test.
    fn one_sample(&self, p: &Point) -> Result<TTestResult> {
        (self.t_test_one_sample)(&p.inputs["x"], Alternative::TwoSided, p.scalar("mu"), None)
    }

    /// The same as the test of the pairs (`x_i`, mu).
    fn pairs(&self, p: &Point) -> Result<TTestResult> {
        let x = &p.inputs["x"];
        let mu = vec![p.scalar("mu"); x.len()];
        (self.t_test)(x, &mu, TTestKind::Paired, Alternative::TwoSided, 0.0, None)
    }

    pub(crate) fn one_sample_two_sided(&self, p: &Point) -> Outcome {
        statistic_and_p_value(self.one_sample(p).map(|r| (r.statistic, r.p_value)))
    }

    pub(crate) fn one_sample_p_value(&self, p: &Point) -> Outcome {
        p_value(self.one_sample(p).map(|r| r.p_value))
    }

    pub(crate) fn paired_t(&self, p: &Point) -> Outcome {
        statistic_and_p_value(self.pairs(p).map(|r| (r.statistic, r.p_value)))
    }

    pub(crate) fn paired_p_value(&self, p: &Point) -> Outcome {
        p_value(self.pairs(p).map(|r| r.p_value))
    }

    pub(crate) fn signed_rank(&self, p: &Point) -> Outcome {
        let d = &p.inputs["d"];
        let (zeros, (correction, exact)) = (vec![0.0; d.len()], method(p));
        let test = self.wilcoxon_signed_rank;
        let r = test(d, &zeros, alternative(p), correction, exact, None, None);
        statistic_and_p_value(r.map(|r| (r.statistic, r.p_value)))
    }

    fn rank_sum(&self, p: &Point) -> Result<MannWhitneyResult> {
        let (correction, exact) = method(p);
        let [x, y] = ["x", "y"].map(|k| &p.inputs[k]);
        (self.mann_whitney_u)(x, y, alternative(p), correction, exact, None, None)
    }

    pub(crate) fn mann_whitney(&self, p: &Point) -> Outcome {
        statistic_and_p_value(self.rank_sum(p).map(|r| (r.statistic, r.p_value)))
    }

    pub(crate) fn mann_whitney_p_value(&self, p: &Point) -> Outcome {
        p_value(self.rank_sum(p).map(|r| r.p_value))
    }

    /// The upper tail.
    pub(crate) fn studentized_range(&self, p: &Point) -> Outcome {
        let [q, k, df] = ["q", "k", "df"].map(|name| p.scalar(name));
        Outcome::scalar((self.ptukey)(q, k, df, 1.0, false))
    }

    pub(crate) fn studentized_range_quantile(&self, p: &Point) -> Outcome {
        let [level, k, df] = ["p", "k", "df"].map(|name| p.scalar(name));
        Outcome::scalar((self.qtukey)(level, k, df, 1.0, true))
    }
}
