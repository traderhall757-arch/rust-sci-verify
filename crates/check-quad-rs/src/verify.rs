use std::time::Duration;

use harness::{Check, Expected, Outcome, Point, finish};
use quad_rs::{Integrable, IntegratorConfig, integrate_interval};

/// A dataset's integrand (its code and two parameters) as quad-rs takes it.
struct Integrand {
    kind: f64,
    p: f64,
    q: f64,
}

impl Integrable for Integrand {
    type Float = f64;
    type Input = f64;
    type Output = f64;

    fn integrand(&self, x: &f64) -> f64 {
        integrands::one_variable(self.kind, self.p, self.q, *x)
    }
}

/// An absolute and a relative accuracy of 1e-10. As for SciPy, the limits on the
/// work are widened so that they do not decide the result: 100,000 evaluations of
/// f (5,000 by default) and pieces down to a length of 1e-300 (1e-12 by default,
/// which ends an integral of x^-0.5 or a jump with an error).
fn config() -> IntegratorConfig<f64> {
    IntegratorConfig::default()
        .with_absolute_tolerance(1e-10)
        .with_relative_tolerance(1e-10)
        .with_max_function_evalutions(100_000)
        .with_minimum_segment_width(1e-300)
}

/// `scipy.integrate.quad(f, a, b, epsabs=1e-10, epsrel=1e-10, limit=1000)` on
/// the crate's adaptive Gauss-Kronrod `integrate_interval` with the same two
/// tolerances.
fn quad(p: &Point) -> Outcome {
    let f = Integrand {
        kind: p.scalar("kind"),
        p: p.scalar("p"),
        q: p.scalar("q"),
    };
    match integrate_interval(f, p.scalar("a")..p.scalar("b"), config()) {
        Ok(r) => Outcome::scalar(r.integral),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The integral over y of a `dblquad` point's integrand, as a function of x.
struct Inner<'a>(&'a Point);

/// The integrand of a `dblquad` point at one x.
struct Slice<'a>(&'a Point, f64);

impl Integrable for Slice<'_> {
    type Float = f64;
    type Input = f64;
    type Output = f64;

    fn integrand(&self, y: &f64) -> f64 {
        let Slice(p, x) = self;
        integrands::two_variables(p.scalar("kind"), p.scalar("p"), p.scalar("q"), *x, *y)
    }
}

impl Integrable for Inner<'_> {
    type Float = f64;
    type Input = f64;
    type Output = f64;

    /// NaN where the inner integral ends with an error.
    fn integrand(&self, x: &f64) -> f64 {
        let Inner(p) = self;
        integrate_interval(Slice(p, *x), p.scalar("c")..p.scalar("d"), config())
            .map_or(f64::NAN, |r| r.integral)
    }
}

/// `scipy.integrate.dblquad(f, a, b, c, d, epsabs=1e-10, epsrel=1e-10)` as SciPy
/// computes it: one integral inside another, both with the settings of `quad`.
fn dblquad(p: &Point) -> Outcome {
    match integrate_interval(Inner(p), p.scalar("a")..p.scalar("b"), config()) {
        Ok(r) => Outcome::scalar(r.integral),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

#[test]
fn quad_rs_matches_reference() {
    let results = [
        Check {
            function: "quad_rs::integrate_interval",
            dataset: "quad",
            expected: &[],
        }
        .run(quad),
        Check {
            function: "quad_rs::integrate_interval, one inside another",
            dataset: "dblquad",
            // |x - y| on [0, 1] x [0, 2].
            expected: &[Expected {
                finding: "242-quad-rs-kinks",
                points: &[&[5.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0]],
            }],
        }
        // Its slowest point takes about 8 s, all others together 6 s: all at once, so
        // that the mutation test has time for the crates after this one.
        .run_with_time_limit(Duration::from_secs(120), dblquad),
    ];
    finish("quad-rs", &results);
}
