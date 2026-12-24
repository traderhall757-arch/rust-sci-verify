use harness::{Check, Outcome, Point, finish};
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

/// `scipy.integrate.quad(f, a, b, epsabs=1e-10, epsrel=1e-10, limit=1000)` on
/// the crate's adaptive Gauss-Kronrod `integrate_interval` with the same two
/// tolerances. As for SciPy, the limits on the work are widened so that they
/// do not decide the result: 100,000 evaluations of f (5,000 by default) and
/// pieces down to a length of 1e-300 (1e-12 by default, which ends an
/// integral of x^-0.5 or a jump with an error).
fn quad(p: &Point) -> Outcome {
    let f = Integrand {
        kind: p.scalar("kind"),
        p: p.scalar("p"),
        q: p.scalar("q"),
    };
    let config = IntegratorConfig::default()
        .with_absolute_tolerance(1e-10)
        .with_relative_tolerance(1e-10)
        .with_max_function_evalutions(100_000)
        .with_minimum_segment_width(1e-300);
    match integrate_interval(f, p.scalar("a")..p.scalar("b"), config) {
        Ok(r) => Outcome::scalar(r.integral),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

#[test]
fn quad_rs_matches_reference() {
    let results = [Check {
        function: "quad_rs::integrate_interval",
        dataset: "quad",
        expected: &[],
    }
    .run(quad)];
    finish("quad-rs", &results);
}
