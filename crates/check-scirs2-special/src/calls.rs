//! The calls of the functions that `fixes/scirs2-special/` changes, for a crate of the release's
//! interface: the release itself, and `scirs2_special_fix` with the patch.

use harness::{Outcome, Point};
use num_complex::Complex64;

/// A result as an outcome: the value, or the error's message.
pub(crate) fn outcome<E: ToString>(r: Result<f64, E>) -> Outcome {
    match r {
        Ok(y) => Outcome::scalar(y),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The argument z = x + iy of a complex function.
pub(crate) fn argument(p: &Point) -> Complex64 {
    Complex64::new(p.scalar("x"), p.scalar("y"))
}

/// One complex result, judged by its modulus.
pub(crate) fn complex(w: Complex64) -> Outcome {
    Outcome::Value(vec![vec![w.re, w.im]])
}

/// The stopping tolerance that `lambert_w`'s documentation calls its default,
/// SciPy's too.
pub(crate) const LAMBERT_W_TOL: f64 = 1e-8;

/// The dataset's branch k = -1, 0 or 1.
fn branch(p: &Point) -> i32 {
    let k = p.scalar("k");
    let found = [-1, 0, 1]
        .into_iter()
        .find(|b| f64::from(*b).to_bits() == k.to_bits());
    found.expect("a branch -1, 0 or 1")
}

/// A module `$name` with the calls to the crate `$target`.
macro_rules! calls {
    ($name:ident, $target:ident) => {
        pub(crate) mod $name {
            use harness::{Outcome, Point};

            use super::{LAMBERT_W_TOL, argument, branch, complex, outcome};

            pub(crate) fn fresnel_s(p: &Point) -> Outcome {
                outcome($target::fresnels(p.scalar("x")))
            }

            pub(crate) fn fresnel_c(p: &Point) -> Outcome {
                outcome($target::fresnelc(p.scalar("x")))
            }

            pub(crate) fn beta(p: &Point) -> Outcome {
                Outcome::scalar($target::beta(p.scalar("a"), p.scalar("b")))
            }

            pub(crate) fn betaln(p: &Point) -> Outcome {
                Outcome::scalar($target::betaln(p.scalar("a"), p.scalar("b")))
            }

            pub(crate) fn hyp2f1(p: &Point) -> Outcome {
                let (a, b, c) = (p.scalar("a"), p.scalar("b"), p.scalar("c"));
                outcome($target::hyp2f1(a, b, c, p.scalar("z")))
            }

            pub(crate) fn expit(p: &Point) -> Outcome {
                Outcome::scalar($target::expit(p.scalar("x")))
            }

            pub(crate) fn logit(p: &Point) -> Outcome {
                outcome($target::logit(p.scalar("p")))
            }

            /// The transformation of every value, or the first error.
            pub(crate) fn boxcox(p: &Point) -> Outcome {
                let t = |y: &f64| $target::boxcox(*y, p.scalar("lmbda"));
                match p.inputs["y"].iter().map(t).collect() {
                    Ok(t) => Outcome::Value(vec![t]),
                    Err(e) => Outcome::Error(e.to_string()),
                }
            }

            pub(crate) fn inv_boxcox(p: &Point) -> Outcome {
                outcome($target::inv_boxcox(p.scalar("y"), p.scalar("lmbda")))
            }

            pub(crate) fn k0(p: &Point) -> Outcome {
                Outcome::scalar($target::k0(p.scalar("x")))
            }

            pub(crate) fn logsumexp(p: &Point) -> Outcome {
                outcome($target::logsumexp(p.inputs["x"].as_slice().into()))
            }

            pub(crate) fn ellipk(p: &Point) -> Outcome {
                Outcome::scalar($target::ellipk(p.scalar("m")))
            }

            /// w(x + iy), each part judged on its own
            pub(crate) fn faddeeva(p: &Point) -> Outcome {
                let w = $target::faddeeva_complex(argument(p));
                Outcome::Value(vec![vec![w.re], vec![w.im]])
            }

            /// w(x + iy) as one complex number
            pub(crate) fn faddeeva_lower(p: &Point) -> Outcome {
                complex($target::faddeeva_complex(argument(p)))
            }

            pub(crate) fn loggamma(p: &Point) -> Outcome {
                complex($target::loggamma_complex(argument(p)))
            }

            /// W_k(x + iy), each part judged on its own
            pub(crate) fn lambert_w(p: &Point) -> Outcome {
                match $target::lambert_w(argument(p), branch(p), LAMBERT_W_TOL) {
                    Ok(w) => Outcome::Value(vec![vec![w.re], vec![w.im]]),
                    Err(e) => Outcome::Error(e.to_string()),
                }
            }

            /// W_k(x + iy) as one complex number
            pub(crate) fn lambert_w_near(p: &Point) -> Outcome {
                match $target::lambert_w(argument(p), branch(p), LAMBERT_W_TOL) {
                    Ok(w) => complex(w),
                    Err(e) => Outcome::Error(e.to_string()),
                }
            }

            pub(crate) fn lambert_w_real(p: &Point) -> Outcome {
                outcome($target::lambert_w_real(p.scalar("x"), LAMBERT_W_TOL))
            }
        }
    };
}

calls!(release, scirs2_special);
calls!(patched, scirs2_special_fix);
