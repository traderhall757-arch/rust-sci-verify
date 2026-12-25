//! The fix in `fixes/windowfunctions/` (`windowfunctions_fix`) on the same data as
//! windowfunctions, and against windowfunctions itself where the fix must not change
//! anything.

use harness::{Check, Outcome, finish};
use windowfunctions as release;
use windowfunctions_fix as fix;

use crate::verify::length;

/// Every point passes. The bound is the verified accuracy documented in
/// `windowfunctions_fix` (worst error 3.8e-16, rounded up); the tolerance is 1e-13.
#[test]
fn windowfunctions_fix_matches_reference() {
    let results = [Check {
        function: "windowfunctions_fix::window",
        dataset: "hann",
        expected: &[],
    }
    .run(|p| {
        let (m, symmetric) = length(p);
        let symmetry = if symmetric {
            fix::Symmetry::Symmetric
        } else {
            fix::Symmetry::Periodic
        };
        let values = fix::window(m, fix::WindowFunction::Hann, symmetry);
        Outcome::Value(vec![values.collect()])
    })];
    finish("windowfunctions-fix", &results);
    let worst = results[0]
        .points
        .iter()
        .map(|p| p.error)
        .fold(0.0, f64::max);
    assert!(worst <= 5e-16, "{worst:e}");
}

/// Every window function of the release and of the fix, in the same order.
fn functions() -> Vec<(release::WindowFunction, fix::WindowFunction)> {
    macro_rules! both {
        ($($name:ident),*) => {
            vec![$((release::WindowFunction::$name, fix::WindowFunction::$name)),*]
        };
    }
    let mut all = both![
        Blackman,
        BlackmanHarris,
        Hamming,
        Hann,
        Nuttall,
        BlackmanNuttall,
        FlatTop,
        Bartlett,
        Triangular,
        Rectangular
    ];
    for beta in [0.0, 4.5, 30.0] {
        all.push((
            release::WindowFunction::Kaiser { beta },
            fix::WindowFunction::Kaiser { beta },
        ));
    }
    all
}

/// Every window but the symmetric ones of length 0 and 1 is the release's, bit for bit, as
/// `f64` and as `f32`, and so is what the iterator says of its length.
#[test]
fn other_windows_are_those_of_the_release() {
    for (old, new) in functions() {
        for m in 0..=65 {
            let periodic = (release::Symmetry::Periodic, fix::Symmetry::Periodic);
            let symmetric = (release::Symmetry::Symmetric, fix::Symmetry::Symmetric);
            let pairs = if m < 2 {
                vec![periodic]
            } else {
                vec![periodic, symmetric]
            };
            for (s, t) in pairs {
                let (a, b) = (
                    release::window::<f64>(m, old, s),
                    fix::window::<f64>(m, new, t),
                );
                assert_eq!(a.size_hint(), b.size_hint());
                let bits = |v: f64| v.to_bits();
                assert_eq!(
                    a.map(bits).collect::<Vec<_>>(),
                    b.map(bits).collect::<Vec<_>>(),
                    "{new:?} {m}"
                );
                let (a, b) = (
                    release::window::<f32>(m, old, s),
                    fix::window::<f32>(m, new, t),
                );
                let bits = |v: f32| v.to_bits();
                assert_eq!(
                    a.map(bits).collect::<Vec<_>>(),
                    b.map(bits).collect::<Vec<_>>(),
                    "{new:?} {m}"
                );
            }
        }
    }
}

/// The symmetric windows of length 0 and 1, for every window function: [] and [1], as in
/// `scipy.signal.windows`. The release has NaN for length 1 but for its triangular and
/// rectangular windows. `size_hint` counts what is left.
#[test]
fn short_windows_are_those_of_scipy() {
    let (mut wrong, symmetric) = (0, fix::Symmetry::Symmetric);
    for (old, new) in functions() {
        assert_eq!(fix::window::<f64>(0, new, symmetric).next(), None);
        let mut one = fix::window::<f64>(1, new, symmetric);
        assert_eq!(one.size_hint(), (1, Some(1)));
        assert_eq!(one.next(), Some(1.0));
        assert_eq!(one.size_hint(), (0, Some(0)));
        assert_eq!(one.next(), None);
        let release: Vec<f64> = release::window(1, old, release::Symmetry::Symmetric).collect();
        wrong += usize::from(release[0].is_nan());
    }
    assert_eq!(wrong, functions().len() - 2);
}

/// `len` counts the values that are left, as `ExactSizeIterator` promises. The release gives
/// the length of the whole window after every step.
#[test]
fn len_counts_what_is_left() {
    for (old, new) in functions() {
        let mut release = release::window::<f64>(5, old, release::Symmetry::Periodic);
        let mut fix = fix::window::<f64>(5, new, fix::Symmetry::Periodic);
        for left in (0..=5).rev() {
            assert_eq!((release.len(), fix.len()), (5, left));
            assert_eq!(release.next().is_some(), left > 0);
            assert_eq!(fix.next().is_some(), left > 0);
        }
    }
}
