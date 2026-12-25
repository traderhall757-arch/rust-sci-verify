use apodize::{blackman_iter, cosine_iter, hamming_iter, hanning_iter, triangular_at};
use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};

use crate::expected;

/// The windows of `get_window` that the crate can form, by the dataset's code.
#[derive(Clone, Copy, PartialEq)]
enum Window {
    Bartlett = 1,
    Blackman = 2,
    BlackmanHarris = 3,
    Hamming = 10,
    Hann = 11,
    Nuttall = 14,
    Triang = 16,
}

const WINDOWS: [Window; 7] = [
    Window::Bartlett,
    Window::Blackman,
    Window::BlackmanHarris,
    Window::Hamming,
    Window::Hann,
    Window::Nuttall,
    Window::Triang,
];

fn window(p: &Point) -> Option<Window> {
    let code = p.scalar("window");
    WINDOWS
        .into_iter()
        .find(|w| (f64::from(*w as u8) - code).abs() < 0.5)
}

/// The points of the windows named.
fn points(names: &str, windows: &[Window]) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "get_window").expect("get_window");
    data.points
        .retain(|p| window(p).is_some_and(|w| windows.contains(&w)));
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of {names}, {} of the get_window grid. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The length of the symmetric window to form and the number of its samples to keep: a periodic
/// window is the symmetric one of length M + 1 without its last sample.
#[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn lengths(p: &Point) -> (usize, usize) {
    let m = p.scalar("m") as usize; // a small whole number (checked by the generator)
    (m + usize::from(p.scalar("periodic") > 0.5), m)
}

/// A cosine window. Hann, Hamming and Blackman-Harris (`blackman_iter`) are the crate's own;
/// the others take SciPy's coefficients.
fn cosine(p: &Point) -> Outcome {
    let (size, keep) = lengths(p);
    let w = match window(p).expect("a window of the crate") {
        Window::Hann => hanning_iter(size),
        Window::Hamming => hamming_iter(size),
        Window::BlackmanHarris => blackman_iter(size),
        Window::Blackman => cosine_iter(0.42, 0.5, 0.08, 0.0, size),
        Window::Nuttall => cosine_iter(0.363_581_9, 0.489_177_5, 0.136_599_5, 0.010_641_1, size),
        Window::Bartlett | Window::Triang => unreachable!("not a cosine window"),
    };
    Outcome::Value(vec![w.take(keep).collect()])
}

/// A triangular window, whose sides reach 0 a distance l / 2 from the middle: l = L - 1 for
/// Bartlett's, and L (even L) or L + 1 (odd L) for `triang`, L the length.
fn triangular(p: &Point) -> Outcome {
    let (size, keep) = lengths(p);
    let l = if window(p) == Some(Window::Bartlett) {
        size - 1
    } else {
        size + size % 2
    };
    Outcome::Value(vec![(0..keep).map(|i| triangular_at(l, size, i)).collect()])
}

#[test]
fn apodize_matches_reference() {
    use Window::{Bartlett, Blackman, BlackmanHarris, Hamming, Hann, Nuttall, Triang};
    let results = [
        Check {
            function: "apodize::cosine_iter, hanning_iter, hamming_iter, blackman_iter",
            dataset: "get_window",
            expected: &[Expected {
                finding: "277-apodize-length-one",
                points: expected::COSINE,
            }],
        }
        .run_on(
            points(
                "hann, hamming, blackman, blackmanharris and nuttall",
                &[Hann, Hamming, Blackman, BlackmanHarris, Nuttall],
            ),
            cosine,
        ),
        Check {
            function: "apodize::triangular_at",
            dataset: "get_window",
            expected: &[Expected {
                finding: "277-apodize-length-one",
                points: expected::TRIANGULAR,
            }],
        }
        .run_on(
            points("bartlett and triang", &[Bartlett, Triang]),
            triangular,
        ),
    ];
    finish("apodize", &results);
}
