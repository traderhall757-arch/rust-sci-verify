//! Items of find_peaks 0.1.5 with the fix in `fixes/find_peaks/` applied, so the
//! harness can verify them before they are offered upstream. Root causes and
//! evidence: `findings/093-find-peaks-index-sets.md`.
//!
//! The patch changes:
//! - the local maxima: a peak is a run of equal values between two lower ones, so
//!   steps and plateaus at an end of the data are none, and it needs no zero, which was
//!   NaN when the first value was not finite;
//! - [`Peak::middle_position`]: rounds down for an even plateau;
//! - [`PeakFinder::find_peaks`]: filters by distance before prominence, in an order
//!   that does not depend on the sort;
//! - [`PeakFinder::with_min_threshold`] and [`PeakFinder::with_max_threshold`], new:
//!   SciPy's `threshold`, at the middle of a plateau.
//!   [`PeakFinder::with_min_difference`] keeps its meaning, the difference at the edges.
//!
//! **Left out:** the limits that the patch does not change and no reference data
//! exercise (`with_max_height`, `with_max_prominence`, `with_max_difference`,
//! `with_min_plateau_size`, `with_max_distance`); the upstream tests cover them.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from find_peaks 0.1.5
//! (<https://github.com/tungli/find_peaks-rs>, the crates.io source, by tungli) after
//! applying the patch. find_peaks is licensed MIT; its package holds no license text.
//! The patch itself is written here from the definitions in the documentation of
//! `scipy.signal.find_peaks` and `peak_prominences`, and copies no code.
//!
//! **Verified accuracy** (`reports/find-peaks-fix-0.1.0.md`): the positions are exact at
//! every point, and the prominences are the reference's rounded once (one subtraction).
//! Off the grid: finding 093, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`.

use core::ops::Range;
use std::borrow::Cow;

/// A peak that was found.
#[derive(Debug, PartialEq, Clone)]
#[allow(missing_docs)]
#[rustfmt::skip]
pub struct Peak<T> {
    /// range indices the peak spans
    pub position: Range<usize>,
    /// absolute value of difference to the nearest neighbour to the left
    pub left_diff: T,
    /// absolute value of difference to the nearest neighbour to the right
    pub right_diff: T,
    pub height: Option<T>,
    pub prominence: Option<T>,
}

#[rustfmt::skip]
impl<T> Peak<T> {
    fn new(position: Range<usize>, left_diff: T, right_diff: T) -> Self {
        Self {
            position,
            left_diff,
            right_diff,
            height: None,
            prominence: None,
        }
    }
    fn add_height(&mut self, h: T) {
        self.height = Some(h);
    }
    fn add_prominence(&mut self, p: T) {
        self.prominence = Some(p);
    }

    /// The middle index of the peak, rounded down for an even plateau
    /// (the position that `scipy.signal.find_peaks` gives).
    pub fn middle_position(&self) -> usize {
        // `position.end` is one past the last index of the peak
        (self.position.start + self.position.end - 1) / 2
    }
}

#[derive(Debug, Clone)]
#[rustfmt::skip]
struct Limits<T> {
    pub lower: Option<T>,
    pub upper: Option<T>,
}

/// As upstream, where the methods are `pub` in this private type (so they are not in the
/// list of compared items: `scripts/check_api_tests.py` takes every `pub fn` for an API).
impl<T> Limits<T>
where
    T: PartialOrd,
{
    fn empty() -> Self {
        Self {
            lower: None,
            upper: None,
        }
    }

    fn is_empty(&self) -> bool {
        self.lower.is_none() && self.upper.is_none()
    }

    fn is_inside(&self, v: &T) -> bool {
        (self.lower.is_none() || v.ge(self.lower.as_ref().unwrap()))
            && (self.upper.is_none() || v.le(self.upper.as_ref().unwrap()))
    }
}

/// The data and the limits of a search for peaks.
#[derive(Clone)]
#[rustfmt::skip]
pub struct PeakFinder<'a, T, S>
where
    [S]: ToOwned,
{
    y_data: &'a [T],
    x_data: Cow<'a, [S]>,
    height: Limits<T>,
    prominence: Limits<T>,
    difference: Limits<T>,
    threshold: Limits<T>,
    plateau_size: Limits<usize>,
    distance: Limits<S>,
}

#[rustfmt::skip]
impl<'a, T> PeakFinder<'a, T, usize>
where
    T: Clone + std::ops::Sub<Output = T> + PartialOrd,
{
    /// A search in `y_data` without limits; distances count samples.
    pub fn new(y_data: &'a [T]) -> Self {
        let x: Vec<usize> = (0..y_data.len()).collect();
        Self {
            y_data,
            x_data: Cow::from(x),
            height: Limits::empty(),
            prominence: Limits::empty(),
            difference: Limits::empty(),
            threshold: Limits::empty(),
            plateau_size: Limits::empty(),
            distance: Limits::empty(),
        }
    }
}

#[rustfmt::skip]
impl<'a, T, S> PeakFinder<'a, T, S>
where
    T: Clone + std::ops::Sub<Output = T> + PartialOrd,
    S: Clone + std::ops::Sub<Output = S> + PartialOrd,
    [S]: ToOwned,
{
    /// A search in `y_data` without limits; distances are differences of `x_data`.
    pub fn new_with_x(y_data: &'a [T], x_data: &'a [S]) -> Self {
        Self {
            y_data,
            x_data: Cow::from(x_data),
            height: Limits::empty(),
            prominence: Limits::empty(),
            difference: Limits::empty(),
            threshold: Limits::empty(),
            plateau_size: Limits::empty(),
            distance: Limits::empty(),
        }
    }

    /// The local maxima: runs of equal values between two lower neighbours.
    fn get_local_maxima<'b>(&'b self) -> impl Iterator<Item = Peak<T>> + 'b {
        let y = self.y_data;
        let mut start = 0;

        (1..y.len()).filter_map(move |i| {
            if y[i] == y[start] {
                return None;
            }

            let run = start..i;
            start = i;

            let top = &y[run.start];
            if run.start > 0 && &y[run.start - 1] < top && &y[i] < top {
                let left_diff = top.clone() - y[run.start - 1].clone();
                let right_diff = top.clone() - y[i].clone();
                Some(Peak::new(run, left_diff, right_diff))
            } else {
                None
            }
        })
    }

    /// The limits of the difference between a peak and the values next to it.
    fn filter_difference<'b, I>(&'b self, peaks: I) -> impl Iterator<Item = Peak<T>> + 'b
    where
        I: Iterator<Item = Peak<T>> + 'b,
    {
        let limit = &self.difference;

        peaks.filter(move |p| limit.is_inside(&p.left_diff) && limit.is_inside(&p.right_diff))
    }

    /// The limits of the difference between a peak's middle point and its two neighbours.
    fn filter_threshold<'b, I>(&'b self, peaks: I) -> impl Iterator<Item = Peak<T>> + 'b
    where
        I: Iterator<Item = Peak<T>> + 'b,
    {
        let limit = &self.threshold;
        let empty = limit.is_empty();

        peaks.filter(move |p| {
            // do nothing if there are no limits
            empty || {
                let i = p.middle_position();
                [i - 1, i + 1]
                    .iter()
                    .all(|&j| limit.is_inside(&(self.y_data[i].clone() - self.y_data[j].clone())))
            }
        })
    }

    fn filter_plateau<'b, I>(&'b self, peaks: I) -> impl Iterator<Item = Peak<T>> + 'b
    where
        I: Iterator<Item = Peak<T>> + 'b,
    {
        let limit = &self.plateau_size;
        let empty = limit.is_empty();

        peaks.filter_map(move |p| {
            if empty {
                // do nothing
                Some(p)
            } else {
                if limit.is_inside(&p.position.len()) {
                    Some(p)
                } else {
                    None
                }
            }
        })
    }

    fn filter_height<'b, I>(&'b self, peaks: I) -> impl Iterator<Item = Peak<T>> + 'b
    where
        I: Iterator<Item = Peak<T>> + 'b,
    {
        let limit = &self.height;
        let empty = limit.is_empty();

        peaks.filter_map(move |mut p| {
            if empty {
                // do nothing
                Some(p)
            } else {
                let y = self.y_data[p.position.start].clone();

                if limit.is_inside(&y) {
                    p.add_height(y);
                    Some(p)
                } else {
                    None
                }
            }
        })
    }

    fn filter_prominence<'b, I>(&'b self, peaks: I) -> impl Iterator<Item = Peak<T>> + 'b
    where
        I: Iterator<Item = Peak<T>> + 'b,
    {
        let limit = &self.prominence;
        let empty = limit.is_empty();

        peaks.filter_map(move |mut p| {
            if empty {
                // do nothing
                Some(p)
            } else {
                let prom = self.calc_prominence(&p);

                if limit.is_inside(&prom) {
                    p.add_prominence(prom);
                    Some(p)
                } else {
                    None
                }
            }
        })
    }

    /// From the highest peak down, each peak removes those too close to it.
    fn filter_distance(&self, mut peaks: Vec<Peak<T>>) -> Vec<Peak<T>> {
        let limit = &self.distance;
        if limit.is_empty() {
            return peaks;
        }

        let x_data = &self.x_data;

        // the highest at the end
        peaks.sort_by(|a, b| self.compare_height(a, b));

        let mut filtered = Vec::with_capacity(peaks.len());

        while let Some(peak) = peaks.pop() {
            let x_i = x_data[peak.middle_position()].clone();

            peaks.retain(|p| {
                let x = x_data[p.middle_position()].clone();

                // done without abs because of trait bounds
                let dist = if x_i > x {
                    x_i.clone() - x
                } else {
                    x - x_i.clone()
                };

                limit.is_inside(&dist)
            });
            filtered.push(peak);
        }

        filtered
    }

    fn compare_height(&self, a: &Peak<T>, b: &Peak<T>) -> std::cmp::Ordering {
        self.y_data[a.position.start]
            .partial_cmp(&self.y_data[b.position.start])
            .unwrap_or(std::cmp::Ordering::Equal)
    }

    fn calc_prominence(&self, p: &Peak<T>) -> T {
        let height = &self.y_data[p.position.start];
        let lower = |low: &'a T, y: &'a T| if y < low { y } else { low };

        // the lowest value on each side, up to a value that is higher than the peak
        let left_valley_y = self.y_data[..p.position.start]
            .iter()
            .rev()
            .take_while(|&y| y <= height)
            .fold(height, lower);
        let right_valley_y = self.y_data[p.position.end..]
            .iter()
            .take_while(|&y| y <= height)
            .fold(height, lower);

        let base = if left_valley_y < right_valley_y {
            right_valley_y
        } else {
            left_valley_y
        };
        height.clone() - base.clone()
    }

    /// The peaks inside every limit, the highest first (`scipy.signal.find_peaks`, which
    /// gives them from left to right). `prominence` is set only if it has a limit.
    pub fn find_peaks(&self) -> Vec<Peak<T>> {
        // there can be no peaks with less than 3 data points
        if [0, 1, 2].contains(&self.y_data.len()) {
            return Vec::new();
        }

        let peaks = self.filter_plateau(self.get_local_maxima());
        let peaks = self.filter_height(self.filter_difference(peaks));
        let peaks: Vec<Peak<T>> = self.filter_threshold(peaks).collect();

        // The distance comes before the prominence, so a peak that is not prominent enough still
        // removes the lower ones next to it.
        let peaks = self.filter_distance(peaks);
        let mut peaks: Vec<Peak<T>> = self.filter_prominence(peaks.into_iter()).collect();

        for p in &mut peaks {
            let y = self.y_data[p.position.start].clone();
            p.add_height(y);
        }
        // the highest first, and from left to right where the height is the same
        peaks.sort_by(|a, b| {
            self.compare_height(b, a)
                .then(a.position.start.cmp(&b.position.start))
        });
        peaks
    }

    /// Sets the lowest height.
    pub fn with_min_height(&mut self, h: T) -> &mut Self {
        self.height.lower = Some(h);
        self
    }

    /// Sets the smallest prominence.
    ///
    /// # Panics
    ///
    /// If it is negative or NaN.
    pub fn with_min_prominence(&mut self, prominence: T) -> &mut Self {
        let zero = prominence.clone() - prominence.clone();
        assert!(zero.le(&prominence), "Prominence must be positive!");

        self.prominence.lower = Some(prominence);
        self
    }

    /// Sets the smallest difference between a peak and the values next to it, at the edges of
    /// a plateau.
    ///
    /// # Panics
    ///
    /// If it is negative or NaN.
    pub fn with_min_difference(&mut self, difference: T) -> &mut Self {
        let zero = difference.clone() - difference.clone();
        assert!(zero.le(&difference), "Difference must be positive!");

        self.difference.lower = Some(difference);
        self
    }

    /// Sets the smallest difference between a peak's middle point and its two neighbours, the
    /// lower `threshold` of `scipy.signal.find_peaks`.
    ///
    /// # Panics
    ///
    /// If it is negative or NaN.
    pub fn with_min_threshold(&mut self, threshold: T) -> &mut Self {
        let zero = threshold.clone() - threshold.clone();
        assert!(zero.le(&threshold), "Threshold must be positive!");

        self.threshold.lower = Some(threshold);
        self
    }

    /// Sets the largest difference between a peak's middle point and its two neighbours, the
    /// upper `threshold` of `scipy.signal.find_peaks`.
    ///
    /// # Panics
    ///
    /// If it is negative or NaN.
    pub fn with_max_threshold(&mut self, threshold: T) -> &mut Self {
        let zero = threshold.clone() - threshold.clone();
        assert!(zero.le(&threshold), "Threshold must be positive!");

        self.threshold.upper = Some(threshold);
        self
    }

    /// Sets the largest number of equal values in a peak.
    pub fn with_max_plateau_size(&mut self, size: usize) -> &mut Self {
        self.plateau_size.upper = Some(size);
        self
    }

    /// Sets the smallest distance between the middle points of two peaks.
    ///
    /// # Panics
    ///
    /// If it is negative or NaN.
    pub fn with_min_distance(&mut self, distance: S) -> &mut Self {
        let zero = distance.clone() - distance.clone();
        assert!(zero.le(&distance), "Distance must be positive!");

        self.distance.lower = Some(distance);
        self
    }
}
