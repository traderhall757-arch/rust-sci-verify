//! `ranks` (patch section 15, finding 089) beside the counts that define a rank, off the grid.

use std::cmp::Ordering;

use statrs::statistics::OrderStatistics as _;
use statrs_fix::statistics::{Data, OrderStatistics as _, RankTieBreaker};

/// The rank of `sample[i]` from its definition: how many values are smaller, and how many equal.
#[expect(clippy::cast_precision_loss, reason = "a few hundred values")]
fn rank(sample: &[f64], i: usize, tie_breaker: RankTieBreaker) -> f64 {
    let x = sample[i];
    let below = sample.iter().filter(|&&y| y < x).count() as f64;
    let equals = |values: &[f64]| {
        let equal = |y: &&f64| y.partial_cmp(&&x) == Some(Ordering::Equal);
        values.iter().filter(equal).count() as f64
    };
    let equal = equals(sample);
    match tie_breaker {
        RankTieBreaker::Average => below + f64::midpoint(equal, 1.0),
        RankTieBreaker::Min => below + 1.0,
        RankTieBreaker::Max => below + equal,
        RankTieBreaker::First => below + 1.0 + equals(&sample[..i]),
    }
}

#[test]
fn ranks_are_counts() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    // 200 samples of 1 to 40 values; every other one has infinities among them.
    let mut state = 12714_u32;
    let mut next = |n: u32| {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (state >> 16) % n
    };
    for number in 0..200 {
        let sample: Vec<f64> = (0..=next(40))
            .map(|_| match next(if number % 2 == 0 { 10 } else { 12 }) {
                0 => -0.0,
                1 => 0.0,
                10 => inf,
                11 => -inf,
                _ => f64::from(next(15)) / 4.0 - 2.0,
            })
            .collect();
        for tie_breaker in [
            RankTieBreaker::Average,
            RankTieBreaker::Min,
            RankTieBreaker::Max,
            RankTieBreaker::First,
        ] {
            let got = Data::new(sample.clone()).ranks(tie_breaker);
            let want: Vec<f64> = (0..sample.len())
                .map(|i| rank(&sample, i, tie_breaker))
                .collect();
            assert_eq!(got, want, "{tie_breaker:?} ranks of {sample:?}");
            if number % 2 == 0 {
                // statrs is right for finite samples.
                let up = statrs::statistics::Data::new(sample.clone()).ranks(tie_breaker);
                assert_eq!(got, up, "{tie_breaker:?} ranks of {sample:?}");
            }
            // One NaN, at the start, in the middle or at the end, takes every rank.
            let mut spoiled = sample.clone();
            spoiled.insert(
                next(1 + u32::try_from(sample.len()).expect("40")) as usize,
                nan,
            );
            let got = Data::new(spoiled).ranks(tie_breaker);
            assert_eq!(got.len(), sample.len() + 1);
            assert!(got.iter().all(|r| r.is_nan()), "{got:?}");
        }
    }
    assert!(Data::new([]).ranks(RankTieBreaker::Average).is_empty());
}
