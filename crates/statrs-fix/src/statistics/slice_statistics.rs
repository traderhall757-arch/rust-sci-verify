//! The ranks of a sample, with infinities and NaN (finding 089).

pub use statrs::statistics::RankTieBreaker;

/// A sample, as `statrs::statistics::Data`.
#[derive(Clone, PartialEq, Debug)]
pub struct Data<D>(D);

#[rustfmt::skip]
impl<D: AsMut<[f64]> + AsRef<[f64]>> Data<D> {
    /// The sample `data`.
    pub fn new(data: D) -> Self {
        Data(data)
    }

    fn len(&self) -> usize {
        self.0.as_ref().len()
    }

    fn iter(&self) -> core::slice::Iter<'_, f64> {
        self.0.as_ref().iter()
    }
}

/// The patched method of `statrs::statistics::OrderStatistics`.
pub trait OrderStatistics<T> {
    /// The rank of each value, 1 for the smallest; NaN for every value if one is NaN.
    fn ranks(&mut self, tie_breaker: RankTieBreaker) -> Vec<T>;
}

#[rustfmt::skip]
impl<D: AsMut<[f64]> + AsRef<[f64]>> OrderStatistics<f64> for Data<D> {
    fn ranks(&mut self, tie_breaker: RankTieBreaker) -> Vec<f64> {
        let n = self.len();
        // A sample with a NaN has no order.
        if self.iter().any(|x| x.is_nan()) {
            return vec![f64::NAN; n];
        }
        let mut ranks: Vec<f64> = vec![0.0; n];
        let mut enumerated: Vec<_> = self.iter().enumerate().collect();
        enumerated.sort_by(|(_, el_a), (_, el_b)| el_a.partial_cmp(el_b).unwrap());
        match tie_breaker {
            RankTieBreaker::First => {
                for (i, idx) in enumerated.into_iter().map(|(idx, _)| idx).enumerate() {
                    ranks[idx] = (i + 1) as f64
                }
                ranks
            }
            _ => {
                let mut prev = 0;
                let mut prev_idx = 0;
                let mut prev_elt = 0.0;
                for (i, (idx, elt)) in enumerated.iter().cloned().enumerate() {
                    if i == 0 {
                        prev_idx = idx;
                        prev_elt = *elt;
                    }
                    if *elt == prev_elt {
                        continue;
                    }
                    if i == prev + 1 {
                        ranks[prev_idx] = i as f64;
                    } else {
                        handle_rank_ties(&mut ranks, &enumerated, prev, i, tie_breaker);
                    }
                    prev = i;
                    prev_idx = idx;
                    prev_elt = *elt;
                }

                handle_rank_ties(&mut ranks, &enumerated, prev, n, tie_breaker);
                ranks
            }
        }
    }
}

#[rustfmt::skip]
fn handle_rank_ties(
    ranks: &mut [f64],
    index: &[(usize, &f64)],
    a: usize,
    b: usize,
    tie_breaker: RankTieBreaker,
) {
    let rank = match tie_breaker {
        // equivalent to (b + a - 1) as f64 / 2.0 + 1.0 but less overflow issues
        RankTieBreaker::Average => b as f64 / 2.0 + a as f64 / 2.0 + 0.5,
        RankTieBreaker::Min => (a + 1) as f64,
        RankTieBreaker::Max => b as f64,
        RankTieBreaker::First => unreachable!(),
    };
    for i in &index[a..b] {
        ranks[i.0] = rank
    }
}
