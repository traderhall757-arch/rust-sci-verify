# 334: anofox-statistics t_test_one_sample and the paired t_test are wrong for data far from 0, of extreme size or without spread

- **Crate / version:** anofox-statistics 0.10.1 (`t_test_one_sample`, `t_test` with `TTestKind::Paired`)
- **Severity:** high (silent: a relative error in p of up to 2.8e-5 at 1e8 and 1.3% at 1e10 times the spread, no digit right from 1e12 on); medium by size alone (p = 1 or 0 needs values beyond 1e153 or below 1e-155)
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** `t_test_one_sample`: samples far from 0 compared with their spread, spreads above about 1e153 (t = 0, p = 1) or below about 1e-155 (t wrong, then infinite with p = 0), and constant samples against
  another value (p about 1e-33 instead of 0). Paired: the same for the differences; an offset that both samples share matters only where x - y is rounded.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{Alternative, TTestKind, t_test, t_test_one_sample};
fn main() {
    // t does not change when x and mu are multiplied by a constant or moved together.
    let x = [0.125, 0.5, 0.25, 0.875, 0.375];
    for (s, a) in [(1.0, 0.0), (1.0, 1e8), (1.0, 1e12), (1e-200, 0.0), (1e200, 0.0)] {
        let (x, mu) = (x.map(|v| v * s + a), 0.75 * s + a);
        let r = t_test_one_sample(&x, Alternative::TwoSided, mu, None).unwrap();
        println!("times {s:e} plus {a:e}: t = {:?}, p = {:?}", r.statistic, r.p_value);
    }
    let (x, y) = (x.map(|v| v * 1e200), [0.75e200; 5]);
    let r = t_test(&x, &y, TTestKind::Paired, Alternative::TwoSided, 0.0, None).unwrap();
    println!("paired, times 1e200: t = {:?}, p = {:?}", r.statistic, r.p_value);
    // No spread: t is infinite and p is 0.
    let r = t_test_one_sample(&[0.1; 3], Alternative::TwoSided, 0.3, None).unwrap();
    println!("0.1 three times against 0.3: t = {:?}, p = {:?}", r.statistic, r.p_value);
}
```

Output:

```text
times 1e0 plus 0e0: t = -2.525343242128887, p = 0.06498591034212087
times 1e0 plus 1e8: t = -2.5253432652861463, p = 0.06498590874005142
times 1e0 plus 1e12: t = -2.5249637881550715, p = 0.06501216785334701
times 1e-200 plus 0e0: t = -inf, p = 0.0
times 1e200 plus 0e0: t = -0.0, p = 1.0
paired, times 1e200: t = -0.0, p = 1.0
0.1 three times against 0.3: t = -2.0380965352082468e16, p = 2.40741243048403e-33
```

## Expected

| Sample and mu | Crate (t, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| plus 0 | -2.525343242128887, 0.06498591034212087 | -2.525343242128887, 0.06498591034212066 | the same to 15 digits |
| plus 1e8 | -2.5253432652861463, 0.06498590874005142 | -2.525343242128887, 0.06498591034212066 | -2.5253432652861463, 0.06498590874005121 (also wrong) |
| plus 1e12 | -2.5249637881550715, 0.06501216785334701 | -2.525343242128887, 0.06498591034212066 | -2.5249637881550715, 0.06501216785334693 (also wrong) |
| times 1e-200 | -inf, 0 | -2.525343242128887, 0.06498591034212065 | -inf, 0 (also wrong) |
| times 1e200 | -0, 1 | -2.5253432421288866, 0.06498591034212067 | -0, 1 (also wrong) |
| 0.1 three times against 0.3 | -2.04e16, 2.4e-33 | -infinity, 0 | -2.04e16, 2.4e-33 (also wrong) |

The samples' doubles are exact at every offset, so t is the same. The second route is the plain double evaluation of the dataset's tests, which
subtracts a value of the sample first, after a division by a power of two, and is right at every size and offset.

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The sums of the samples are formed in twice the working precision (T. J. Dekker, Numer. Math. 18 (1971), 224-242), relative to the first value and in units of a power of two next to the largest distance from it (`src/utils/centered.rs`). The paired test does not round the differences (two-sum). All points of `ttest_1samp`, `ttest_1samp_wide` and `ttest_1samp_constant` pass for both tests ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 6.9e-14 and 2.4e-15).

Off the grid: on the scans below the fix is right at every sample (worst 1.0e-14); more in [finding 105](105-anofox-statistics-t-test.md). A one-sample test of 1,000 values takes 15 instead of 4.7 microseconds, a paired one 16 instead of 5.0.

## Notes

- The one-sample side of findings [183](183-anofox-statistics-t-test-size.md) and [185](185-anofox-statistics-t-test-offset.md), which hold the two-sample tests; met while their fix was written (part 132). `ttest_1samp`, on which the
  crate passes, holds ordinary sizes and offsets up to 10 only.
- Root cause: `src/utils/math.rs` squares the deviations as they are and takes them from the rounded mean; `src/parametric/ttest.rs` (`t_test_one_sample`, `paired_t_test`) subtracts mu from
  the rounded mean, and the paired test rounds the differences too. The mean of equal numbers can differ from them ((0.1 + 0.1 + 0.1) / 3 = 0.10000000000000002), which leaves a
  tiny variance. For a constant sample against its own value see finding [184](184-anofox-statistics-undefined-tests.md).
- Checklist step 2: `_mp_ttest_1samp_wide` in `reference/rsv_reference/functions.py` (t^2 in exact fractions), tested in `reference/tests/test_functions.py` against the textbook formula in
  mpmath at 80 digits and a plain double evaluation that stays inside the tolerance; the constant samples against the limit of samples with less and less spread.
- On `ttest_1samp_wide` all 41 points fail for `t_test_one_sample` (list `ONE_SAMPLE_WIDE`) and 32 for the paired test of the same differences (`PAIRED_WIDE`); on `ttest_1samp_constant` 2 and 1 of the 3 points
  with a value (`ONE_SAMPLE_CONSTANT`, `PAIRED_CONSTANT`), in `crates/check-anofox-statistics/src/expected.rs`. SciPy fails every point of the first too.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 13241, 1,500 normal samples of 5 to 40 values and mu moved by 10^U(0, 15): 1,293 fail; worst error of t or p
  8.6e-11 (offsets up to 1e4), 5.2e-8 (to 1e6), 4.3e-7 (to 1e8), 2.8e-5 (to 1e10), 1.3% (to 1e12), and no digit right above. Seed 13242, 1,500 samples of sizes 10^U(-300, 300): 725 fail, those below 1e-156 and above 3e153.
- Gap-map row `scipy.stats.ttest_1samp`, where this crate is another full match; `scipy.stats.ttest_rel` has no row.
- Nothing was sent to the crate's authors.
