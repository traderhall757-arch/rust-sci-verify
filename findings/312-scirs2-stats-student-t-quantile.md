# 312: scirs2-stats Student's t quantiles stop near 1e8, panic for tiny probabilities and can run without end

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::StudentT::ppf` and `isf`; without default features)
- **Severity:** high (silently wrong: 8.9e7 instead of 3.2e9; an endless loop)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) Quantiles beyond about 1e8 sqrt(df), so tail probabilities below about 1e-8 to the power df: 1e-9 for one degree of freedom. (2) Quantiles of ordinary size lose digits: about 1e-16 / p of them for p beyond 1/2, and up
  to 1e-10 in the tails. (3) A tail probability of 1e-300 and less: a panic. (4) Large df (1e8 on the grid) with a tail of about 1e-14: the call never returns.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::StudentT;
use scirs2_stats::traits::ContinuousDistribution;
fn main() {
    let t = |df| StudentT::new(df, 0.0, 1.0).unwrap();
    for (df, p) in [(1.0, 1e-3), (1.0, 1e-10), (0.5, 1e-5), (3.0, 1e-20), (30.0, 1e-15)] {
        println!("df {df}: ppf({p:?}) = {:?}, isf({p:?}) = {:?}", ContinuousDistribution::ppf(&t(df), p), t(df).isf(p));
    }
    println!("df 3, ppf(1e-300):");
    println!("{:?}", std::panic::catch_unwind(|| ContinuousDistribution::ppf(&t(3.0), 1e-300)).is_ok());
    println!("df 1e8, ppf(0.99999999999999):");
    println!("{:?}", ContinuousDistribution::ppf(&t(1e8), 0.999_999_999_999_99));
}
```

Output (stopped after 60 s):

```text
df 1: ppf(0.001) = Ok(-318.30883898555055), isf(0.001) = Ok(318.30883898555055)
df 1: ppf(1e-10) = Ok(-88563319.23203078), isf(1e-10) = Ok(88563319.23203078)
df 0.5: ppf(1e-5) = Ok(-50375718.0274357), isf(1e-5) = Ok(50375718.0274357)
df 3: ppf(1e-20) = Ok(-4795275.720188615), isf(1e-20) = Ok(4795275.720188615)
df 30: ppf(1e-15) = Ok(-14.925858475139089), isf(1e-15) = Ok(14.925858475139089)
df 3, ppf(1e-300):
thread 'main' panicked at statrs-0.19.1/src/function/beta.rs:131:31:
called `Result::unwrap()` on an `Err` value: XOutOfRange
false
df 1e8, ppf(0.99999999999999):
```

## Expected

| df | p | Crate, ppf(p) | mpmath (true value) | SciPy |
|---|---|---|---|---|
| 1 | 1e-3 | -318.30883898555055 | -318.30883898555044 | -318.30883898555044 |
| 1 | 1e-10 | -88563319.23203078 | -3183098861.837907 | -3183098861.8379064 |
| 0.5 | 1e-5 | -50375718.0274357 | -1028491156.3163399 | -1028491156.3163396 |
| 3 | 1e-20 | -4795275.720188615 | -4795275.720468973 | -4795275.720468973 |
| 3 | 1e-300 | panic | -1.033110836044653e100 | infinity (also wrong) |
| 1e8 | 0.99999999999999 | no result | 7.650732043846265 | 7.650732043846266 |

`isf(p)` is -`ppf(p)` in every line.

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). t^2 = df (1 - z) / z with the quantile z of the beta distribution for df / 2 and 1 / 2, by the quantile function of the fourth
patch, which keeps the logarithm of the odds; its square root is taken before the multiplication, so that nothing overflows. Infinitely many degrees of freedom give the normal quantile. Fixed in full: all 513 points of `t_ppf` and 475 of `t_isf` pass
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 5.1e-14 (tolerance 2e-13).

Off-grid (scratch scan, seeds 13111 to 13114): 240 random inputs for each of the two, 0.1 to 1e6 degrees of freedom, half of the probabilities down to 1e-20. The release is wrong at 64 and 63, the fix at none (worst 2.6e-14).

## Notes

- Root cause: `src/distributions/student_t.rs` calls `inv_beta_reg` of statrs 0.19.1. That function works to an absolute accuracy, so a small z comes out as about 1e-16; it unwraps an error for tiny probabilities, and its loop has no limit
  (for statrs itself: findings [011](011-statrs-students-t-inverse-cdf.md) and [020](020-statrs-beta-inverse-cdf.md)).
- Checklist step 2: the routes `_mp_t_ppf` and `_mp_t_isf` in `reference/rsv_reference/functions.py` were there and tested before.
- Lists `STUDENT_T_PPF` (219 of 513 points) and `STUDENT_T_ISF` (246 of 475) in `crates/check-scirs2-stats/src/expected.rs`; both checks have a time limit of 5 s for a point.
- Nothing was sent to the crate's authors.
