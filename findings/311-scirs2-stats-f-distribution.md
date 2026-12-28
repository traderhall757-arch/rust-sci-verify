# 311: scirs2-stats F distribution: density 0 at 0, wrong small quantiles, a finite quantile of 1 and lost digits

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::F::pdf`, `cdf`, `sf` and `ppf`; without default features)
- **Severity:** high (silently wrong: the quantile of 1e-6 for 0.5 and 5 degrees of freedom is 4.6e-12 instead of 3.1e-24, the density at 0 is 0 instead of infinity or 1)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** `pdf`: x = 0 with at most 2 numerator degrees of freedom; more than about 1,000 degrees of freedom (relative error about 1e-16 times their number). `cdf` and `sf`: many degrees of freedom, and x next to 0 or
  far out with few on the other side (up to 7% off). `ppf`: nearly every p but for 0 (relative error 1e-12 / p and more), all of it for quantiles below about 1e-12; p = 1, where the quantile is infinite (rule 4).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::F;
fn main() {
    let f = |a, b| F::new(a, b, 0.0, 1.0).unwrap();
    println!("pdf(0), 1 and 5: {:?}; 2 and 5: {:?}", f(1.0, 5.0).pdf(0.0), f(2.0, 5.0).pdf(0.0));
    println!("pdf(1), 1e6 and 1e6: {:?}", f(1e6, 1e6).pdf(1.0));
    println!("cdf(1e15), 1e5 and 0.5: {:?}", f(1e5, 0.5).cdf(1e15));
    println!("sf(1e-15), 0.5 and 1e5: {:?}", f(0.5, 1e5).sf(1e-15));
    println!("sf(1.01), 1e6 and 1e6: {:?}", f(1e6, 1e6).sf(1.01));
    for p in [0.0, 1e-6, 0.05, 0.5, 0.95, 1.0] {
        println!("ppf({p}): 5 and 2: {:?}; 0.5 and 5: {:?}", f(5.0, 2.0).ppf(p).unwrap(), f(0.5, 5.0).ppf(p).unwrap());
    }
}
```

Output:

```text
pdf(0), 1 and 5: 0.0; 2 and 5: 0.0
pdf(1), 1e6 and 1e6: 199.47108999437006
cdf(1e15), 1e5 and 0.5: 1.0
sf(1e-15), 0.5 and 1e5: 1.0
sf(1.01), 1e6 and 1e6: 3.2597907348846975e-7
ppf(0): 5 and 2: 0.0; 0.5 and 5: 0.0
ppf(0.000001): 5 and 2: 0.001598793896602257; 0.5 and 5: 4.5574735088667085e-12
ppf(0.05): 5 and 2: 0.172826937585709; 0.5 and 5: 1.9686956534652715e-5
ppf(0.5): 5 and 2: 1.251925184054085; 0.5 and 5: 0.20584446190114428
ppf(0.95): 5 and 2: 19.29640965227368; 0.5 and 5: 7.511780798480095
ppf(1): 5 and 2: 1000000000000000.0; 0.5 and 5: 1e16
```

## Expected

| Call | Degrees of freedom | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|
| pdf(0) | 1 and 5 | 0 | infinity (x^(-1/2)) | infinity |
| pdf(0) | 2 and 5 | 0 | 1 | 1 |
| pdf(1) | 1e6 and 1e6 | 199.47108999437006 | 199.47109033293754 | 199.47108999437006 (also wrong) |
| cdf(1e15) | 1e5 and 0.5 | 1 | 0.999861272326166 | 0.999861272326166 |
| sf(1.01) | 1e6 and 1e6 | 3.2597907348846975e-7 | 3.2597907372698105e-7 | 3.259790737268764e-7 |
| ppf(1e-6) | 0.5 and 5 | 4.5574735088667085e-12 | 3.1498995440105592e-24 | 3.1498995440105567e-24 |
| ppf(0.05) | 0.5 and 5 | 1.9686956534652715e-5 | 1.968695741653697e-5 | 1.9686957416536945e-5 |
| ppf(1e-6) | 5 and 2 | 0.001598793896602257 | 0.0015987935941546687 | 0.001598793594154668 |
| ppf(0.95) | 5 and 2 | 19.29640965227368 | 19.296409652017232 | 19.296409652017235 |
| ppf(1) | 5 and 2 | 1e15 | infinity | infinity |

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). `F` uses the incomplete beta function of the fourth patch
([finding 310](310-scirs2-stats-beta-cdf.md)): z = d1 x / (d1 x + d2) and 1 - z are formed apart from each other, and the rounding error of z is corrected to first order. Close to 0 and far out, where z or 1 - z has left the doubles, the values
follow from those at a point 2^200 times larger or smaller. The quantile is that of the beta distribution, kept with the logarithm of its odds. The quantile of 1 is infinite. Fixed in full: all 7,773 points of `f_pdf`, `f_cdf`, `f_sf` and `f_ppf` pass
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 1.4e-13 (tolerance 2e-13; 1e-12 for `cdf` and `sf`).

Two unit tests of the crate expected the wrong values: `test_f_pdf` (0 at 0 for 2 and 10 degrees of freedom) and `test_f_ppf_edge_cases` (a finite quantile of 1). The patch corrects them.

Off-grid (scratch scan, seeds 13111 to 13114): 240 random inputs for each function, 0.1 to 1e6 degrees of freedom. The release is wrong at 49 (`pdf`), 32 (`cdf`), 31 (`sf`) and 237 (`ppf`), the fix at none (worst 1e-14).

## Notes

- Root cause: `src/distributions/f.rs`. `pdf` returns 0 for x <= 0 and adds up logarithms of the size of the degrees of freedom. `cdf` and `sf` use a private incomplete beta function without the smaller of the two tails. `ppf` halves an interval for z
  from 1e-15 to 1 - 1e-15 until it is 1e-12 wide, so z has an absolute accuracy of 1e-12 at best. For p = 1 it returns 1e15 max(1, d2 / d1) on purpose ("a large-but-finite sentinel").
- Checklist step 2: the routes `_mp_f_pdf`, `_mp_f_cdf`, `_mp_f_sf` and `_mp_f_ppf` in `reference/rsv_reference/functions.py` were there and tested before.
- Lists `F_PDF` (514 of 2,155 points), `F_CDF` (211 of 1,999), `F_SF` (222 of 1,999) and `F_PPF` (1,509 of 1,620) in `crates/check-scirs2-stats/src/expected.rs`.
- Nothing was sent to the crate's authors.
