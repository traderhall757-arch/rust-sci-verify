# 241: statrs kde_pdf and knn_pdf compare the bandwidth with squared distances

- **Crate / version:** statrs 0.19.1 (`density::kde::kde_pdf`, `density::knn::knn_pdf`; feature `kde`)
- **Severity:** high (silently wrong: the density for another bandwidth)
- **Status:** approved (Claude, checklist complete, 2026-12-24). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** every call with a bandwidth other than 1. The crate documents it as "a fixed search radius", but takes the values up to a distance of sqrt(bandwidth): too many below 1, too few above. The result differs whenever a value lies between the two distances. Without a bandwidth
  (the number of neighbours by Orava's formula) nothing is affected.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1 --features kde
use statrs::density::{kde::kde_pdf, knn::knn_pdf};
fn main() {
    // The samples lie at distances 0.05, 0.25, 1.45 and 2.95 from 0.05.
    let samples = vec![[0.0], [0.3], [1.5], [3.0]];
    for radius in [0.1, 2.0, 4.0] {
        println!("{radius}: {:?} {:?}", kde_pdf(&[0.05], &samples, Some(radius)), knn_pdf(&[0.05], &samples, Some(radius)));
    }
}
```

Output:

```text
0.1: Ok(0.6330134382677957) Ok(1.0000000000000018)
2: Ok(0.6330134382677957) Ok(1.0000000000000018)
4: Ok(0.1869130060995583) Ok(0.25862068965517293)
```

## Expected

The kernel of `kde_pdf` is as wide as the distance of the farthest value within the radius; `knn_pdf` is the share of the values within it over the length 2 r.

| Radius | Farthest value within it | `kde_pdf` | mpmath | SciPy `gaussian_kde` with that width | `knn_pdf` | true |
|---|---|---|---|---|---|---|
| 0.1 | 0.05 | 0.6330134382677957 | 1.2098610561932904 | 1.20986106 | 1.0000000000000018 | 2.5 |
| 2 | 1.45 | 0.6330134382677957 | 0.18691300609955828 | 0.18691301 | 1.0000000000000018 | 0.25862068965517241 |
| 4 | 2.95 | 0.1869130060995583 | 0.11795894772920831 | 0.11795895 | 0.25862068965517293 | 0.16949152542372881 |

With 4 the crate gives the right answer for a radius of 2.

## Notes

- Root cause: `src/density/mod.rs:100`, `tree.within(x.as_ref(), bandwidth, &squared_euclidean)`. kdtree's `within` compares the radius with the given distance function, here the square of the distance, so it should get `bandwidth * bandwidth`. The documentation is in the same file,
  line 11: "Both accept an explicit `bandwidth` (a fixed search radius)".
- Checklist step 2 (part 109): `_mp_gaussian_kde` and `_mp_gaussian_kde_2d` (findings 239 and 240). `kde_pdf` is a different estimator from SciPy's, whose kernel is equally wide everywhere, and the two agree only where a value of the sample lies exactly at the
  bandwidth's distance from the place. Three points of `gaussian_kde` and two of `gaussian_kde_2d` are of that kind; it is wrong at those with h = 2, and right at h = 0.5, where no value lies between 0.5 and sqrt(0.5), and at 1. Lists `KDE` and `KDE_2D` in `crates/check-statrs/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; numpy `default_rng(10910)`): 400 normal samples of 5 to 59 values, a bandwidth from 0.05 to 4 and a place between -2 and 2. The crate agrees with the exact density for the squared radius at all 400, within 1e-12, and
  with the documented one at 71; the worst is 2.8 times the true density.
- Part 63 passed `kde_pdf` because its cases were compared with the formula as the crate computes it. `knn_pdf` has no row in the gap map; it is named here because the line is the same.
- Gap-map row `scipy.stats.gaussian_kde` (statrs is its matched crate, a partial match).
- No patch is written here; the held statrs patch (`fixes/statrs/`) does not cover this file. Nothing was sent to the crate's authors.

## Fix

Part 128 (2026-12-26), part 16 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The tree gets the square of the bandwidth, with the sign of the bandwidth, so that a negative one still finds nothing. No signature changes.

- **On the data:** the points of `gaussian_kde` and `gaussian_kde_2d` with h = 2 pass (worst 3.9e-16), and so do all 51 of the new dataset `knn_density` (part 128: `knn_pdf` in 1, 2 and 3 dimensions), 35 of which statrs 0.19.1 gets wrong. Their list is `KNN` in `crates/check-statrs/src/expected.rs`.
- **Off the grid** (scratch scan, not committed, rule 6; seed 12810): 1,000 samples of 5 to 60 values with a bandwidth from 0.05 to 4. Neither function fails; statrs 0.19.1 is wrong at 855.
- **What users notice:** other densities for every bandwidth but 1. Code that passed the square of its radius to work around the fault has to pass the radius.
- **Speed:** the same.
