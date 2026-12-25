# 272: kendalls tau_b gives a wrong z for long samples with ties

- **Crate / version:** kendalls 1.0.0 (`tau_b`, `tau_b_with_comparator`)
- **Severity:** high (silently wrong in release builds: z = 5.41 where it is 4.92, so p is 14 times too small; a panic where overflow is checked, as in debug builds)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** samples with ties in both x and y and about 2,300 values or more, where each has two equally common values; from about 1,450 values
  on where nearly all values of each are equal; later where the ties are spread over more values. tau itself is right at every length checked (up to 6,000 values), and so is z for shorter samples and for samples without ties.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add kendalls@=1.0.0
use kendalls::tau_b;

fn main() {
    // Two groups and a yes-or-no answer: 10 of the first 20 say yes and 12 of the second, repeated.
    let x: Vec<i32> = (0..40).map(|i| i / 20).collect();
    let y: Vec<i32> = (0..40).map(|i| if i < 20 { i % 2 } else { i32::from(i >= 28) }).collect();
    for repeats in [10, 50, 60, 100, 200] {
        let (tau, z) = tau_b(&x.repeat(repeats), &y.repeat(repeats)).unwrap();
        println!("n = {}: tau = {tau:?}, z = {z:?}", 40 * repeats);
    }
}
```

Output:

```text
n = 400: tau = 0.1005037815259212, z = 2.0075614636426526
n = 2000: tau = 0.10050378152592121, z = 4.493541942824078
n = 2400: tau = 0.10050378152592121, z = 5.414665079864075
n = 4000: tau = 0.10050378152592121, z = 6.749389206718719
n = 8000: tau = 0.10050378152592121, z = 9.557108112040302
```

## Expected

The p-value is 2 Phi(-|z|). `cargo run` (a debug build) panics from n = 2,400 on: `attempt to multiply with overflow`.

| n | Crate z | mpmath z (true value) | mpmath p | SciPy p `kendalltau(method='asymptotic')` |
|---|---|---|---|---|
| 2,000 | 4.493541942824078 | 4.4935419428240783 | 7.0048216992589929e-6 | 7.0048216992589976e-06 |
| 2,400 | 5.414665079864075 | 4.9226337698759627 | 8.5387158377388131e-7 | 8.538715837738769e-07 |
| 4,000 | 6.749389206718719 | 6.3556226598138592 | 2.0758402789414489e-10 | 2.0758402789414298e-10 |
| 8,000 | 9.557108112040302 | 8.9887696487327896 | 2.5001342099336586e-19 | 2.5001342099336473e-19 |

## Notes

- Root cause: `src/lib.rs:225` multiplies two sums over the groups of equal values, sum t (t - 1) (t - 2) for x and for y, as `isize`.
  With two halves in each sample the product is about n^6 / 16, above 2^63 from n of about 2,300 on. A release build wraps around and takes the wrong number as the last term of the variance of S;
  a debug build panics. The products of `:224` and `:247` overflow later (about 92,000 and 2 million values). Taking the factors to `f64` before they are multiplied would do.
- Checklist step 2: `_mp_kendalltau` and `_kendall_var` in `reference/rsv_reference/functions.py`; `kendalltau_long` is tested in `reference/tests/test_functions.py` against SciPy, against the samples written out in full, and by the bound on its own rounding.
- On `kendalltau_long` (12 points, tolerance 5e-13) 5 fail, all with ties and 2,000 values or more; list `KENDALLTAU_LONG` in `crates/check-kendalls/src/expected.rs`. All 149 tau-b points of `kendalltau` are right (4 of them by convention), worst 3.7e-15.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 12002, 60 samples of 1,000 to 6,000 values on 2 to 5 levels or many: 9 have a wrong z in a release build
  (p off by up to 99.6%), 18 panic in a debug build, and tau is right in all. Seed 12001, 1,500 samples of 3 to 60 values: none is wrong (worst 1.8e-14).
- Gap-map row `scipy.stats.kendalltau`, where kendalls is right for ties up to about 1,400 values. No patch is written here; nothing was sent to the crate's authors.
