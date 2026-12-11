# 136: statrs Beta::sample returns NaN for small shape parameters

- **Crate / version:** statrs 0.19.1 (`distribution::Beta` sampling, through `gamma::sample_unchecked`)
- **Severity:** medium (22.5% of Beta(0.001, 0.001) draws are NaN; the far lower tail is also misshaped)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** a + b below about 0.02: NaN whenever both gamma draws underflow to 0 (probability 2^(-1075 a) 2^(-1075 b)). Shapes from (0.5, 0.5) to (1000, 1000) pass the KS test.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1 rand@=0.10.5
use rand::SeedableRng;
use rand::distr::Distribution;
use statrs::distribution::Beta;
// Beta(a, a) draws for small a: exact zeros, ones and NaNs in 1e6 draws
// (true chance of a draw below 2^-1075, which rounds to 0: 290.4 per 1e6 at a = 0.01)
fn main() {
    for a in [0.01, 0.001] {
        let d = Beta::new(a, a).unwrap();
        for seed in [63, 64] {
            let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
            let (mut zeros, mut ones, mut nans) = (0, 0, 0);
            for _ in 0..1_000_000 {
                let x: f64 = d.sample(&mut rng);
                if x == 0.0 { zeros += 1 } else if x == 1.0 { ones += 1 } else if x.is_nan() { nans += 1 }
            }
            println!("Beta({a}, {a}) seed {seed}: zeros {zeros}, ones {ones}, NaN {nans} in 1e6 draws");
        }
    }
}
```

Output:

```text
Beta(0.01, 0.01) seed 63: zeros 595, ones 345571, NaN 0 in 1e6 draws
Beta(0.01, 0.01) seed 64: zeros 558, ones 344811, NaN 0 in 1e6 draws
Beta(0.001, 0.001) seed 63: zeros 249412, ones 373218, NaN 225053 in 1e6 draws
Beta(0.001, 0.001) seed 64: zeros 248972, ones 373495, NaN 224936 in 1e6 draws
```

## Expected

A beta draw is never NaN. Exact expectations per 1e6 draws (mpmath, the repository's
`_mp_beta_cdf` at 60 digits): (0.01, 0.01) 290.4 exact zeros (draws below 2^-1075), about
343,941 exact ones, 0 NaN; (0.001, 0.001) 237,336 zeros, about 481,632 ones, 0 NaN. SciPy
1.18.1 `beta.rvs` (numpy `default_rng(63)`, 1e6 draws): (0.01, 0.01) 309 zeros, 345,060 ones;
(0.001, 0.001) 237,701 zeros, 481,884 ones; no NaN.

## Notes

- Root cause: `src/distribution/gamma.rs:416-418` draws `U^(1 / shape)` for shape < 1, which
  underflows to 0 when U < 2^(-1075 shape) (probability 0.475 at shape 0.001).
  `src/distribution/beta.rs:122-124` then returns `x / (x + y)`, which is 0 / 0 = NaN when both
  draws are 0, and 0 when only x is 0 (so Beta(0.01, 0.01) gives about twice the exact zeros it
  should). Keeping the gamma draws as logarithms and returning 1 / (1 + exp(ly - lx)) avoids
  both.
- Off-grid (part 63d scratch scan, numpy `default_rng(63)`, 24 shape pairs a, b = 10^U(-4, 0),
  1e5 draws each with `StdRng` seed 63): NaN counts match 1e5 2^(-1075 a) 2^(-1075 b) in every
  pair (for example 43,392 against 43,337 predicted); pairs with a + b above about 0.02 give no
  NaN; no draw outside [0, 1].
- Lead (not checked): other statrs samplers that divide gamma draws, such as Dirichlet, probably
  share the underflow.
- Gap-map row `scipy.stats.beta.rvs` (`docs/gap-map/spot-checks.csv`).
