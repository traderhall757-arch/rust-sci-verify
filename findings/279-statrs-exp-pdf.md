# 279: statrs Exp::pdf is 0 or loses digits where rate x is above 716 and the rate is large

- **Crate / version:** statrs 0.19.1 (`distribution::Exp::pdf`)
- **Severity:** high (silently wrong: 0 or a number with few right digits in place of a number that `f64` holds). It takes no extreme inputs, but a density below about 1e-290, so few users will meet it
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** rate x above about 716 with a rate above about 1,900: exp(-rate x) alone is then a subnormal number, or 0 from rate x = 745 on, while the density, rate times that, is a normal number. `ln_pdf` is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Exp};

fn main() {
    let pdf = |rate, x| Exp::new(rate).unwrap().pdf(x);
    println!("{:e}", pdf(1e5, 0.0072)); // should be 2.032230802424333e-308
    println!("{:e}", pdf(1e16, 7.4e-14)); // should be 4.1887398800480395e-306
    println!("{:e}", pdf(1e16, 7.45e-14)); // should be 2.8223507304719906e-308
    println!("{:e}", pdf(1e100, 7.6e-98)); // should be 8.63363637721323e-231
    println!("{:e}", pdf(1e16, 7e-14)); // fine: should be 9.859676543759312e-289
}
```

Output:

```text
2.03223080241836e-308
4.1995579896505956e-306
4.940656458412465e-308
0e0
9.859676543759771e-289
```

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 `expon.pdf` |
|---|---|---|---|
| rate 1e5, x = 0.0072 | 2.03223080241836e-308 | 2.032230802424333e-308 | 2.03223080241836e-308 |
| rate 1e16, x = 7.4e-14 | 4.1995579896505956e-306 | 4.1887398800480395e-306 | 4.1995579896505956e-306 |
| rate 1e16, x = 7.45e-14 | 4.940656458412465e-308 | 2.8223507304719906e-308 | 4.940656458412465e-308 |
| rate 1e100, x = 7.6e-98 | 0 | 8.63363637721323e-231 | 0 |
| rate 1e16, x = 7e-14 | 9.859676543759771e-289 | 9.859676543759312e-289 | 9.85967654375865e-289 |

rate e^(-rate x). SciPy computes it the same way and is wrong at the same points, so the second opinion is a second mpmath route: the gamma density with shape 1, and the power (e^-1)^(rate x) (both in the tests).

## Notes

- Root cause: `src/distribution/exponential.rs`, `pdf`: `self.rate * (-self.rate * x).exp()`. The exponential alone leaves the range of normal doubles before the product does.
- Checklist step 2: `_mp_expon_pdf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the two routes above.
- On `expon_pdf` (new, 176 points) 20 fail (`EXP_PDF` in `crates/check-statrs/src/expected.rs`), all with rate x from 720 up. SciPy fails at 20 points too.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference mpmath at 90 digits and more): seeds 12605 to 12607, 12,000 inputs each with rates 10^U(-3, 3), 10^U(-300, 300) and 10^U(5, 20), rate x up to 1,400: 0, 1,698 and 2,097 wrong.
- The cdf, sf and quantile are [finding 023](023-statrs-exp-cdf.md).
- No gap-map row: no scanned package calls this density.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Where the exponential would leave the range of normal numbers, half of the exponent is taken on each side of the rate, with the rounding error of rate x put back (`internal::SplitDensity`, part 9 of the patch). No signature changes.

- **On the data:** all 176 points pass, worst 4.4e-16.
- **Off the grid:** of the 36,000 inputs above none is wrong, worst 7.5e-16.
- **Speed:** 7.6 ns a call instead of 6.0.
