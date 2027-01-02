# 337: puruspe Kn and Inu_Knu return 0 for K_nu(x) above about x = 714, whatever the order

- **Crate / version:** puruspe 0.4.4 (`puruspe::Kn(n, x)`, and the second result of `puruspe::Inu_Knu(nu, x)`, `besselik` and their cached variants)
- **Severity:** high (silently wrong: K_1000(1000) is 1.3e-233, and both functions return 0)
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** 16 of the 121 points of `reference/data/kv_large.jsonl` (tolerance 5e-13) for each function: every order from 200 on with x from 720 on where K is above 2.2e-308. Lists `KN_LARGE` and `KNU_LARGE` in `crates/check-puruspe/src/expected.rs`. Off the grid every x above 714.8 with a normal K is wrong, most often 0, for orders of about 120 and more; below 713 every point is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    println!("K_1000(1000) = {:?}", puruspe::Kn(1000, 1000.0));
    println!("K_500(750) = {:?}", puruspe::Kn(500, 750.0));
    println!("K_200(720) = {:?}", puruspe::Kn(200, 720.0));
    println!("K_1000(1000) = {:?}", puruspe::Inu_Knu(1000.0, 1000.0).1);
    println!("K_500(750) = {:?}", puruspe::Inu_Knu(500.0, 750.0).1);
    println!("K_500.5(710) = {:?}", puruspe::Inu_Knu(500.5, 710.0).1);
}
```

Output:

```text
K_1000(1000) = 0.0
K_500(750) = 0.0
K_200(720) = 9.060125227665907e-303
K_1000(1000) = 0.0
K_500(750) = 0.0
K_500.5(710) = 1.2885951509674495e-236
```

The last one is right.

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| K_1000(1000) | 0 | 1.298180251466701e-233 | 1.2981802514665018e-233 |
| K_500(750) | 0 | 7.968129062729403e-258 | 7.968129062730813e-258 |
| K_200(720) | 9.060125227665907e-303 | 9.060125222145538e-303 | 9.060125222144795e-303 |

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. K_0 and K_1 are formed without the factor e^-x, and the recurrence upwards (DLMF 10.29.1) divides by 2^512 when a value passes that; e^-x and the power of two come in together at the end. `Kn` takes this way from x = 700 on and is unchanged below. All points of `kv_large` pass for both functions (worst 2.8e-14), and those of `kv` as before ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)). On the 1,500 points of the scan below none is wrong.

## Notes

- **Root cause** (`src/bessel.rs`), read from the source: both functions start the recurrence from K_0(x) and K_1(x), or from K of the fractional order, which carry e^-x. That is subnormal from x = 708 on, with fewer digits at every step, and 0 from about 745 on. The recurrence then multiplies 0. Starting from e^x K instead, in the patch, gives all points, which confirms the cause.
- Arbiter: K by its upward recurrence from `mpmath.besselk` at the orders 0 and 1. All terms are positive, so no digits are lost. `mpmath.besselk` itself is **not** used for large orders: it forms K as a difference of two values of I and returns a negative K at (546.18, 521.41) with 30 digits (`test_mpmath_besselk_cancels_for_large_orders`). The route is tested with the Wronskian (DLMF 10.28.2) and with the integral DLMF 10.32.9 in `reference/tests/test_functions.py`; 50 and 100 digits agree at every point.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(13341)`, 1,500 points, whole orders from 2 to 3,000, x from 600 to 2,500, tolerance 5e-13): of the 458 with a normal K, both functions are wrong at 419, `Kn` with 0 at 412 of them. SciPy's `kv` also returns 0 for values below about 1e-305.
- Met in part 133 while fixing finding [008](008-puruspe-inu_knu.md), which checks only the I_nu result. Nothing was sent to the crate's authors.
