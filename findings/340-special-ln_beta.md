# 340: special ln_beta loses its digits when one argument is much larger than the other

- **Crate / version:** special 0.14.2 (`special::Beta::ln_beta`, the logarithm of the beta function B(a, b), called as `a.ln_beta(b)`; default features)
- **Severity:** high (silently wrong: `1.0.ln_beta(1e20)` is 0 instead of -46.05, `1.0.ln_beta(1e15)` is -32 instead of -34.54)
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** 311 of the 666 points of `reference/data/betaln.jsonl` (tolerance 2e-13; list `LN_BETA` in `crates/check-special/src/expected.rs`). The error grows with the larger argument: 1.9e-10 at (0.1, 1e5), 1.1e-7 at (1, 1e10), and 1 from about 1e20 on. 156 of the points give exactly 0 and 35 give NaN (an argument so large that its ln Gamma overflows). With both arguments up to 1e6, 48 points are off, at most by 7.1e-10.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add special@=0.14.2
use special::Beta;
fn main() {
    for (a, b) in [(0.1, 1000.0), (1.0, 1e10), (1.0, 1e15), (1.0, 1e20), (1e306, 1e306), (2.0, 3.0)] {
        println!("ln_beta({a:?}, {b:?}) = {:?}", f64::ln_beta(a, b));
    }
}
```

Output:

```text
ln_beta(0.1, 1000.0) = 1.561982129835087
ln_beta(1.0, 10000000000.0) = -23.025848388671875
ln_beta(1.0, 1000000000000000.0) = -32.0
ln_beta(1.0, 1e20) = 0.0
ln_beta(1e306, 1e306) = NaN
ln_beta(2.0, 3.0) = -2.4849066497880004
```

## Expected

| Input (a, b) | Crate | mpmath (true value) | SciPy `betaln` |
|---|---|---|---|
| (0.1, 1000) | 1.561982129835087 | 1.5619821298353165 | 1.5619821298359966 (also wrong) |
| (1, 1e10) | -23.025848388671875 | -23.025850929940457 | -23.025850929940457 |
| (1, 1e15) | -32 | -34.538776394910684 | -34.538776394910684 |
| (1, 1e20) | 0 | -46.051701859880914 | -46.051701859880914 |
| (1e306, 1e306) | NaN | -1.3862943611198906e306 | NaN (also wrong) |
| (2, 3) | -2.4849066497880004 | -2.4849066497880004 | -2.4849066497880004 |

## Fix

Part 133 (2027-01-02), in [the special patch](../fixes/special/0001-Fix-the-incomplete-beta-and-gamma-functions-polygamm.patch), held, not submitted (rule 8), copied in `crates/special-fix`. The logarithms of the gamma functions are not subtracted. With R(z) = z^z e^-z / Gamma(z), which Stirling's series gives (DLMF 5.11.1), ln B(a, b) is -ln(R(a) R(b) / R(a + b)) - a ln(1 + b / a) - b ln(1 + a / b), the form of DiDonato and Morris (ACM TOMS 18 (1992) 360-373). For a smaller argument up to 1/2 the difference ln Gamma(b) - ln Gamma(a + b) is formed in terms of the size of a, and next to the zero at (1, 1) a Taylor series is used (DLMF 5.7.3). All 666 points pass, worst 7.6e-14 ([reports/special-fix-0.1.0.md](../reports/special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13345)`, 4,000 points, arguments from 1e-10 to 1e10 or from 0.3 to 3, mpmath): the release is wrong at 876, by up to 2.8e-5, the fix at none.

What changes for users: 0.18 instead of 0.05 microseconds.

## Notes

- **Root cause** (`src/beta.rs`), read from the source: the function returns ln Gamma(a) + ln Gamma(b) - ln Gamma(a + b). For b much larger than a, the last two are about b ln b each and their difference is about a ln b, so b / a times the rounding error of a double is left. Above about 2.5e305 both overflow, and their difference is NaN.
- `inc_beta` and `inv_inc_beta` take this value as an argument, and its error is the main cause of finding [014](014-special-inc-beta.md). statrs has the same fault (finding [115](115-statrs-ln-beta.md)).
- Arbiter: the `betaln` route of `reference/rsv_reference/functions.py` (mpmath's loggamma with enough extra digits for the cancellation), tested in `reference/tests/test_functions.py`; 50 and 100 digits round to the same double at every point.
- Seen in part 133. Nothing was sent to the crate's authors.
