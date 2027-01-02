# 339: puruspe ldexp returns infinity where the result underflows, and ldexp and frexp are wrong for subnormal numbers

- **Crate / version:** puruspe 0.4.4 (`puruspe::utils::ldexp(x, e)`, x 2^e, and `puruspe::utils::frexp(x)`, the mantissa and the power of two of x; both are public)
- **Severity:** high (silently wrong at ordinary input: `ldexp(1.0, -2000)` is infinity instead of 0)
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** `ldexp`: 87 of the 231 points of `reference/data/ldexp.jsonl` (exact; list `LDEXP` in `crates/check-puruspe/src/expected.rs`), every point with a result that is subnormal or rounds to 0, unless x is 0, and every subnormal x. `frexp`: 6 of the 23 points of `reference/data/frexp.jsonl` (list `FREXP`), every subnormal x. Both are right where x and the result are normal numbers.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
use puruspe::utils::{frexp, ldexp};
fn main() {
    println!("1 * 2^-1075 = {:?}", ldexp(1.0, -1075));
    println!("1 * 2^-2000 = {:?}", ldexp(1.0, -2000));
    println!("1 * 2^-1074 = {:?}", ldexp(1.0, -1074));
    println!("1.5 * 2^-1023 = {:?}", ldexp(1.5, -1023));
    println!("1e-310 * 2^100 = {:?}", ldexp(1e-310, 100));
    println!("1.5 * 2^1024 = {:?}", ldexp(1.5, 1024));
    println!("frexp(1e-310) = {:?}", frexp(1e-310));
}
```

Output:

```text
1 * 2^-1075 = inf
1 * 2^-2000 = inf
1 * 2^-1074 = inf
1.5 * 2^-1023 = 1.1125369292536007e-308
1e-310 * 2^100 = 1.4166463591455392e-278
1.5 * 2^1024 = NaN
frexp(1e-310) = (0.5022471164185779, -1022)
```

## Expected

| Input | Crate | mpmath (true value) | NumPy |
|---|---|---|---|
| ldexp(1, -2000) | inf | 0 (2^-2000, below half the smallest double) | 0 |
| ldexp(1, -1074) | inf | 5e-324 | 5e-324 |
| ldexp(1.5, -1023) | 1.1125369292536007e-308 | 1.668805393880401e-308 | 1.668805393880401e-308 |
| ldexp(1e-310, 100) | 1.4166463591455392e-278 | 1.2676506002282255e-280 | 1.2676506002282255e-280 |
| ldexp(1.5, 1024) | NaN | overflow | inf |
| frexp(1e-310) | (0.5022471164185779, -1022) | (0.5752618031559393, -1029) | (0.5752618031559393, -1029) |

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. `frexp` multiplies a subnormal number by 2^54 first and returns infinities and NaN as they are. `ldexp` multiplies the mantissa by two powers of two that are both in range, so that only the second product rounds. Every point of both datasets is exact ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

## Notes

- **Root cause** (`src/utils.rs`), read from the source: `ldexp` adds e to the exponent field and returns an infinity when the sum is outside 0 to 0x7ff, also below 0. A sum of 0 or 0x7ff, and a field of 0 in x, are treated as those of normal numbers; `frexp` does the same with a field of 0. The Bessel functions divide by 2^512 with `ldexp`, which is the cause of finding [006](006-puruspe-jn.md) and of part of [007](007-puruspe-in.md).
- Arbiter: `mpmath.ldexp` and `mpmath.frexp`, exact, rounded once by the generator, and tested with Python's fractions in `reference/tests/test_functions.py`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(13343)`, 20,000 points, x of every size and sign, e from -2200 to 2200, against Python's `math.ldexp`): 5,622 are wrong, 5,174 of them where the true result is 0. None is wrong with a normal x and a normal result (9,182 points). The fix is exact at all.
- Seen in part 133. Nothing was sent to the crate's authors.
