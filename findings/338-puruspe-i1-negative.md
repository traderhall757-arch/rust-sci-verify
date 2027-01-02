# 338: puruspe In(1, x) is about 0 for x from -15 down

- **Crate / version:** puruspe 0.4.4 (`puruspe::In(1, x)`)
- **Severity:** high (silently wrong: I_1(-20) = -4.2e7 is returned as -1.8e-10)
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** n = 1 and every x <= -15: 9 of the 112 points of `reference/data/iv_negative.jsonl` (tolerance 2e-13; list `I1_NEGATIVE` in `crates/check-puruspe/src/expected.rs`). 19 more points of this dataset fail for the causes of finding [007](007-puruspe-in.md). The documentation asks for a non-negative x, but the code has branches for negative ones in every order, and gives the right value for all others.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    for x in [-14.9, -15.0, -20.0, -100.0, -700.0] {
        println!("I_1({x:?}) = {:?}, I_1({:?}) = {:?}", puruspe::In(1, x), -x, puruspe::In(1, -x));
    }
}
```

Output:

```text
I_1(-14.9) = -297840.69477957446, I_1(14.9) = 297840.69477957446
I_1(-15.0) = -3.070469306477296e-8, I_1(15.0) = 328124.92197020666
I_1(-20.0) = -1.8036376683899883e-10, I_1(20.0) = 42454973.38512779
I_1(-100.0) = -1.4785126885608295e-45, I_1(100.0) = 1.068369390338163e42
I_1(-700.0) = -1.4859044707135022e-306, I_1(700.0) = 1.5285003902339006e302
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| I_1(-15) | -3.070469306477296e-8 | -328124.9219702064 | -328124.92197020643 |
| I_1(-20) | -1.8036376683899883e-10 | -42454973.38512777 | -42454973.38512777 |
| I_1(-100) | -1.4785126885608295e-45 | -1.0683693903381625e42 | -1.0683693903381619e42 |
| I_1(-700) | -1.4859044707135022e-306 | -1.5285003902339006e302 | -1.528500390233903e302 |

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. `i1` takes e^|x|, in two halves so that it does not overflow before I_1 does (finding 007). Every point of `iv_negative` passes (worst 3.4e-15, [reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

## Notes

- **Root cause** (`src/bessel.rs`, `i1`), read from the source and confirmed by the fix: for |x| >= 15 the function forms `x.exp() * ...` where `i0` next to it has `ax.exp()`, with `ax = x.abs()`. The sign is then set right.
- Arbiter: (-1)^n I_n(-x) (DLMF 10.34.1) with `mpmath.besseli`, tested against the power series DLMF 10.25.2 in `reference/tests/test_functions.py`; 50 and 100 digits agree at every point.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(13342)`, 1,000 points from -709 to 0, `mpmath.besseli` at 40 digits, tolerance 2e-13): 983 are wrong, all of those from -15.5 down and none from -14.8 up.
- Met in part 133 while fixing finding 007. Nothing was sent to the crate's authors.
