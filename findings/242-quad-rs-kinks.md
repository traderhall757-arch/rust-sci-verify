# 242: quad-rs integrate_interval accepts some kinks with errors up to 10,000 times larger than asked for

- **Crate / version:** quad-rs 0.7.0, found in 0.5.0 (`integrate_interval`)
- **Severity:** high (silently wrong: 1.2e-6 at a requested 1e-10, with an estimate of 2.2e-14). SciPy `quad` has the same weakness, with larger errors
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** functions with a kink (a jump in the slope) inside the range, for about 1 place in 60 of the kink; an integral over |x - y| in two variables meets such places by itself.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add quad-rs@=0.7.0
use quad_rs::{Integrable, IntegratorConfig, integrate_interval};

/// |x - kink|, whose integral over [0, 2] is (kink^2 + (2 - kink)^2) / 2.
struct Kink(f64);

impl Integrable for Kink {
    type Float = f64;
    type Input = f64;
    type Output = f64;

    fn integrand(&self, x: &f64) -> f64 {
        (x - self.0).abs()
    }
}

fn main() {
    let ask = |kink| {
        let config = IntegratorConfig::default()
            .with_absolute_tolerance(1e-10)
            .with_relative_tolerance(1e-10)
            .with_max_function_evalutions(100_000)
            .with_minimum_segment_width(1e-300);
        integrate_interval(Kink(kink), 0.0..2.0, config).unwrap()
    };
    for kink in [0.5, 0.3, 0.0010772962536500508, 1.9956891896492857] {
        let (r, exact) = (ask(kink), (kink * kink + (2.0 - kink) * (2.0 - kink)) / 2.0);
        println!("kink {kink}: {} (error {:.1e}, the crate's estimate {:.1e})", r.integral, (r.integral - exact).abs(), r.error);
    }
}
```

Output:

```text
kink 0.5: 1.250000000000001 (error 1.1e-15, the crate's estimate 1.4e-14)
kink 0.3: 1.4899999999999998 (error 0.0e0, the crate's estimate 1.8e-14)
kink 0.0010772962536500508: 1.9978454074927017 (error 1.2e-6, the crate's estimate 2.2e-14)
kink 1.9956891896492857: 1.9913969623844534 (error 2.2e-15, the crate's estimate 2.4e-14)
```

## Expected

| Integral of abs(x - q) over [0, 2] | Crate | mpmath (true value) | SciPy `quad` |
|---|---|---|---|
| q = 0.5 | 1.250000000000001 | 1.25 | 1.25 |
| q = 0.3 | 1.4899999999999998 | 1.49 | 1.49 |
| q = 0.0010772962536500508 | 1.9978454074927017 | 1.997846568059918 | 1.9978454074927 (also wrong) |
| q = 1.9956891896492857 | 1.9913969623844534 | 1.9913969623844511 | 1.9913783792985713 (wrong, estimate 2.2e-14) |

Second opinion for the third row: the formula (q^2 + (2 - q)^2) / 2 in exact fractions, and the first two rows, where all agree with it.

## Notes

- Root cause: the error estimate is the difference between a Gauss and a Kronrod sum, made smaller by QUADPACK's rule (200 d / s)^1.5 (`rescale_error`, `src/core/mod.rs`, line 656). For some places of a kink the two sums agree by
  chance, and the rule then turns a small difference into almost nothing, so the piece is never halved. SciPy uses the same rule with other nodes, hence other unlucky places.
- Checklist step 2 (part 104): `_mp_dblquad` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`; here the integral is also a formula.
- On `dblquad`, one integral inside another, 1 of 40 points fails: abs(x - y) on [0, 1] x [0, 2] gives 1.3333333314142803 for 4/3 (0.5.0: 1.3333333314468436), off by 1.9e-9 at a requested 1e-10 (`crates/check-quad-rs/src/verify.rs`). SciPy fails it too. All
  points of `quad` pass: its kinks lie at places that are not unlucky. The dataset stays as it is (no point is added to make a crate fail or pass).
- Off-grid (scratch scans, not committed, rule 6): 20,000 kinks q drawn evenly from [0, 2] (Rust `StdRng`, seed 11001): 322 results off by more than 1e-10, 226 by more than 1e-9, the worst by 1.2e-6 (third row). SciPy (Python
  `random.Random(11002)`, 4,000 kinks): 104 and 66, the worst by 1.9e-5 (fourth row).
- **Work-around:** split the range at the kink and add the two integrals. In two variables, split the inner range at the line where the slope jumps.
- Gap-map rows `scipy.integrate.quad` and `scipy.integrate.dblquad`. Nothing was sent to the crate's authors.
- **quad-rs 0.7.0** (part 147, 2026-12-25): not fixed. Its changelog announces a corrected error estimate, but that changes nothing for an ordinary range: on 20,000 kinks q in U(0, 2) (scratch scan, Rust `StdRng`, seed 14720) both versions miss 1e-10 at 301 and a relative 1e-9 at the same 234, worst 1.1e-6. No point of `quad` or `dblquad` changed its verdict. The line number above is that of 0.5.0.
- **Jumps are met more often than kinks and lose more** (the same scan): of 3,000 step functions on [0, 2] that jump from 0 to 1 at q in U(0, 2), both versions miss a relative 1e-9 at the same 127 (4%), the worst by 1.2e-3 at q = 0.99882. SciPy (Python `random.Random(14721)`, 3,000 jumps) misses it at 373, the worst by 4.2e-3 with an estimate of 1.5e-15. The work-around is the same: split the range at the jump. The three jumps on the `quad` grid (0.5, 0.3 and 1/3) are at lucky places.

## Fix

Milestone 14, part 134 (2027-01-02): [the quad-rs patch](../fixes/quad-rs/0001-See-jumps-and-kinks-wherever-they-are.patch), held, not submitted (rule 8).
QUADPACK's power of 1.5 is gone: the error of a piece is the difference of the two sums as it is. That alone still misses places where both sums agree by chance. So every piece takes one more sample next to each end, 2^-20 of its width away, and compares it with the polynomial through the nodes (the barycentric formula,
J.-P. Berrut and L. N. Trefethen, SIAM Rev. 46 (2004) 501-517); and the change that a split makes counts as an error of the two halves. Fixed in full: checked as `quad_rs_fix::integrate_interval` ([reports/quad-rs-fix-0.1.0.md](../reports/quad-rs-fix-0.1.0.md)), all 137 points of `quad` and `dblquad` pass (1 failed), worst 2.2e-13.

Off-grid (scratch scan, `random.Random(13422)`, reference exact fractions, target 1e-10): of 20,000 kinks in [0, 2] the release misses a relative 1e-9 at 234 and 1e-10 at 301, worst 1.1e-6, the patched crate at none, worst 1.1e-13. Of 3,000 jumps the release misses 1e-9 at 110, worst 1.8e-3, the patched crate at none, worst 3.6e-11. In 12 families of 300 other
integrals (seed 13421) neither is wrong for smooth functions, peaks, powers and waves.

**What changes for users:** a piece takes 23 evaluations instead of 21, and about 10% more are needed in all for smooth functions; the 20,000 kinks take 2% fewer, because pieces are no longer split at the wrong places. The time rises by up to 15%. The returned error estimate is larger and can be relied on more. `fixes/README.md` lists three upstream tests whose integrand is now found, and how they
were changed. No signature changes. **What stays:** no rule of this kind sees a peak between all its samples.
