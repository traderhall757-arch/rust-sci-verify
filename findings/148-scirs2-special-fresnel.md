# 148: scirs2-special fresnels and fresnelc are silently wrong from |x| = 2.5 to about 1800, and C is 0 for tiny x

- **Crate / version:** scirs2-special 0.6.6 (`fresnels`, `fresnelc` and the pair `fresnel`, the Fresnel integrals S(x) and C(x) for real x; without default features)
- **Severity:** high (silently wrong answers at ordinary arguments: S(6) = -2.4e15, true 0.447)
- **Status:** approved (Claude, checklist complete, 2026-12-15)
- **Affected inputs:** three ranges, each sign alike (S and C are odd).
  1. **2.5 <= |x| <= 6** (the power series): the error grows from about 1e-13 near |x| = 2.5 to 1.7e-7 at 4, 2e-3 at 4.75, and then the result is nonsense: S(5.5) = -5.4e7, S(6) = -2.4e15, C(6) = -4.3e15 (true values near 0.5).
  2. **6 < |x| <= about 1800** (the asymptotic branch): errors of 1e-6 to 1e-3 for 6 < |x| <= 20 (C(10) = 0.5, true 0.49989869), falling like 1/x^2 above 20 to the 2e-8 tolerance of the large-x datasets near |x| = 1600 (S) and 1800 (C); up to 1.4e-4 at |x| = 20 to 25.
  3. **Tiny |x|, below 1e-100**: both are returned as exactly 0. C(x) = x there (normal down to 2.2e-308), so C is wrong for every |x| from about 2.2e-321 up to 1e-100 (relative error 1); S(x) = pi x^3 / 6 is wrong where that is still above about 2e-321, |x| from about 5e-107 to 1e-100.
  Correct: 0 < |x| below about 2.5 apart from range 3, |x| above about 1800, x = 0 and the infinities. The checked datasets: 152 of 279 points of `fresnel_s`, 12 of 302 of `fresnel_s_large`, 196 of 279 of `fresnel_c`, 22 of 302 of `fresnel_c_large`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
fn main() {
    for x in [1e-200, 4.0, 5.5, 6.0, 10.0, 25.0, 1000.0] {
        let s = scirs2_special::fresnels(x).unwrap();
        let c = scirs2_special::fresnelc(x).unwrap();
        println!("x = {x:e}: S = {s:e}, C = {c:e}");
    }
}
```

Output:

```text
x = 1e-200: S = 0e0, C = 0e0
x = 4e0: S = 4.2051568290300284e-1, C = 4.9842602927481283e-1
x = 5.5e0: S = -5.4494315311679445e7, C = -1.165807347264411e8
x = 6e0: S = -2.380493582583636e15, C = -4.274419423209465e15
x = 1e1: S = 4.681690113816209e-1, C = 5e-1
x = 2.5e1: S = 4.999459620353906e-1, C = 5.127323954473516e-1
x = 1e3: S = 4.996816901138162e-1, C = 4.999999662262366e-1
```

## Expected

| Input x | Crate S | mpmath S | SciPy S | Crate C | mpmath C | SciPy C |
|---|---|---|---|---|---|---|
| 1e-200 | 0 | 0 (5.2e-600) | 0 | 0 | 1e-200 | 1e-200 |
| 4 | 0.42051568290300284 | 0.42051575424692844 | 0.42051575424692844 | 0.49842602927481283 | 0.4984260330381776 | 0.4984260330381776 |
| 5.5 | -54494315.311679445 | 0.5536840627790217 | 0.5536840627790217 | -116580734.7264411 | 0.4784214149253145 | 0.4784214149253144 |
| 6 | -2380493582583636 | 0.4469607612369303 | 0.4469607612369303 | -4274419423209465 | 0.4995314678555011 | 0.4995314678555011 |
| 10 | 0.4681690113816209 | 0.46816997858488224 | 0.46816997858488224 | 0.5 | 0.49989869420551575 | 0.49989869420551575 |
| 25 | 0.4999459620353906 | 0.4999935154694762 | 0.4999935154694762 | 0.5127323954473516 | 0.5127323855397702 | 0.5127323855397702 |
| 1000 | 0.4996816901138162 | 0.4996816901138163 | 0.4996816901138163 | 0.4999999662262366 | 0.4999999998986788 | 0.4999999998986788 |

SciPy 1.18.1 agrees with mpmath at every row (within the datasets' tolerances: 1e-13 for |x| <= 20, 2.5e-8 for S and 2e-8 for C above). The S value at x = 1000 is right; the row shows that S recovers before C does.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). Up to |x| = 1.5 the power series is added with 36 terms, enough for every digit there. Above, S and C come from the auxiliary functions f and g (DLMF 7.5.3, 7.5.4), which are the parts of
w((1 + i) sqrt(pi) x / 2) from the new Faddeeva function (DLMF 7.5.10, finding 266), and from the sine and cosine of pi x^2 / 2 with x^2 reduced modulo 4 with its rounding error. Tiny x need no special case.
All 1,162 points of the four datasets pass (382 failed), worst error 3.8e-16 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 2,000 values of x from 1e-300 to 1e8 in size, both signs. The release is wrong at 1,327, the fix at none (worst 5.3e-16).

What changes for users: 80 instead of 62 nanoseconds. `mod_fresnel_plus` and `mod_fresnelminus` call `fresnel` and are wrong by a factor for another reason (a lead in `docs/status.md`). `fresnel_complex` has code of its own and is unchanged.

## Notes

- Root cause (`src/fresnel.rs`), one per range:
  1. `fresnel_power_series` (used for |x| <= 6) sums the Maclaurin series (DLMF 7.6.4, 7.6.6) in double precision with at most 50 terms. The terms grow to about e^(pi x^2 / 2) before they cancel (1.2e6 at x = 3, 2.5e24 at x = 6), so rounding loses that factor, and for |x| above about 4.8 the 50 terms do not reach the point where the series converges (t = pi x^2 / 2 = 56.5 at x = 6 needs over 100 terms), which gives the huge values.
  2. `fresnel_asymptotic` (|x| > 6): for 6 < |x| <= 20 the "asymptotic series" uses wrong terms: (4k - 1) z^(-2k) / (pi x) with z = pi x^2 / 2 for f, where DLMF 7.12.2 has the product 1 * 3 * ... * (4k - 1) over (pi x^2)^(2k), and a g series that starts at 0 instead of 1 / (pi^2 x^3) (DLMF 7.12.3). For |x| > 20 it keeps one term of each, but its g term is 1 / (6 pi z) = 1 / (3 pi^2 x^2) instead of 1 / (pi^2 x^3): an error of about 1 / (3 pi^2 x^2) relative, 5e-5 at x = 25, below 2e-8 only past x of about 1800, as seen.
  3. `fresnel_power_series` returns (0, 0) for |x| < 1e-100 ("to avoid underflow"); C(x) = x needs no special case.
  Not ported from (rule 7).
- Severity high: the wrong values come silently, as `Ok`, at ordinary arguments between 2.5 and about 1800; the tiny-x zeros are the same kind (C(1e-200) = 0, true 1e-200).
- Checklist step 2: the repository's route (`mpmath.fresnels` and `mpmath.fresnelc`, with 2 log10|x| + 10 extra digits for |x| > 1) is tested against the power series at 50 + 1.4 x^2 digits, the erf route C + i S = (1 + i)/2 erf(sqrt(pi)/2 (1 - i) x) (DLMF 7.5.7), and the auxiliary-function expansions with an exact reduction of the phase (DLMF 7.5.10, 7.5.11, 7.12.2, 7.12.3), in `reference/tests/test_functions.py` (`test_fresnel_*`).
- Off-grid (scratch scan, not committed, rule 6): Python `random.Random(89)`: 1,500 points with log10|x| uniform in [-320, 300], 2,500 with log10|x| in [-3, 8], the negatives of 200 of them, plus x = 10^(k/500) for k = 0 to 2000 (1 to 1e4); 6,201 points, judged like the datasets (1e-13 for |x| <= 20, 2.5e-8 for S and 2e-8 for C above), reference the datasets' mpmath route at 50 digits. S fails 1,965 points: 14 tiny (|x| from 5.2e-107 to 4.2e-101), 653 with 2.55 <= |x| <= 19.95 (worst 5.0e15 at |x| = 5.998), 1,298 with 20 < |x| <= 1615 (worst 1.4e-4). C fails 2,571: 582 tiny (|x| from 1.1e-320 to 4.2e-101), 655 with 2.54 <= |x| <= 19.95 (worst 8.0e15 at |x| = 5.998), 1,334 with 20 < |x| <= 1786 (worst 1.3e-4). In the same scan xsf 0.7.0 fails none.
- Part 70's spot check (`docs/fresnel-placement-proposal.md`) found the same: S(4) 1.7e-7 off, C(10) = 0.5, S(5.95) = -4.5e14.
- Gap map: Fresnel has no row (no package of the 85-package corpus uses it, part 61), so the total is unchanged.
