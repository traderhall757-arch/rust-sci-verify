# 149: spec_math Fresnel integrals are NaN for |x| above 7.56e153

- **Crate / version:** spec_math 0.1.6 (the `Fresnel` trait on f64, `x.fresnel()` returning S(x) and C(x); `cephes64::fresnl`)
- **Severity:** medium (NaN instead of an answer; only for |x| above about 7.56e153, where both integrals are 1/2 to double precision)
- **Status:** approved (Claude, checklist complete, 2026-12-15)
- **Affected inputs:** every finite x with |x| > sqrt(DBL_MAX / pi) = 7.564545572282618e153 (the largest good x, found by bisection on doubles), up to DBL_MAX, both signs: S and C are NaN, the true values +-1/2. The infinities themselves return +-1/2 (a separate branch). The checked datasets: 32 of 302 points of `fresnel_s_large` and the same 32 of `fresnel_c_large`; every point of `fresnel_s` and `fresnel_c` (|x| <= 20) passes, worst 2.3e-15.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add spec_math@=0.1.6
use spec_math::Fresnel;

fn main() {
    for x in [7.564545572282618e153, 7.56454557228262e153, 1e200, f64::MAX, f64::INFINITY] {
        let r = x.fresnel();
        println!("x = {x:e}: S = {:e}, C = {:e}", r.s, r.c);
    }
}
```

Output:

```text
x = 7.564545572282618e153: S = 5e-1, C = 5e-1
x = 7.56454557228262e153: S = NaN, C = NaN
x = 1e200: S = NaN, C = NaN
x = 1.7976931348623157e308: S = NaN, C = NaN
x = inf: S = 5e-1, C = 5e-1
```

## Expected

| Input x | Crate S, C | mpmath S, C (true values) | SciPy S, C |
|---|---|---|---|
| 7.564545572282618e153 | 0.5, 0.5 | 0.5, 0.5 | 0.5, 0.5 |
| 7.56454557228262e153 | NaN, NaN | 0.5, 0.5 | 0.5, 0.5 |
| 1e200 | NaN, NaN | 0.5, 0.5 | NaN, NaN |
| 1.7976931348623157e308 | NaN, NaN | 0.5, 0.5 | NaN, NaN |

The first row (the largest good x) is right, for comparison. SciPy 1.18.1 is also NaN from |x| above sqrt(DBL_MAX) = 1.3407807929942596e154 (where x * x overflows), so on the datasets 28 of the 32 points are "both wrong" and 4 (|x| = 1.3407807929942594e154 and 1.3407807929942596e154) "crate wrong". Where SciPy is wrong the second opinion is a second mpmath route: the auxiliary-function expansions with the phase reduced exactly (`_fresnel_asymptotic` in `reference/tests/test_functions.py`, at 1e300, sqrt(DBL_MAX) and DBL_MAX), which agrees with `mpmath.fresnels` and `mpmath.fresnelc` to 40 digits; |S - 1/2| and |C - 1/2| are at most about 1/(pi x), below 4.3e-155 here, so both round to 1/2.

## Notes

- Root cause (`src/cephes64/fresnl.rs`, `fresnl`, branch x > 36974): S = 0.5 - cos(M_PI * x2 / 2) / (M_PI * x) and C likewise with sin, where x2 = x * x. `M_PI * x2` overflows to inf once x2 > DBL_MAX / pi, i.e. |x| > 7.5645e153 (and x2 itself from 1.34e154), and sin(inf) and cos(inf) are NaN; NaN times the tiny 1 / (pi x) stays NaN. Returning 1/2 when 1 / (pi x) is below half an ulp of 1/2 (any |x| above about 6e15) would avoid it. The code is Cephes' `fresnl` as SciPy has it, which is why SciPy shares most of it; xsf 0.7.0 (the Rust translation of SciPy's xsf) returns 1/2 there and passes. No patch written (rule 7: not ported from Cephes).
- Severity medium (NaN instead of an answer), as part 70's proposal graded it; the inputs are extreme, but a NaN propagates.
- Checklist step 2: the repository's route is tested as described in finding 148 (power series, erf route, exact-phase asymptotic expansions; `test_fresnel_*` in `reference/tests/test_functions.py`).
- Off-grid (the scratch scan of finding 148: Python `random.Random(89)`, 6,201 points, 1,500 of them log-uniform in |x| from 1e-320 to 1e300): S and C fail at the same 376 points, |x| from 1.214e154 (the smallest sampled point above the bound) to 4.1e298, all NaN, and nowhere else. The bound itself was found by bisection on doubles between 1e153 and 1.34e154.
- The `fresnel` crate 0.1.0 has the same Cephes code (part 70's spot check) and is not checked here.
- Gap map: Fresnel has no row (no package of the 85-package corpus uses it, part 61), so the total is unchanged.
