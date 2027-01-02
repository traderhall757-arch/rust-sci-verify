# 090: quadrature integrate (double exponential) is wrong by up to a factor of 7,800 on peaked integrands and its error estimate does not bound the error

- **Crate / version:** quadrature 0.1.2 (`quadrature::integrate(f, a, b, target_absolute_error)`, the match for SciPy's `quad`)
- **Severity:** high (silently wrong at times: an error of 2.3e-6 with an estimate of 5.9e-13 at a target of 1e-10; 88 of 999 kinks at a target of 1e-6). Most wrong values come with an estimate above the target, which is the only sign of them
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft since part 63, 2026-12-11)
- **Affected inputs:** peaks narrower than about a thirtieth of the range, kinks (abs(x - c)) and jumps anywhere inside it, x^p with p below about -0.36 at an end, long ranges, and waves with more than 65 periods.
  Smooth functions on ranges that fit them are right, waves with up to 65 periods and bell curves down to a fiftieth of the range included.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add quadrature@=0.1.2
const A: f64 = -2089.6945851362075;
const B: f64 = 1.569592418378011;

fn main() {
    // The last column is the true value.
    let cases: [(&str, fn(f64) -> f64, f64, f64, f64); 4] = [
        ("x^-0.5 on [0, 1]", |x| x.powf(-0.5), 0.0, 1.0, 2.0),
        ("|x - 0.3| on [0, 1]", |x| (x - 0.3).abs(), 0.0, 1.0, 0.29),
        ("1/(1e-4 + x^2) on [-1, 1]", |x| 1.0 / (1e-4 + x * x), -1.0, 1.0, 200.0 * 100f64.atan()),
        ("1/(1 + x^2) on [-2089.69, 1.57]", |x| 1.0 / (1.0 + x * x), A, B, B.atan() - A.atan()),
    ];
    for (name, f, a, b, exact) in cases {
        let o = quadrature::integrate(f, a, b, 1e-10);
        println!("{name}: {:?} (estimate {:.1e}, true error {:.1e})", o.integral, o.error_estimate, (o.integral - exact).abs());
    }
    // How often does a target of 1e-6 end with an estimate below it and a larger error?
    let missed = (1..1000).filter(|i| {
        let c = f64::from(*i) / 1000.0;
        let o = quadrature::integrate(|x| (x - c).abs(), 0.0, 1.0, 1e-6);
        let exact = 0.5 * (c * c + (1.0 - c) * (1.0 - c));
        o.error_estimate <= 1e-6 && (o.integral - exact).abs() > 1e-6
    });
    println!("|x - c|, target 1e-6: {} of 999 wrong with a good estimate", missed.count());
}
```

Output:

```text
x^-0.5 on [0, 1]: 1.9999997416581117 (estimate 3.2e-8, true error 2.6e-7)
|x - 0.3| on [0, 1]: 0.2899872158193159 (estimate 5.1e-5, true error 1.3e-5)
1/(1e-4 + x^2) on [-1, 1]: 364.8046471052675 (estimate 1.9e2, true error 5.3e1)
1/(1 + x^2) on [-2089.69, 1.57]: 2.573852901914975 (estimate 5.9e-13, true error 2.3e-6)
|x - c|, target 1e-6: 88 of 999 wrong with a good estimate
```

## Expected

| Integral (target 1e-10) | Crate | Error estimate | mpmath (true value) | SciPy `quad`, same accuracy |
|---|---|---|---|---|
| x^-0.5 on [0, 1] | 1.9999997416581117 | 3.2e-8 | 2 | 1.9999999999999991 |
| abs(x - 0.3) on [0, 1] | 0.2899872158193159 | 5.1e-5 | 0.29 | 0.2899999999999998 |
| 1/(1e-4 + x^2) on [-1, 1] | 364.8046471052675 | 189 | 312.1593320216463 | 312.1593320216462 |
| 1/(1 + x^2) on [-2089.69, 1.57] | 2.573852901914975 | 5.9e-13 | 2.5738552126861904 | 2.57385521268619 |

True values from the closed forms (2, 0.29, 200 atan(100), atan b - atan a).

## Notes

- Root cause: `src/double_exponential/constants.rs:6` truncates the tanh-sinh range at
  t in [-3, 3] (outer node 1 - 4.3e-14, so the part of x^-p nearest 0 is never sampled);
  `src/double_exponential/mod.rs:56` caps refinement at 7 levels (385 evaluations), and the range is never
  split, so a peak or kink inside it is met by ever finer sums over the whole range only;
  `:86-93` estimates the error as the change between the last two levels, or as its square when the
  last two changes look like quadratic convergence, and neither is a bound; `:40` silently replaces non-finite values with 0.
  The documentation names the limit of about 350 evaluations and advises splitting the range at difficult places.
- Checklist step 2 (part 104): the closed forms `_mp_antiderivative` and `_mp_mixed_antiderivative` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against their derivatives, numerical integration at 30 digits
  (one variable), a graded Gauss-Legendre sum in double precision (one and two variables) and known integrals.
- On `quad` 20 of 97 points fail (3 powers, 9 narrow peaks, 5 kinks, 3 steps; list `QUAD` in `crates/check-quadrature/src/expected.rs`). The estimate exceeds the target at all 20. It is below the true error at 30 of the 97 points, by more than rounding; estimates are not judged (question 9 in `docs/status.md`).
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, requested accuracy 1e-10, wrong means off by more than 1e-9 relatively): seed 10401, x^p on [0, 1], p in (-0.95, 3): 49 of 300 wrong, by up to 16%. Seed 10402, peaks of width 1 to 1e-4: 167 of 300, by up to a factor of 8. Seed 10403, |x - c|: 299 of 300, by up to 9.9e-5. Seed 10404, steps: all 300, by up to 4%. Seed 10405, 1 + cos(p x), p in (0.5, 300): none; 1 + cos(2 pi n x) for n = 1 to 100: the 35 with n above 65, by up to 28%.
  Seed 10407, bell curves of width 0.02 to 1: none. Seed 10408, 1 / (1 + x^2) on ranges up to 2e4 long: 140 of 300, by up to a factor of 11. Of these wrong values 3 come with an estimate below the target of 1e-10; at a target of 1e-6, 17 of the 300 kinks do.
- Corrected in part 104: the draft named singular ends, peaks and long ranges; kinks and jumps inside the range fail as well. It also called every failure silent; most come with an estimate above the target.
- Gap-map row `scipy.integrate.quad`. Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the quadrature patch](../fixes/quadrature/0001-Integrate-peaks-jumps-kinks-waves-and-strong-singula.patch), held, not submitted (rule 8).
The rule is applied to parts of the range. A part starts with four levels of the tanh-sinh rule; where the change from level to level falls slowly, as at a peak, a kink or a jump, the part with the largest error is halved, up to 200 parts. The nodes reach to the smallest distance from an end that a double can hold
(H. Takahasi and M. Mori, Publ. RIMS 9 (1974) 721-741), written as distances from the nearer end, so a power that is infinite at 0 keeps its digits. The estimate is the last change, a guess from the change before, and what lies beyond the outermost nodes; the sum over all parts must meet the target. Fixed in full: checked as
`quadrature_fix::double_exponential::integrate` ([reports/quadrature-fix-0.1.0.md](../reports/quadrature-fix-0.1.0.md)), all 97 points pass (20 failed), worst 7.1e-11 at a requested 1e-10.

Off-grid (scratch scan, `random.Random(13421)`, reference the closed forms in mpmath, 12 families of 300 integrals, target 1e-10, wrong means off by more than 1e-9 relatively): the release is wrong for 45 powers, 193 peaks, 599 kinks, 300 jumps, 103 waves with whole periods and 216 long ranges; the patched crate for none, and at targets of
1e-6 and 1e-3 for none either.

**What changes for users:** more evaluations where the release stopped too early (|x - 0.3|: 1,611 instead of 384) and sometimes fewer (x^-0.5: 104 instead of 117). A smooth function takes 2 to 4 times as long, for example 0.6 to 1.0 microseconds for exp on [0, 1] instead of 0.3, and a kink up to 19 times. The documented limit of about 350 evaluations is gone:
a divergent integral ends after at most about 80,000. **What stays:** next to an end other than 0 the doubles are too far apart for a steep pole, so (1 - x)^-0.5 on [0, 1] is right to 1e-8 and no better; the estimate says so. Values that are no number are left out, as before, but where there are no others the estimate is infinite.
