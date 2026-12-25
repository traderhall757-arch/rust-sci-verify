# 252: scirs2-signal bessel filters have a gain far from 1, and wrong poles at order 3 and from 7

- **Crate / version:** scirs2-signal 0.6.6 (`filter::bessel` and
  `filter::iir::bessel_bandpass_bandstop`)
- **Severity:** high (silently wrong: the gain at frequency 0 of a lowpass filter is 2.6 to 3,498 below, and must be 1)
- **Status:** approved (Claude, checklist complete, 2026-12-25; found in part 114 while checking the
  designs beside finding 123)
- **Affected inputs:** the numerator of every design checked (orders 1 to 12, lowpass and highpass). The
  denominator is right at orders 1, 2, 4, 5 and 6 and wrong at 3, 7, 8 and from 9 up. The band function has the same table
  of poles and the same gain, and is wrong at all 20 designs of the dataset (part 143).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::bessel;

// |H(e^{jw})| of b/a (b, a in powers of z^-1)
fn mag(b: &[f64], a: &[f64], w: f64) -> f64 {
    let (mut nr, mut ni, mut dr, mut di) = (0.0, 0.0, 0.0, 0.0);
    for (k, c) in b.iter().enumerate() { nr += c * (w * k as f64).cos(); ni -= c * (w * k as f64).sin(); }
    for (k, c) in a.iter().enumerate() { dr += c * (w * k as f64).cos(); di -= c * (w * k as f64).sin(); }
    ((nr * nr + ni * ni) / (dr * dr + di * di)).sqrt()
}

fn main() {
    // Bessel lowpass filters with the cutoff 0.2 (Nyquist = 1); the gain at 0 must be 1.
    for order in [1, 2, 3, 4, 9] {
        let (b, a) = bessel(order, 0.2, "lowpass").unwrap();
        println!("order {order}: |H(0)| = {:.6e}", mag(&b, &a, 0.0));
        if order < 4 {
            println!("  b = {b:?}\n  a = {a:?}");
        }
    }
}
```

Output:

```text
order 1: |H(0)| = 2.649839e0
  b = [0.6498393924658126, 0.6498393924658126]
  a = [1.0, -0.5095254494944288]
order 2: |H(0)| = 6.673401e0
  b = [0.42229123600033636, 0.8445824720006727, 0.42229123600033636]
  a = [1.0, -1.07222952860074, 0.3253485848330697]
order 3: |H(0)| = 1.629969e1
  b = [0.27442148024609564, 0.823264440738287, 0.823264440738287, 0.27442148024609564]
  a = [1.0, -1.5709628743474155, 0.8924925293660092, -0.18684170927329757]
order 4: |H(0)| = 4.159375e1
order 9: |H(0)| = 3.497710e3
```

## Expected

SciPy's definition (`besselap` with norm "phase", `lp2lp`, `bilinear_zpk`) in mpmath at 50 digits, for
order 3:

- b = [0.016450876442181975, 0.049352629326545924, 0.049352629326545924, 0.016450876442181975]
- a = [1.0, -1.6436246357718478, 0.9841228941698575, -0.20889124686055402]

SciPy 1.18.1 agrees with them to 2.5e-16. |H(0)| is 1 for every order.

## Fix

Milestone 12, part 143 (2026-12-25): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held,
not submitted (rule 8). The poles are the roots of the reverse Bessel polynomial
(Thomson 1949) for every order, divided by the n-th root of theta(0) as before (SciPy's norm "phase"), and all four filter types
go through `design_from_prototype`, the function of findings 250 and 251. Fixed in full: checked as
`scirs2_signal_fix::filter::iir::bessel::bessel` and `bessel_bandpass_bandstop`
([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)), all 40 points of the new dataset `bessel` pass (all 40
failed), worst 9.8e-15.

Off-grid (scratch scan against mpmath, `default_rng(14308)`, tolerance 1e-13 of the largest coefficient): 2,000 random designs of all four
types, up to order 12 (6 for the band filters): the release is wrong at all, the fix at none (worst 3.2e-14, as SciPy's 3.1e-14).
The roots get sensitive with the order: among 400 designs up to order 25 (`default_rng(5)`) the fix is beyond the
tolerance at one, of order 22, by 1.1e-13; SciPy at five, by up to 3.6e-13.

## Notes

- Root causes (`src/filter/iir/bessel.rs`): the gain is the one of an analog prototype whose poles have the product 1
  and is never multiplied by the bilinear transform's factor. The table of poles for order 3 mixes up
  two of its numbers: it has -0.9416 +- 0.7456i and -0.7456, and the poles are -0.7456 +- 0.7114i and -0.9416. The table for
  orders 7 and 8 has wrong digits (up to 2.1e-2 and 1.6e-4 in a). From order 9 up the poles lie on a circle like a Butterworth
  filter's ("approximate", says a comment, but not the documentation), which gives a up to 0.8 off.
- Off-grid (checklist step 4; scratch scan against mpmath, `default_rng(25201)`): 400 random lowpass and highpass designs of
  orders 1 to 12, tolerance 1e-13 of the largest coefficient: b is wrong at all 400, a at 244 (every design of orders 3, 7,
  8 and 9 to 12, and none of the others, worst 8.0e-16).
- Arbiter route (checklist step 2): `test_bessel_finding_values` designs orders 1 to 12 from the roots of the reverse
  Bessel polynomial at 50 digits and compares the response with theta(0) / theta(s), which needs no root
  (1e-35). It checks the coefficients above and that the crate's fail. Second opinion (step 3): SciPy, at every order, in the
  same test.
- Dataset (part 143): `reference/data/bessel.jsonl`, orders 1 to 10 in all four filter types, judged by array rule C; its route
  is checked without any root by `test_bessel_response_is_that_of_the_reverse_bessel_polynomial`. `bessel` has no row in the gap
  map's scores.
- A lead, not a finding: `filter::ellip` of an even order has the gain 1 at frequency 0, where SciPy's has the
  ripple's lower end, 10^(-rp/20). Its source says that this is meant, so it is another convention and not an error.
