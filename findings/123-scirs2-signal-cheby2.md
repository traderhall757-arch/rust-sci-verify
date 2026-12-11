# 123: scirs2-signal cheby2 designs filters with almost no stopband attenuation

- **Crate / version:** scirs2-signal 0.6.6 (`filter::cheby2`)
- **Severity:** high (the 40 dB filter below has gain about 1.003 at every frequency)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every design checked (lowpass and highpass, orders 1 to 12, attenuation 10 to 100 dB): the stopband gain is 10 to 10,000 times the requested 10^(-rs/20). Bandpass and bandstop share the prototype code but were not checked.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::filter::cheby2;

// |H(e^{jw})| of b/a (b, a in powers of z^-1)
fn mag(b: &[f64], a: &[f64], w: f64) -> f64 {
    let (mut nr, mut ni, mut dr, mut di) = (0.0, 0.0, 0.0, 0.0);
    for (k, c) in b.iter().enumerate() { nr += c * (w * k as f64).cos(); ni -= c * (w * k as f64).sin(); }
    for (k, c) in a.iter().enumerate() { dr += c * (w * k as f64).cos(); di -= c * (w * k as f64).sin(); }
    ((nr * nr + ni * ni) / (dr * dr + di * di)).sqrt()
}

fn main() {
    // 4th-order Chebyshev II lowpass, 40 dB stopband attenuation, stopband edge 0.3 (Nyquist = 1)
    let (b, a) = cheby2(4, 40.0, 0.3, "lowpass").unwrap();
    println!("b = {:?}\na = {:?}", b, a);
    let pi = std::f64::consts::PI;
    for f in [0.0, 0.3, 0.5, 0.8, 1.0] {
        println!("|H| at {f}*Nyquist = {:.6e}", mag(&b, &a, f * pi));
    }
    println!("expected |H| at and beyond 0.3*Nyquist: <= 10^(-40/20) = 1.0e-2");
}
```

Output:

```text
b = [1.0, -0.5097106477983899, 1.405193534343573, -0.5097106477983899, 1.0]
a = [1.0, -0.5108712449498063, 1.4005035430191466, -0.5051647833296014, 0.9933169676908875]
|H| at 0*Nyquist = 1.003359e0
|H| at 0.3*Nyquist = 1.003347e0
|H| at 0.5*Nyquist = 1.003316e0
|H| at 0.8*Nyquist = 1.003339e0
|H| at 1*Nyquist = 1.003347e0
expected |H| at and beyond 0.3*Nyquist: <= 10^(-40/20) = 1.0e-2
```

## Expected

SciPy's definition (`cheb2ap`, `lp2lp`, `bilinear_zpk`, then polynomial expansion) computed in
mpmath at 50 digits (same doubles at 100):

- b = [0.018267424020139672, -0.009311100530913264, 0.025669266122212743, -0.009311100530913264, 0.018267424020139672]
- a = [1.0, -2.6566257090265157, 2.8076073961961803, -1.3628990956390825, 0.25549932157008337]

|H| at 0, 0.3, 0.5, 0.8 and 1 times Nyquist is 1, 0.01, 0.00538, 0.00787, 0.01: the gain at
the stopband edge is exactly 10^(-40/20). SciPy 1.18.1 agrees with these coefficients to
2.5e-15.

## Notes

- Root cause (`src/filter/iir/chebyshev.rs`): line 332 computes
  `ln(sqrt(eps + eps^2 + 1)) / N`; the prototype needs asinh(1/eps)/N. Line 351 puts a zero at
  `1 / cos(theta)`, which is about 1.6e16 for odd orders (theta = pi/2); SciPy drops it.
  Lines 361 and 367 fix the gain at 1, so b is never scaled to unit passband gain. A float
  emulation of these lines reproduces the crate to 8.9e-16; with the three fixes it matches
  SciPy to 3.5e-15.
- Off-grid (part 63d scratch scan, numpy `default_rng(63)`, 200 designs: order 1..12, rs
  uniform in 10..100 dB, Wn uniform in 0.05..0.95, lowpass or highpass): 200 of 200 differ from
  SciPy by more than 1e-6 (smallest 0.157), and none has its stopband-edge gain within 1% of
  10^(-rs/20).
- Gap-map row `scipy.signal.cheby2` (`docs/gap-map/spot-checks.csv`).
