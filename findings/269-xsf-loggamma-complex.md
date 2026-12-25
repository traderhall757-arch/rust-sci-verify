# 269: xsf complex loggamma loses digits for a subnormal imaginary part next to a pole

- **Crate / version:** xsf 0.8.0 (`loggamma(z)` with a complex argument, a port of SciPy's)
- **Severity:** low (at most 6.8e-5 off, and only for |y| below about 1e-314 next to a pole)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** 10 of the 2,120 points of `reference/data/loggamma_complex.jsonl` (one complex number, tolerance 1e-13; list `LOGGAMMA_COMPLEX` in `crates/check-xsf/src/expected.rs`): y = +-5e-324 at x = 0, -1, -2, -5 and -1e10. Every other point is right, also next to the zeros at 1 and 2.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0 && cargo add num-complex@=0.4.6
use num_complex::Complex64;
fn main() {
    for (x, y) in [(0.0, 5e-324), (-1.0, 5e-324), (-5.0, -5e-324), (-1.0, 1e-320), (-1.0, 1e-310)] {
        let w = xsf::loggamma(Complex64::new(x, y));
        println!("loggamma({x} + {y:e}i) = {:e} {:e}i", w.re, w.im);
    }
}
```

Output:

```text
loggamma(0 + 5e-324i) = 7.444861895185626e2 -1.5707963267948966e0i
loggamma(-1 + 5e-324i) = 7.444861895185626e2 -4.71238898038469e0i
loggamma(-5 + -5e-324i) = 7.396986977757805e2 1.727875959474386e1i
loggamma(-1 + 1e-320i) = 7.368271753959633e2 -4.71238898038469e0i
loggamma(-1 + 1e-310i) = 7.138013788281542e2 -4.71238898038469e0i
```

## Expected

| Input z | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 5e-324i | 744.4861895185626 - 1.5707963267948966i | 744.4400719213812 - 1.5707963267948966i | as the crate (also wrong) |
| -1 + 5e-324i | 744.4861895185626 - 4.71238898038469i | 744.4400719213812 - 4.71238898038469i | as the crate (also wrong) |
| -5 - 5e-324i | 739.6986977757805 + 17.27875959474386i | 739.6525801785992 + 17.278759594743864i | as the crate (also wrong) |
| -1 + 1e-320i | 736.8271753959633 - 4.71238898038469i | 736.8272408909739 - 4.71238898038469i | as the crate (also wrong) |
| -1 + 1e-310i (right) | 713.8013788281542 - 4.71238898038469i | 713.8013788281542 - 4.71238898038469i | 713.8013788281543 - 4.71238898038469i |

SciPy 1.18.1 returns the same numbers. Second opinion: log Gamma(z) = -log z - gamma z + ... at 0, so its real part at 5e-324i is -log(5e-324) = 744.44007192138126.

## Notes

- **Root cause** (`src/xsf/loggamma.rs`): the reflection formula takes the logarithm of sin(pi z), and next to a pole that is pi y, a product that keeps only a few bits when it is subnormal: pi times 2^-1074 rounds to 3 times 2^-1074, and log(pi / 3) = 0.0461 is the error in the table.
- Arbiter: mpmath at 50 and at 100 digits rounds to the same double at every point (the generator checks it), and the route is tested against independent ones in `reference/tests/test_functions.py`: the recurrence with Stirling's series, mpmath's own reflection far to the left, and the series at 0, 1 and 2.
- Off-grid (scratch scans, not committed, rule 6; the dataset's route at 50 digits): Python `random.Random(11808)`, 3,000 points at the poles 0 to -1e6 with |y| from 5e-324 to 1e-290: 735 fail, all with |y| below 7.7e-315, by at most 6.8e-5; SciPy fails the same 735, scirs2-special 708. `random.Random(11801)`, 4,000 points over the plane and next to 1 and 2: none fails.
- No patch is written here; nothing was sent to the crate's authors.
