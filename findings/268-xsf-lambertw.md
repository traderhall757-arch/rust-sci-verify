# 268: xsf lambertw has an imaginary part three times too large for huge z next to the real axis, and is infinite at the smallest z

- **Crate / version:** xsf 0.8.0 (`lambertw(z, k, tol)`, a port of SciPy's)
- **Severity:** medium (silently wrong, but only with numbers beyond 1e150 or below 1e-150: at most medium, owner's answer 10)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs**, with SciPy's default tolerance 1e-8 (1e-12 and 1e-15 fail the same points): 40 of the 1,821 points of `reference/data/lambertw.jsonl` and 14 of the 1,910 of `reference/data/lambertw_near.jsonl` (1e-13; lists `LAMBERTW` and `LAMBERTW_NEAR` in `crates/check-xsf/src/expected.rs`). The real versions `lambertw0` and `lambertwm1` pass at every point, also where SciPy loses digits next to -1/e.
  1. **k = 0, x > 0, where y / x^2 is below about 1e-314** (for example 1e270 + i; then x is above 1e150 or the imaginary part below 1e-150): the imaginary part is about 3 times the true one. The number as a whole is right, because that part is tiny: it is wrong only in the older dataset, which judges each part.
  2. **|z| = 5e-324, k = +-1:** infinities and NaN instead of about -751 (off the grid, 1e-11 off at |z| = 1e-313).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.8.0 && cargo add num-complex@=0.4.6
use num_complex::Complex64;
fn main() {
    for (k, x, y) in [(0, 1e300, 1.0), (0, 1e270, 1.0), (0, 1e20, 1e-300), (1, 0.0, 5e-324), (-1, 5e-324, 0.0), (1, 1e-300, 1e-300)] {
        for tol in [1e-8, 1e-15] {
            let w = xsf::lambertw(Complex64::new(x, y), k, tol);
            println!("W_{k}({x:e} + {y:e}i), tol {tol:e} = {:e} {:e}i", w.re, w.im);
        }
    }
}
```

Output:

```text
W_0(1e300 + 1e0i), tol 1e-8 = 6.842472086297608e2 2.991241687687995e-300i
W_0(1e300 + 1e0i), tol 1e-15 = 6.842472086297608e2 3.985417159492296e-300i
W_0(1e270 + 1e0i), tol 1e-8 = 6.152759043162833e2 2.9902618238808367e-270i
W_0(1e270 + 1e0i), tol 1e-15 = 6.152759043162833e2 3.9837870261547954e-270i
W_0(1e20 + 1e-300i), tol 1e-8 = 4.2306755091738395e1 3.7737e-320i
W_0(1e20 + 1e-300i), tol 1e-15 = 4.2306755091738395e1 3.7737e-320i
W_1(0e0 + 5e-324i), tol 1e-8 = NaN infi
W_1(0e0 + 5e-324i), tol 1e-15 = NaN infi
W_-1(5e-324 + 0e0i), tol 1e-8 = inf NaNi
W_-1(5e-324 + 0e0i), tol 1e-15 = inf NaNi
W_1(1e-300 + 1e-300i), tol 1e-8 = -6.969757208024578e2 3.9326331820382756e0i
W_1(1e-300 + 1e-300i), tol 1e-15 = -6.969757208024578e2 3.932633182038275e0i
```

## Expected

| Input | Crate (tol 1e-8) | mpmath (true value) | SciPy |
|---|---|---|---|
| W_0(1e300 + i) | 684.2472086297608 + 2.991241687687995e-300i | 684.2472086297608 + 9.985406726398788e-301i | as the crate (also wrong) |
| W_0(1e270 + i) | 615.2759043162833 + 2.9902618238808367e-270i | 615.2759043162833 + 9.983773501559996e-271i | as the crate (also wrong) |
| W_1(5e-324i) | NaN + inf i | -751.0615793017686 + 4.7186715670773856i | as the crate (also wrong) |
| W_-1(5e-324) | inf + NaN i | -751.0615683230378 - 3.145781075435271i | as the crate (also wrong) |

SciPy 1.18.1 returns the same numbers, so the second opinion is another route: Im W_0(x + iy) = y W_0(x) / (x (1 + W_0(x))) + O(y^2) (`test_lambertw_near_real_axis_matches_first_order_expansion`), and L - log L with L = log z + 2 pi i k for tiny z (`test_lambertw_near_satisfies_its_defining_equation_on_its_branch`).

## Notes

- **Root cause of 1** (`src/xsf/lambertw.rs`, `lambertw_c64`): the step uses z e^-w. Its imaginary part is x Im(e^-w) + y Re(e^-w), and the two nearly cancel at the solution, but Im(e^-w) = -e^(-Re w) sin(Im w) is about 1/x times y/x and underflows to 0. So every step adds the true imaginary part once more: about 2, 3 and 4 times it after 1, 2 and 3 steps (**confirmed** with a copy of the loop, which goes on to 7 times after 6 steps).
- **Root cause of 2:** e^w is subnormal or 0 there, and the step divides by it.
- Arbiter: mpmath at 50 and at 100 digits rounds to the same double at every point (the generator checks it), and the route is tested against independent ones in `reference/tests/test_functions.py`: the first-order expansion next to the real axis, the defining equation and the range of each branch.
- Off-grid (scratch scans, not committed, rule 6; the datasets' routes): Python `random.Random(11806)`, 1,500 points with k = 0, x from 1 to 1e300 and y / x from 1e-40 to 1: 39 fail, all with x above 3.6e278 and y / x below 3.5e-17, with -0.9 to 3 times the true imaginary part; SciPy returns the same bits at all 1,500. `random.Random(11810)`, 3,000 points with x from 10 to 1e300 and y / x down to 1e-300: 1,372 fail, exactly those with y / x^2 below about 1e-314, and at each x is above 1e150 or the true imaginary part below 1e-150; as one complex number none fails. `random.Random(11802)`, the 5,320 points of finding 263: 2 fail, both with |z| below 1e-312, by at most 1e-11.
- No patch is written here; nothing was sent to the crate's authors.
