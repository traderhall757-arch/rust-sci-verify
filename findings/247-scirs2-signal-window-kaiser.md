# 247: scirs2-signal window::kaiser is 0 at both ends and good to 1e-7 only

- **Crate / version:** scirs2-signal 0.6.6 (`window::kaiser(m, beta, sym)`)
- **Severity:** high (silently wrong: the ends are 0 instead of 1/I0(beta), which is 0.44 at
  beta 2 and 1 at beta 0)
- **Status:** approved (Claude, checklist complete, 2026-12-24; found in part 112 while fixing
  finding 092)
- **Affected inputs:** every length from 2 and every beta. The first sample (and the last of a
  symmetric window) is 0; the others are up to 3.8e-8 off.

The crate has two Kaiser windows. `get_window("kaiser", ..)` uses
`window::families::exponential::kaiser`, which finding 092 covers. The path a user writes,
`scirs2_signal::window::kaiser`, is this second one, from `src/window/kaiser.rs`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6
use scirs2_signal::window::kaiser;
fn main() {
    println!("{:?}", kaiser(4, 8.6, true).unwrap());
    println!("{:?}", kaiser(3, 2.0, true).unwrap());
    println!("{:?}", kaiser(3, 0.0, true).unwrap());
}
```

Output:

```text
[0.0, 0.6304119232440184, 0.6304119232440184, 0.0]
[0.0, 1.0, 0.0]
[0.0, 1.0, 0.0]
```

## Expected

| Input | Crate | mpmath | SciPy `windows.kaiser` |
|---|---|---|---|
| kaiser(4, 8.6) | [0, 0.6304119232440184, 0.6304119232440184, 0] | [0.0013325139979024198, 0.6304119273359409, 0.6304119273359409, 0.0013325139979024198] | agrees within the tolerance |
| kaiser(3, 2) | [0, 1, 0] | [0.43867627983704874, 1, 0.43867627983704874] | agrees (0.43867628) |
| kaiser(3, 0) | [0, 1, 0] | [1, 1, 1] | [1, 1, 1] |

## Fix

Part 112 (2026-12-24): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-and-fi.patch), held, not
submitted (rule 8). `window::kaiser` calls the window of finding 092, whose I0 the patch
computes to full precision. Either sign of beta is accepted, as before (I0 is even). Checked as
`scirs2_signal_fix::window::kaiser` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)):
all 27 points pass (26 failed), worst 5.6e-16.

## Notes

- Root cause: `src/window/kaiser.rs:55-61` returns 0 wherever 1 - x^2 is not above 0, that is at
  x = -1 and 1, where the formula gives I0(0) / I0(beta) = 1 / I0(beta). The errors inside come from
  `scirs2_special::i0`, a polynomial with coefficients of 8 digits (Abramowitz and
  Stegun 9.8.1 and 9.8.2).
- Dataset: the 27 Kaiser points of `reference/data/get_window.jsonl` (beta 8.6; part 81). The crate
  is wrong at the 26 with a length above 1 (`crates/check-scirs2-signal/src/expected.rs`).
- Arbiter route (checklist step 2): the dataset's, `mpmath.besseli` against the power series of I0
  (`test_windows_match_independent_routes`). Second opinion (step 3): SciPy agrees at every point.
- Off-grid (step 4; scratch scan): every length from 2 to 100, symmetric and periodic, at beta 8.6,
  and 500 random cases (numpy `default_rng(24701)`, beta 10^u with u uniform in -3..2.8): wrong at all
  698, the first sample 0 at all 698, the samples inside at most 3.8e-8 off.
- A lead, not a finding: `kaiser_bessel_derived` (`src/window/kaiser.rs:95`, also a name of
  `get_window`) starts from this window and then takes cosine sums where the definition takes
  running sums: `kaiser_bessel_derived(4, 8.6, true)` is [0.688, 0, 0, 0], SciPy's is
  [0.036, 0.999, 0.999, 0.036]. No dataset covers it and the patch does not fix it.
