# 093: find_peaks reports different peaks from SciPy on plateaus, steps and with distance plus prominence

- **Crate / version:** find_peaks 0.1.5 (`PeakFinder::find_peaks`)
- **Severity:** high (silently different peak sets on integer-valued or quantized data;
  963 of 1,000 random integer series differ)
- **Status:** approved (Claude, checklist complete, 2026-12-14)
- **Affected inputs:** 7 of 36 points of `reference/data/find_peaks.jsonl` and 7 of 27
  points of `reference/data/argrelmax.jsonl`; the exact lists are `FIND_PEAKS` and
  `ARGRELMAX` in `crates/check-find-peaks/src/expected.rs`, and the report is
  `reports/find_peaks-0.1.5.md`. Series with equal neighbouring values (flat steps,
  plateaus), plateaus with a threshold, distance combined with prominence, and a NaN, +inf
  or -inf first value. Continuous-valued data without ties gives the same peaks as SciPy
  (0 of 1,000 differ). Heights and prominences of the peaks that both report agree
  exactly.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add find_peaks@=0.1.5
use find_peaks::PeakFinder;
fn mids(y: &[f64], f: impl Fn(&mut PeakFinder<f64, usize>)) -> Vec<usize> {
    let mut pf = PeakFinder::new(y);
    f(&mut pf);
    let mut v: Vec<usize> = pf.find_peaks().iter().map(|p| p.middle_position()).collect();
    v.sort();
    v
}
fn main() {
    println!("{:?}", mids(&[0.0, 5.0, 3.0, 3.0, 1.0], |_| {}));
    println!("{:?}", mids(&[5.0, 5.0, 4.0, 6.0, 2.0], |_| {}));
    println!("{:?}", mids(&[0.0, 2.0, 2.0, 0.0], |_| {}));
    println!("{:?}", mids(&[0.0, 11.0, 9.5, 9.5, 9.5, 10.0, 0.0, 8.0, 0.0],
                          |p| { p.with_min_prominence(1.0); p.with_min_distance(3); }));
    println!("{:?}", mids(&[0.0, 3.0, 3.0, 3.0, 0.0], |p| { p.with_min_difference(0.5); }));
}
```

## Expected

| Input (options) | Crate | SciPy `find_peaks` (exact rule) |
|---|---|---|
| [0, 5, 3, 3, 1] | [1, 3] | [1] (3, 3 is a step down, not a peak) |
| [5, 5, 4, 6, 2] | [1, 3] | [3] (a plateau touching the edge is not a peak) |
| [0, 2, 2, 0] | [2] | [1] (middle of an even plateau rounds down) |
| [0, 11, 9.5, 9.5, 9.5, 10, 0, 8, 0] (prominence >= 1, distance >= 3) | [1, 7] | [1] |
| [0, 3, 3, 3, 0] (threshold 0.5) | [2] | [] |

Peak indices are exact (rule C, `docs/conventions.md`, "Arrays"); the reference is SciPy's
documented definition, decided exactly on the double inputs.

## Checklist

1. **Reproduced** (part 63, 2026-12-11) with the program above in a fresh `cargo new`
   project, find_peaks 0.1.5; part 63d added the non-finite first value.
2. **Arbiter checked** (part 80, 2026-12-14): the datasets `find_peaks` and `argrelmax`
   decide every peak exactly (comparisons of doubles, differences as exact fractions;
   mpmath at 50 and 100 digits only forms the prominences). The route is tested in
   `reference/tests/test_functions.py` against a second, brute-force reading of the
   definitions (peaks as maximal runs of equal samples, prominence from the nearest higher
   sample, distance as "keep when no kept peak is closer", argrelmax by padding each end
   with itself), on the grid and on 300 random whole-number arrays per test
   (`random.Random(80)` to `(82)`), and against SciPy itself on those arrays, where its
   double arithmetic is exact.
3. **Second opinion:** SciPy 1.18.1 `find_peaks` and `argrelmax` give the expected
   positions at every point of both datasets.
4. **Off-grid confirmation:** the scans in "Notes" (seeds 11, 12 and 63).
5. **Root cause:** in "Notes".

How the crate is called (`crates/check-find-peaks/src/verify.rs`): on `find_peaks` the
options map to `with_min_height`, `with_min_difference` (threshold), `with_min_distance`
(ceil of the distance) and `with_min_prominence` (always set, 0 when the point has none,
so that prominences are returned); positions are `Peak::middle_position`, sorted. On
`argrelmax` the crate's peaks with `with_max_plateau_size(1)` are its strict local maxima:
that call still fails on steps (a step down is reported as a peak of width 1), on a plateau
touching the start, and on a non-finite first value.

## Fix

Milestone 12, part 115 (2026-12-25): [the find_peaks patch](../fixes/find_peaks/0001-Fix-steps-plateaus-and-the-order-of-distance-and-pro.patch),
held, not submitted (rule 8). A peak is a run of equal values between two lower neighbours (so no zero is
needed, which was NaN for a first value that is not finite); the middle of an even plateau rounds
down, as the documentation of `middle_position` says; the distance is filtered before the
prominence; and of equal heights the last goes first, where the order was arbitrary. Checked as
`find_peaks_fix` ([reports/find-peaks-fix-0.1.0.md](../reports/find-peaks-fix-0.1.0.md)): every point of
both datasets is right (7 of 36 and 7 of 27 were wrong), the prominences exactly.

**One method keeps its meaning.** `with_min_difference` limits the difference at the edges of a
plateau, and an upstream test (`plateau_with_diff`) asks for that. SciPy's `threshold` is the difference at
the middle point, which is 0 on a plateau. So the patch leaves that method alone and adds
`with_min_threshold` and `with_max_threshold`, which are SciPy's. The report shows both: the old
method as `threshold` still differs at one point ([0, 3, 3, 3, 0]), an expected failure under this finding.

Off-grid (scratch scan, `default_rng(11501)`): 6,000 random series, half of small whole numbers
(3 to 40 samples) and half normal (3 to 200), one in ten with values that are not finite, with random lower
and upper limits of height, threshold, distance, prominence and plateau size, compared with SciPy 1.18.1 in
positions, prominences, heights and plateau edges, all exactly: the release differs at 1,702 (1,437 of
the 3,000 whole-number series), the fix at none. At the 4,298 where the release is right the
fix gives the same peaks with the same bits in the same order. Where equal heights compete for a
distance, SciPy's answer depends on NumPy's sort, which on processors with AVX2 is not a stable one; the scan ran
without AVX2, and the fix gives the answer of a stable sort. With `with_min_difference` and `with_max_difference`
on 2,000 series without ties (`default_rng(11502)`) nothing changes.

## Notes

- The crate's prominences are right wherever both report the same peak (no element of
  `prominences` fails at any point).
- Root causes (`src/lib.rs`): `:114` and `:181`/`:198` (the default difference limit 0
  is inclusive, so equal neighbours count as rises and the backward difference is reset);
  `:39` (`middle_position` takes the upper middle); `:181-198` (threshold applied at the
  plateau edges, not to the plateau); `:387`/`:394` (prominence is filtered before distance,
  SciPy does distance first); `:284` (`sort_unstable` makes the distance tie order
  arbitrary).
- Off-grid (scratch scans): integer series 0..5 of length 50, `default_rng(11)`: 963 of 1,000
  differ; normal floats, `default_rng(12)`: 0 of 1,000 differ.
- Gap-map row `scipy.signal.find_peaks`.

- Part 63d (2026-12-11) checked `PeakFinder::find_peaks` against `scipy.signal.argrelmax`
  (gap-map row `scipy.signal.argrelmax`): besides the plateau and step differences above, a NaN,
  +inf or -inf first value removes every peak, and a plateau of +inf is never reported.
  `PeakFinder::new(&[f64::NAN, 0.0, 1.0, 0.0]).find_peaks()` is empty (SciPy `find_peaks` and
  `argrelmax` report index 2); `[0.0, inf, inf, 0.0]` gives no peak (SciPy `find_peaks` reports
  the plateau 1..3). Cause: `src/lib.rs:107` takes `y[0] - y[0]` as zero, which is NaN for a
  non-finite y[0], and it becomes the default lower limit at line 114, so the `>=` tests at
  lines 64-65 never pass; for the +inf plateau, line 177 computes inf - inf = NaN. Scan: Python
  `random.Random(63)`, 2,000 arrays of 20 normal values per pattern: a non-finite first value
  loses every peak in 2,000 of 2,000; a +inf pair inside differs in 2,000 of 2,000; a single
  interior NaN or +inf, 0 of 2,000.
