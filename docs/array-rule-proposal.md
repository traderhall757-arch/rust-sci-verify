# Proposal: a rule for judging array results

Status: **approved, option C** (owner, 2026-12-12: "C"); **in force since
part 80** (Milestone 8, 2026-12-14): option C and the shared rules are in
`docs/conventions.md` ("Arrays"), the data format in `docs/data-format.md`,
the judging in `crates/harness/src/compare.rs`, and the first array datasets
are `find_peaks` and `argrelmax`. Written in the Milestone 6 follow-up, part
69 (2026-12-12). The "4 x SciPy" allowances are dropped, and draft finding
127 is re-judged under C when `detrend` gets its dataset. Nothing goes to any
other project (rule 8 in `CLAUDE.md`).

## The question

Roadmap steps 3 and 4 (`docs/roadmap.md`, "Order after Milestone 6") are
functions that return whole arrays: `hilbert`, the windows, `welch`,
`periodogram`, `detrend`, `find_peaks`, the filters, `cumulative_trapezoid`,
`rankdata`, `zscore`, the interpolators. The conventions judge one number
against one correctly rounded mpmath value. The data format already stores
every output as a list (`docs/data-format.md`), and the harness compares
lists element by element, but no rule says when a whole returned array
counts as right. Part 63's spot checks used four different allowances for
array rows (1e-13 per element, 1e-13 "normwise", max(1e-13, 4 x SciPy)
normwise, exact index sets; `docs/gap-map/spot-checks.csv`), chosen row by
row. Before the first array dataset is committed, one rule has to be
written into `docs/conventions.md`.

Which rule should judge an array element (or a whole array) against
mpmath?

**Recommendation: option C, per element with a scale from the
mathematics** (reasons under "Recommendation"). **Decided:** the owner
chose option C on 2026-12-12.

## Why arrays are harder than scalars

Two things that are rare for scalar functions are normal for arrays:

1. **Elements that are exactly or nearly zero.** A periodogram's bin at
   frequency 0 after the mean is removed is exactly 0; a filter's output
   crosses zero; a second difference of smooth data cancels; a Blackman
   window's end points are 0.42 - 0.5 + 0.08 = 0. A correct double-precision
   computation leaves a rounding residue there (SciPy's Blackman window
   gives -1.39e-17 at both ends), and relative to a true value of 0 any
   residue is infinitely wrong.
2. **Elements of very different size in one array.** A spectrum can span
   20 or more decades; a bin far below the peak can still be computed to
   good relative accuracy, and a bug can live only in such bins.

A rule that is too strict on (1) fails correct crates and SciPy; a rule that
is too loose on (2) passes real bugs. The three options below differ only in
how they balance the two.

## Rules every option shares

These are needed whichever option is chosen, and none of them is new in
spirit: they apply the scalar conventions to each element.

1. **Shape first.** Each output must have exactly the length (and shape) of
   the reference. A different length is crate wrong, without comparing the
   overlap (part 63: sci-rs `butter_dyn` pads b and a, draft finding 095;
   scirs2-fft pads to a power of two, draft finding 091).
2. **Complex values are judged by modulus**: |v - r| against |r|, never the
   real and imaginary parts apart (an analytic signal's imaginary part is
   often exactly 0).
3. **Non-finite elements use the scalar rules per element.** The generator
   tags elements (`pole`, `overflow`) by rule; at a tagged element NaN, an
   infinity (with the true sign at `overflow`) is a convention difference,
   a finite value is crate wrong. An untagged element that is NaN or
   infinite is crate wrong. An `Err` for the whole call is accepted only
   where the point is tagged; a panic never.
4. **Index outputs are exact.** Peak positions, `argrelmax`, sort orders
   and other integer outputs must equal the reference exactly (as sets where
   order does not matter). The reference decides every comparison exactly
   on the double inputs (mpmath or exact rationals). Where a decision rests
   on a computed quantity (a prominence, a threshold test) whose exact value
   lies within rounding of the threshold, the generator tags the point by
   rule (a new tag, proposed name `near-threshold`, verdict Skipped like
   `unstable-reference`), because double precision cannot decide it. This
   tag is part of whichever option is chosen.
5. **Several outputs are judged separately** (`welch` gives `f` and `Pxx`),
   each with its own rule and tolerance from its own mathematics. A point
   fails when any element of any output fails.
6. **Reports and expected failures stay per point.** One call with one
   input array is one point. The report shows, for a failing point, the
   worst element (index, crate value, reference, error) and how many
   elements fail. Expected-failure lists keep naming whole points.
7. **No allowance from SciPy.** The tolerance comes from the mathematics,
   as for scalars ("Tolerances" in `docs/conventions.md`). Part 63's
   "4 x SciPy" allowances made SciPy a judge, which rule 5 in `CLAUDE.md`
   reserves for mpmath; they are replaced when each row gets its dataset.

## The options

Write r_i for the correctly rounded mpmath value of element i, v_i for the
crate's value and T for the dataset's tolerance (set from the mathematics,
as today; 1e-13 in every test below).

### A: each element as a scalar

|v_i - r_i| <= T max(|r_i|, 2.2e-308) for every element: the scalar rule,
unchanged, applied element by element. This is what the harness's list
comparison does today.

- **For:** no new idea; strict in every element, so it misses nothing.
- **Against:** it fails correct answers wherever an element is zero or
  cancels. Every Blackman window, every mean-removed periodogram's zero
  bin, every filter output near a zero crossing and every second difference
  of smooth data fails, SciPy included. Living with that needs hand-made
  exceptions per element, which the conventions forbid ("assigned by rules,
  never by hand").

### B: the whole array at once (normwise)

max_i |v_i - r_i| <= T max_i |r_i| per output: the largest error measured
against the largest value. Part 63 used this for filters and transforms.

- **For:** simple; never trips on zeros or cancellation.
- **Against:** blind to errors in elements far below the largest one. Any
  element smaller than T times the peak can be anything, even zero or of the
  wrong sign, and still pass. Spectra are exactly where this happens, and
  spectra are most of roadmap step 3. It also fails correct answers where
  the whole output is ill-conditioned (detrending data on a large offset),
  so it still needs a per-dataset tolerance from the conditioning.

### C: each element, with a scale from the mathematics (recommended)

|v_i - r_i| <= T max(|r_i|, s_i), where s_i is a **scale** the generator
computes for each element from the function's definition: the size of the
quantities the element is built from, so that T s_i is the error that
rounding in a sound double-precision evaluation can cause. Examples:

| Function | Scale s_i |
|---|---|
| a sum, convolution or other linear map y = A x | sum_j \|A_ij\| \|x_j\| (the same map on absolute values) |
| `detrend` ("constant") | \|x_i\| + mean \|x\| |
| `cumulative_trapezoid` | the running trapezoid sum of \|y\| \|dx\| |
| `hilbert` (linear in x) | sum_j \|A_ij\| \|x_j\| with A the analytic-signal matrix |
| `periodogram` bin c \|X_k\|^2 | c (2 \|X_k\| S + T S^2), S = sum_j (\|x_j\| + \|mean\|) |
| a window w = sum_m a_m cos(m t) | sum_m \|a_m\| \|cos(m t)\| |
| a recursive filter | the input's scale through \|h\|, plus each section's rounding through its noise gain (to derive per filter) |

Where nothing cancels, s_i <= |r_i| and the rule is exactly the scalar
rule; scalar datasets are unaffected. Each array dataset stores its scale
as one more list beside the mpmath values, documents its formula in the
header, and tests it in `reference/tests/test_functions.py` (for example by
perturbing the inputs and the intermediate results by 2^-53 in mpmath and
checking that the outputs move by less than s_i times a few 2^-53). Only two
or three digits of s_i matter.

- **For:** strict where the answer is determined (a small but
  well-conditioned bin is judged by its own size), lenient exactly where
  rounding makes the answer undetermined (zeros, cancellation), and the
  leniency comes from the mathematics, not from SciPy, in the same way the
  scalar tolerances come from condition numbers.
- **Against:** the most work: each function needs its scale written,
  justified and tested, like a condition number. Recursive filters and
  anything iterative need care. The data files grow by one list per output.
  Harness change: one comparison function (small).

## Test on rows part 63 already checked

Thirteen calls on five rows from part 63 (17 outputs), with the crate at
the version pinned in `docs/gap-map/rust-match.csv`, SciPy 1.18.1, and
mpmath at 60 digits from the definition (direct sums, direct DFT, the
filter recursion on the exact double coefficients). Scales as in the table
above (for `sosfilt`, the input's scale through \|h\| only). T = 1e-13 for
all three options. Each cell gives the verdict and the worst element's
error divided by its allowance (pass at 1 or below).

| Case (row, crate) | What is known | A: crate / SciPy | B: crate / SciPy | C: crate / SciPy |
|---|---|---|---|---|
| `convolve` (ndarray-conv 0.6.1): 1000 + sin(2 pi i/50), kernel [1/3, -2/3, 1/3] | crate right (equal to SciPy) | **fail 300 / fail 300** | pass 0.0023 / pass 0.0023 | pass 0.00057 / pass 0.00057 |
| `convolve`: random data, random kernel | crate right | pass 0.15 / pass 0.15 | pass 0.0017 / pass 0.0017 | pass 0.0019 / pass 0.0019 |
| `sosfilt` (sci-rs 0.4.1): Butterworth order 4, sine | crate right | pass 0.16 / pass 0.16 | pass 0.0078 / pass 0.0078 | pass 0.0092 / pass 0.0092 |
| `sosfilt`: same filter, 2,000 samples of noise | crate right (equal to SciPy) | **fail 7.8 / fail 7.8** | pass 0.0065 / pass 0.0065 | pass 0.010 / pass 0.010 |
| `hilbert` (scirs2-signal 0.6.6): [1, 2, 3, 4, 5] | crate wrong, draft finding 091 | fail 1.5e13 / pass 0.00055 | fail 5.7e12 / pass 0.00034 | fail 4.8e12 / pass 0.00019 |
| `hilbert`: random, length 64 | crate right (power of two) | pass 0.023 / pass 0.023 | pass 0.0033 / pass 0.0024 | pass 0.0042 / pass 0.0033 |
| `hilbert`: constant 1, length 64 | crate right | pass 0 / pass 0 | pass 0 / pass 0 | pass 0 / pass 0 |
| `detrend` constant (scirs2-signal 0.6.6): finding 127's 4,000 values near 1e8 | draft finding 127 (low) | fail 9.8e10 / **fail 2.1e9** | fail 2.0e6 / **fail 4.2e4** | pass 0.020 / pass 0.00042 |
| `detrend` constant: random near 0 | crate right | pass 0.0071 / pass 0.052 | pass 0.00012 / pass 0.00012 | pass 0.00035 / pass 0.00035 |
| `periodogram` (scirs2-stats 0.6.6): [1, 0, 0, 0, 0] | crate wrong, draft finding 128 | fail 2.8e287 / pass 0.0019 | fail 5.0e12 / pass 0.0019 | fail 1.2e12 / pass 0.00049 |
| `periodogram`: [1, 0, 0, 0, 0, 0] (even) | crate right | **fail 8.1e103 / fail 5.4e103** | pass 0.0056 / pass 0.0028 | pass 0.0014 / pass 0.00069 |
| `periodogram`: Gaussian pulse (sd 2), n = 257 (odd) | crate wrong: last bin halved (finding 128); that bin is 2.9e-17 of the peak | fail 7.1e104 / **fail 2.2e103** | **pass 0.028** / pass 0.0056 | fail 6.8e3 / pass 0.0015 |
| `periodogram`: noise, n = 257 (odd) | crate wrong (finding 128) | fail 6.7e104 / **fail 3.8e103** | fail 1.4e11 / pass 0.0015 | fail 1.1e11 / pass 0.00071 |
| `periodogram` frequencies, all four cases | crate right | pass (at most 0.0012) | pass | pass |

Bold marks a verdict that is wrong by what is known.

- **A** catches all four outputs with a known bug, but fails SciPy on 6
  of the 17 outputs, and the crate on the three of those where the crate is
  correct (equal to SciPy bit for bit in the `convolve` and `sosfilt`
  cases). The causes are exactly zero bins (frequency 0 after
  the mean is removed), cancellation and filter outputs near zero.
- **B** fails no correct answer except SciPy at the large offset, but **misses
  finding 128 on the Gaussian pulse**: the crate halves the last bin there,
  a 50% error, and passes because that bin is 2.9e-17 of the peak. It also
  fails SciPy on the large-offset `detrend` (4e4 times the allowance), so a
  B dataset there would need a tolerance of about 5e-9 from the
  conditioning, which then lets the crate's error through as well.
- **C** judges all 17 outputs as what is known: every known bug fails,
  every correct answer passes, SciPy fails nowhere. Its one change from
  part 63 is draft finding 127: the crate's error is 17.7 units of 2^-53
  of the scale (SciPy's 0.4), well inside T = 1e-13, so under C with the
  usual tolerance the large-offset `detrend` is not a failure. Part 63
  called it wrong only against "4 x SciPy", which rule 7 above drops. If
  the owner wants naive summation (an error that grows with n) to count as
  inaccurate, that is a tighter T for summing functions, set per dataset
  when it is built, not a different rule.

Measured in units of 2^-53 of the scale, SciPy's worst error in these
tests is 9.1 (`sosfilt`, where the scale leaves out the filter's internal
noise gain) and the correct crates' is the same. The `detrend` crate of
finding 127 is at 17.7; the outputs with known bugs are at 6.1e6 (the
Gaussian pulse) and 1e14 to 4e15 (the others).

How the test was run: scratch programs outside the repository (rule 6), a
Rust binary calling the five crates on the cases and a Python script
computing the mpmath values, the scales and the three verdicts. Inputs: as
listed in the table, random data from NumPy `default_rng(69)`, finding
127's input from its LCG (seed 2), the filter `scipy.signal.butter(4, 0.2,
output="sos")`. The script is described here and not committed.

## Recommendation

**Option C.** It is the only option that got every test case right, and it
is the scalar convention extended rather than replaced: where nothing
cancels it is the scalar rule, and its allowance at zeros comes from the
same kind of mathematics as the scalar condition numbers. A fails correct
crates and SciPy wherever a value is zero, which is in most signal
outputs; B is blind below T times the largest value, which is where
spectral bugs hide. The cost of C is writing and testing one scale formula
per function, which each array dataset would need in some form anyway to
choose its tolerance.

## What each choice leads to

- **A:** `docs/conventions.md` says arrays are judged element by element as
  scalars. No harness change. Datasets must avoid outputs that are zero or
  cancel (no mean-removed spectra, no zero crossings), or such points
  become "both wrong" and are reviewed by hand.
- **B:** `docs/conventions.md` gets the normwise rule. Small harness change.
  Each dataset still sets T from its conditioning. Errors below T times the
  peak are not checked, so spectra need extra datasets that look at small
  bins some other way.
- **C:** `docs/conventions.md` gets the scaled rule and the shared rules
  above; the data format gets an optional scale list per output
  (`docs/data-format.md`); the harness gets one comparison function. Each
  array dataset defines and tests its scale. Draft finding 127 is
  re-judged under C when `detrend` gets its dataset.

Whichever is chosen, the shared rules (shape, complex modulus, per-element
tags, exact indices with the `near-threshold` tag, separate outputs, no
SciPy allowance) go into `docs/conventions.md` with it, as one "Checks
changed" item in the PR that adds the first array dataset.
