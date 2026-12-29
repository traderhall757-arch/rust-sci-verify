# Conventions: how every point is judged

The rules here are implemented in `crates/harness/src/compare.rs` (judging) and
`reference/rsv_reference/` (tagging). Changing either is a "Checks changed" item
in the pull request.

## The error metric

```
rel_error(value, reference) = |value - reference| / max(|reference|, 2.2250738585072014e-308)
```

This is ordinary relative error. Below the smallest normal double (about
2.2e-308) the error is measured relative to that number instead: subnormal results
carry fewer significant bits, so demanding full relative accuracy there would be
meaningless. Identical values, including two equal infinities, have error 0.

`reference` is the mpmath value **correctly rounded** to a double. A perfect
implementation has error at most half an ulp (about 1.1e-16).

## Tolerances

Each function has one tolerance, recorded with its reason in the header of its
data file. Every crate is held to the same tolerance for the same function.
Tolerances are set from the mathematics (conditioning and unavoidable rounding),
**before** looking at any crate's results, and are never loosened to make a
crate pass.

**A function that takes the accuracy as an argument** (`quad`, part 104) has
more than one right answer: every number within the requested accuracy of the
true value. Its tolerance follows from that: the dataset asks every function
for one fixed accuracy, the same as SciPy, and the tolerance is the largest
relative error an answer within it can have, provided that rounding costs less
(tested). For `quad`, `quad_inf`, `quad_line` and `dblquad` that is 1e-10 asked for, true
values of at least 0.1, and so 1e-9. (`quad_log`, part 131, gives logarithms of integrals: a relative accuracy of
the integral is an absolute one of its logarithm, and the logarithms are at least 0.1 in size too.) Limits on the work (a number of
evaluations or of pieces) are set high enough not to decide the result, and the
check says how. Judged is the value alone: an answer that misses the
tolerance is wrong also when the function reports that it did not converge (the
finding's severity takes that into account, as it does an error), and an error
estimate returned with the value is not judged (owner, 2026-12-24, question 9
in [status.md](status.md)). Rules for solvers, whose tolerance applies to a step
and not to the result, are still to come (roadmap, part 116).

**The smoothing factor s of a smoothing spline** (`UnivariateSpline`, `splprep`,
part 107) is such an accuracy: the function is asked for a curve whose weighted sum of
squared distances to the data is s, and SciPy documents that it stops within 0.1% of
s. Where a polynomial already meets s, or s = 0, the answer is one definite curve
and is judged like any array (1e-13). Everywhere else the function chooses its
knots, and what every right answer shares is the distance to the data: at most
sqrt(1.001 s) / w_i at data point i. The datasets `univariate_spline_smooth` and
`splprep_smooth` ask for the same relative accuracy, 1e-3, at every point, and
judge the curve at the data points only, against the data. The curve between the
data points is not judged (owner, 2026-12-24, answer 14 in [status.md](status.md)).

Where the function iterates towards a limit that can be computed directly
(`clough_tocher`: the gradients solve linear equations), the limit is the
reference. The dataset asks for an accuracy so high that what remains when the
iteration stops is far below the usual tolerance, with the bound in the header
and tested.

**Inputs with several right answers** are left out (a lattice of points, which can be cut into
Delaunay triangles in several ways), unless all the right answers give the same
result (a plane on that lattice), or a dataset of its own judges only what they
have in common: `linear_sum_assignment_cost` (part 109) compares the total cost of
the assignment returned, which every best assignment shares, and the check makes sure that
it is an assignment. Where one answer must be the only right one, the
dataset tests that it wins by more than rounding can hide.

## Resampling by a filter of the crate's own

rubato's `Fft` resampler follows neither SciPy's `resample` nor `resample_poly`; it documents a filter of its own. It is judged on
the dataset `resample_bandlimited`, and only there (owner, 2026-12-24, question 3 in [status.md](status.md); in force since part 119). No other crate has to pass
this dataset, and no other dataset uses its limit.

- **The signals are band-limited**, so that every right resampler gives the same values: a tone under a Gaussian, inside the documented
  passband and inside the clip to 1e-12 (tested). The true value of output frame m is the signal at m fs_in / fs_out.
- **An element passes when |v - r| <= 8e-8,** full scale being 1 (rule C with scale 1). The limit follows from the documentation alone: a sinc under the squared
  Blackman-Harris window (`WindowFunction::BlackmanHarris2`, which `Fft::new` names), with "the highest cutoff that keeps aliasing below the window's sidelobe level"
  (`SincInterpolationParameters::f_cutoff`, on `calculate_cutoff`, which `Fft` uses). By the window method of filter design the response of such a filter is the
  integral of the window's transform. It first reaches zero 6.757 DFT bins from the cutoff, and its highest sidelobe beyond is **7.65e-8 (-142 dB) at every filter length;** the error in the passband has the same bound. 8e-8 is
  that number rounded up. Both numbers are computed from the window's four coefficients with sine integrals, and tested. rubato gives no figure in decibels.
- **The passband** ends 4 x 6.757 / N below the lower Nyquist frequency (as a share of it), N being the filter's length at the lower rate, taken from
  the documented block size (about 256 frames, in whole numbers of the smallest block that fits the ratio). `calculate_cutoff` is documented for N from 32 to 2048, and the dataset stays there.
- **SciPy's column** is `resample_poly` with the same documented filter as its window: an independent implementation of the design, within 2.8e-8.
- **The number of frames** is a count, ceil(n fs_out / fs_in), and has an exact dataset of its own, `resample_length`.

## Next to a zero

A relative error asks for more and more digits next to a zero of the function, sometimes more
than any double-precision method has. Three rules, for the functions they name and no other
(owner, 2026-12-24, questions 1 and 2 in [status.md](status.md); in force since part 118):

1. **Complex functions are judged as one number.** `wofz` in the lower half plane, `loggamma` of
   a complex argument and `lambert_w` around its branch point pass when |v - r| <= T |r| with |.| the
   complex modulus: the distance to the true value divided by its size, as complex elements
   of arrays (shared rule 2 below, with scale 0). One part may pass through zero while the
   other carries the value; next to a zero of the function itself the rule stays strict.
   Datasets `faddeeva_lower`, `loggamma_complex` and `lambertw_near`. The older datasets
   `faddeeva`, `faddeeva_huge` and `lambertw` hold only points where neither part comes near a
   zero, and keep their stricter rule, a relative error for each part; no point is in both.
2. **`polygamma` at negative x is judged strictly, without the points right next to a zero**
   (dataset `polygamma_negative`). Which points those are follows from the definition
   alone, psi^(n)(x) = (-1)^(n+1) n! sum over k >= 0 of 1 / (x + k)^(n+1) (DLMF 5.15.1), never from
   a crate's or SciPy's result. Let C be the sum of the absolute values of the terms divided by
   the absolute value of their sum. For odd n every term is positive, C = 1, there is no zero
   and nothing is left out. For even n there is one zero between any two poles, close to
   halfway, and C grows without limit towards it. A point is right next to a zero when

   ```
   (n + 3) C > 800
   ```

   Rounding x + k, the power and the sum costs a sound evaluation about n + 3 units of 2^-53 per
   term, so at every other point it loses at most 800 2^-53 = 8.9e-14, within the
   tolerance 1e-13. In distance, that leaves out the points within 0.001 of a zero for n = 2 and
   within 0.0006 for large n (tested). The rule is `_polygamma_next_to_zero` in
   `reference/rsv_reference/functions.py`; the generator applies it to the grid.
3. **`logsumexp` is judged against its largest input** where it cancels: |v - r| <= T max(|r|, s), with s
   the largest |x_i| (dataset `logsumexp_near_zero`). The result is the largest element plus the
   logarithm of a sum, both rounded at about the size of that element, so for log-probabilities that add up
   to 1 the true result can be 1e-17 while no double evaluation comes closer than about 1e-16. The dataset
   holds only the points that `logsumexp` leaves out by its own rule (a sound evaluation can lose more than
   400 2^-53 of the result); all others keep the relative error. No other real function has this rule:
   the log densities of gamma, chi-squared and beta and the skewness of nearly symmetric
   data stay left out where they cancel.

`digamma` at negative x keeps its rule (a relative error, on a grid where the cancellation is
bounded and tested).

## Tags (assigned by rules, never by hand)

The generator assigns tags by fixed rules in code:

| Tag | Rule | mpmath value recorded |
|---|---|---|
| `pole` | the function has a pole or is undefined at this input (per-function rule on the inputs) | `"nan"` (not evaluated); on array datasets `[]`, or `"nan"` per element where the length is known, for each array output (shared rule 3 under "Arrays") |
| `overflow` | the true value is finite but larger than the largest double | `"inf"` or `"-inf"` |
| `unstable-reference` | mpmath at 50 and at 100 digits rounds to different doubles | the 50-digit value |
| `near-threshold` | array datasets: a decision behind an exact output (a peak's prominence or threshold difference) is within rounding of its limit, so double precision cannot decide it (per-function rule; see "Arrays" below) | the exact decision |

A point is a `pole` only where the function has no value. **`binom(n, k)` at a negative whole n** has
one where k is a whole number of 0 or more: the polynomial n (n - 1) ... (n - k + 1) / k!
(DLMF 1.2.6), for example binom(-5, 3) = -35. These are ordinary points, and NaN there is wrong;
at every other k a negative whole n is a pole (owner, 2026-12-25, question 17 in [status.md](status.md)).

**A density at an end of its support** has the value of its formula there, the limit from inside: sqrt(2/pi) for the chi density with
one degree of freedom at x = 0, and 1 for the F density with two degrees of freedom in the numerator. Where that limit is infinite the point is a
pole. A 0 is wrong at both, although one point changes no probability (owner, 2026-12-26, question 28 in [status.md](status.md)).

## Verdicts

| Verdict | Meaning | Fails CI? |
|---|---|---|
| **Pass** | crate and SciPy both within tolerance of mpmath | no |
| **SciPy wrong** | crate within tolerance, SciPy not. Recorded, not a crate failure | no |
| **Convention** | at a `pole` or `overflow` point, the crate returned an accepted value | no |
| **Skipped** | `unstable-reference` or `near-threshold`: the arbiter itself is in doubt, or the question cannot be decided in double precision | no |
| **Crate wrong** | crate outside tolerance, SciPy within | yes, unless listed as an expected failure with a finding |
| **Both wrong** | crate and SciPy both outside tolerance (reviewed by hand) | same as crate wrong |

### Accepted values at tagged points

A tagged point is a *convention difference* only if the crate returns one of:

- **NaN**;
- **an infinity**: either sign at a `pole`, but at an `overflow` point it must have the true value's sign;
- **an error** (e.g. `Err(..)`).

Any **finite** value at a pole or overflow point is **crate wrong**. Example:
statrs `gamma(-6.0)` returning `5.94e12` is a finding, not a convention. A
**panic** is never accepted: it is always crate wrong; nor is a crash (below).

### Calls that never return

A check whose crate function is known to loop forever at some inputs runs with
`Check::run_with_time_limit`: every point runs on its own thread, and a point
with no result when the limit expires gets the outcome "no result within N s".
Like a panic, that is always crate wrong. Each point's limit counts from the
moment its own call starts (since Milestone 6 follow-up part 67, 2026-12-11;
before, from the start of the check), so the time a thread waits for a CPU
before its call is not charged to the crate: hundreds of threads start at
once, and on a busy machine the last ones used to run out of time before
they ran at all. The limit is far above the time a correct call takes
(check-statrs uses 5 s for calls that take microseconds), so it only
separates an endless loop from a slow machine. Abandoned threads run until
the test process exits, so such a check comes last in its test.

### Calls that end the process

Some failures cannot be caught inside the process: a stack overflow aborts
it (special's `digamma` recurses once per unit below 8 and does this for
large negative x, finding 017). A check whose crate function can do this runs
with `Check::run_isolated`: its points are evaluated in child processes (the
same test executable, running only that check), one after another. If a
child dies during a point, the point gets the outcome "crash: stack
overflow" (or "crash: process ended (...)" for another cause), always crate
wrong, and a new child continues at the next point. A point with no result
within the time limit after the previous one gets "no result within N s"
and its child is killed. Such a check comes first in its test, so that the
checks before it, which every child skips, do not even load their data
again.

## Arrays (rule C)

Some functions return whole arrays (peak positions, windows, spectra, filter
outputs). Owner's decision, 2026-12-12: option C of
[array-rule-proposal.md](array-rule-proposal.md). Each output of an array
dataset is either **exact** or **scaled**, as its header says
([data-format.md](data-format.md)).

- **Scaled outputs** are judged element by element:

  ```
  |v_i - r_i| <= T max(|r_i|, s_i)
  ```

  where r_i is the correctly rounded mpmath value, v_i the crate's value, T
  the dataset's tolerance and s_i a **scale** that the generator computes for
  each element from the function's definition: the size of the quantities
  the element is built from, so that T s_i is the error rounding can cause in
  a sound double-precision evaluation. Where nothing cancels, s_i <= |r_i|
  and this is the scalar rule. Each dataset documents its scale's formula in
  its header and tests it in `reference/tests/test_functions.py`. The error
  shown in reports is `|v_i - r_i| / max(|r_i|, s_i, 2.2e-308)`, with the
  scalar rules for identical and non-finite values. (Until part 83 the
  harness also gave an infinite error to a finite v_i above about 4e-16
  against r_i = 0, whatever s_i, because the scalar error's division by
  2.2e-308 overflows; tested in `crates/harness/src/compare.rs`,
  `scaled_error_cases`.)
- **Exact outputs** (indices, peak positions, counts) must equal the
  reference exactly. The reference decides every comparison exactly on the
  double inputs.

Rules every array dataset shares:

1. **Shape first.** Each output must have exactly the reference's length. A
   different length is crate wrong without comparing the overlap.
2. **Complex values are judged by modulus**: |v - r| against |r| (and s_i),
   never the real and imaginary parts apart: an element passes when
   |v_i - r_i| <= T max(|r_i|, s_i) with |.| the complex modulus, and the
   error shown is |v_i - r_i| / max(|r_i|, s_i, 2.2e-308). A complex output
   is always a scaled output (header field `complex`, data stored as real
   and imaginary parts in turn: [data-format.md](data-format.md)); its scale
   has one value per complex element. Identical parts (equal infinities, two
   NaNs) give error 0, any other non-finite part an infinite error. In force
   since `hilbert` (part 82); tested in `crates/harness/src/compare.rs`
   (`complex_outputs_follow_rule_c_by_modulus`).
3. **Non-finite elements follow the scalar rules per element**: tags by rule
   per element, NaN or an infinity accepted only at a tagged element, a
   finite value there crate wrong, a panic never accepted. Per-element tags
   are not used yet: a tag covers the whole point. A `pole` on an array
   dataset means the whole result is undefined, in one of two ways:
   - **No result of a known length** (for example `filtfilt` on a signal not
     longer than its padding, where SciPy raises ValueError): the generator
     records every array output as `[]` (a scalar output as `"nan"`) with
     empty scales, and SciPy's ValueError there as the same empty values. With
     nothing to compare, only an **error** is accepted there; any value, even
     an empty one, and any panic are crate wrong. In force since part 85;
     tested in `crates/harness/src/compare.rs`
     (`an_undefined_array_point_accepts_only_an_error`) and
     `reference/tests/test_generate.py`
     (`test_undefined_array_points_record_empty_outputs`).
   - **A known length, every element undefined** (`zscore` of constant data,
     0 / 0 for each value; `rankdata` of a sample with a NaN): the generator
     records one `"nan"` per element, with scale 0. An error is accepted, and
     so is a result of that length whose elements are all NaN or infinite; a
     finite element, another length and a panic are crate wrong. In force since
     part 103 (`Spec.undefined_length`); tested in
     `crates/harness/src/compare.rs`
     (`undefined_elements_accept_nan_or_an_error_but_no_finite_value`) and
     `reference/tests/test_generate.py`
     (`test_undefined_array_points_of_known_length_record_nan_elements`).
4. **Exact outputs and `near-threshold`.** Where a decision behind an exact
   output rests on a computed quantity (a prominence, a threshold
   difference) whose exact value is not a double and lies within 2^-52 times
   its scale of the limit, the generator tags the point `near-threshold`
   (verdict Skipped), because double precision cannot decide it.
5. **Several outputs are judged separately**, each by its own rule; a point
   fails when any element of any output fails.
6. **Reports and expected failures stay per point.** One call is one point.
   For a failing point the report names, per failing output, the length
   mismatch or the worst element (index, crate value, mpmath) and how many
   elements fail. Expected-failure lists name whole points (all inputs
   flattened in the header's order).
7. **No allowance from SciPy.** Tolerances and scales come from the
   mathematics, as for scalars.
8. **Sets are compared in any order** (Milestone 8, part 84, 2026-12-14). A
   complex output whose elements form a set with no defined order, such as
   the zeros and poles of a filter or the roots of a polynomial, is named
   `unordered` in the header (always also `complex`). Its lengths must still
   match (rule 1). The crate's elements are paired one to one with mpmath's
   by the bottleneck matching, the pairing that makes the largest element
   error smallest, and each pair is then judged as in rule 2; the report
   shows the crate's elements in that paired order. SciPy's values are
   paired the same way. So listing the same set in another order passes,
   while a root that is missing, repeated or off fails: every reference
   element must pair with a distinct crate element. Tested in
   `crates/harness/src/compare.rs` (`unordered_outputs_are_matched_as_sets`).

## Functions with several usual definitions

Some functions have no counterpart in SciPy and more than one usual definition. The dataset then follows one published definition that agrees with
what the crate documents, named here, in the dataset's header and in the finding (owner, 2026-12-25: "Add this card", for part 150).

| Datasets | Definition | Why this one |
|---|---|---|
| `wiener_filter` | Lim and Oppenheim, Proc. IEEE 67 (1979), 1586-1604, eq. 28: the gain P / (P + N) on the noisy signal, P the power of the last result, N = n v for noise of the variance v and n samples | the crate has this iteration already, only with N = v |
| `spectral_subtraction` | the same paper, eq. 6: the power \|X\|^2 - N, not below the floor | the crate's own formula; a noise spectrum passed in is \|N_k\|^2 of a noise of the signal's length |
| `reassigned_spectrogram` | Auger and Flandrin, IEEE Trans. Signal Process. 43 (1995), 1068-1089, with central differences of the window's samples, zeros beyond its ends | the crate cites the method; a window given as samples has no other derivative that is exact for a pure tone up to one known factor near 1 |
| `bicoherence` | Kim and Powers, IEEE Trans. Plasma Sci. 7 (1979), 120-131, the root, not the square | the only usual one that lies between 0 and 1, as the crate documents |
| `bispectrum`, `skewness_spectrum` | densities over the window's sum of cubes and of squares; \|B(f, f)\| / P(f)^1.5 (Hinich, J. Time Series Anal. 3 (1982), 169-176) | the crate's own formulas, with one window and one set of segments for both |
| `squeezed_transform` | the same reassignment, for the short-time transform: Thakur and Wu, SIAM J. Math. Anal. 43 (2011), 2078-2095, with the phases at the frame's centre | the crate names synchrosqueezing; with these phases the bins add up to the signal |
| `cohens_class`, `choi_williams` | Cohen, Proc. IEEE 77 (1989), 941-981, and Choi and Williams, IEEE Trans. ASSP 37 (1989), 862-871, with the frequency shift in radians per sample and the lag in samples; the weights of `choi_williams` over time add up to 1 | the owner's choice (2026-12-28, question 29: "Radians"): the papers' form, and the crate's Choi-Williams kernel fits it as it is |
| `root_music` | Barabell, Proc. IEEE ICASSP 1983, 336-339, with the steering vector exp(-2 pi i d k sin(theta)) | the crate names the method, and its other estimators have this sign |

What was rejected, and why, is in findings 258 to 260 and 332.

## Property checks

Since Milestone 4, part 55 (2026-12-06), check-statrs also checks identities
between statrs's own functions, over the existing reference points (no new
data): `cdf + sf = 1`; the cdf never decreases between neighbouring grid
points; for discrete distributions, the cdf equals the running sum of the
pmf, and the pmf sums to 1 (also for `Multinomial`, over every count
vector); and the `inverse_cdf(cdf(x))` round trip. Each property is a check
of its own in the report, with the usual verdicts and expected-failure lists.

- **Tolerances come from the mathematics**: each is the largest error that
  functions meeting their own datasets' tolerances, plus the rounding of the
  property's own arithmetic, could reach, so a correct crate cannot fail. The
  derivations are in `crates/check-statrs/src/verify/properties.rs`.
- **The round trip allows for the cdf's own tolerance**: `inverse_cdf`
  searches the crate's cdf, so its answer is judged against the exact
  quantile of every value within the cdf dataset's tolerance of the cdf value
  it was given. The interval comes from the reference data alone (domain ends,
  cdf grid, quantile data). Where it is a single infinite value, the rule for
  tagged points above applies: a finite answer is crate wrong.
- **Panics and loops**: a panic in a function a property calls is that
  point's outcome (crate wrong) and counts as NaN in a sum. Round trips of
  distributions whose `inverse_cdf` loops run as `Check::run_isolated`.
- **SciPy's column**: `cdf + sf = 1` and the monotone check are also judged
  on SciPy's values; the other properties need values off the grid, so SciPy
  has no opinion and a failure is crate wrong.
- **Findings**: a property failure cites the finding of the failing function
  it calls, or, where no called function fails on the grid, the finding whose
  cause the property shows (for example a pmf that loses digits off the grid).
  A failure no finding explains needs a new finding.

## Expected failures

A crate-wrong point does not fail CI only if the check crate lists it as an
expected failure that cites an existing `findings/NNN-crate-function.md`. Each
check crate keeps one exact list of input points per finding in
`src/expected.rs` (a `harness::Expected` names the finding and its points). CI
fails when:

- a crate-wrong point is not listed;
- a listed point no longer fails (fixed upstream: update the finding);
- a listed point cites a findings file that does not exist.

## Limits of the arbiter

Agreement between mpmath at 50 and at 100 digits catches loss of precision
inside mpmath, but it **does not catch systematic errors**: a wrong formula, a
wrong branch, or a bug in mpmath's algorithm gives the same wrong answer at
every precision. Defences:

- where we implement a formula ourselves on top of mpmath (e.g. the erfcx
  asymptotic series), the generator's tests check it against an independent
  mpmath route where both are valid;
- SciPy is an independent implementation, so a crate-vs-mpmath disagreement
  where SciPy agrees with the crate is reviewed by hand before it becomes a finding;
- findings quote the mathematical identity or published value they rely on.
