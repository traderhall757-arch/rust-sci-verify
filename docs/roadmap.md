# Roadmap

Mission: strengthen Rust's scientific-computing ecosystem through verification.
mpmath at high precision is the arbiter; SciPy is the practical reference.
Confirmed bugs become reproducible reports and, when small, fixes. Later the
same harness verifies implementations we write.

Background survey (October 2026, settled; do not redo): repository
`traderhall757-arch/claude`, branch `claude/vibrant-hopper-iq8rj5`,
`docs/survey-2026-10.md` and `pilot/`.

## Phase A: the verification harness (now)

Design (approved by the owner, with amendments):

1. Rust workspace: `crates/harness` + one `crates/check-<crate>` per target crate.
2. `reference/` Python package with exact pins (SciPy, NumPy, mpmath) writes
   `reference/data/*.jsonl` with both mpmath and SciPy values per point.
3. Rust tests read committed data; `cargo test` needs no Python.
4. CI regenerates the data and fails if it differs.
5. Every point classified: pass / crate wrong / SciPy wrong / both wrong /
   convention (see conventions.md). Convention only for accepted values (NaN,
   infinity, error) at rule-tagged points; finite values there are crate wrong.
6. Tolerance per function, with a documented reason.
7. Generated markdown report per crate version in `reports/`.
8. `findings/NNN-crate-function.md` per confirmed bug: minimal Rust repro,
   expected values (mpmath and SciPy), affected ranges, severity, status
   (draft / approved by owner / reported / fixed upstream).

Milestones:

1. Scaffold, split into two PRs:
   - **1a**: workspace, harness, data format, fmt/clippy/test CI, data freshness.
   - **1b**: coverage, guardrails, mutation testing, weekly workflow, SessionStart
     hook. After 1b, propose a minimum mutation score to make it a required check.
2. Reproduce the four pilot findings in the harness, with findings files:
   puruspe `betai` (large a or b), puruspe `gammp(500, 100)` = NaN,
   statrs `gamma(-6.0)` = 5.94e12, statrs `erfc(0.5)` about 10 digits.
   Include the SciPy K_100(0.0631) = inf false alarm as a "SciPy wrong" point.
3. Diagnose `puruspe::betai`: root cause and a minimal, tested, fork-ready fix.
   Do not submit it.
4. Expand coverage: statrs distribution CDF/PPF/SF; the `special` crate; puruspe
   Bessel functions over wider ranges; then statrs hypothesis tests vs `scipy.stats`.
   Last part (owner, 2026-12-01): property checks for the statrs distributions,
   once every distribution is in the harness, run over the existing reference
   points. Candidates: cdf never decreases; cdf + sf = 1; for discrete
   distributions, cdf equals the running sum of pmf and pmf sums to 1;
   inverse_cdf(cdf(x)) returns x where defined. This changes how points are
   judged, so it is a "Checks changed" convention item; new failures need
   findings like any other. The exact property list and tolerances are set at
   the start of that part, from the mathematics. Done 2026-12-06 (part 55;
   five properties, tolerances in `docs/conventions.md`).
5. `betai`/`gammp` accuracy floor (owner, 2026-10-14: after milestone 4): a
   Boost-style prefactor and a better `ln_gamma`, as a second puruspe patch.
   Started 2026-12-10 on the owner's go-ahead, as parts 56 to 60. Done
   2026-12-11: one combined puruspe patch, under which every point of
   every dataset passes (see `docs/status.md`; not submitted).
6. Gap map: commonly used SciPy functions without a trustworthy Rust
   implementation. Feeds Phases B and C. Approved 2026-12-10 as parts 61 to
   64, after Milestone 5. Done 2026-12-11 in `docs/gap-map.md`: the
   commonly used SciPy functions (part 61), their Rust counterparts (62),
   spot checks of the untested ones (63) and a score per row with the order
   below (64, `docs/gap-map/scores.csv`).

## Order after Milestone 6 (from the gap map, 2026-12-11)

Part 64 scored every gap (use x gap / effort; `docs/gap-map.md`, "Part
64") and the scores set this order. The owner can change it.

1. **Statistics and distributions** (Phase A, continued; 54% of the
   score): datasets for the draft findings and untested rows, most-scored
   first (`pearsonr`, `linregress`, `skew`, ...), which lets the drafts be
   approved. Fixes for the 24 statrs rows already verified wrong (`t.ppf`,
   `t.sf`, `chi2.ppf`, `t.cdf`, `norm.cdf`, ...) as a statrs patch and fix
   crate like the puruspe one (proposal with groups, effort and risks:
   `docs/statrs-patch-proposal.md`, part 68). The owner chose the patch
   first (2026-12-12), before the datasets.
2. **Special functions in use** (Phase C, first half; 12% since part 71):
   `digamma`, `binom`, `betaln`, `polygamma`, `beta`, `expit` and the rest.
   13 rows need only the matched crate (xsf, libm, statrs) run against
   existing datasets; part 71 found 9 of them right (`erf` among them) and
   `polygamma`, `beta` and `wofz` wrong (draft findings 139 to 141).
   After the part that adds `check-xsf`, one part checks the Fresnel
   integrals Rust already has (owner, 2026-12-12: option B of
   `docs/fresnel-placement-proposal.md`, part 70): datasets `fresnel_s`
   and `fresnel_c`, `xsf::fresnel` in `check-xsf`, and scirs2-special and
   spec_math if the owner wants them; building one for puruspe stays in
   step 6.
3. **Signal processing, spectral analysis included** (Phase B; 16%):
   first a rule for judging whole arrays (a conventions change the owner
   decided 2026-12-12: option C of `docs/array-rule-proposal.md`, part 69,
   written into the conventions with the first array dataset), then `find_peaks`, `get_window`, `hilbert`, `welch` (the
   spectral build, with `periodogram`, `detrend` and the windows), the
   filters and resamplers.
4. **Other array outputs** (14% since part 66): quadrature (`quad`,
   `trapezoid`, `dblquad`, building `cumulative_trapezoid`), `rankdata`,
   `zscore`, interpolation (`CubicSpline` first, then `splprep`, finding
   138).
5. **Solvers and random draws** (4%): ODE solvers, optimisers, root
   finders, random draws; they need judging rules for tolerances and
   statistical tests.
6. **Missing special functions** (Phase C, second half): unused in the
   85-package corpus, so last unless the owner moves one up (Fresnel has
   been requested in puruspe issue #20 since 2024). Fresnel's checks of
   the existing crates moved to step 2 (owner, 2026-12-12, option B of
   `docs/fresnel-placement-proposal.md`); building it stays here.

Phase A keeps running on schedule after B and C start.

Milestones 7 (the statrs patch, step 1), 8 (signal, step 3), 9 (special
functions, step 2), 10, 11 and 12 (below) are done; `docs/status.md` has a summary of each ("in
sum").

## Milestones 10 to 15 (2026-12-23 and 2026-12-24)

The owner asked for new milestones after Milestone 9, to run one part after
the other without waiting for answers. Parts are done in this order. Numbers in
brackets are the draft or approved findings that a part takes up.

**Milestone 10: statistics datasets** (step 1; done, `docs/status.md`,
"Milestone 10 in sum"). Each dataset gives a draft
finding its tested mpmath route, so it can be approved.

- **95** (done): `chi2.pdf`, `gamma.pdf`, `t.pdf`, `t.logpdf`, `beta.pdf`,
  `norm.pdf` and `norm.logpdf` (082, 083)
- **96** (done): `pearsonr`, `spearmanr`, `kendalltau` (088, 100)
- **97** (done): `linregress`, `skew`, `gmean` (101, 102, 118)
- **98** (done): `chi2_contingency`, `ttest_ind`, `wilcoxon` (120, 105, 119)
- **99** (done): `isf` of f, gamma, chi2, beta and binom (086, 116, 085, 135)
- **100** (done): `studentized_range` (122)
- **101** (done): `iqr`, `mode`, multivariate normal, moments (121, 137)
- **102** (done): wrap-up, with `norm.isf`, `norm.logcdf`, `t.isf`,
  `t.interval`, `kurtosis` and the other crates for the statistics rows

**Milestone 11: array functions** (step 4; **done**, `docs/status.md`,
"Milestone 11 in sum"), judged by rule C.

- **103** (done): `rankdata`, `zscore` (089, 106)
- **104** (done): `quad`, `dblquad` (090, 109)
- **105** (done): `trapezoid`, `simpson` (107)
- **106** (done): `CubicSpline`, `PchipInterpolator`, `interp1d` (096, 111)
- **107** (done): smoothing splines, `splprep` (103, 138)
- **108** (done): Clough-Tocher interpolation, `BPoly` (130)
- **109** (done): `linear_sum_assignment`, `boxcox`, `gaussian_kde` (104, 143)
- **110** (done): wrap-up, with `splev`, `BSpline`, `RectBivariateSpline`, `interpn`,
  `LinearNDInterpolator`, `NearestNDInterpolator`, `griddata`, `rv_continuous` and
  `LinearConstraint` (117)

**Milestone 12: signal fixes** (step 3; **done**, `docs/status.md`, "Milestone 12 in sum"), written as patches with fix crates,
like the puruspe and statrs ones, and held in `fixes/`. Nothing is sent to a
crate's authors (rule 8 in `CLAUDE.md`).

- **111** (done): sci-rs (095, 126, 144, 145)
- **112** (done): scirs2-signal `hilbert`, `get_window`, `detrend` (091, 092, 127, 247)
- **113** (done): scirs2-signal `savgol_filter`, `resample_poly` (099, 146, 248)
- **114** (done): scirs2-signal filter design (114, 123, 124, 125, 249, 250, 251)
- **115** (done): the small crates find_peaks, welch-sde, butterworth, scirs2-stats
  and windowfunctions (093, 094, 097, 128, 129)
- **143** (done): what was left of scirs2-signal, in the same patch: `bessel` (252), `kaiser_bessel_derived` (253),
  `periodogram`, `welch`, `stft` and `spectrogram` with the old copy of `detrend` and more (254),
  `parallel_savgol_filter` (255) and the filter length of `resample_poly` (256)
- **144** (done): the weekly job tries the newest release of every checked crate, also of the 9 that it
  skipped (sci-rs, statrs, good_lp, numeris and five scirs2 crates), and goes on when one does not build
- **145** (done): sci-rs `zscore` (106), in the sci-rs patch, with `mean`, `variance`, `stdev` and `autocorr`, which had the same fault
- **116** (done; the owner picked the rules on 2026-12-25): a proposal of judging rules for solvers and random draws (with the
  estimated Box-Cox lambda, question 15, and cubic `griddata`): `docs/solver-random-rule-proposal.md`, questions 18 to 24
- **146** (done): what was left of finding 091 in the scirs2-signal patch: of 15 other files that call a transform without a length, the
  fault reaches results in two (Wiener filters, time-frequency), and in a third with a kernel made by hand; with it the frequencies of the Wigner-Ville
  distributions (257), the second `kaiser_bessel_derived` (253) and the NaN of `get_window_simd_ultra` (254)
- **147** (done): the answer to question 17 (`binom` at a negative whole n has a value where k is a whole number of 0 or more), and
  the move to xsf 0.8.0, which closes `polygamma`, `inv_boxcox` and `wofz` (141, 134, 140), and to quad-rs 0.7.0
- **148** (done): the weekly full mutation run finishes again, split over several jobs, with one score or none; the mutants it
  missed are caught or excluded with a reason
- **117** (done): wrap-up, with the small leftovers (`rmssd`, `median`, the length of windowfunctions's iterator), two new bugs found on the way and fixed (261 sci-rs `autocorr_fast32`,
  262 scirs2-signal `group_delay`), and fixed seeds for the upstream tests. `docs/status.md`, "Milestone 12 in sum"

- **149** (done): the mutants that didn't compile only because of our lint settings are tried too, in the weekly and the pull-request job
  (owner, 2026-12-25: "Add the mutation card"); of 1,109 more tried, the tests missed 8, one of them a real gap

Parts 143 to 145 are cards that the owner approved on 2026-12-24 ("Yes to all three"). They have later
numbers because the parts up to 142 were numbered already; they run after part 115 and before
part 116. `bessel` (finding 252, from part 114) joined part 143 in part 115. Part 146 is a card that the owner
approved on 2026-12-25 ("Add the card"); it runs after part 116 and before part 117. Parts 147 and 148 are cards that the owner
approved the same day, together with the answer to question 17 ("Yes", to "Should I go with all three?"); they run after part 146 and before part 117.

**Milestone 13: the owner's answers of 2026-12-24** (questions 1 to 8, then 9 to 15,
both "Go with your picks"; `docs/status.md`, "Decisions recorded"). After part 117, in
this order. The parts that change how points are judged (118 and 119) write it
into `docs/conventions.md` as a "Checks changed" item of their own PR.

- **118** (done): functions next to their zeros (questions 1 and 2): `wofz` in the
  lower half plane, complex `loggamma` and `lambert_w` near its branch point,
  judged as one complex number; `polygamma` at negative x without the points
  right beside its zeros; `logsumexp` near 0, judged against its largest input. New findings 263 to 269: `lambert_w`
  of puruspe and scirs2-special can return another branch, and scirs2-special's Faddeeva function is wrong from |z| = 4
- **119** (done): a dataset for the resampler of rubato (question 3, finding 098), with a limit of 8e-8 from its filter's documented
  design; the shift is confirmed, and there are two new findings: 270 (one frame too many) and 271 (`process_all` drops the end of a clip when the output size is fixed)
- **120** (done): less used crates, one only where every crate checked so far is wrong
  on ordinary data (question 8). Six came in: hilbert_transform and idsp are right for `hilbert` and `freqz`, kendalls, apodize and savgol-rs for most of
  `kendalltau`, `get_window` and `savgol_filter`, statskit for little; xsf's exact p-values for `mannwhitneyu` and `kendalltau` are right. New findings 272 to 278
- **121** (done): the held statrs patch (question 5), special functions: `ln_beta`,
  `beta`, `binomial`, `logistic`, `logit`, `ln_gamma` at subnormal x (115, 139,
  153, 084, 142, 150). A second patch on top of the first; all 770 points pass
- **122** (done): the statrs patch, densities: gamma (with chi-squared and Erlang),
  Student's t, beta (082, 083, 162, 163, 164). A third patch on top of the
  other two; all 1,795 points pass
- **123** (done): the statrs patch, the small fixes: the multivariate normal density
  (137, 211), the variance of Student's t (212), `geometric_mean` (118),
  `skewness` (102); all 97 points pass. One combined patch in ten parts, still held (rule 8)
- **124** (done): the grades of findings that need extreme numbers (question 10): "medium"
  at most where only numbers beyond 1e150 or below 1e-150 are affected. 16 findings
  regraded, 10 close calls kept; the points still count as wrong; gap total 917.6 to 906.6
- **125** (done): a check crate for splinify (question 13), outside the normal build, with
  a CI check of its own, the only one that installs gfortran. 153 of 215 points right; the other
  62 are findings 138 and 233. Milestone 13 is done

**Milestone 14: fixes for the remaining bugs** (owner, 2026-12-24: "Add the
cards"), written as patches with fix crates like those of Milestone 12. All
patches are held and unsent (rule 8).

- **126:** statrs, continuous distributions: done: the 20 findings, and the leads of parts 122 and 123, which were all real faults (279 to 286, fixed in the same patch)
- **127:** statrs, discrete distributions: done in two pull requests: the listed findings and the rest of 070, and `try_inverse_cdf` for 069; then the leads `ln_binomial` and `multinomial` (287, 288) the densities at x = 0 (289, question 28), and `ranks` (089, moved here from 128 by the owner)
- **128:** statrs, hypothesis tests, gamma functions and density estimates: the listed findings (003, 028 to 030, 051, 053 to 055, 241), and in a second pull request the leads of parts 126 and 127, twelve new findings (290 to 301): done. The last statrs part; the whole patch in sum is in `docs/status.md`
- **129:** scirs2-stats, correlations and tests: done, in two pull requests: the correlations (171 to 174, 177, 178, and the new 302 to 304) and the tests (187 to 195, 205, 221, and the new 305 to 309)
- **130:** scirs2-stats, the rest: the densities, tails and quantiles are done (165 to 168, 200, 201, 209, 210, 246, and the new 310), in a first pull request; the summaries and density estimates (121, 179, 206 to 208, 222, 223, 239, 240) in a second; the leads of part 129, ten new findings (311 to 320), in a third: done. The last scirs2-stats part; the whole series in sum is in `docs/status.md`
- **150:** scirs2-signal, what is left: the Wiener filter and spectral subtraction (258), `reassigned_spectrogram` (259) and `bicoherence` (260), each
  by a published definition (Lim and Oppenheim 1979, Auger and Flandrin 1995, Kim and Powers 1979; owner, 2026-12-25: "Add this card"), and the new 321 to 323: done in a first pull request; the leads
  that findings 249, 092 and 257 had left (324 to 332), in a second, and `cohens_class` and `choi_williams` (332, question 29) in a third: done. The last scirs2-signal part; the whole patch in sum is in `docs/status.md`
- **153** (done): the mutation check of a pull request runs on up to twelve machines at once instead of one (owner, 2026-12-28: "Yes, add the
  card"), with the same mutants, tests and rule (`docs/guardrails.md`, "Pull requests: how the check is split")
- **131:** the other scirs2 crates, one pull request each: scirs2-integrate (109, 225, 226, 227, 229, and the new 333) and scirs2-special (148, 154 to 161, 202, 238, 265 to 267, with the rest of 168 in scirs2-core) and scirs2-interpolate (111, 130, 231, 232, 235, 243 to 245). Done
- **132:** anofox-statistics (088, 100, 105, 119, 120, 122, 169, 170, 183 to 186, 204, and the new 334 and 335), done in a first pull request, and cdflib (086, 196 to 199, 213 to 218, and the new 336), in a second one. Done
- **133:** puruspe (005 to 008, 058 to 064, 263, and the new 337 to 339), and special (014 to 018, 264, and the new 340), a pull request each. Done
- **134:** the remaining smaller crates (with quad-rs at jumps and kinks, 242)
- **151:** savgol-rs (273, 274) and apodize (277, 278), and
- **152:** kendalls (272) and statskit (275, 276): the findings of part 120 (owner, 2026-12-25: "Make a new card or cards for those 7 new findings");
  held, unsent patches like the others. Both run after part 134 and before the wrap-up
- **135:** wrap-up

**Milestone 15: solvers, random draws and new functions** (owner, 2026-12-24;
steps 5 and 6). Parts 136 to 140 no longer wait: the owner picked all seven rules that
part 116 suggested on 2026-12-25 (`docs/status.md`, "Decisions recorded", 18 to 24). Each rule goes into
`docs/conventions.md` as a "Checks changed" item in the first part that uses it.

- **136:** ODE solvers
- **137:** minimizers
- **138:** curve fitting and root finding
- **139:** random draws
- **140:** `linprog`, `nnls` and the splines work that part 107 left open
- **141:** the functions with no Rust version: `cumulative_trapezoid`,
  `norm.expect`, `chi2.expect`
- **142:** wrap-up

The signal fixes came before step 5 (solvers and random draws), because step 5
needed the judging rules that part 116 proposed. Step 6 (missing special functions) stays last. Open decisions are
collected in `docs/status.md`, "Questions for the owner" (none is open; the next number is 30).

## Phase C: special functions

The gap map (part 64) split this phase. First half (step 2 above): the
special functions the corpus uses whose Rust versions are wrong or
untested (`digamma`, `binom`, `betaln`, `polygamma`, `beta`, ...). Second half
(step 6): the missing ones, Fresnel, exponential integrals, sine/cosine
integrals, Struve, zeta, later hypergeometric functions; no package in the
corpus uses Fresnel or Struve, and one each uses `expi`, `exp1`, `sici` and
`zeta`. Scalar functions, so they use the Phase A harness unchanged.
Natural upstream home: puruspe (issue #20 has requested Fresnel integrals
since 2024; the betai fix builds the relationship). Port only from clearly licensed sources (Boost, published
papers); Cephes licensing is unclear.

## Phase B: spectral analysis

`welch`, `periodogram`, `spectrogram`, `csd`, `coherence` on rustfft. Needs
array comparison: the data format already stores every value as a list.
Before building, verify sci-rs's existing filters (butter, sosfilt,
sosfiltfilt, savgol). Natural upstream home: sci-rs (active, slow to release).
The gap map (step 3 above) widens it to the signal rows in use: part 63
found 19 of the 27 wrong (including the existing `welch` and `periodogram`
crates and `butter`'s padded b, a) and spot-checked the filters above
(`sosfilt` and `sosfiltfilt` pass); their datasets come in this phase.

Anything built in B or C passes the same harness and guardrails.

## Automation

- CI on every push/PR: fmt, clippy, tests, data freshness, all guardrails.
- Weekly: latest target crates and latest SciPy in a separate environment;
  opens or updates an issue in this repository if results differ. Never
  modifies committed data; never posts to other repositories. Full mutation run.
- Cloud sessions: SessionStart hook installs the pinned Python environment.

## Guardrails (CI fails on violation)

1. Orphan `.rs` files (compared with compiler dep-info).
2. Warnings are errors; deny dead code, unused, unreachable pub.
3. No stubs: deny `clippy::todo`, `clippy::unimplemented`.
4. Coverage at least 90% lines (`cargo llvm-cov`), exclusions explained.
5. Mutation testing (`cargo-mutants`) on changed code in PRs; all code weekly.
6. Every public function has a reference test (script compares API vs tests).
7. No unused dependencies (`cargo-machete`).
8. Pinned versions: `rust-toolchain.toml`, Python lockfile, `Cargo.lock`.
