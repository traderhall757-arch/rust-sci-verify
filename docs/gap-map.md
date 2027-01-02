# Gap map

Milestone 6 (`docs/roadmap.md`): the commonly used SciPy functions that have
no trustworthy Rust implementation. It feeds Phases B (spectral analysis) and
C (missing special functions). Built in four parts:

| Part | Adds | Status |
|---|---|---|
| 61 | The commonly used SciPy functions in six modules, and how "commonly used" was judged | done (sections before part 62) |
| 62 | Each function's Rust counterpart (crate and function) or "none", and what this repository already checks | done (section "Part 62") |
| 63 | Spot checks of Rust counterparts this repository has not tested | done: 133 of the 134 untested rows checked in batches 1, 63b, 63c and 63d (sections "Part 63" to "Part 63, batch 63d"); `entropy` skipped (owner, 2026-12-01); the 15 rows whose matched crate was untested followed in part 71 (section "Part 71") |
| 64 | A score per row and the order of the work after Milestone 6 | done (section "Part 64", `docs/gap-map/scores.csv`) |

Parts 61 and 62 are desk research. Part 63 ran small scratch checks and added
draft findings. Part 64 scores the results. No code, data or checks in this
repository changed for any of them.

## How "commonly used" was judged

**Measure.** For each public SciPy name, the number of packages, in a fixed
corpus of 85 open-source Python packages, whose own code uses it. A package
counts once however often it calls the name, so one heavy user cannot carry a
function onto the list.

**Threshold.** A name is *commonly used* when at least **5 of the 85 packages**
(about 6%) use it: **list A**, 73 names. Names used by 3 or 4 packages form
**list B** (68 names): not commonly used by this rule, but kept as candidates
because the corpus is small. Names used by 1 or 2 packages appear only in
`docs/gap-map/scipy-usage.csv`. The threshold was fixed before the lists were
drawn up; 5 rather than 3 so that a name needs users in more than one or two
fields.

**Modules.** `scipy.special`, `scipy.stats`, `scipy.signal`,
`scipy.integrate`, `scipy.optimize` and `scipy.interpolate`, as planned for
part 61. Their submodules count under them (for example
`scipy.signal.windows`).

**Corpus.** 97 well-known open-source packages, picked by hand to cover seven
fields of use; the 85 whose PyPI metadata declares SciPy as a run-time
requirement were kept (74 as a plain requirement, 11 through a run-time extra
such as networkx's `default` or seaborn's `stats`; extras for tests, docs and
development do not count). The 12 dropped do not declare SciPy: arviz,
cantera, corner, empyrical, gplearn, healpy, nolds, pymatgen, resampy,
scikit-fuzzy, sympy, uncertainties. `docs/gap-map/corpus.csv` lists every kept
package with its field, version, the exact file scanned and its SHA-256.

| Field | Packages |
|---|---|
| Machine learning and data science | 20 |
| Signal, audio, physiological signals, control | 14 |
| Astronomy, earth sciences, engineering, optimization | 17 |
| Statistics and probabilistic programming | 12 |
| Neuroscience, biology, chemistry, physics | 11 |
| General science and numerics | 9 |
| Finance | 2 |

Versions are the newest on PyPI on 2026-12-11. The file scanned is the
pure-Python wheel where one exists, otherwise the smaller of the source
archive and the CPython 3.13 x86-64 Linux wheel; its SHA-256 was checked
against PyPI's.

**Scan.** Each `.py` file is parsed with Python's `ast` module (nothing is
imported or run). Every form of import is followed (`import scipy`,
`import scipy.stats as st`, `from scipy import special as sp`,
`from scipy.special import gammaln as gl`, imports inside functions), and
every attribute chain that starts at such a name counts as a use, whether it
is called or passed on (`minimize(f, x0)` and `fit(curve_fit)` both count).
An import alone counts too. Not counted:

- files under directories named `test`, `tests`, `testing`, `benchmarks`,
  `benchmark`, `examples`, `example`, `docs`, `doc` or `doc_src`, and files
  named `test_*.py`, `*_test.py` or `conftest.py` (tests exercise far more of
  SciPy than the package itself needs);
- copies of SciPy vendored inside a package (paths with a `scipy` directory);
- private names (any part starting with `_`), and names that do not exist in
  SciPy 1.18.1 and have no documented replacement (four: three are local
  variables that shadow a SciPy alias, and `stats.nanmean`, removed in favour
  of NumPy's); `from scipy.x import *` would not be followed, but no scanned
  file uses it;
- 8 of 11,731 files, which Python 3.13's parser rejects (old syntax).

**Resolving names.** Every recorded name is looked up in SciPy 1.18.1 (this
repository's pin):

- a name reached through a submodule is counted under its top-level name when
  it is the same object (`scipy.stats.distributions.norm` is
  `scipy.stats.norm`);
- two names for one object count under the name SciPy documents first:
  `psi` under `digamma`, `jn` under `jv`, `p_roots` and the other `*_roots`
  under `roots_*`;
- names removed before 1.18.1 count under the replacement their deprecation
  notice names: `special.sph_harm` under `sph_harm_y`, `special.lpn` under
  `legendre_p`, `special.lpmn` under `assoc_legendre_p`, `integrate.trapz`,
  `cumtrapz` and `simps` under `trapezoid`, `cumulative_trapezoid` and
  `simpson`, `signal.hann`, `hamming` and `gaussian` under
  `signal.windows.*`, `stats.binom_test` under `binomtest`;
- a distribution (`scipy.stats.norm`) is one name; the methods called on it
  directly (`norm.cdf`, `norm.ppf`) are counted per package and shown with it,
  since part 62 matches distribution and method together.

**Cross-check.** A 2019 study by Quansight Labs counted SciPy calls with the
same `ast` approach in about 10,000 GitHub repositories that depend on NumPy
([blog post](https://labs.quansight.org/blog/python-library-function-usage),
tool `python-api-inspect`). The post names `signal.lfilter`,
`signal.fftconvolve`, `signal.convolve2d`, `signal.lti`,
`signal.savgol_filter`, `interpolate.interp1d` and `optimize.minimize` as the
used ones. Five are on list A here; `convolve2d` (2 packages) and `lti` (1)
are not. The post calls `signal.find_peaks` rarely used; here 8 packages use
it (it was new in SciPy 1.1, 2018). The post gives no numbers, so this is
only a check of direction.

**Limitations.**

- The corpus is chosen by judgement, not by a measured ranking: the PyPI
  download ranking (top-pypi-packages) and the ecosyste.ms list of SciPy's
  dependents were not reachable from the session that did this work. A
  different choice of packages would move names near the threshold. The field
  table shows where the corpus leans (machine learning, signal processing,
  physical sciences; finance is thin).
- Libraries, not end users: scripts and notebooks are not in the corpus.
  Libraries call building blocks (special functions, root finders) more, and
  one-off analyses (a single `ttest_ind`, a single `curve_fit`) less.
- A static scan misses dynamic lookups (`getattr(stats, name)`) and methods
  called on frozen distributions (`d = norm(0, 1); d.cdf(x)`), so
  distribution methods are undercounted; the distribution itself is still
  counted.
- Only each package's newest release is scanned.

## List A: commonly used (at least 5 of 85 packages)

"Packages" is the number of corpus packages that use the name; the users are
listed per name in `docs/gap-map/scipy-usage.csv`. For distributions, the
methods column gives how many packages call each method directly.

### `scipy.special` (13)

| Name | What it computes | Packages |
|---|---|---|
| `gamma` | Gamma function | 14 |
| `erf` | Error function | 14 |
| `binom` | Binomial coefficient for real arguments | 13 |
| `gammaln` | Logarithm of the absolute value of the gamma function | 11 |
| `logsumexp` | log(sum(exp(x))) without overflow, over an array | 9 |
| `comb` | Number of combinations, exact (integers) or floating point | 8 |
| `expit` | Logistic sigmoid 1 / (1 + exp(-x)) | 8 |
| `factorial` | Factorial, exact or through the gamma function | 7 |
| `digamma` (also `psi`) | Digamma function | 6 |
| `erfinv` | Inverse error function | 6 |
| `erfc` | Complementary error function | 5 |
| `hyp2f1` | Gauss hypergeometric function 2F1 | 5 |
| `sph_harm_y` (and the removed `sph_harm`) | Spherical harmonics | 5 |

### `scipy.stats` (17)

| Name | What it computes | Packages | Methods called directly (packages) |
|---|---|---|---|
| `norm` | Normal distribution | 30 | ppf 17, cdf 15, pdf 11, sf 9, isf 4, rvs 2, logcdf, logpdf, expect, moment, interval 1 each |
| `chi2` | Chi-squared distribution | 18 | sf 10, ppf 6, cdf 3, isf 2, rvs 2, pdf 1, expect 1 |
| `pearsonr` | Pearson correlation and its p-value | 13 | |
| `t` | Student's t distribution | 12 | ppf 11, sf 7, cdf 6, isf 3, interval 2, pdf, logpdf, moment, rvs 1 each |
| `gaussian_kde` | Gaussian kernel density estimate | 11 | |
| `f` | F distribution | 9 | sf 5, cdf 3, isf 3, ppf 2 |
| `rankdata` | Ranks with ties (average, min, max, dense, ordinal) | 9 | |
| `kurtosis` | Sample kurtosis | 8 | |
| `spearmanr` | Spearman rank correlation and its p-value | 8 | |
| `binom` | Binomial distribution | 6 | cdf 5, pmf 2, sf 2, isf 1, ppf 1 |
| `skew` | Sample skewness | 6 | |
| `entropy` | Shannon entropy or relative entropy of a distribution | 6 | |
| `kendalltau` | Kendall's tau and its p-value | 6 | |
| `linregress` | Simple linear regression with standard errors and p-value | 6 | |
| `zscore` | Standard scores | 5 | |
| `mode` | Most frequent value | 5 | |
| `ttest_ind` | Two-sample t-test | 5 | |

### `scipy.signal` (14)

| Name | What it computes | Packages |
|---|---|---|
| `lfilter` | IIR or FIR filter along one axis (direct form II transposed) | 9 |
| `find_peaks` | Peaks of a signal, with height, distance and prominence conditions | 8 |
| `hilbert` | Analytic signal by the Hilbert transform | 7 |
| `butter` | Butterworth filter design | 7 |
| `welch` | Power spectral density by Welch's method | 7 |
| `get_window` | Window function by name | 7 |
| `filtfilt` | Zero-phase forward-backward filter (transfer function form) | 6 |
| `convolve` | Convolution (direct or FFT, chosen automatically) | 6 |
| `fftconvolve` | Convolution by FFT | 6 |
| `correlate` | Cross-correlation | 6 |
| `savgol_filter` | Savitzky-Golay smoothing filter | 6 |
| `resample_poly` | Resampling by a rational factor with a polyphase filter | 6 |
| `sosfiltfilt` | Zero-phase forward-backward filter (second-order sections) | 5 |
| `resample` | Resampling by FFT | 5 |

### `scipy.integrate` (5)

| Name | What it computes | Packages |
|---|---|---|
| `quad` | Adaptive quadrature of a function on an interval (QUADPACK) | 12 |
| `trapezoid` (and the removed `trapz`) | Trapezoidal rule on samples | 12 |
| `odeint` | Initial value problem for ODEs (LSODA) | 6 |
| `cumulative_trapezoid` | Running trapezoidal integral of samples | 6 |
| `simpson` | Simpson's rule on samples | 5 |

### `scipy.optimize` (14)

| Name | What it computes | Packages |
|---|---|---|
| `minimize` | Local minimization, many methods (BFGS, L-BFGS-B, Nelder-Mead, SLSQP, trust-region, ...) | 29 |
| `leastsq` | Nonlinear least squares (MINPACK Levenberg-Marquardt) | 11 |
| `curve_fit` | Fit of a model function to data, with parameter covariance | 10 |
| `minimize_scalar` | Minimization of a function of one variable (Brent, bounded, golden) | 10 |
| `brentq` | Root of a function of one variable in a bracket (Brent) | 9 |
| `least_squares` | Bounded nonlinear least squares (trust-region reflective, dogbox, LM) | 8 |
| `fmin` | Nelder-Mead simplex minimization (legacy interface) | 5 |
| `nnls` | Non-negative linear least squares | 5 |
| `root` | Root of a system of nonlinear equations, many methods | 5 |
| `root_scalar` | Root of a function of one variable, many methods | 5 |
| `fmin_l_bfgs_b` | L-BFGS-B minimization with bounds (legacy interface) | 5 |
| `linear_sum_assignment` | Assignment problem (minimum-cost matching) | 5 |
| `linprog` | Linear programming (HiGHS) | 5 |
| `OptimizeResult` | Result type of the solvers above; no computation of its own | 6 |

`OptimizeResult` passes the threshold but only holds results; part 62 matches
it together with the solvers, not on its own.

### `scipy.interpolate` (10)

| Name | What it computes | Packages |
|---|---|---|
| `interp1d` | 1-D interpolation (linear, nearest, cubic, ...); legacy | 24 |
| `splev` | Evaluation of a B-spline from `splrep`/`splprep` (FITPACK) | 7 |
| `RectBivariateSpline` | Spline on a rectangular 2-D grid | 6 |
| `CubicSpline` | Cubic spline interpolation with boundary conditions | 6 |
| `InterpolatedUnivariateSpline` | 1-D interpolating spline (FITPACK) | 5 |
| `UnivariateSpline` | 1-D smoothing spline (FITPACK) | 5 |
| `NearestNDInterpolator` | Nearest-neighbour interpolation of scattered N-D data | 5 |
| `LinearNDInterpolator` | Piecewise linear interpolation of scattered N-D data (Delaunay) | 5 |
| `BSpline` | B-spline in its basis form | 5 |
| `griddata` | Interpolation of scattered data onto points (nearest, linear, cubic) | 5 |

## List B: candidates (3 or 4 of 85 packages)

Packages in parentheses.

- **special (19):** polygamma (4), xlogy (4), iv (4), betaln (4), ndtr (4),
  j1 (4), jn_zeros (4), wofz (3), k0 (3), ellipk (3), gammainc (3),
  loggamma (3), logit (3), beta (3), entr (3), inv_boxcox (3), gammaincc (3),
  jv (3), j0 (3).
- **stats (14):** uniform (4), gamma (4), gmean (4), wilcoxon (4), beta (3),
  studentized_range (3), boxcox (3), multivariate_normal (3), chisquare (3),
  ttest_1samp (3), chi2_contingency (3), mannwhitneyu (3), iqr (3); and
  `rv_continuous` (4), the base class for user-defined distributions.
- **signal (13):** freqz (4), iirfilter (4), detrend (3), sosfilt (3),
  tf2zpk (3), firwin (3), periodogram (3), argrelmax (3), cheby2 (3),
  lfilter_zi (3), medfilt (3), windows.hann (3), iirnotch (3).
- **integrate (2):** dblquad (4), solve_ivp (4).
- **optimize (13):** newton (4), fmin_bfgs (4), brent (4), fsolve (4),
  fmin_powell (3), bisect (3), fminbound (3), differential_evolution (3),
  fmin_cg (3), fmin_slsqp (3); and the input types `LinearConstraint` (4),
  `Bounds` (4), `NonlinearConstraint` (3).
- **interpolate (7):** make_interp_spline (4), PchipInterpolator (4),
  interpn (4), splprep (4), LSQUnivariateSpline (3), BPoly (3),
  CloughTocher2DInterpolator (3).

## Facts for later parts

Counts only; parts 62 to 64 judge them.

- Phase C candidates named in the roadmap are rare in this corpus: `fresnel`
  0 packages, `struve` 0, `expi` 1, `exp1` 1, `sici` 1, `zeta` 1.
- Phase B candidates: `welch` 7, `periodogram` 3, `spectrogram` 2, `stft` 1,
  `csd` 0, `coherence` 0.
- Some names this repository already has datasets for, as they rank here
  (part 62 does the full match): `erf` 14, `gamma` 14, `gammaln` 11,
  `digamma` 6, `erfinv` 6, `erfc` 5, `iv` 4, `gammainc` 3, `gammaincc` 3,
  `jv` 3, `wofz` 3, `erfcx` 2, `betainc` 1, `kv` 1, `yv` 0; distributions
  `norm` 30, `t` 12, `f` 9, `binom` 6, `gamma` 4, `uniform` 4, `beta` 3.
  `chi2` (18 packages) is checked on the `gamma_*` datasets (statrs's
  `ChiSquared` is its `Gamma`; Milestone 4, part 6).
- Outside the six modules (not in this milestone's plan), packages that use
  each SciPy module at all: `sparse` 54, `linalg` 48, `spatial` 46, `io` 20,
  `ndimage` 20, `cluster` 15, `fft` 11, `constants` 7, `fftpack` 6.
- 75 of the 85 packages use at least one of the six modules; the other 10 use
  SciPy only through those other modules.

## Data files

- `docs/gap-map/corpus.csv`: one row per package: `package`, `version`,
  `field`, `scipy_declared` (`required` or the run-time extra), `file`,
  `sha256`, `files_scanned`, `files_skipped` (tests, docs, vendored SciPy),
  `parse_failures`.
- `docs/gap-map/scipy-usage.csv`: one row per public SciPy name used by at
  least one package (355 rows), most used first: `name`, `module`, `kind`
  (`function`, `class` or `distribution`), `packages`, `references` (uses
  counted in the code, all packages together; a rough measure of weight, not
  used for the lists), `distribution_methods` (`method:packages`),
  `used_by`.

The scan scripts were scratch work and are not committed (rule 6 in
`CLAUDE.md`); this section and the one on method describe them fully enough
to redo the count from the files and hashes in `corpus.csv`.

## How parts 62 to 64 extend this file

Rows are keyed by the full SciPy name (`scipy.special.gamma`), as in
`scipy-usage.csv`. Each later part adds its own section (and, if useful, its
own CSV in `docs/gap-map/` keyed the same way) rather than rewriting part 61's:

- **62:** for every name on lists A and B (distributions per method called),
  the Rust crate and function that covers it, or "none"; and whether this
  repository already checks it (dataset, report, findings).
- **63:** spot-check results for counterparts not yet checked here.
- **64:** a score per row and the resulting order of the work (Phases A, B
  and C).
- **66:** the one row part 63 could not compare (`splprep`), checked with
  gfortran installed; it updates part 63c's counts and part 64's scores.

## Part 62: Rust counterparts, and what this repository already checks

Desk research, 2026-12-11. One row per name on lists A and B, and for a
distribution one row per method the corpus calls (`scipy.stats.norm.ppf`):
181 rows for the 141 names, in `docs/gap-map/rust-match.csv`. The 100 crates
read are in `docs/gap-map/rust-crates.csv`.

### What it found

- **140 of the 141 names have a Rust counterpart** in at least one crate.
  The one without is `scipy.integrate.cumulative_trapezoid` (running
  integral of samples).
  - List A (73): 59 names matched in full, 9 only in part, 4 distributions
    with some methods matched only in part or not at all (`norm`, `chi2`,
    `t`, `binom`), and `cumulative_trapezoid`.
  - List B (68): 53 in full, 15 only in part.
  - By row: 149 full, 29 partial, 3 none (`cumulative_trapezoid`, and
    `expect` of `norm` and `chi2`: no crate integrates an arbitrary function
    against a distribution).
- **38 crates** are the matched (primary) crate for at least one row; most
  rows go to statrs (56), xsf (20), scirs2-interpolate (13), basin (9),
  scirs2-signal (9), anofox-statistics (8), argmin (7), libm (6) and sci-rs
  (6).
- **Already checked here: 29 rows check the matched crate itself**, over 15
  names: `special` `gamma`, `gammaln`, `digamma`, `gammainc`, `ndtr`; the
  distributions `norm`, `chi2`, `t`, `f`, `binom`, `gamma`, `beta` (their
  `cdf`, `sf`, `ppf` and `pmf`); and `chisquare`, `ttest_1samp`,
  `mannwhitneyu`. libm's `tgamma` and `lgamma` count as checked because the
  `special` crate calls them, at the same version, for `Gamma::gamma` and
  `Gamma::ln_gamma` (part 8).
- **11 rows are checked only through another crate** (11 `special` names:
  the matched crate is libm, statrs or xsf, while this repository checks
  puruspe's or statrs's version): `erf`, `erfc`, `erfinv`, `beta`,
  `gammaincc`, `iv`, `jv`, `j0`, `j1`, `k0`, `wofz`. **4 rows are checked
  in part**: `polygamma` (order 1, through `special`'s `trigamma`),
  `loggamma` (real positive arguments, through statrs `ln_gamma`), and
  `interval` of `norm` and `t` (through their checked `inverse_cdf`).
- **Not tested by anyone here: 134 rows with a Rust counterpart** (plus the
  3 with none). That is every `signal`, `integrate`, `optimize` and
  `interpolate` name, 14 `special` names, and 43 `stats` rows. They are
  listed for part 63 below.

Matching says a crate offers the function, not that it is right; accuracy is
part 63's question.

### Method

- **Which crates.** Searches of crates.io (its public API, with a generic
  client name) by SciPy name and by topic (special functions, statistics,
  signal processing, optimisation, interpolation, integration), plus the
  three crates this repository already verifies. A crate
  stayed in if it had at least 5,000 downloads in all. 100 crates.
- **How they were read.** Each crate's published archive (`.crate`, latest
  version on 2026-12-11) was downloaded from crates.io's static host, its
  SHA-256 compared with the checksum crates.io lists (in `rust-crates.csv`),
  and its source read. Nothing was built or run. docs.rs could not be
  reached from this environment, so `source` gives the file and line inside
  the published archive (the files docs.rs renders). A script confirmed
  that every file and line cited exists, and that each matched item's line
  names it.
- **What counts.** Only items a user can reach (public, through `pub mod`
  or `pub use`); methods on public types count.
  - `full`: computes the same quantity from the same main inputs; missing
    minor options (axis, keyword arguments) are named in `note`.
  - `partial`: only part of it: one method of several, 1-D only, no
    p-value, integers only, no bounds, a fixed window type, or a different
    algorithm that gives a different answer.
  - `none`: no crate read has it.
- **Which crate is the match.** Of the `full` matches, the one with the
  most downloads in the last 90 days (crates.io's "recent" count,
  2026-12-11); with no `full` match, the most downloaded `partial` one. All
  others are in `other_matches`. One exception: `OptimizeResult` stays with
  basin, the crate matched for `minimize`, as the list above asked to match
  it with its solvers (argmin's result type has more downloads).
- **Distributions.** statrs has `cdf`, `sf`, `inverse_cdf` (SciPy's `ppf`),
  `pdf`, `ln_pdf`, `pmf` and sampling, but no `isf`, `logcdf`, `expect`,
  `interval` or moments of order n. `isf` and `logcdf` are matched to the
  SciPy-style functions of xsf (`ndtri`, `chdtri`, `stdtri`,
  `gammainccinv`, `betainccinv`, `log_ndtr`) or to cdflib's
  `inverse_ccdf`; `interval` and `moment` are partial.
- **Checked here.** From `docs/status.md`, `reports/` and `findings/`.
  `checked_here` is `yes` (this repository checks the matched crate's
  item), `other crate` (only another crate's version of the function is
  checked), `partly` (only some inputs or orders), or `no`.
  `checked_where` names the item, the part ("part N" in the numbering of
  Milestones 4 to 6; "M2 part N" for Milestone 2), the datasets and the
  findings; a script confirmed that every cited finding and dataset exists.
- **Bindings and licences.** Four crates bind C, C++ or Fortran libraries
  (nlopt, highs, splinify, lbfgsb; column `binding`); only splinify is a
  match (`splprep`, partial). Two are GPL-3.0: rusty-fitpack (matched for
  `UnivariateSpline` and `InterpolatedUnivariateSpline`) and scilib (other
  matches only).
- The search and scan scripts were scratch work and are not committed
  (rule 6); this section describes them.

### For part 63: Rust counterparts nobody here has tested

The 134 rows with `checked_here` = `no` and a counterpart, by module and
matched crate:

- **special (14):** xsf 8 (`binom`, `logsumexp`, `hyp2f1`, `sph_harm_y`,
  `xlogy`, `jn_zeros`, `entr`, `inv_boxcox`); statrs 4 (`expit`,
  `factorial`, `betaln`, `logit`); num-integer (`comb`); special
  (`ellipk`).
- **stats (43):** statrs 20 (`pdf`, `logpdf`, `rvs`, `moment` of the
  distributions; `gaussian_kde`, `rankdata`, `skew`, `gmean`,
  `rv_continuous`, `multivariate_normal.logpdf`); anofox-statistics 8
  (`pearsonr`, `spearmanr`, `kendalltau`, `ttest_ind`, `wilcoxon`,
  `chi2_contingency`, `studentized_range` `sf` and `ppf`); xsf 6 (`isf` of
  `norm`, `chi2`, `t`, `gamma`, `beta`, and `norm.logcdf`); cdflib 2
  (`f.isf`, `binom.isf`); ndarray-stats 2 (`kurtosis`, `entropy`);
  scirs2-stats 2 (`mode`, `iqr`); linregress, sci-rs (`zscore`), u-numflow
  (`boxcox`).
- **signal (27):** scirs2-signal 9 (`lfilter`, `hilbert`, `get_window`,
  `savgol_filter`, `freqz`, `detrend`, `tf2zpk`, `firwin`, `cheby2`); sci-rs
  5 (`butter`, `sosfiltfilt`, `sosfilt`, `iirfilter`, `lfilter_zi`);
  ndarray-conv 3 (`convolve`, `fftconvolve`, `correlate`); find_peaks 2
  (`find_peaks`, `argrelmax`); rubato 2 (`resample`, `resample_poly`);
  welch-sde (`welch`), butterworth (`filtfilt`), scirs2-stats
  (`periodogram`), numeris (`medfilt`), windowfunctions (`windows.hann`),
  biquad (`iirnotch`).
- **integrate (6):** scirs2-integrate 3 (`odeint`, `solve_ivp`, `dblquad`);
  gauss-quad 2 (`trapezoid`, `simpson`); quadrature (`quad`).
- **optimize (27):** basin 9 (`minimize`, `least_squares`, `root_scalar`,
  `fmin_l_bfgs_b`, `differential_evolution`, `fmin_slsqp`, `Bounds`,
  `NonlinearConstraint`, `OptimizeResult`); argmin 7 (`minimize_scalar`,
  `brentq`, `fmin`, `fmin_bfgs`, `fmin_cg`, `brent`, `fminbound`);
  levenberg-marquardt 3 (`leastsq`, `root`, `fsolve`); good_lp 2
  (`linprog`, `LinearConstraint`); rmpfit (`curve_fit`), nnls, lsap
  (`linear_sum_assignment`), roots (`newton`), scirs2-optimize
  (`fmin_powell`), peroxide (`bisect`).
- **interpolate (17):** scirs2-interpolate 13; rusty-fitpack 2
  (`UnivariateSpline`, `InterpolatedUnivariateSpline`); ndarray-interp
  (`CubicSpline`); splinify (`splprep`).

The 15 `other crate` and `partly` rows have an untested matched crate too
(for example libm's `erf`, while puruspe's is checked). Part 71 checked them.

Notes for part 63:

- xsf 0.7.0 (BSD-3-Clause) is a Rust translation of SciPy's own special
  function library. It has every `special` name on both lists and the
  SciPy-style distribution functions, so a check of it covers many rows at
  once, including the 11 functions this repository checks only in another
  crate.
- Read in the source, not run (leads, not findings):
  - scirs2-signal `convolve` in "same" mode returns a hard-coded output for
    the inputs [1, 2, 3] and [0.5, 0.5]; `correlate` calls it.
  - scirs2-signal `firwin` uses wc/pi instead of wc for the centre tap
    before normalising; its `cheby2` poles do not follow SciPy's `cheb2ap`;
    its `tf_to_zpk` can drop repeated roots of degree above 2; its legacy
    `welch` has an extra 1/nperseg factor and does not double the one-sided
    spectrum.
  - windowfunctions' Hamming window uses 0.53836 and 0.46164, not SciPy's
    0.54 and 0.46.
  - scirs2-ndimage's `local_extrema` (an `argrelmax` other match) calls
    itself a placeholder in its documentation.

### Data files (part 62)

- `docs/gap-map/rust-match.csv`: one row per name, or per distribution
  method: `name` (the row key: the SciPy name, plus `.method` for a
  distribution), `scipy_name` (the key of `scipy-usage.csv`), `list`,
  `packages`, `rust` (`full`, `partial`, `none`), `crate`, `version`,
  `item` (the path a user writes), `source` (file:line in the published
  crate), `note` (what differs from SciPy), `other_matches` (entries
  `crate version item (file:line)`, separated by "; ", partial ones marked
  `[partial]`), `checked_here`, `checked_where`.
- `docs/gap-map/rust-crates.csv`: one row per crate read: `crate`,
  `version`, `license`, `downloads` (all time), `recent_downloads` (last 90
  days), `version_published`, `repository`, `sha256` (of the `.crate`, equal
  to crates.io's checksum), `binding` (the foreign library, or `no`),
  `primary_rows`, `other_rows`. Download counts are as of 2026-12-11.

Parts 63 and 64 can add their columns or their own CSV keyed by `name` from
`rust-match.csv`.

## Part 63: spot checks of untested Rust counterparts (batch 1)

Spot checks, 2026-12-11, of the 134 rows that part 62 found have a Rust
counterpart nobody here has tested. Results are in
`docs/gap-map/spot-checks.csv`: one row per untested row, keyed by `name`.
This first batch checks the 41 list A rows used by at least 7 of the 85
packages (most used first). Batch 63b (next section) checks list A's rows
used by 5 or 6 packages; the rows still unchecked say `not checked` and name
the batch that will check them.

### What it found

- **25 pass, 2 inaccurate, 14 wrong** of the 41 rows checked.

  | Module | Checked | Pass | Inaccurate | Wrong | Not checked yet |
  |---|---|---|---|---|---|
  | `special` | 5 | 3 | 1 | 1 | 9 |
  | `stats` | 20 | 12 | 1 | 7 | 23 |
  | `signal` | 6 | 1 | 0 | 5 | 21 |
  | `integrate` | 2 | 1 | 0 | 1 | 4 |
  | `optimize` | 6 | 6 | 0 | 0 | 21 |
  | `interpolate` | 2 | 2 | 0 | 0 | 15 |

- **Passed** (no error beyond the allowance in the cases tried): `norm`
  `pdf`, `logpdf`, `isf` (xsf `ndtri`), `logcdf` (xsf `log_ndtr`),
  `moment` and `rvs`; `chi2.rvs`; `t.isf` (xsf `stdtri`), `t.moment` and
  `t.rvs`; `minimize` (basin: BFGS, L-BFGS-B, Nelder-Mead),
  `least_squares` (basin), `leastsq` (levenberg-marquardt), `curve_fit`
  (rmpfit), `minimize_scalar` and `brentq` (argmin); `interp1d` and `splev`
  (scirs2-interpolate); `trapezoid` (gauss-quad, function form only);
  `lfilter` (scirs2-signal); `logsumexp` (xsf), `comb` (num-integer, exact
  up to n = 67), `factorial` (statrs); `kurtosis` (ndarray-stats);
  `gaussian_kde` (statrs, against its own k-nearest-neighbour formula,
  which is not SciPy's kernel density estimate). For the `moment` rows,
  statrs has only mean, variance and skewness (checked, all exact);
  entropy is skipped, as the owner decided on 2026-12-01.
- **Inaccurate** (beyond the allowance, never above 1e-6): `binom` (xsf,
  tiny |n|, finding 087) and `spearmanr` (anofox-statistics p-value,
  finding 088).
- **Wrong**, each with a draft finding:
  - 082 statrs `ChiSquared::pdf`: NaN or 0 for large x (`chi2.pdf`).
  - 083 statrs `StudentsT::pdf` and `ln_pdf`: 0 and -inf for |x| above
    1.34e154 (`t.pdf`, `t.logpdf`).
  - 084 statrs `logistic`: 0 where the answer is subnormal (`expit`; low).
  - 085 xsf `chdtri`: up to 1.6e-4 off at subnormal q (`chi2.isf`; low).
  - 086 cdflib `FisherSnedecor::inverse_ccdf`: about 1e-8 accurate by
    design, 0 near q = 1, wrong at tiny q (`f.isf`).
  - 088 anofox-statistics `pearson`: p = 0 for near-perfect correlation
    (`pearsonr`).
  - 089 statrs `ranks`: repeated infinities not tied, NaN panics
    (`rankdata`).
  - 090 quadrature `integrate`: up to 17% off on peaked integrands, error
    estimate not a bound (`quad`).
  - 091 scirs2-signal `hilbert`: wrong for every length that is not a power
    of two.
  - 092 scirs2-signal `get_window`: 9 of 18 window types wrong.
  - 093 find_peaks: different peaks from SciPy on plateaus and steps.
  - 094 welch-sde: divides by the requested segment count, frequencies off
    (`welch`).
  - 095 sci-rs `butter_dyn`: lowpass and highpass b, a padded with N zeros
    (`butter`; low).
- SciPy has the same error in 084, 085, 087 and part of 083 (xsf is a
  translation of SciPy's own code); mpmath, not SciPy, decides.
- Conventions to know (not counted as errors): rmpfit's covariance is
  SciPy's `absolute_sigma=True` (multiply by chi2/(n - p) for the default
  `pcov`); argmin's `BrentRoot` tolerance is absolute although its
  documentation says relative; `BrentOpt`'s default tolerance (1e-5) is
  loose; num-integer `binomial` overflows u64 above n = 67 (a panic in
  debug builds, a silently wrong value in release); anofox-statistics
  `spearman` gives rho = 0, p = 1 for constant input where SciPy gives NaN;
  statrs returns `None` for a t moment that is undefined or infinite, where
  SciPy returns NaN or infinity.

A pass is a spot check, not a verification: a handful of cases (5 to a few
hundred) per row, not a dataset. A row only becomes verified here when a
later part gives it a dataset.

### Method

- **Batch.** The brief asked for most-used first and a first batch if 134
  rows do not fit one part. List A's 77 untested rows split by package count
  into 41 (7 or more packages), 15 (6) and 21 (5); the first group is this
  batch.
- **Checks.** For each row, a small Rust program called the matched item at
  the version pinned in `rust-match.csv` (exact `=x.y.z` dependency, Rust
  1.97.0), on cases chosen to cover ordinary inputs and the hard ones SciPy
  handles (tiny and huge scales, subnormal probabilities, ill-conditioned
  data). The reference was the defining mathematics in mpmath 1.4.1 at 50
  digits, confirmed to round to the same double at 100 digits; where the
  repository already has a tested mpmath route (normal, gamma, beta and t
  quantiles) it was used. SciPy 1.18.1 on the same cases is the second
  opinion. Errors use the harness's relative error; array outputs that can
  be near zero (filters, transforms) use the normwise error
  max |v - ref| / max |ref|.
- **Allowance**, fixed before the crate's results were read: 1e-13 for closed
  forms and exact sums, max(1e-13, 2 kappa 2^-53) for scalar functions with
  condition number kappa, max(1e-13, 4 x SciPy's worst error) where
  conditioning makes 1e-13 unreachable for SciPy too, the requested
  tolerance for solvers and quadrature, and a one-sample Kolmogorov-Smirnov
  p-value of at least 0.01 for random draws (1e6 draws per parameter set,
  rand 0.10.5 `StdRng`, seeds 63 and 64).
- **Verdicts:** `pass` (every case within the allowance), `inaccurate`
  (some case beyond it, every error at most 1e-6), `wrong` (an error above
  1e-6, a wrong NaN, infinity or zero, a panic, or a wrong output length).
  NaN, infinity or an error is accepted where the true value is undefined
  or overflows.
- **Confirming a bug.** Each wrong or inaccurate row was rerun as a minimal
  program in a fresh `cargo new` project with one pinned dependency, the
  reference was rederived a second way (an identity, a second mpmath route,
  or SciPy agreeing with mpmath), a random scan with a fixed seed gave the
  affected range, and the crate's source gave the root cause. These are
  checklist steps 1, 3, 4 and 5 of `findings/README.md`.
- **Findings 082 to 095 are drafts.** Checklist step 2 needs the mpmath
  route tested in `reference/tests/test_functions.py`, which comes with a
  dataset; none of these functions has one yet. No expected failure cites
  them, and nothing was reported to any other project.
- The check programs and scripts were scratch work and are not committed
  (rule 6); this section describes them, and each finding has its minimal
  program.

### `spot-checks.csv` columns

`name` (the key of `rust-match.csv`), `list`, `packages`, `crate`,
`version`, `item_used` (what the check called), `features` (crate features
enabled), `cases`, `values` (output values compared), `reference` (how the
mpmath reference was computed), `allowance`, `worst_error`, `worst_at`,
`scipy_worst` (SciPy's worst error on the same cases, where measured),
`verdict` (`pass`, `inaccurate`, `wrong`, `not comparable` (the crate
could not be built or run here; batch 63c's `splprep` until part 66 compared
it, so no row has it now), or `not checked`), `finding`,
`note` (what the check covered and did not; for unchecked rows, the batch
that will check them, or why the row is skipped).

### Split for the 93 rows not checked in batch 1

The owner chose on 2026-12-11 to check these before part 64 scores the
rows, in three batches, each its own pull request:

- **63b:** list A rows used by 5 or 6 packages, 36 rows (done, next
  section).
- **63c:** list B rows used by 4 packages, 23 rows (done, section "Part
  63, batch 63c").
- **63d:** list B rows used by 3 packages, 34 rows (done, section "Part
  63, batch 63d").
- Left out (the owner did not ask for them): the 15 `other crate` and
  `partly` rows from part 62, whose matched crate is untested (for example
  xsf's and libm's `erf`). The owner later asked for them; they were
  checked in part 71 (section "Part 71").

## Part 63, batch 63b: list A rows used by 5 or 6 packages

Spot checks, 2026-12-11, of the 36 list A rows used by 5 or 6 of the 85
packages, by the method of batch 1 ("Method" above). One row is skipped:
`scipy.stats.entropy` (ndarray-stats), because the owner decided on
2026-12-01 to skip entropy for now. Results are in
`docs/gap-map/spot-checks.csv`.

### What it found

Of the 35 rows checked, **21 pass, 3 are inaccurate and 11 are wrong**.

| Module | Rows | Pass | Inaccurate | Wrong | Skipped |
|---|---|---|---|---|---|
| `special` | 2 | 2 | 0 | 0 | 0 |
| `stats` | 8 | 2 | 2 | 3 | 1 |
| `signal` | 8 | 4 | 0 | 4 | 0 |
| `integrate` | 2 | 0 | 1 | 1 | 0 |
| `optimize` | 8 | 7 | 0 | 1 | 0 |
| `interpolate` | 8 | 6 | 0 | 2 | 0 |

- **Pass:** `hyp2f1` and `sph_harm_y` (xsf; xsf beats SciPy on
  near-integer `hyp2f1` cases); `binom.isf` (cdflib, judged on the real
  number it documents; its ceiling is SciPy's integer in 156 of 158 cases)
  and `mode` (scirs2-stats, integers only); `convolve`, `correlate` and
  `fftconvolve` (ndarray-conv), `sosfiltfilt` (sci-rs); `OptimizeResult`,
  `fmin_l_bfgs_b` and `root_scalar` (basin), `fmin` (argmin Nelder-Mead),
  `linprog` (good_lp with its pure-Rust `microlp` backend, also `highs`),
  `nnls`, `root` (levenberg-marquardt, method `lm` only);
  `RectBivariateSpline`, `BSpline`, `LinearNDInterpolator`,
  `NearestNDInterpolator` and `griddata` (scirs2-interpolate),
  `InterpolatedUnivariateSpline` (rusty-fitpack, s = 0).
- **Inaccurate** (beyond the allowance, never above 1e-6), each with a
  draft finding:
  - 100 anofox-statistics `kendall`: p-value about 1e-10 off, from statrs
    `erfc` (finding 004).
  - 105 anofox-statistics `t_test`: p and confidence limits up to 1.8e-11
    off for df above 30, from statrs (findings 010, 011).
  - 107 gauss-quad `Simpson`: naive summation, up to 1.8e-9 off above about
    1.3e6 intervals.
- **Wrong**, each with a draft finding:
  - 096 ndarray-interp `CubicSpline`: not-a-knot wrong whenever the last two
    intervals differ (errors up to 1.9).
  - 097 butterworth `Filter`: even-order highpass and bandstop numerators
    negated (`forward` gives -y; cancels in the two-pass filter, whose values
    are right), and a panic when the data length equals the padding
    (`filtfilt`).
  - 098 rubato `Fft`: output shifted by a fraction of a sample when an FFT
    size is odd (errors up to 0.18), one frame too long for some ratios
    (`resample_poly`, `resample`).
  - 099 scirs2-signal `savgol_filter`: wrong values, errors or panics for
    almost every window and order.
  - 101 linregress: p-values wrong when a standard error is below 2.2e-16;
    offset x loses digits.
  - 102 statrs `OnlineMoments` skewness: 0 or NaN for data spread below
    about 1e-104 or above 1e102 (`skew`).
  - 103 rusty-fitpack `splrep` with s > 0: never adds knots and panics
    (`UnivariateSpline`).
  - 104 lsap `solve`: rejects every cost matrix with +inf, which SciPy
    treats as a forbidden pairing (`linear_sum_assignment`).
  - 106 sci-rs `zscore`: naive mean loses digits on offset data (3.9e-5),
    inf or 0 at extreme scales.
  - 108 scirs2-integrate LSODA: NaN with `success = true`, a 4% first-step
    error, errors on stiff problems (`odeint`).
- SciPy is also wrong where 102 and 106 fail at extreme scales; mpmath
  decides. Where SciPy's own triangulation is the problem (Qhull at a
  1e6 offset gives a triangulation that is not Delaunay, 3e-2 off),
  scirs2-interpolate is right.
- Conventions to know (not counted as errors): anofox-statistics `kendall`
  always uses the normal approximation (SciPy is exact for small samples)
  and gives tau = 0, p = 1 for constant input; statrs skewness gives 0 for
  constant data (SciPy NaN); butterworth pads 3 x order samples (MATLAB's
  rule; part 62's note in `rust-match.csv` says 3 x (order + 1), the code
  says 3 x order); sci-rs `sosfiltfilt` and ndarray-conv reject short or
  too-long inputs with a panic or an error where SciPy raises or swaps
  them; argmin's Nelder-Mead stops on the spread of f only; cdflib
  `Binomial::inverse_ccdf` returns an error where the answer is below 0.

Findings 096 to 108 are drafts for the same reason as 082 to 095: checklist
step 2 waits for a dataset. No expected failure cites them, and nothing was
reported to any other project.

## Part 63, batch 63c: list B rows used by 4 packages

Spot checks, 2026-12-11, of the 23 list B rows used by 4 of the 85
packages, by the method of batch 1 ("Method" above). Results are in
`docs/gap-map/spot-checks.csv`.

### What it found

Of the 23 rows, **9 pass, 3 are inaccurate and 11 are wrong**. One of the
wrong rows, `splprep`, was not comparable here (its crate needs gfortran) and
was compared in part 66 (below); the table counts its verdict.

| Module | Rows | Pass | Inaccurate | Wrong | Not comparable |
|---|---|---|---|---|---|
| `special` | 3 | 2 | 0 | 1 | 0 |
| `stats` | 6 | 1 | 2 | 3 | 0 |
| `signal` | 2 | 0 | 0 | 2 | 0 |
| `integrate` | 2 | 0 | 0 | 2 | 0 |
| `optimize` | 6 | 4 | 0 | 2 | 0 |
| `interpolate` | 4 | 2 | 1 | 1 | 0 |

- **Pass:** `jn_zeros` and `xlogy` (xsf; `bessel_zeros` is bit-identical
  to SciPy on all 712 zeros); `uniform.rvs` (statrs, every draw inside
  [min, max]); `Bounds` (basin `BoxBounds` with L-BFGS-B, TNC and SLSQP,
  never a step outside the box), `LinearConstraint` (good_lp with
  `microlp`), `fsolve` (levenberg-marquardt, not MINPACK's hybrid method),
  `newton` (roots, judged by its documented stop rule); `interpn` and
  `make_interp_spline` (scirs2-interpolate; knots equal SciPy's).
- **Inaccurate** (beyond the allowance, never above 1e-6), each with a
  draft finding:
  - 111 scirs2-interpolate `PchipInterpolator`: polynomial extrapolation
    far outside the data up to 1.75e-12 off (inside the data it is right).
  - 118 statrs `geometric_mean`: logs added one by one, up to 1.9e-9 off
    for 1e5 values (`gmean`).
  - 119 anofox-statistics `wilcoxon_signed_rank`: the normal-approximation
    p-value is about 1e-10 off, from statrs `erfc` (finding 004).
- **Wrong:**
  - 109 scirs2-integrate `nquad`: a fixed 7-point rule per axis with no
    subdivision, always `converged = true` (`dblquad`).
  - 110 scirs2-integrate `solve_ivp` Radau and BDF: 5% to 2300% errors with
    `success = true`, errors at tight tolerances, event times off (RK45,
    RK23 and DOP853 pass).
  - 112 argmin `BrentOpt`: NaN once the interval passes about 1.3e154
    (`brent`).
  - 113 argmin `HagerZhangLineSearch`: an error on Beale's function and an
    endless loop on a scaled problem (`fmin_bfgs`; BFGS with More-Thuente
    passes).
  - 114 scirs2-signal `frequency_response`: phase off by w (len(b) -
    len(a)) for every FIR filter, inf where |A| < 1e-10 (`freqz`).
  - 115 statrs `ln_beta`: every digit lost once a/b exceeds about 1e10
    (`betaln`).
  - 116 xsf `gammainccinv`: up to 1.6e-4 off at subnormal q (`gamma.isf`);
    SciPy gives the same values, and mpmath decides.
  - 117 statrs `ContinuousCDF::inverse_cdf` (default): no quantile below
    7.9e-31, an endless loop for p > 1 (`rv_continuous`).
  - `gamma.pdf` (statrs `Gamma::pdf`): inf near the mode for shapes 144 to
    160, NaN or 0 in the tails; the code path of draft finding 082, which
    now records it.
  - `iirfilter` (sci-rs `iirfilter_dyn`): lowpass and highpass ba padded
    with N trailing zeros, the code path of draft finding 095; only
    Butterworth is implemented (the other types panic as not yet
    implemented; the documentation does not claim they work).
  - 138 splinify `cardinal_spline` (`splprep`, compared in part 66 below):
    the fit on equally spaced knots errors when u starts at 0 and silently
    drops the last knot in 11% of a scan. Batch 63c recorded the row as not
    comparable, because splinify binds the Fortran Dierckx library and does
    not build without gfortran, which was not installed then.
- Conventions to know (not counted as errors): anofox-statistics
  `wilcoxon_signed_rank` reports W+ where SciPy's two-sided statistic is
  min(W+, W-), and stays exact with zeros where SciPy switches to the
  normal approximation; basin's `Tnc` and `De` accept finite boxes only
  (documented); roots stops when |f| or the step is below one absolute eps,
  so multiple roots are found to sqrt(eps) or cbrt(eps), as documented.

Findings 109 to 119 are drafts for the same reason as 082 to 108:
checklist step 2 waits for a dataset. No expected failure cites them, and
nothing was reported to any other project.

## Part 63, batch 63d: list B rows used by 3 packages

Spot checks, 2026-12-11, of the 34 list B rows used by 3 of the 85
packages, by the method of batch 1 ("Method" above). Results are in
`docs/gap-map/spot-checks.csv`. With this batch every one of part 62's 134
untested rows has a verdict except `scipy.stats.entropy` (skipped).

### What it found

Of the 34 rows, **8 pass, 5 are inaccurate and 21 are wrong** (as first
recorded: 10 pass, 3 inaccurate, 21 wrong; part 72 changed the three
judgment calls below on the owner's word).

| Module | Rows | Pass | Inaccurate | Wrong |
|---|---|---|---|---|
| `special` | 4 | 2 | 0 | 2 |
| `stats` | 9 | 0 | 2 | 7 |
| `signal` | 11 | 3 | 1 | 7 |
| `optimize` | 7 | 3 | 0 | 4 |
| `interpolate` | 3 | 0 | 2 | 1 |

- **Pass:** `ellipk` (special), `entr` (xsf), `iirnotch` (biquad, against its documented
  cookbook design), `sosfilt` (sci-rs, as SciPy), `medfilt` (numeris,
  exact; 2-D square kernels), `NonlinearConstraint` (basin Slsqp and
  Cobyla), `differential_evolution` (basin De, 60 of 60 runs; SciPy 59)
  and `fmin_slsqp` (basin Slsqp).
- **Inaccurate** (beyond the allowance, never above 1e-6):
  - `BPoly` (scirs2-interpolate `HermiteSpline`): 1.24e-13 against 1e-13
    (power-basis Horner); no finding.
  - `LSQUnivariateSpline` (scirs2-interpolate `make_lsq_bspline`): 1.19e-13
    against 1.04e-13 at one extrapolated point; no finding.
  - `beta.pdf` (statrs `Beta::pdf`): 2e-10 to 8e-10 when a or b is above
    80, the `ln_gamma` cancellation of draft finding 115, which now
    records it.
  - 143 u-numflow `box_cox` (`boxcox`; part 72): the documented switch to
    ln y for |lambda| < 1e-10 is up to 3.55e-8 off; the lambda estimate
    passes.
  - 127 scirs2-signal `detrend` "constant" (part 72, under array rule C):
    a naive mean; long arrays on a large offset fail, up to 330 x the
    allowance (3.3e-11 of the scale).
- **Wrong:**
  - 120 anofox-statistics `chisq_test`: Yates' correction without the
    min(0.5, |O - E|) clamp, so p 0.75 where it is 1 (`chi2_contingency`).
  - 121 scirs2-stats `iqr` "nearest": ties rounded away from zero, wrong
    for every n = 3 (mod 4) (`iqr`).
  - 122 anofox-statistics `ptukey` and `qtukey`: absolute errors up to
    2.1e-5, upper tail as 1 - lower, quantiles up to 17% off
    (`studentized_range.sf` and `.ppf`).
  - 123 scirs2-signal `cheby2`: almost no stopband attenuation.
  - 124 scirs2-signal `firwin`: wrong centre tap for every odd length,
    highpass filters flipped.
  - 125 scirs2-signal `tf_to_zpk`: roots of degree 3 and up lost,
    duplicated or misplaced (`tf2zpk`).
  - 126 sci-rs `lfilter_zi_dyn`: a panic in debug builds and an
    out-of-bounds write in release builds for a length-1 filter.
  - 128 scirs2-stats `periodogram`: the last bin halved for every odd
    length.
  - 129 windowfunctions Hann: NaN for length 1, a panic for length 0
    (`windows.hann`).
  - 130 scirs2-interpolate Clough-Tocher: error about 2e-17 x offset /
    size far from the origin (`CloughTocher2DInterpolator`).
  - 131 peroxide `BisectionMethod`: "no root" on valid brackets when f is
    tiny or the bracket huge (`bisect`).
  - 132 argmin `NonlinearConjugateGradient`: an error instead of a result
    on most problems (`fmin_cg`).
  - 133 scirs2-optimize `minimize_powell`: stops at the start of a line
    with `success = true` (`fmin_powell`).
  - 134 xsf `inv_boxcox`: wrong for subnormal lambda; SciPy gives the same
    values, and mpmath decides.
  - 135 xsf `betainccinv`: up to 4e-4 off at q near 2^-1074, documented in
    the crate (`beta.isf`).
  - 136 statrs `Beta::sample`: NaN draws when a + b is below about 0.02
    (`beta.rvs`).
  - 137 statrs `MultivariateNormal::ln_pdf`: infinite when (2 pi)^d det
    Sigma overflows or underflows (`multivariate_normal.logpdf`).
  - 142 statrs `logit` (part 72): up to 0.5 relative near p = 1/2, where
    SciPy is exact; the absolute error stays below 2.9e-16.
  - `argrelmax` (find_peaks): a non-finite first value removes every peak
    and a +inf plateau is never reported; added to draft finding 093.
  - `fminbound` (argmin `BrentOpt`): the huge-interval failure of draft
    finding 112.
- Conventions and judgment calls (not counted as errors):
  - `logit`: statrs takes the log of the rounded ratio p / (1 - p), so near
    p = 1/2 the relative error reaches 0.5 where SciPy is exact. The
    condition number there is about 9e15, so the committed allowance
    max(1e-13, 2 kappa 2^-53) is about 2 and the row passed. **Overruled in
    part 72** (owner, 2026-12-12): the allowance stands for rounding no
    double-precision method can avoid, and SciPy avoids this one; the row is
    wrong, low-severity draft finding 142. statrs panics on NaN.
  - `boxcox`: u-numflow uses ln y for |lambda| < 1e-10, as documented
    (3.5e-8 from the exact series there), and its lambda estimate stops at
    its documented 1e-6 golden-section tolerance. On the flattest dataset
    lambda is 1.25e-6 relative off, but the exact log-likelihood there is
    within 2.4e-14 of its maximum, below one unit in the last place, so
    double precision cannot tell the two apart. Counted as a pass. **Overruled
    in part 72** (owner, 2026-12-12): the documented switch is judged like
    any value (as draft finding 135 was), so the row is inaccurate,
    low-severity draft finding 143. The lambda estimate keeps its pass
    against its documented 1e-6 bracket; part 72 found that the reason above
    holds only on flat, clustered data (on ordinary data SciPy finds lambda
    50 to 4,000 times more closely).
  - `detrend`: one scan array is above 1e-6 and 2.3 x its allowance
    (4 x SciPy's error on that array), so the row was wrong, not
    inaccurate; the fixed cases stay within their allowance. **Overruled in
    part 72** (owner, 2026-12-12): under array rule C every case above
    passes, but long arrays on a large offset still fail C, so the row is
    inaccurate and draft finding 127 is kept, rewritten to the C numbers.
  - `iirnotch`: biquad implements the RBJ cookbook notch, which differs
    from SciPy's design by up to 0.77 for ordinary inputs; judged against
    its own documented formula.
  - `windows.hann`: the periodic window of length 1 is 0 by the closed form
    and 1 in SciPy; a convention.
  - `ellipk` (special) panics for m > 1 (documented) and for NaN (not
    documented).

Findings 120 to 137 are drafts for the same reason as 082 to 119:
checklist step 2 waits for a dataset. No expected failure cites them, and
nothing was reported to any other project.

## Part 64: scores and the order of the work

Desk work, 2026-12-11, from parts 61 to 63 only; nothing was run against a
crate. Part 66 later changed one row (`splprep`, from not comparable to
wrong, score 2.0 to 6.0); the numbers below include it. Every one of the 181 rows of `rust-match.csv` gets a score in
`docs/gap-map/scores.csv` (same key, `name`), and the scores set the order of
the work after Milestone 6 (section "The order" below; `docs/roadmap.md`
follows it). The owner can change the order; the scores say where the
numbers point, not what must happen.

### How a row is scored

A row is a **gap** when there is no Rust implementation that this
repository knows to be right: the matched crate is wrong, inaccurate,
untested, only a partial match, or missing. Each row gets three numbers.

1. **Use**: how many of the 85 corpus packages use it (part 61). For a
   distribution method it is the number of packages that call that method
   directly (`norm.cdf` 15, `norm.expect` 1), not the distribution's count
   (`norm` 30), because the work is per method. Methods called on a frozen
   distribution are missed by the scan, so these counts are low limits.
2. **Gap**, 0 to 3: how badly the matched crate fails, from part 62's
   `checked_here` and part 63's verdict, using the severity already recorded
   in each finding (`findings/README.md`: silently wrong is high, an error,
   panic or NaN is medium, a small inaccuracy is low; since part 124 a fault
   that only numbers beyond 1e150 or below 1e-150 show is medium at most).

   | Gap | When |
   |---|---|
   | 3 | No Rust crate at all, or wrong with a high-severity finding |
   | 2 | Wrong with a medium-severity finding |
   | 1 | Wrong with a low-severity finding; inaccurate (part 63's verdict, at most 1e-6); matched crate not tested here (part 62's `other crate` and `partly`, part 63's `not comparable`, `entropy` skipped); or a partial match that passed |
   | 0 | Passed (a dataset here, or a spot check) and a full match |

   For rows with a dataset here, the findings counted are those for the
   matched crate in `checked_where`; for spot-checked rows, those in
   `spot-checks.csv`. With several findings the highest severity counts.
3. **Effort**, 1 to 3: how hard the row is to verify or fix, by the kind of
   answer it gives, because that decides how much the harness must grow.

   | Effort | Kind | Rows | Why |
   |---|---|---|---|
   | 1 | `scalar`: numbers in, one number or a few out (special functions, distribution methods, tests and statistics of a sample) | 91 | The harness, data format and judging rules take these unchanged, as in Milestones 2 to 5 |
   | 2 | `array or function`: an array out (filters, windows, interpolants, ranks) or a function in (quadrature) | 60 (3 of them at effort 3: no crate) | Needs a rule for judging a whole array (part 63 used max \|v - ref\| / max \|ref\|), a change to the conventions for the owner, and a catalogue of test functions |
   | 3 | `search or random`: iterative solvers and optimisers judged by their stopping rules, ODE solvers, random draws | 30 | Needs judging rules for tolerances and statistical tests, another conventions change |

   A row with no Rust crate gets one more (at most 3), because the code has
   to be written first.

**Score = use x gap / effort**, rounded to one decimal. Rows are ranked by
score, then by use, then by name. Examples: `pearsonr` (13 packages,
wrong with high-severity draft finding 088, scalar) scores 13 x 3 / 1 = 39,
the top; `welch` (7 packages, finding 094 high, array) 7 x 3 / 2 = 10.5;
`odeint` (6, finding 108 high, solver) 6 x 3 / 3 = 6; `erf` (14 packages,
libm untested here) 14 x 1 / 1 = 14 (0 since part 71 checked libm). A row with gap 0 scores 0.

The rule was fixed before the totals were added up, and the three judgment
calls of part 63d stood as recorded: `boxcox` and `logit` passed (gap 0),
`detrend` was wrong (low-severity finding 127, gap 1). Part 72 overruled
all three on the owner's word (section "Part 72"); the figures below
include that.

### What it found

- **118 of the 181 rows are gaps**: 64 with gap 3, 11 with gap 2, 43 with
  gap 1. The other 63 have no gap found: 3 pass a dataset here (`norm.ppf`,
  libm `tgamma` and `lgamma`) and 60 passed a spot check, which is not yet a
  verification (next step `dataset to verify the pass`).
- **Statistics dominate.** The scores add up to 775.1, and the scalar
  `stats` rows hold 419.0 of it (54%). statrs alone is the matched crate on
  47 gap rows worth 373.7 (48%); anofox-statistics follows with 83.0, partly
  because its p-values call statrs's `erfc` (draft findings 100, 105, 119
  repeat finding 004).
- **A third of the score is already verified.** 26 rows (all statrs, score
  261.0) are checked here against a dataset and fail with an approved
  finding (009 to 013, 019 to 022, 026, 027, 031, 032, 050, 066, 067). Their
  next step is a fix, not more checking (`next` = `fix (verified)`). Part 71
  added two statrs rows that call a verified function directly and fail
  under its approved finding (`t.interval`, 011; `gammaincc`, 012), so 28
  rows worth 270.0 now have that next step.
  (Corrected in part 68: `binom.ppf` fails under finding 066, the default
  discrete quantile search, not 067 and 069 as first recorded; its score is
  unchanged. Part 68's proposal for a statrs patch covering these rows is
  `docs/statrs-patch-proposal.md`.)
- **The top 10:** `pearsonr` 39.0 (anofox-statistics, draft 088), `t.ppf`
  33.0 (statrs, 011), `t.sf` 21.0 (010), then at 18.0 `quad` (quadrature,
  draft 090), `digamma` (statrs, 031), `chi2.ppf` (statrs, 013),
  `linregress` (draft 101), `skew` (statrs, draft 102) and `t.cdf` (010),
  and `norm.cdf` 15.0 (statrs, low-severity 009 but 15 packages).
- **Spectral analysis is a small part of the use.** `welch` (7 packages,
  10.5) and `periodogram` (3, 4.5) are the only spectral rows on the lists;
  `spectrogram` (2 packages), `stft` (1), `csd` and `coherence` (0) are
  below them. The signal rows as a whole score 122.5, mostly filters,
  windows, peaks and the Hilbert transform.
- **The missing special functions of Phase C are not used in the corpus.**
  `fresnel` and `struve` 0 packages, `expi`, `exp1`, `sici` and `zeta` 1
  each (part 61), so none is on list A or B and none has a score. The
  special-function gaps that matter are existing functions: `digamma`,
  `binom`, `betaln`, `polygamma`, `beta` and 7 more, scoring 94.0 together.
  (Before part 71 this was 20 rows and 122.0: 13 of them, untested here,
  could be checked against datasets this repository already has. Part 71
  did so: 9 pass and leave the gaps, `polygamma`, `beta` and `wofz` are
  wrong, and `gammaincc` repeats approved finding 012.)
- **Only 3 rows have no Rust crate:** `cumulative_trapezoid` (6.0) and
  `expect` of `norm` and `chi2` (1.0 each).

| Step | Rows that are gaps | Score | Share | Next steps |
|---|---|---|---|---|
| 1. Statistics and distributions, scalar | 52 | 419.0 | 54% | 27 datasets, 24 fixes (statrs), `entropy` skipped |
| 2. Special functions in use, scalar | 12 | 94.0 | 12% | 8 datasets, 4 fixes (statrs) |
| 3. Signal processing, spectral analysis included | 21 | 122.5 | 16% | 21 datasets |
| 4. Other array outputs (integrate, interpolate, statistics returning arrays, exact optimisation) | 21 | 109.5 | 14% | 18 datasets, 3 builds |
| 5. Solvers and random draws | 12 | 30.1 | 4% | 12 datasets |

### The order

Steps follow from the scores: the biggest total first, and between two
nearly equal totals, the one the harness can take unchanged.

1. **Statistics and distributions (Phase A, continued).** About half of all
   the score, and the harness needs nothing new. Two kinds of work:
   - Datasets for the other 27 gap rows (draft findings, inaccurate,
     untested or partial), by score: `pearsonr` (088), `linregress` (101), `skew` (102),
     `chi2_contingency` (120), `f.isf` (cdflib, 086), `gamma.pdf` (082),
     `studentized_range.sf` (122), `spearmanr` (088), then the rest in
     `scores.csv` order. Each dataset gives its draft finding the tested
     mpmath route of checklist step 2, so the finding can be approved.
   - Fixes for the 24 verified statrs rows, from `t.ppf` (33.0) down
     (`t.interval` joins them in part 71: two `t.ppf` calls, finding 011): a
     statrs patch and fix crate like the puruspe one (Milestones 3 and 5).
     The owner decides whether and when (Milestone 5 also waited for the
     owner's go-ahead). With the 4 statrs rows of step 2 they are a third
     of all the score.
2. **Special functions in use (Phase C, first half).** 94.0 at effort 1
   (122.0 before part 71, 91.0 before part 72): `digamma` (fix, 031), `binom` (xsf, 087),
   `betaln` (statrs, 115), `polygamma` (xsf, 141), `beta` (statrs, 139),
   `expit` (statrs, 084), then the rest in `scores.csv` order. New
   `check-xsf` and `check-libm` crates, and three more items in
   `check-statrs`, run against datasets this repository already has
   (`erf`, `erfc`, `erfinv`, `iv`, `jv`, `kv`, `faddeeva`, `beta`,
   `gamma_sf`, `digamma`, `trigamma`, `gammaln`) and cover 13 rows at
   little cost. Part 71 ran those 13 in scratch: 9 pass, so wiring them in
   verifies the passes, and the datasets give findings 139 and 140 their
   expected failures. xsf's 13 and libm's 4 spot-check passes (for example
   `hyp2f1`, `norm.isf`, `erf`) can be verified on the way.
3. **Signal processing (Phase B).** 122.5, nearly the same total as step 2
   before part 71 (94.0 since; see "Part 71" and "Part 72"),
   but every row needs the array rule first (effort 2), so it comes after
   step 2; the owner can decide that rule while step 2 runs. In score
   order: `find_peaks` (093), `get_window` (092), `hilbert` (091), `welch`
   (094), `filtfilt` (097), `resample_poly` (098), `savgol_filter` (099),
   `resample`, `freqz`, and the rest. The spectral build of the roadmap
   (`welch`, `periodogram`, `spectrogram`, `csd`, `coherence` on rustfft)
   comes at `welch`'s place and takes `periodogram`, `detrend` and the
   windows (`get_window`, `windows.hann`) with it, since a spectral
   estimate is built from them. The filter checks the roadmap asked for
   before building (`butter`, `sosfilt`, `sosfiltfilt`, `savgol_filter`)
   were spot-checked in part 63; their datasets come in this step.
4. **Other array outputs.** 109.5, same array rule: `quad` (18.0, 090),
   `rankdata` (13.5, 089), `CubicSpline` (096), `zscore` (106), `trapezoid`,
   `cumulative_trapezoid` (to build), `dblquad`, `splprep` (138), then the
   rest.
5. **Solvers and random draws.** 30.1: `odeint` (108), `solve_ivp` (110),
   the argmin, scirs2-optimize and peroxide failures (112, 113, 131 to
   133) and `beta.rvs` (136). Last because they need new judging rules and
   score least.
6. **Missing special functions (Phase C, second half):** Fresnel,
   exponential, sine and cosine integrals, Struve, zeta, hypergeometric.
   Unused in the corpus, so last; puruspe issue #20 (Fresnel, open since
   2024) is the one reason from outside the corpus to move Fresnel up, and
   that is the owner's call.

Within a step, rows that share a crate or a code path go together (statrs
`StudentsT` `ppf`, `sf` and `cdf`; finding 082's `ChiSquared::pdf` and
`Gamma::pdf`), and a crate's spot-check passes join the step that adds its
check crate.

### Limitations

- The score uses the matched crate of part 62 (the most downloaded). Where
  another crate in `other_matches` does better (xsf `ndtr` for `norm.cdf`),
  the gap for a user who switches is smaller than the score says.
- Effort is a class, not a time estimate; one dataset can be much bigger
  than another of the same class.
- Severity is taken as recorded. Draft finding 116 (xsf `gammainccinv`,
  subnormal q only) is graded high while 085 and 135 (the same kind of
  error in `chdtri` and `betainccinv`) are low; scored as recorded, so
  `gamma.isf` scores 3.0 rather than 1.0 (use 1). Nothing else in the order
  depends on it.
- Use counts come from 85 libraries, not from scripts and notebooks
  (part 61, "Limitations").

### `scores.csv` columns

`rank`, `name` (the key of `rust-match.csv`), `list`, `module`, `use`,
`use_basis` (`name`: the name's package count; `method`: the packages
calling that distribution method), `crate` (matched crate, `-` if none),
`match` (`full`, `partial`, `none`), `basis` (where the gap comes from:
`dataset here, crate wrong`, `dataset here, passes`, `spot check` and its
verdict, `matched crate untested`, `not comparable`, `not checked
(skipped)`, `no Rust crate`; `; partial match` when a pass is only
partial), `findings`, `gap`, `effort`, `kind` (`scalar`, `array or
function`, `search or random`), `score`, `step` (1 to 5 of "The order"; `-`
for no gap), `next` (`dataset`, `fix (verified)`, `build (no crate)`,
`dataset to verify the pass`, `none (no gap found)`, `none (partial match
passes)`, `skipped (owner, 2026-12-01)`).

The scoring script was scratch work and is not committed (rule 6); this
section gives every rule needed to recompute `scores.csv` from
`scipy-usage.csv`, `rust-match.csv`, `spot-checks.csv` and the findings.

## Part 66: `splprep` compared with gfortran installed

Spot check, 2026-12-11, of the one row batch 63c could not compare:
`scipy.interpolate.splprep` (list B, 4 packages), matched to splinify 0.2.2.
splinify binds the netlib Fortran Dierckx library through dierckx-sys 0.1.1,
which compiles it with gfortran. gfortran 13.3.0 was installed on the
checking machine from the system package manager (`apt-get install
gfortran`); nothing in this repository depends on it, and no crate here uses
splinify.

### What it found

**Wrong** (draft finding 138, high severity). The interpolating, smoothing
and closed-curve fits are right; the fit on equally spaced knots is not.

- **Pass:** `interpolating_spline`, `smoothing_spline` (s = m rms^2) and the
  closed-curve fits of `ClosedParameterSplineCurveFit`, for k = 1, 3 and 5,
  1 to 3 dimensions, 2 to 200 points, weights, clustered u (spacing 1e-6),
  u offset by 1e6 and points scaled by 1e-200 and 1e200. The knots equal
  SciPy's bit for bit in all 37 fits that ran, the curve is within 1.0e-15
  (normwise) of SciPy's, and the crate's error is at most 1.86 times SciPy's.
  The worst error, 3.4e-12 (clustered u), is SciPy's too.
- **Wrong:** 138 splinify `cardinal_spline` (least squares on knots dt
  apart, SciPy's `splprep(task=-1)` with those knots):
  - u starting or ending at 0, or at a negative multiple of dt, gives
    `FitError(53)`, displayed as "unknown error" (u in [0, 1], SciPy's
    default parameter range, is one such case);
  - exactly one knot inside the range gives `FitError(205)`;
  - in a scan of 20,000 fits, 11% silently used one knot fewer than
    documented, moving the curve by up to 4.6e-4 (median 1.8e-5), and 0.6%
    added a knot within rounding of the end.

  The cause is the knot construction in the crate's Rust code (a relative
  nudge that does nothing at 0, and knots built by a running sum); the
  finding gives the lines.
- Also found (in the finding's notes, not counted): the accessors `u()` and
  `xn()` of `ParameterSplineCurveFit` panic on every fit.
- Conventions to know (not counted as errors):
  - splinify needs the parameter u from the caller; SciPy computes it from
    chord lengths when it is not given. The check passed SciPy's u.
  - Only k = 1, 3 and 5.
  - Smoothing results that FITPACK flags with ier 1 to 3 (knot storage
    full, s too small, iteration limit) are returned as `Err`; SciPy warns
    and returns the fit.
  - A closed curve needs the first and last points equal to within
    2.2e-16 (absolute) or Dierckx refuses it (ier = 10), although the crate's
    own check allows 1e-10; SciPy sets the last point equal to the first.
  - spliny's `evaluate` holds the end values outside [u(1), u(m)] where SciPy
    extrapolates, and needs u strictly increasing.
  - `smoothing_spline_optimize` has no SciPy counterpart and was not
    checked.

### Method

Part 63's method ("Method" above), for the same kind of row as
`UnivariateSpline` (batch 63b):

- **Cases:** 44: 14 interpolating, 12 smoothing, 10 on equally spaced knots,
  4 closed interpolating and 4 closed smoothing; 6,370 output values compared.
- **Reference:** mpmath 1.4.1 at 50 digits, confirmed at 100 (the two agree
  to 1.5e-52). Interpolation and least squares are solved exactly on the same
  knots. Smoothing uses FITPACK's criterion: minimise the jumps of the k-th
  derivative at the interior knots subject to the residual sum fp(p) = s,
  solved exactly in mpmath on SciPy's knots. SciPy 1.18.1 is the second
  opinion.
- **Allowance:** 4 x SciPy's distance from the exact solution, since FITPACK
  stops when fp is within 0.1% of s; for interpolation and least squares,
  max(1e-13, 4 x SciPy's error).
- **Errors** are normwise per curve: max |v - ref| / max |ref| for each
  dimension.
- Numbers were passed to the Rust program as IEEE bit patterns, because
  serde_json 1.0.157 without `float_roundtrip` read some decimals 1 ulp off.
- The check program and scan were scratch work and are not committed
  (rule 6); the finding has the minimal program.

### Effect on the scores

`splprep` goes from gap 1 (not comparable) to gap 3 (wrong, high severity):
score 4 x 3 / 2 = 6.0 instead of 2.0, rank 46 instead of 99, still step 4.
The total becomes 797.6 and step 4's 108.0; part 64's figures above already
include this.

## Part 71: the 15 rows whose matched crate was untested

Spot checks, 2026-12-12, of the 15 rows that part 63 left out: part 62's
`other crate` rows (this repository checks another crate for the function,
not the matched one) and `partly` rows (it checks only part of the
function). Results are in `docs/gap-map/spot-checks.csv`; draft findings 139
to 141 are new.

### What it found

9 rows are right, 1 is right but only a partial match, and 5 are wrong.

| Row | Matched crate | Verdict | Finding |
|---|---|---|---|
| `erf` | libm 0.2.16 | pass (worst 2.2e-16) | |
| `erfc` | libm 0.2.16 | pass (3.2e-16) | |
| `erfinv` | statrs 0.19.1 | pass (2.9e-16) | |
| `j0` | libm 0.2.16 | pass (4.7e-16) | |
| `j1` | libm 0.2.16 | pass (8.3e-16) | |
| `jv` | xsf 0.7.0 | pass (5.4e-14, half the allowance) | |
| `iv` | xsf 0.7.0 | pass (1.4e-14) | |
| `k0` | xsf 0.7.0 | pass (6.4e-16) | |
| `loggamma` | xsf 0.7.0 | pass (1.0e-14, real and complex) | |
| `norm.interval` | statrs 0.19.1 | pass, partial match (7.0e-15) | |
| `polygamma` | xsf 0.7.0 | wrong: inf or NaN for n of 171 or more, 0 in a window of x for n from about 10 to 170 | 141 (draft, high) |
| `beta` | statrs 0.19.1 | wrong: 1, 0, inf or NaN when a and b differ greatly; up to 2.5e-10 for a, b up to 1e5 | 139 (draft, high) |
| `wofz` | xsf 0.7.0 | wrong: 0 instead of a subnormal value for \|z\| above 1.27e308 | 140 (draft, low) |
| `gammaincc` | statrs 0.19.1 | wrong: up to 1e-9 for large a, subnormal results flushed to 0 | 012 (approved, low) |
| `t.interval` | statrs 0.19.1 | wrong: two `inverse_cdf` calls, each with finding 011's errors and slowness | 011 (approved, high) |

- SciPy 1.18.1 gives the same wrong values for `polygamma` and `wofz`: xsf
  translates SciPy's code. SciPy is right where statrs `beta` is wrong,
  except for moderate a and b, where both are off by up to about 2.5e-10.
- Conventions to know (not counted as errors): xsf's real `loggamma` is NaN
  for x < 0, as SciPy's (the complex one gives the principal branch);
  statrs `gamma_ur` panics at x = 0, as its documentation says.
- 13 of the 15 rows were run on datasets this repository already has
  (`erf`, `erfc`, `erfinv`, `jv`, `jv_large`, `iv`, `iv_large`,
  `iv_nonint`, `kv`, `faddeeva`, `digamma`, `trigamma`, `gammaln`, `beta`,
  `gamma_sf`) through the harness, in a scratch program outside the
  repository. Wiring them into check crates (roadmap step 2) makes the
  passes verifications and lets expected failures cite findings 139 and
  140.

### Method

Part 63's method ("Method" above).

- **Reference:** the repository's mpmath routes for the datasets; for the
  scans, mpmath 1.4.1 at 50 and 100 digits (points where the two disagree
  were dropped), plus the second routes named in each finding.
- **Allowance:** the dataset's own tolerance on its points; on scan points
  max(1e-13, 2 kappa 2^-53), with kappa the condition number of the row's
  function in its inputs. For the intervals kappa also covers loc and scale.
- **Scans** (numpy `default_rng`, seed 71 unless noted): 1,500 random
  arguments each for `erf`, `erfc`, `erfinv`, `j0` and `j1`; 1,200 for
  `k0`; 1,000 (order and argument) for `jv` and `iv`; 1,000 complex
  arguments for `loggamma`; 1,280 for `polygamma` with n from 2 to 100, and
  600 more with n up to 200 and x up to 1e300 (seed 7101); 1,614 points with
  |z| from 1e300 to the largest double for `wofz` (seed 7101); 1,500 for
  `beta` with a and b from 1e-300 to 1e300 (seed 7139).
- **Intervals:** endpoints loc + scale x ppf((1 -+ c)/2), with (1 -+ c)/2
  formed in doubles as SciPy's `interval` does; 11 values of c from 1e-10
  to 1 - 1e-15 and 5 (loc, scale) pairs; df from 1 to 1e8 (10 values) for
  `t`. Each `inverse_cdf` call had 5 s; 55 `t` cases did not return.
- The check program, scans and generator were scratch work and are not
  committed (rule 6); each finding has its minimal program and seeds.

### Effect on the scores

- The 9 passing rows go from gap 1 (matched crate untested) to gap 0, next
  step `dataset to verify the pass`; their 45.0 drops out. `erf` (14.0) was
  the largest.
- `norm.interval` stays at gap 1 (a partial match that passed).
- `polygamma` goes to gap 3 (12.0, rank 17), `beta` to gap 3 (9.0, rank
  27) and `t.interval` to gap 3 (6.0, rank 56, next `fix (verified)`).
  `wofz` (low-severity 140) and `gammaincc` (approved low-severity 012,
  next `fix (verified)`) stay at gap 1 (3.0 each).
- The total goes from 797.6 to 770.6; step 1 from 415.0 to 419.0 and step 2
  from 122.0 (20 rows) to 91.0 (11 rows). Part 64's figures above already
  include this.
- Step 2 (91.0) is now well below step 3, signal processing (122.5). By the
  rule of "The order" (biggest total first) signal processing would come
  before the special functions. The order above is left as it was, since
  the owner has already set step 2's place (the Fresnel crate check, option
  B, runs in step 2); this is for the owner when the next milestone is
  planned.

## Part 72: part 63's three judgment calls overruled

The evidence for part 63d's three judgment calls is in
`docs/judgment-calls-review.md` (part 72, PR #96). The owner answered
"Overrule all three" on 2026-12-12:

- `logit` (statrs): pass to **wrong**, low-severity draft finding 142. The
  condition-number allowance stands for rounding that no double-precision
  method can avoid; SciPy is exact where statrs is 0.5 off.
- `boxcox` (u-numflow): pass to **inaccurate**, low-severity draft finding
  143, for the documented switch to ln y below |lambda| = 1e-10 (up to
  3.55e-8). The lambda estimate keeps its pass against its documented 1e-6
  bracket.
- `detrend` "constant" (scirs2-signal): wrong to **inaccurate** under array
  rule C; draft finding 127 is kept and rewritten (long arrays on a large
  offset fail C, up to 330 x the allowance).

### Effect on the scores

- `logit` goes from gap 0 to gap 1: 3 x 1 / 1 = 3.0, rank 78, step 2
  (special functions), next `dataset`.
- `boxcox` goes from gap 0 to gap 1: 3 x 1 / 2 = 1.5, rank 106, step 4
  (statistics returning arrays), next `dataset`.
- `detrend` stays at gap 1 (an inaccurate verdict and a low-severity
  finding both score 1): 1.5, rank 102.
- The total goes from 770.6 to 775.1; step 2 from 91.0 (11 rows) to 94.0
  (12 rows) and step 4 from 108.0 (20 rows) to 109.5 (21 rows). Part 64's
  figures above already include this. The order of the steps is unchanged.

## Part 84: filter design datasets

Part 84 (Milestone 8) added datasets for `butter`, `iirfilter`, `cheby2`,
`firwin`, `tf2zpk`, `freqz` and `iirnotch`. No gap, score or total changes;
only `basis` and `next`:

- `butter` (sci-rs, 095), `cheby2` (123), `firwin` (124), `tf2zpk` (125)
  and `freqz` (114, all scirs2-signal) fail their datasets under approved
  findings: `dataset here, crate wrong`, next `fix (verified)`.
- `iirfilter` (sci-rs): its zeros, poles and gain pass all 112 points
  (`dataset here, passes; partial match`). Finding 095 stays on the row:
  its cause is the `b, a` output of `iirfilter_dyn` itself
  (`iirfilter.rs:209`), verified through the `butter` dataset, so next is
  `fix (verified)`.
- `iirnotch` (biquad): passes all 42 points once SciPy's quality factor is
  converted to the cookbook's (`crates/check-biquad`); it stays at gap 1 as
  a partial match that passed (only the notch, with a different Q), next
  `none (partial match passes)`.

## Part 85: filtering datasets

Part 85 (Milestone 8) added datasets for `lfilter`, `lfilter_zi`, `sosfilt`,
`sosfiltfilt`, `filtfilt` (with `lfilter_butter` for the butterworth crate's
one-pass filter), `savgol_filter` and `medfilt`.

- `filtfilt` (butterworth, 097), `savgol_filter` (scirs2-signal, 099) and
  `lfilter_zi` (sci-rs, 126) fail their datasets under now approved
  findings: `dataset here, crate wrong`, next `fix (verified)`; gaps
  unchanged (all three high severity).
- `lfilter` (scirs2-signal) and `sosfilt` (sci-rs) pass every point:
  `dataset here, passes`, next `none (no gap found)`; gap 0 as before.
- `medfilt` (numeris) passes all 11 points with the square kernel: `dataset
  here, passes; partial match` (numeris filters 2-D arrays with a square
  window only), gap 1 as before, next `none (partial match passes)`.
- `sosfiltfilt` (sci-rs) gives the right values at every defined point but
  panics on a signal not longer than its padding, where SciPy raises
  ValueError: new medium-severity finding 144. It goes from gap 0 to gap 2:
  5 x 2 / 2 = 5.0, rank 60, step 3, next `fix (verified)`. Rows from the old
  rank 60 down move one place.

### Effect on the scores

- The total goes from 775.1 to 780.1; step 3 (signal processing) from 122.5
  (21 rows) to 127.5 (22 rows). The order of the steps is unchanged.

## Part 86: resampling datasets

Part 86 (Milestone 8) added datasets for `resample` and `resample_poly`.
No gap, score or total changes; the rows keep their part 62 match:

- Both rows are matched to rubato (`Fft`), the most downloaded crate, with
  draft finding 098 from part 63b's spot check. rubato resamples in chunks
  with its own sinc filter, so it differs from both SciPy definitions by
  far more than rounding even when aligned (2e-4 to 1.3e-3 from
  `resample_poly`, about 3e-11 from `resample`); the datasets cannot judge
  it, so 098 stays draft and the rows stay `spot check wrong`, next
  `dataset` (a dataset for rubato would need a filter-accuracy tolerance,
  a conventions change for the owner).
- The `other_matches` crates now have datasets and fail them under new
  high-severity findings: sci-rs `resample` (145, wrong at 110 of 189:
  the bin m // 2 dropped for odd m, the bin num/2 not doubled when
  downsampling to an even num) and scirs2-signal `resample_poly` (146,
  wrong at 222 of 319: a step hold at every phase but 0 when up > 1). For
  a user who picks either of them the gap is the same high severity; the
  scores are unchanged.

### Effect on the scores

- None: the total stays 780.1 and step 3 (signal processing) 127.5.

## Part 87: convolution datasets

Part 87 (Milestone 8, its last part) added datasets for `convolve`,
`correlate` and `fftconvolve` (385 points each: 1-D and 2-D, modes full,
same and valid) to verify part 63's spot-check passes.

- ndarray-conv 0.6.1 passes every point of all three: `conv` for
  `convolve`, `conv` with `no_reverse()` for `correlate` and `conv_fft` for
  `fftconvolve` (worst 3.5e-16, 2.4e-16 and 2.9e-16 of the scale; tolerance
  1e-13). The rows go from `spot check pass` to `dataset here, passes`,
  next `none (no gap found)`; gap 0 as before.
- Not checked: the `other_matches` (sci-rs, scirs2-signal, numeris and
  others, 1-D only). Part 63's lead that scirs2-signal's `convolve` in
  "same" mode returns a hard-coded output for [1, 2, 3] and [0.5, 0.5]
  (a point on this grid) is still a lead, not a finding.

### Effect on the scores

- None: the total stays 780.1 and step 3 (signal processing) 127.5.

## Part 88: special-function datasets for libm, xsf and statrs

Part 88 (Milestone 9, special functions, roadmap step 2) wired nine of
part 71's spot-checked rows into check crates against datasets, so their
verdicts now come from the harness instead of a spot check. New datasets
`j0`, `j1`, `j0_large`, `j1_large` and `k0` were built for the functions
that had none; real `loggamma` is judged on the `gammaln` dataset
restricted to x > 0 (and its poles).

- **Pass** (`dataset here, passes`, next `none (no gap found)`, gap 0 as
  before): libm `erf` (211 points), `erfc` (281), `j0` (263 + 42 large-x),
  `j1` (263 + 42); statrs `erf_inv` for `erfinv` (263); xsf `bessel_j` for
  `jv` (120 + 80), `bessel_i` for `iv` (120 + 80 + 96) and `loggamma`
  (831).
- **`k0` (xsf `bessel_k0`) is wrong**, new low-severity finding 147:
  +inf at the smallest subnormal x = 5e-324 and up to 3.9e-4 relative
  error at odd multiples of 2^-1074 below about 5.6e-314 (165 of 172
  points pass). Low, because only inputs below about 5.6e-314 are hit.
  The row goes from gap 0 to gap 1: 3 x 1 / 1 = 3.0, step 2, basis
  `dataset here, crate wrong`, next `fix (verified)`. It moves from rank
  173 to rank 79 (after `inv_boxcox`); the rows from the old rank 79 to
  172 move down one place.
- Not checked: the `other_matches` of these rows (for example xsf's own
  `erf`, `bessel_j0` and `bessel_j1`, puruspe, scirs2-special) and complex
  `loggamma` (its real and imaginary parts pass through zeros, so judging
  them per part needs a conventions decision by the owner, as for
  `faddeeva` below the real axis).

### Effect on the scores

- The total goes from 780.1 to 783.1; step 2 (special functions in use)
  from 94.0 (12 rows) to 97.0 (13 rows). The order of the steps is
  unchanged.

## Part 89: Fresnel datasets for xsf, spec_math and scirs2-special

Part 89 (Milestone 9, roadmap step 2, the owner's option B of
`docs/fresnel-placement-proposal.md`) built datasets `fresnel_s`,
`fresnel_c`, `fresnel_s_large` and `fresnel_c_large` and checked the
Fresnel integrals of three crates against them.

- **xsf `fresnel` passes** all 1,162 points (56 are `SciPy wrong`: SciPy
  1.18.1 is NaN above sqrt(DBL_MAX)).
- **scirs2-special `fresnels` and `fresnelc` are wrong**, new high-severity
  finding 148: silently wrong from |x| = 2.5 to about 1800 and 0 below
  1e-100 (382 of 1,162 points).
- **spec_math `Fresnel::fresnel` is wrong**, new medium-severity finding
  149: NaN for |x| above 7.56e153 (64 of 1,162 points).

### Effect on the scores

- None. Fresnel has no row: no package of the 85-package corpus uses it
  (part 61), so the gap map has nothing to score. The total stays 783.1.
  Building a Fresnel for puruspe (issue #20) stays in step 6.

## Part 90: binom, betaln and beta datasets for xsf and statrs

Part 90 (Milestone 9, roadmap step 2) built datasets `binom` (836 points)
and `betaln` (666 points, the `beta` grid) and checked xsf `binom` and
statrs `ln_beta` and `beta` against them (statrs `beta` on the existing
`beta` dataset). All three rows were spot checks before; their drafts are
now approved.

- **`binom` (xsf `binom`) is inaccurate**, finding 087 (approved, low,
  widened): 71 of 836 points beyond 1e-13, worst 3.6e-8, never above 1e-6.
  Three causes: the large-k expansion for tiny n, the product rounding n
  for whole k, and `beta` at a large negative argument for whole n with
  large half-integer k. SciPy 1.18.1 is wrong at the same points.
- **`betaln` (statrs `ln_beta`) is wrong**, finding 115 (approved, high):
  340 of 666 points fail, 256 by more than 1e-6. 27 of them, at
  a = 5e-324, come from new low-severity finding 150 (statrs `ln_gamma`
  is off by up to 6.2e-5 at subnormal x).
- **`beta` (statrs `beta`) is wrong**, finding 139 (approved, high): 353
  of 666 points fail, 223 by more than 1e-6.
- The Milestone 7 statrs fix crate does not cover `ln_beta` or `beta`.
- Not checked: xsf's own `beta` and `betaln` (Cephes `beta` and `lbeta`,
  `other_matches` of these rows), puruspe `beta` (already in
  `check-puruspe`), and the other statrs callers of `ln_gamma` at
  subnormal arguments.

### Effect on the scores

- The three rows change basis from a spot check to `dataset here, crate
  wrong` and next step from `dataset` to `fix (verified)`; `betaln` also
  lists finding 150. Gaps and severities are unchanged (binom 1, betaln 3,
  beta 3), so no score, rank or total changes: the total stays 783.1.

## Part 91: polygamma and wofz datasets for xsf

Part 91 (Milestone 9, roadmap step 2) built datasets `polygamma` (1,344
points: orders 2 to 300 times x from 0 to the largest double) and
`faddeeva_huge` (324 points, |z| from 1e300 to the largest double) and
checked xsf `polygamma` and `wofz` against them (`wofz` also on the
existing `faddeeva` dataset). Both rows were spot checks before; their
drafts are now approved.

- **`polygamma` (xsf `polygamma`) is wrong**, finding 141 (approved,
  high): 263 of 1,344 points fail. Every order of 171 or more gives inf or
  NaN where the true value is finite or 0 (220 points); for orders 10 to
  170 a window of x gives 0 or loses digits (43). SciPy 1.18.1 is wrong
  at the same points.
- **`wofz` (xsf `wofz`) is wrong where |z| is above 1.27e308**, finding
  140 (approved, low): 2 of 1,755 points on `faddeeva` and 118 of 324 on
  `faddeeva_huge`, all where the true value is subnormal and xsf returns
  0. SciPy is wrong at the same points.
- Not checked: polygamma at negative x (for even n its zeros make a
  single relative tolerance unfair, as for digamma), and `wofz` in the
  lower half plane (left to the owner as a conventions decision, see
  `docs/status.md`).

### Effect on the scores

- The two rows change basis from a spot check to `dataset here, crate
  wrong` and next step from `dataset` to `fix (verified)`. Gaps and
  severities are unchanged (polygamma 3, wofz 1), so no score, rank or
  total changes: the total stays 783.1.

## Part 92: expit, logit and inv_boxcox datasets for statrs and xsf

Part 92 (Milestone 9, roadmap step 2) built datasets `expit` (625
points: x from -inf to inf, with a tail crossing -709.78, where e^-x
overflows, and -745.13, where the result rounds to 0), `logit` (351
points: p in [0, 1], dense next to 1/2) and `inv_boxcox` (1,261 points:
y up to +-100 times lambda from 0 through the subnormal values to +-10,
with 1 + lambda y > 0) and checked statrs `logistic` and `logit` and xsf
`inv_boxcox` against them, plus xsf's own `expit` and `logit` (`other
matches` of the first two rows). All three rows were spot checks before;
their drafts are now approved.

- **`expit` (statrs `logistic`) is wrong where the answer is
  subnormal**, finding 084 (approved, low): 11 of 625 points fail, x from
  -709.79 to -735, where it returns 0. SciPy 1.18.1 is wrong at the same
  points; xsf `expit` passes every point.
- **`logit` (statrs `logit`) is wrong near p = 1/2**, finding 142
  (approved, low): 40 of 351 points fail, |p - 1/2| up to 2.6e-4, worst
  0.5 relative (absolute error at most 2.9e-16). SciPy and xsf `logit`
  pass every point.
- **`inv_boxcox` (xsf `inv_boxcox`) is wrong for subnormal lambda**,
  finding 134 (approved, low): 52 of 1,261 points fail, all at lambda =
  +-5e-324 or +-1e-320, worst 0.65. SciPy is wrong at the same points.
- Not checked: scirs2-special's `expit`, `logit` and `inv_boxcox` and
  u-numflow's `inverse_box_cox` (the other `other_matches`), and xsf's
  `log_expit`, `boxcox` and `inv_boxcox1p` (other functions).

### Effect on the scores

- The three rows change basis from a spot check to `dataset here, crate
  wrong` and next step from `dataset` to `fix (verified)`. Gaps and
  severities are unchanged (1 each), so no score, rank or total changes:
  the total stays 783.1.

## Part 93: datasets for nine spot-checked special functions

Part 93 (Milestone 9, roadmap step 2) built datasets for the nine rows that
part 63 had only spot-checked and passed: `logsumexp` (296 points), `comb`
(2,472), `factorial` (188), `hyp2f1` (5,648), `sph_harm_y` (3,289), `xlogy`
(930), `entr` (384), `jnyn_zeros` (20 calls, 2,240 zeros; `jn_zeros` is the
first of its four outputs) and `ellipk` (269).

- **Pass** (`dataset here, passes`, next `none (no gap found)`, gap 0 as
  before): xsf `logsumexp`, `sph_harm_y`, `xlogy`, `entr` and
  `bessel_zeros` (for `jn_zeros`); num-integer `binomial` (for `comb`,
  exact at every point, also at the largest n that fits in 64 bits for
  each k up to 33); statrs `factorial`; special `elliptic_k` (for
  `ellipk`). xsf's own `comb`, `factorial` (n <= 34, exact integers) and
  `ellipk` (`other_matches`) pass too.
- **`hyp2f1` (xsf `hyp2f1`) is slightly inaccurate**, new low-severity
  finding 151: 3 of 5,648 points fail, by 1.0e-13 to 1.3e-13; up to
  1.0e-12 off the grid. SciPy fails at the same 3 points and at 68 others.
  The row goes from gap 0 to gap 1: 5 x 1 / 1 = 5.0, step 2, basis
  `dataset here, crate wrong`, next `fix (verified)`. It moves from rank
  156 to rank 61 (after `sosfiltfilt`); the rows from the old rank 61 to
  155 move down one place.
- Not checked: `logsumexp` where the result cancels to near 0 (left out by
  rule, a question for the owner in `docs/status.md`); complex z in
  `hyp2f1`; `ellipk` for m > 1 (special panics there, as documented);
  non-integer arguments of `factorial` and `comb` (SciPy's
  `exact=False`); statrs `binomial`; the crates logaddexp, logsumexp and
  ellip; every scirs2-special match.

### Effect on the scores

- The total goes from 783.1 to 788.1; step 2 (special functions in use)
  from 97.0 (13 rows) to 102.0 (14 rows). The order of the steps is
  unchanged.

## Part 94: the other crates for the special-function rows

Part 94 (Milestone 9's wrap-up) ran more of the `other_matches` of the
`scipy.special` rows on the datasets already here: 29 more checks of xsf,
36 of scirs2-special, 5 of puruspe and statrs `binomial`. The question for a
Rust user is then answered row by row: where the matched crate is wrong, is
another one right?

| Row | Score | Matched crate (wrong) | Right at every dataset point here |
|---|---|---|---|
| `digamma` | 18.0 | statrs (031) | xsf `digamma`, scirs2-special `digamma` |
| `binom` | 13.0 | xsf (087) | whole n and k only: num-integer `binomial` and xsf `comb` (exact), scirs2-special `binomial` |
| `betaln` | 12.0 | statrs (115, 150) | xsf `betaln` (but NaN at some random points with both arguments above 3e305) |
| `polygamma` | 12.0 | xsf (141) | scirs2-special `polygamma` |
| `beta` | 9.0 | statrs (139) | xsf `beta` |
| `expit` | 8.0 | statrs (084) | xsf `expit` |
| `gammainc` | 6.0 | statrs (012, 032) | scirs2-special `gammainc` |
| `hyp2f1` | 5.0 | xsf (151) | none; xsf is off by at most 1.3e-13 on the dataset |
| `ndtr` | 4.0 | statrs (009) | xsf `ndtr`, scirs2-special `ndtr` |
| `gammaincc` | 3.0 | statrs (012) | scirs2-special `gammaincc` |
| `inv_boxcox` | 3.0 | xsf (134) | none; xsf fails only at subnormal lambda |
| `k0` | 3.0 | xsf `bessel_k0` (147) | xsf `bessel_k` at order 0, puruspe `Kn` at order 0 |
| `logit` | 3.0 | statrs (142) | xsf `logit` |
| `wofz` | 3.0 | xsf (140) | none; xsf fails only where the result is subnormal |

- **10 of the 14 rows have a right alternative** at every point. They hold
  78.0 of step 2's 102.0.
- **scirs2-special is mixed.** Its gamma family, error functions and J
  Bessel functions pass everything, `polygamma` where SciPy and xsf both
  fail; but `hyp2f1` is silently wrong for every z < -1 (finding 154), and
  `beta` and `betaln` (161), `expit` (155), `logit` (156), `inv_boxcox`
  (157), `k0` (158), `logsumexp` (159) and `ellipk` (160) fail some points.
- **statrs `binomial`** (a partial match of `binom` and `comb`) is silently
  wrong for large n (finding 153).
- **xsf `gammainc` and `gammaincc`** return 0 where the result is subnormal
  (finding 152); right elsewhere.
- Not checked, with the reasons, in `docs/status.md`, "Milestone 9 in sum".

### Effect on the scores

- None. A row is scored by its matched crate ("How a row is scored"), and no
  matched crate changed its verdict. The total stays 788.1. Whether a right
  alternative should close a gap is a question for the owner
  (`docs/status.md`, "Questions for the owner").

## Part 95: density datasets for statrs and scirs2-stats

Part 95 (Milestone 10, roadmap step 1) built datasets for the densities:
`norm_pdf` and `norm_logpdf` (687 points each), `t_pdf` and `t_logpdf`
(1,470 each), `gamma_pdf` (1,162), `chi2_pdf` (1,032) and `beta_pdf`
(1,985). It checked statrs 0.19.1, the matched crate of all seven rows, and
the five densities of scirs2-stats 0.6.6 (it has no log densities), which
part 62 had not listed as `other_matches`.

| Row | statrs | scirs2-stats |
|---|---|---|
| `norm.pdf` | right at every point | right at every point |
| `norm.logpdf` | right at every point | none |
| `chi2.pdf` | wrong at 192 of 1,032 (082, 162) | wrong at 95 (166) |
| `gamma.pdf` | wrong at 197 of 1,162 (082, 162) | wrong at 19: a panic at x below 1e-309 (168) |
| `t.pdf` | wrong at 244 of 1,470 (083, 163) | wrong at 292 (165) |
| `t.logpdf` | wrong at 544 of 1,470 (083, 163) | none |
| `beta.pdf` | wrong at 432 of 1,985 (164) | wrong at 350 (167) |

- **Drafts 082 and 083 are approved, with corrections.** `Gamma::pdf` gives
  inf near the mode from shape 133 on (the draft said 144), and
  `StudentsT` returns the normal density from df = 1e8 on, which is off by
  up to 0.4% in the tail of `pdf` and by any amount in the tail of `ln_pdf`.
- **New: every density that subtracts log-gamma values fails for large
  parameters** (statrs 162, 163, 164; scirs2-stats 165, 166, 167): the error
  grows with the parameter, passes 1e-6 at about 1e8 to 1e10 and leaves no
  correct digit from about 1e14. statrs `StudentsT` escapes the worst of it
  by its switch to the normal density.
- **A right alternative:** for `gamma.pdf`, scirs2-stats `Gamma::pdf` (right
  up to shape 1e15, apart from the panic at subnormal x). It also serves
  `chi2.pdf`: half its value at x / 2 with shape df / 2 is right at every
  point of `chi2_pdf` with x of 1e-310 or more, except that panic (scratch
  run). Neither crate is right for `t.pdf`, `t.logpdf` and `beta.pdf` at
  large parameters; for df up to 20 with |x| below 1e150, and for beta shapes
  up to 80, both are right at every dataset point.
- Not checked: the log densities `Gamma::ln_pdf`, `ChiSquared::ln_pdf` and
  `Beta::ln_pdf` of statrs (no gap-map row asks for them, and they pass
  through 0, where a relative error is no fair limit), locations and scales
  other than 0 and 1, and other crates with these densities (each a new
  dependency; part 62 lists none).

### Effect on the scores

- The five failing rows go to basis `dataset here, crate wrong` and next step
  `fix (verified)`, `norm.pdf` and `norm.logpdf` to `dataset here, passes`
  and `none (no gap found)`.
- `beta.pdf` goes from gap 1 to gap 3: finding 164 is high, because the error
  passes 1e-6 for shapes from about 1e8 (the spot check had stopped at 1e5
  and scored it under a note in finding 115). Its score goes from 1.0 to 3.0
  and its rank from 113 to 84; the rows between move down one place.
- The total goes from 788.1 to 790.1 and step 1 (statistics and
  distributions) from 419.0 to 421.0, still 52 rows. The order of the steps
  is unchanged.

## Part 96: datasets for the correlation tests

Part 96 (Milestone 10, roadmap step 1) built datasets for `pearsonr` (161
points), `pearsonr_near` (16: samples within 1e-6 of a line, p-value only, with
a tolerance of their own), `spearmanr` (153) and `kendalltau` (161: tau-b and
tau-c, normal-approximation p-value), each with coefficient and p-value. It
checked both full matches of the three rows: anofox-statistics 0.10.1 in the new
`check-anofox-statistics` (its tests are two-sided only, so only those points)
and scirs2-stats 0.6.6.

| Row | anofox-statistics | scirs2-stats |
|---|---|---|
| `pearsonr` | wrong at 9 of 61 (088, 169, 170) | wrong at 58 of 161 (171, 173, 174) |
| `pearsonr`, near a line | wrong at 16 of 16 (088) | wrong at 16 of 16 (173) |
| `spearmanr` | wrong at 6 of 59 (088, 170) | wrong at 58 of 153 (171, 173) |
| `kendalltau` | wrong at 51 of 67 (100, 170) | wrong at 101 of 161 (171, 172) |

- **The coefficients are right in both crates** wherever the samples are neither constant nor of
  extreme size, except scirs2-stats's tau-c (172). The p-values are the problem.
- **Drafts 088 and 100 are approved, with corrections.** 088: the digits are
  lost in `1 - r * r`, not in statrs's t distribution, and SciPy loses them too.
  Both drafts had recorded that constant input gives 0 and p = 1 as a convention
  difference; by `docs/conventions.md` a finite value where a function is
  undefined is crate wrong, so it is now finding 170 (high, as 003 and 018).
- **New:** 169 (high: anofox-statistics `pearson` for values below 1e-155 or above 1e154), 170,
  171 (high: scirs2-stats returns p = 1 for one-sided tests against the
  coefficient's sign, and for rank tests at n = 3), 172 (high: scirs2-stats
  `kendalltau` with ties, and tau-c), 173 (high: 088's loss in scirs2-stats),
  174 (high: scirs2-stats `pearsonr` gives r = 0 and p = 1 for values above 1e77, and an error
  below 1e-8).
- **What to use:** for two-sided tests anofox-statistics, checking for constant samples first and
  not relying on p-values of samples with 1 - r^2 below 1e-2 (its Kendall
  p-values have 10 digits); for Kendall without ties scirs2-stats is right to full precision,
  two-sided and with the sign. Neither crate is right for one-sided tests against the sign: take 1 minus
  the other side.
- Not covered: Kendall's exact p-value, SciPy's default for up to 33 values
  without ties (no crate here computes it), anofox-statistics's tau-a (SciPy has none), confidence
  intervals, n = 2 (no degrees of freedom), NaN or infinite values, and exact lines whose values are not
  whole numbers (double precision cannot tell them from near lines).
  `kendalls` 1.0.0 and the coefficient-only crates of part 62 are partial matches and
  were not added.

### Effect on the scores

- The three rows go to basis `dataset here, crate wrong` and next step `fix
  (verified)`; 64 rows, worth 551.0, now have that next step.
- `pearsonr` keeps gap 3 and the top score, 39.0. `spearmanr` (8 packages) goes
  from gap 1 to 3 and from rank 37 to 3 (24.0), `kendalltau` (6) from gap 1 to 3
  and from rank 44 to 8 (18.0). For `kendalltau` that rests on finding 170 (constant
  samples) alone; `spearmanr` is at gap 3 through 088 as well. Whether made-up values
  for constant samples should count that much is question 6 for the owner
  (`docs/status.md`).
- The total goes from 790.1 to 818.1 and step 1 (statistics and distributions)
  from 421.0 to 449.0, still 52 rows. The order of the steps is unchanged.

## Part 97: datasets for linregress, skew and gmean

Part 97 (Milestone 10, roadmap step 1) built datasets for `linregress` (66 points: slope,
intercept, r, two-sided p-value and both standard errors), `skew` (41), `skew_offset` (60: samples
far from 0), `gmean` (38) and `gmean_wide` (28: values near the ends of the double range). It checked
the matched crates, linregress 0.5.4 (new `check-linregress`) and statrs 0.19.1, and two other full
matches of part 62: scirs2-stats 0.6.6 and ndarray-stats 0.7.0 (new `check-ndarray-stats`).

| Dataset | linregress | statrs | scirs2-stats | ndarray-stats |
|---|---|---|---|---|
| `linregress` | wrong at 22 of 66 (101, 175, 176) | none | wrong at 13 (177, 178) | none |
| `skew` | none | wrong at 12 of 41 (102) | wrong at 12 (179) | wrong at 11 (181) |
| `skew_offset` | none | wrong at 33 of 60 (102) | wrong at 34 (179) | wrong at 28 (180) |
| `gmean` | none | wrong at 16 of 38 (118) | none | wrong at 11 (182) |
| `gmean_wide` | none | wrong at 15 of 28 (118) | none | wrong at 10 (182) |

- **Ordinary data are right everywhere:** values of ordinary size near 0, samples not within 1% of
  a line, and fewer than 100 values for the geometric mean.
- **Drafts 101, 102 and 118 are approved, with corrections.** 101 also covers exact lines (standard
  errors of 1e-16 to 1e-15 instead of 0). 102 had called the 0 for constant data a convention difference and data
  far from 0 right; both are crate wrong by `docs/conventions.md`. 118 fails from about 100 values on, not only in
  long samples.
- **New:** 175 (high: linregress loses a parameter of the fit for x below about 1e-15 or above 1e15), 176 (high:
  linregress fits a line through a constant x), 177 (high: scirs2-stats `linregress` refuses x spreads below
  1e-8 and gives r = 0, p = 1 above 1e154), 178 (high: scirs2-stats `linregress` near a line), 179 (high: scirs2-stats `skew`
  at extreme scales, for constant data and far from 0), 180 (high: ndarray-stats corrects the rounded mean with the wrong
  binomial row), 181 (high: ndarray-stats `skewness` of constant data, NaN at extreme scales), 182 (low:
  ndarray-stats `geometric_mean` of 1e4 values and more).
- **What to use:** for a regression, scirs2-stats `linregress` for ordinary data (right at every x offset
  tested) and the linregress crate for points close to a line, where scirs2-stats and SciPy lose digits. For skewness no crate is right far
  from 0: subtract the mean from the data first. For the geometric mean of long samples ndarray-stats is
  up to 8 times closer than statrs.
- **SciPy** fails 14 points of `linregress`, 10 of `skew` and 33 of `skew_offset`, none of the geometric means.
- Not covered: one-sided p-values of `linregress` (no crate here has them) and a constant y (slope 0 is
  right, r and p are 0 / 0: a point can only be tagged as a whole); `bias=False` and weights; skewness of n = 2 (always 0) and of other symmetric
  samples (true value 0: question 2 for the owner, `docs/status.md`); infinite or NaN values; and
  anofox-regression 0.12.2 (`linregress`), incr_stats 1.0.2 and u-numflow 0.17.0 (`skew`), the other full
  matches of part 62, each a new dependency.

### Effect on the scores

- The three rows go to basis `dataset here, crate wrong` and next step `fix (verified)`; 67 rows, worth
  591.0, now have that next step.
- No gap changes: `linregress` and `skew` stay at 3 (18.0 each), `gmean` at 1 (4.0). The total stays
  818.1 and step 1 at 449.0, 52 rows.

## Part 98: datasets for chi2_contingency, ttest_ind and wilcoxon

Part 98 (Milestone 10, roadmap step 1) built datasets for `chi2_contingency` (63 tables: statistic and p-value) and
`chi2_contingency_near` (16: large, nearly independent tables), `ttest_ind` (130 points: t, degrees of freedom, p-value),
`ttest_ind_offset` (24: samples far from 0), `ttest_ind_constant` (6: equal constant samples) and `ttest_ind_ci` (58: confidence
limits), and `wilcoxon` (272: W+, min(W+, W-), p-value). It checked the matched crate of all three rows,
anofox-statistics 0.10.1, and the other full match with that many functions, scirs2-stats 0.6.6.

| Dataset | anofox-statistics | scirs2-stats |
|---|---|---|
| `chi2_contingency` | wrong at 8 of 63 (120, 184) | `chi2_independence` and `chi2_yates` wrong at 20 (187), `chi2_contingency` at 24 (187, 190) |
| `chi2_contingency_near` | wrong at 11 of 16 (120, 186) | wrong at 10 (192), both forms |
| `ttest_ind` | wrong at 16 of 130 (105, 183) | wrong at 23 (188, 189) |
| `ttest_ind_offset` | wrong at 22 of 24 (185) | wrong at 24 (191) |
| `ttest_ind_constant` | wrong at 4 of 6 (184) | wrong at 4 (190) |
| `ttest_ind_ci` | wrong at 9 of 58 (105) | none |
| `wilcoxon` | wrong at 116 of 236 (119, 184) | `wilcoxon` wrong at 37 of 76 (193, 194), `wilcoxon_signed_rank` at 63 of 182 (194, 195) |

- **The one to know: 187 (high).** scirs2-stats's chi-square cdf is wrong above its mean, by 13% at the usual 5% point for 1
  degree of freedom, so its chi-square tests give wrong p-values for ordinary tables.
- **Drafts 105, 119 and 120 are approved.** 120 (high) and 119 (low) as they were. 105 is corrected from low to high: the draft had not looked at
  large samples, where the confidence limits keep only 3 to 6 digits above 1e5 degrees of freedom. The two "conventions" in 119 hold: W+ is another,
  documented quantity than SciPy's min(W+, W-), and the exact test on the nonzero differences is right.
- **New, anofox-statistics:** 183 (high: t = 0 or infinite for values above 1e153 or below 1e-157), 184 (high: a p-value for a table with an empty row, equal constant
  samples or no differences), 185 (high: `t_test` far from 0), 186 (low: digits of the statistic for nearly independent tables).
- **New, scirs2-stats:** 187, 188 (high: `ttest_ind` gives 0 for p below 1e-16), 189 to 192 (as 183 to 186), 193 (high: `wilcoxon` ignores
  ties and counts zeros as positive with `pratt`), 194 (high: `wilcoxon_signed_rank` applies the continuity correction in the wrong direction), 195 (high: it
  takes differences below 1e-15 for ties).
- **What to use:** for a table, anofox-statistics `chisq_test` without the correction, after dropping empty rows and columns. For a t-test,
  anofox-statistics `t_test`, with values near 0 (subtract a common value first), and its confidence limits only up to about 2,000 degrees of
  freedom. For the signed-rank test, anofox-statistics `wilcoxon_signed_rank` with `exact = true` without ties (up to 300 differences); with ties, scirs2-stats
  `wilcoxon_signed_rank` without the continuity correction, which is right to full precision for all three alternatives
  as long as the differences are well above 1e-15 (195).
- **SciPy** fails 10 points of `chi2_contingency_near`, 10 of `ttest_ind` and 22 of `ttest_ind_offset`. At points where the test is undefined it gives a finite t and
  p-value for the constant samples of 0.1 (4 of the 6 of `ttest_ind_constant`) and W = 0 with p = NaN without nonzero differences.
- Not covered: tables with one row or column (SciPy returns 0 and 1), more than two dimensions and other statistics (`lambda_`; scirs2-stats has the G-test); the expected
  frequencies; two constant samples with different values (t is infinite); samples of one value, a hypothesised difference other than 0, one-sided confidence limits, trimmed means; the
  exact signed-rank distribution with ties (no crate here computes it; anofox-statistics falls back to the normal approximation, as documented), `zsplit` (neither crate has it), and
  anofox-statistics's estimate and confidence interval for the signed-rank test; infinite or NaN values. statskit 0.4.0 (`wilcoxon`, the third full match of part 62) would be a new
  dependency (question 8 for the owner, `docs/status.md`).

### Effect on the scores

- The three rows go to basis `dataset here, crate wrong` and next step `fix (verified)`; 70 rows, worth 627.0, now have that next step.
- `ttest_ind` (5 packages) goes from gap 1 to 3 and from rank 63 to 15 (15.0), through 105, 183, 184 and 185. `wilcoxon` (4) goes from gap 1 to 3 and from
  rank 73 to 21 (12.0), through 184 alone (question 6 for the owner). `chi2_contingency` stays at 3 (9.0).
- The total goes from 818.1 to 836.1 and step 1 (statistics and distributions) from 449.0 to 467.0, still 52 rows. The order of the steps is
  unchanged.

## Part 99: datasets for the inverse survival functions

Part 99 (Milestone 10, roadmap step 1) built datasets for `f.isf` (`f_isf`, 1,127 points), `gamma.isf` (`gamma_isf`, 368), `chi2.isf`
(`chi2_isf`, 345), `beta.isf` (`beta_isf`, 1,127) and `binom.isf` (`binom_isf`, 1,277), with q from the smallest double 5e-324 to 1. It checked the
matched crates of the five rows, xsf 0.7.0 and cdflib 0.4.4 (new `check-cdflib`), and three crates that were already in the build:
spec_math 0.1.6, scirs2-special 0.6.6 and scirs2-stats 0.6.6.

| Dataset | xsf | cdflib | Others |
|---|---|---|---|
| `f_isf` | no isf | wrong at 677 (086) | none |
| `gamma_isf` | wrong at 19, subnormal q only (116) | wrong at 73 (199) | spec_math `igamci` wrong at 22 (203); scirs2-special `gammainccinv` and scirs2-stats `Gamma::isf` at 27, subnormal q only (202) |
| `chi2_isf` | wrong at 17, subnormal q only (085) | wrong at 265 (196) | spec_math `chdtri` wrong at 17, subnormal q only (203); scirs2-stats `ChiSquare` at 304 (200) |
| `beta_isf` | wrong at 19, subnormal q only (135) | wrong at 1,006 (197) | scirs2-stats `Beta` wrong at 680 (201) |
| `binom_isf` | no isf | wrong at 509 (198) | none |

- **The one to know: 200 (high).** scirs2-stats's chi-squared isf gives wrong critical values at ordinary inputs: 13.58 instead of 18.31 for 10
  degrees of freedom at 5%.
- **Drafts 085, 086, 116 and 135 are approved.** 116 is corrected from high to low: only subnormal q is affected, which findings 147 and 150 grade as low, as
  do 085 and 135. 085, 116 and 135 reach 4e-4 to 7e-4, more than the drafts had found. 086 stays high; its largest errors have a cause of their own:
  a product of two function values underflows for q below 2.2e-162, and the search loses its bracket.
- **New, cdflib:** 196 (high: chi-squared, as 086), 197 (high: beta, an absolute error of up to 5e-9 and errors at tiny q), 198 (high: binomial, no answer
  for n below 5 or p = 0, far off at tiny q; the spot check of part 63 had passed it), 199 (medium: gamma, an error for q below 2.2e-298).
- **New, others:** 200, 201 (high: scirs2-stats `Beta` loses small q), 202 and 203 (low: subnormal q).
- **What to use:** xsf for gamma (`gammainccinv`), chi-squared (`chdtri`) and beta (`betainccinv`): right at every q from 2.2e-308 to 1. For F,
  1 / `xsf::fdtri(d2, d1, q)`, which failed 1 of 800 random points (by 2.9e-13) in a scratch scan; it has no dataset check of its own here. For the binomial,
  cdflib's `inverse_ccdf` rounded up, with 0 for "answer below 0", for n from 5 to 1e6, 0 < p < 1 and 1e-161 < q < 1.
- **SciPy** fails 386 points of `f_isf` and 243 of `binom_isf`: for these two it inverts the cdf at the rounded 1 - q, so `f.isf` is infinite for
  q <= 1e-20 and has relative errors of up to 3.3e-7 at q = 1e-10. It fails 22, 17 and 55 of the gamma, chi-squared and beta points, nearly all at subnormal q.
- Not covered: `norm.isf` and `t.isf` (spot checks passed, no dataset); shapes above 1e6 for gamma, 1e5 for chi-squared, beta and F, and 1e8
  trials; xsf's gamma isf at shape 1e10 was checked at 8 values of q >= 1/2 only (all right, finding 116); infinite or NaN arguments; the location and scale
  parameters; cdflib's cdfs, densities and parameter searches; its real-valued binomial answer, judged only after rounding up; `ppf` of scirs2-stats's `ChiSquare`, which has the formula of finding 200.

### Effect on the scores

- The five rows go to basis `dataset here, crate wrong` and next step `fix (verified)`; 75 rows, worth 643.0, now have that next step.
- `gamma.isf` (1 package) goes from gap 3 to 1 and from rank 89 to 115 (1.0), because 116 is low; `binom.isf` (1) goes from gap 1 to 3 and from rank 114 to 87
  (3.0), through 198. `f.isf` stays at 9.0 (rank 35), `chi2.isf` at 2.0 (101) and `beta.isf` at 1.0 (113).
- The two changes cancel: the total stays 836.1 and step 1 (statistics and distributions) 467.0, still 52 rows. The order of the steps is unchanged.

## Part 100: datasets for the studentized range distribution

Part 100 (Milestone 10, roadmap step 1) built datasets for `studentized_range.sf` (`studentized_range_sf`, 750 points) and `studentized_range.ppf`
(`studentized_range_ppf`, 630), the p-value and the critical value of Tukey's test, for 2 to 20 means and 1 to infinitely many degrees of freedom. It checked the matched crate
of both rows, anofox-statistics 0.10.1, and the p-value of the partial match, scirs2-stats 0.6.6 `tukey_hsd`.

| Dataset | anofox-statistics | scirs2-stats |
|---|---|---|
| `studentized_range_sf` | `ptukey` wrong at 634: 564 (122) and 70 with df = 1 (204) | `tukey_hsd` wrong at all 180 points it can take (205) |
| `studentized_range_ppf` | `qtukey` wrong at 545: 480 (122) and 65 with df = 1 (204) | critical values are private and not checked by the dataset |

- **The one to know: 205 (high).** scirs2-stats's `tukey_hsd` returns a p-value that has nothing to do with the data: 0 for up to 10 error degrees of freedom, even for equal groups, and
  above that a number that rises with the difference (0.67 where the true value is 3.4e-11). Its `significant` flag uses critical values that are too small and flags a pair with a true p of 0.10 in the crate's own
  documentation example.
- **Draft 122 is approved** (high) and corrected: with 2 to 5 degrees of freedom and a large statistic `ptukey` loses every digit (6.5e-7 instead of 0.0014), far more than the 2e-5 the draft had found; more than 25,000 degrees of freedom are treated as infinitely many
  (up to 2e-3 off); and `qtukey` can return NaN or a number far away, also at ordinary levels: p = 0.1 for 20 means gives NaN. For everyday inputs (p-values above 0.001, a statistic up to 8, 5 to 1,000 degrees of freedom) `ptukey` is right to 1.4e-5 or better, and `qtukey` at p = 0.95 and 0.99 to 3.5e-5.
- **New: 204** (medium): anofox-statistics gives NaN for one degree of freedom, as R does; `tukey_hsd` passes it on in an `Ok` result.
- **What to use:** anofox-statistics for p-values above 0.001 with at least 5 degrees of freedom and a statistic up to 8, where four or five digits are enough. For two means, twice the Student t tail at q / sqrt 2, exact at every q. No crate here computes small tails or few degrees of freedom right.
- **SciPy** fails 289 points of `studentized_range_sf` and 244 of `studentized_range_ppf`: its sf is 1 - cdf, right to about 5e-13 absolute, so small tails have no digits; it returns 0 at 1 degree of freedom and q = 1e4, where the value is 9e-5; and it treats 1e5
  degrees of freedom as infinitely many. For the bulk it agrees with mpmath, which is a second opinion on the route.
- Not covered: `studentized_range.cdf` with its lower tail (no row; the quantile dataset inverts it down to p = 1e-10); `ppf` for df = 1e5 (each quantile would need its own set of nodes; `sf` covers the crate's switch); numbers of means other than 2, 3, 5, 10 and 20, above all more than 20; degrees of
  freedom that are not whole numbers, except in the scans; R's `nranges` above 1; `tukey_hsd` as a whole (unequal group sizes, confidence limits), scirs2-stats's `significant` flag and `one_way_anova`; infinite or NaN arguments except df = inf.

### Effect on the scores

- The two rows go to basis `dataset here, crate wrong` and next step `fix (verified)`; 77 rows, worth 655.0, now have that next step.
- `studentized_range.sf` (3 packages) stays at gap 3 and rank 38 (9.0), `studentized_range.ppf` (1) at gap 3 and rank 90 (3.0). The total stays 836.1 and step 1 (statistics and distributions) 467.0, still 52
  rows. The order of the steps is unchanged.

## Part 101: datasets for iqr, mode, moments, intervals and the multivariate normal

Part 101 (Milestone 10, roadmap step 1) built datasets for the last statistics rows that had only a spot check: `iqr` (120 points, five methods) and `iqr_offset` (24: samples far from 0), `mode` (17, whole numbers), `norm_moment` (85) and `t_moment` (152), `norm_interval` (119),
`multivariate_normal_logpdf` (95, 1 to 400 dimensions) and `multivariate_normal_logpdf_near` (40: correlations next to 1). It checked the matched crates of the six rows, scirs2-stats 0.6.6 and statrs 0.19.1, and scirs2-stats also where statrs is the match.

| Dataset | scirs2-stats | statrs |
|---|---|---|
| `iqr` | `iqr` wrong at 7 of 120 (121, 208); `iqr_simd` at 39 (121, 206, 208) | another definition of the quartiles |
| `iqr_offset` | `iqr` wrong at 13 of 24 (207); `iqr_simd` at 14 (206, 207) | another definition of the quartiles |
| `mode` | passes | none |
| `norm_moment` | mean and variance pass (orders 1 and 2) | mean, variance and skewness pass (orders 1 to 3) |
| `t_moment` | wrong at 3 of 104, infinite df only (210) | wrong at 2 of 152 (212) |
| `norm_interval` | passes | passes |
| `multivariate_normal_logpdf` | wrong at 8 of 95 (209) | wrong at 11 (137) |
| `multivariate_normal_logpdf_near` | passes | wrong at 8 of 40, all points of three variables (211) |

- **The one to know: 206 (high).** scirs2-stats's `iqr_simd`, `quantile_simd` and `median_simd` pick the wrong values from unsorted data: the median of 1 to 9 comes out as 7, and 92% of the ranges of 13 to 200 random values are wrong. `iqr`, which sorts, does not have this fault.
- **Drafts 121 and 137 are approved, both corrected from medium to high**, because the severity rule counts a wrong number or an infinity without an error as high. 121 also covers `iqr_simd`. 137 needs no extreme covariance, as the draft had it: 100 variables with a standard deviation of 0.01, or 387 of
  variance 1, are enough.
- **New, scirs2-stats:** 207 (high: `iqr` far from 0, as in SciPy), 208 (high: "midpoint" overflows for values above 9e307, as in SciPy), 209 (high: `logpdf` infinite in many dimensions, the mistake of 137), 210 (medium: no variance for infinitely many degrees of freedom).
- **New, statrs:** 211 (high: `ln_pdf` of exactly three strongly correlated variables, 3.5e-7 off at correlations of 1 - 1e-6 and 0.12% at 1 - 1e-8, from nalgebra's formula for a 3 x 3 determinant), 212 (high, but only for scales above about 1e144: the variance of Student's t overflows).
- **What to use:** for the range, scirs2-stats `iqr` with any method but "nearest", on data near 0 (subtract a common value first). For the multivariate normal, scirs2-stats `logpdf` as long as the logarithm of the determinant is between -308 and 308 in base 10; beyond that no crate here is right, and
  the sum of the logarithms of the Cholesky diagonal has to be formed by hand (statrs gives the factor, `clone_cov_chol_decomp`). For the moments and normal intervals either crate; t intervals rest on `t.ppf` (finding 011).
- **SciPy** fails 1 point of `iqr` (NaN for the "midpoint" of values near 1.5e308), 13 of `iqr_offset` and 6 of `multivariate_normal_logpdf`: it calls a covariance singular when the variances are 1e12 apart, for example for variables in different units. It passes every point of the other five.
- Not covered: `t.interval` (no dataset of its own: its row rests on finding 011, two calls of the quantile that `t_ppf` checks); moments of order 4 and above and other raw moments the crates do not give; `mode` of values that are not whole numbers (the crate takes only integers) and its list of all modes;
  `iqr` with other percentiles (`rng`), a scale, an axis or NaN; scirs2-stats's `quantile_simd` family beyond `iqr_simd`; covariances that are not symmetric; `pdf`, `cdf` and samples of the multivariate normal; more than one repeated block; infinite or NaN values. statify 0.2.0 (`mode`, `iqr`) and nalgebra-mvn 0.17.0 (`logpdf`),
  the other matches of part 62, would be new dependencies (question 8 for the owner, `docs/status.md`).

### Effect on the scores

- `iqr`, `multivariate_normal.logpdf` and `t.moment` go to basis `dataset here, crate wrong` and next step `fix (verified)`; `mode`, `norm.moment` and `norm.interval` to `dataset here, passes; partial match` and `none (partial match passes)`. 80 rows, worth 670.0, now have the next step `fix (verified)`.
- `iqr` (3 packages) goes from gap 2 to 3 and from rank 52 to 37 (9.0), `multivariate_normal.logpdf` (1) from gap 2 to 3 and from rank 102 to 90 (3.0), `t.moment` (1) from gap 1 to 3 and from rank 120 to 93 (3.0), the last through 212 alone.
- The total goes from 836.1 to 842.1 and step 1 (statistics and distributions) from 467.0 to 473.0, still 52 rows, none of which waits for a dataset any more. The order of the steps is unchanged.

## Part 102: what parts 95 to 101 left open, and the other crates for the statistics rows

Part 102 (Milestone 10's wrap-up) did two things. It built datasets for the five statistics rows that parts 95 to 101 had left with a spot check: `norm.isf` (`norm_isf`, 138 points), `norm.logcdf` (`norm_logcdf`, 441), `t.isf` (`t_isf`, 475), `t.interval` (`t_interval`, 216) and
`kurtosis` (`kurtosis`, 41, and `kurtosis_offset`, 60: samples far from 0). And it ran the other crates that were already in the build, xsf 0.7.0, cdflib 0.4.4, scirs2-stats 0.6.6, anofox-statistics 0.10.1 and ndarray-stats 0.7.0, on the older statistics datasets, 65 new checks in all, so that each row with a gap can name a
right crate where there is one, as part 94 did for the special functions.

| Dataset | xsf | cdflib | scirs2-stats | Others |
|---|---|---|---|---|
| `norm_isf` | passes | wrong at 9 of 138 (218) | passes | none |
| `norm_logcdf` | passes | none | none | none |
| `t_isf` | passes | wrong at 274 of 475 (213) | not run: its search takes far too long | none |
| `t_interval` | passes | none | none | statrs wrong at 50 of 216 (011) |
| `kurtosis` | none | none | wrong at 15 of 41 (222) | ndarray-stats wrong at 11 (181) |
| `kurtosis_offset` | none | none | wrong at 41 of 60 (222) | ndarray-stats wrong at 30 (180) |

**Which crate is right for each row with a gap.** "Right" means at every point of the row's dataset.

| Row | Score | Matched crate (wrong) | Right at every dataset point here |
|---|---|---|---|
| `t.ppf` | 33.0 | statrs (011) | xsf `stdtri` |
| `t.sf` | 21.0 | statrs (010) | xsf `stdtr` at -x |
| `t.cdf` | 18.0 | statrs (010) | xsf `stdtr` |
| `norm.cdf` | 15.0 | statrs (009) | xsf `ndtr`, scirs2-stats `Normal::cdf`, scirs2-special `ndtr` |
| `binom.cdf` | 15.0 | statrs (067) | xsf `bdtr` |
| `f.sf` | 15.0 | statrs (021) | xsf `fdtrc` (cdflib too on the dataset, but finding 217) |
| `chi2.sf` | 10.0 | statrs (012) | scirs2-special `gammaincc` at df / 2, x / 2 |
| `norm.sf` | 9.0 | statrs (009) | xsf `ndtr` at -x, scirs2-stats `Normal::sf` |
| `chisquare` | 9.0 | statrs (027) | with `ddof = 0` only: anofox-statistics `chisq_goodness_of_fit` |
| `f.cdf` | 9.0 | statrs (021) | xsf `fdtr`, cdflib `FisherSnedecor::cdf` |
| `ttest_1samp` | 9.0 | statrs (026) | anofox-statistics `t_test_one_sample` |
| `beta.cdf` | 6.0 | statrs (019) | xsf `betainc` (cdflib too on the dataset, but finding 217) |
| `binom.sf` | 6.0 | statrs (067) | xsf `bdtrc` |
| `t.interval` | 6.0 | statrs (011) | xsf `stdtri`, two calls |
| `chi2.cdf` | 3.0 | statrs (012) | scirs2-stats `Gamma::cdf`, scirs2-special `gammainc` |
| `beta.sf` | 3.0 | statrs (019) | xsf `betaincc` (cdflib too on the dataset, but finding 217) |
| `t.pdf`, `t.logpdf` | 3.0 each | statrs (083, 163) | cdflib `StudentsT::pdf` and `ln_pdf` |
| `gamma.sf` | 1.0 | statrs (012) | scirs2-special `gammaincc` |
| `gamma.ppf`, `chi2.ppf`, `beta.ppf`, `f.ppf` | 6.0, 18.0, 3.0, 6.0 | statrs (013, 013, 019 and 020, 022) | none; xsf `gammaincinv`, `betaincinv` and `fdtri` fail only at p = 5e-324, and `fdtri` by up to 5.6e-13 with a parameter of 1e5 (219, 220) |
| `gamma.isf`, `chi2.isf`, `beta.isf`, `f.isf` | 1.0, 2.0, 1.0, 9.0 | xsf (116, 085, 135), cdflib for F (086) | none; xsf fails only at subnormal q, and for F also in the last digits (219, 220) |
| `gamma.pdf`, `chi2.pdf` | 9.0, 3.0 | statrs (082, 162) | none; scirs2-stats `Gamma::pdf` fails only at x below 1e-309 (168; for chi2 use shape df / 2 and scale 2) |
| `binom.pmf`, `beta.pdf` | 6.0, 3.0 | statrs (067, 164) | none; cdflib is right below 1e4 trials and for beta parameters below 1000 (214) |
| `mannwhitneyu` | 9.0 | statrs (050) | none; anofox-statistics has the exact p-values right and 10 digits of the others (119); more in "Part 120" |
| `multivariate_normal.logpdf` | 3.0 | statrs (137, 211) | none; scirs2-stats is right unless the determinant leaves the double range (209) |
| `pearsonr`, `spearmanr`, `kendalltau`, `kurtosis`, `skew`, `linregress`, `ttest_ind`, `wilcoxon`, `chi2_contingency`, `iqr`, `gmean`, `studentized_range.sf` and `.ppf`, `binom.ppf` and `.isf`, `t.moment` | 211.0 together | see `scores.csv` | none; what to use when is in the section of its part ("Part 96" to "Part 101", below for `kurtosis`, and "Part 120" for `kendalltau` and `wilcoxon`) |

- **18 of the 49 statistics rows with a dataset that finds the matched crate wrong have a right alternative** at every point. They hold 185.0 of step 1's 497.0. `chisquare` is the nineteenth, for `ddof = 0`.
- **For the everyday distributions the short answer is xsf:** it is right for the normal, t, F, beta and binomial distribution functions and for normal and t quantiles at every point, and for the gamma, beta and F quantiles at every ordinary p (F to 12 digits when a parameter is near 1e5).
- **The two to know: 222 and 221 (high).** scirs2-stats's `kurtosis` returns 1.7 for every sample of five values, whatever they are, because its source answers its own test case. Its `mann_whitney` reports the p-value of the wrong side in one-sided tests (0.0012 instead of 0.9988), ignores ties and applies the continuity correction in the wrong direction.
- **New, cdflib:** 213 (high: t isf has 6 to 10 digits and fails above 1e30), 214 (high: gamma, chi-squared, beta and binomial densities lose digits as the parameters grow), 215 (high, but only for |t| above 1e154), 216 (low: gamma and binomial tails for shapes above 1e6), 217 (high: beta and F tails as large as 1e-262 come
  back as 0), 218 (low: normal isf near q = 1/2 and at subnormal q).
- **New, xsf:** 219 (low: F quantiles with a parameter of 1e5), 220 (low: gamma, beta and F quantiles at subnormal p).
- **Older findings that now cover more:** 011 (statrs, t intervals), 119 (anofox-statistics `mann_whitney_u`), 180 and 181 (ndarray-stats `kurtosis`), 187 (scirs2-stats `chi2_gof`: p = 0.052 instead of 0.042), 188 (`ttest_1samp`), 200 (`ChiSquare::ppf`), 202 (`Gamma::ppf`), 205 (`tukey_hsd`'s flag: wrong at 14 of 180 points, always "significant" where it is not).
- **What to use for `kurtosis`:** ndarray-stats, after subtracting a common value from data far from 0 and checking for constant samples. scirs2-stats never with five values.
- **SciPy** fails 3 points of `norm_logcdf`, 65 of `t_isf`, 2 of `t_interval`, 10 of `kurtosis` and 33 of `kurtosis_offset`, none of `norm_isf`.

### What stays uncovered, and why

| Left open by | Item | Now |
|---|---|---|
| 95 | other crates with these densities | cdflib checked (214; its normal and t densities pass) |
| 95 | log densities of gamma, chi-squared and beta | open: they pass through 0 (question 2 for the owner is about the same problem), and no row asks for them |
| 96 | Kendall's exact p-value, tau-a, confidence intervals, one-sided tests in anofox-statistics | the exact p-value is checked (xsf, "Part 120"); the others are open: no crate here computes them, or SciPy has no counterpart |
| 97 | one-sided `linregress` p-values, `bias=False`, weights, true values of 0 | open: no crate here has the first; no row asks for the next two; the last waits for question 2 |
| 97, 98, 101 | statskit, anofox-regression, incr_stats, u-numflow, nalgebra-mvn, statify | settled: statskit is checked, the others are left out ("Part 120"). u-numflow came with part 109 for `boxcox` |
| 98 | `chi2_gof`, `ttest_1samp`, `mann_whitney` of scirs2-stats and anofox-statistics | checked (119, 187, 188, 221; anofox-statistics passes the first two) |
| 98 | the exact signed-rank test with ties, `zsplit`, more than two dimensions, `lambda_` | open: no crate here computes the first two; no row asks for the others |
| 99 | `norm.isf`, `t.isf` | checked, datasets of their own |
| 99 | xsf's F isf, cdflib's distribution functions and densities, `ChiSquare::ppf` | checked (219, 220; 214 to 217; 200) |
| 99 | cdflib's quantiles (`inverse_cdf`) | checked and fixed in the held patch (336, part 132); the binomial one is open, as a lead (26 of 1,713 points) |
| 100 | `tukey_hsd`'s "significant" flag | checked (205) |
| 100 | more than 20 means or other numbers of means, fractional degrees of freedom, `studentized_range.cdf` | open: every new combination needs its own set of nodes (minutes each), no row asks for the cdf, and both crates already fail ordinary points |
| 100 | `tukey_hsd` with unequal groups, confidence limits, `one_way_anova` | open: the p-values are meaningless for equal groups already (205), the crate returns no limits, and no row asks for the others |
| 101 | `t.interval` | checked, a dataset of its own |
| 101 | moments of order 4 and above | open: neither crate gives them |
| 101 | `mode` of values that are not whole numbers | open: the crate takes integers only |
| 101 | `quantile_simd` and `median_simd`, asymmetric covariances, samples of the multivariate normal | open: 206 names the first two and their cause; no row asks for the others |
| new | scirs2-stats's t, F and beta distribution functions, binomial pmf and t quantile | open, as leads: 144 of 1,007, 211 of 1,999, 153 of 1,895 and 315 of 1,222 points fail in a scratch run; the quantile is too slow to run. Its t tail has the cause of 188 |
| new | infinite or NaN data; locations and scales other than 0 and 1 except in `t_interval` and `norm_interval` | open: no row turns on it |

### Effect on the scores

- **`kurtosis` (8 packages) goes from gap 0 to 3 and from rank 137 to 3** (24.0), through 180 and 181: made-up values for constant samples and data far from 0. For ordinary data ndarray-stats is right. So this rests on the rules that questions 6 and 7 for the owner are about; under options B of both, the row would be at gap 2 (16.0).
- `t.interval` goes to basis `dataset here, crate wrong` (6.0 as before). `norm.isf`, `t.isf` and `norm.logcdf` go to `dataset here, passes` and `none (no gap found)`.
- The total goes from 842.1 to 866.1 and step 1 (statistics and distributions) from 473.0 to 497.0, now 53 rows. 81 rows, worth 694.0, have the next step `fix (verified)`. The order of the steps is unchanged.
- Every row of step 1 now has a verdict from a dataset, except `entropy`, which the owner skipped (2026-12-01).

## Part 103: datasets for rankdata and zscore

Part 103 (Milestone 11, roadmap step 4) built the first datasets for functions of the "other array outputs" step: `rankdata` (84 points: 21 samples with four ways of ranking ties, some with infinities or NaN), `zscore` (65: sizes from 5e-324 to 1e308, long and constant samples)
and `zscore_offset` (69: samples far from 0 compared with their spread). Ranks are exact; scores are judged by rule C with the scale |z| + mean |z|.

| Dataset | Matched crate | Other crates here |
|---|---|---|
| `rankdata` | statrs `ranks` wrong at 28 of 84 (089) | anofox-statistics `rank` passes its 21 points (average ranks only) |
| `zscore` | sci-rs `zscore` wrong at 21 of 65 (106) | scirs2-stats `normalize_inplace` wrong at 23 (223) |
| `zscore_offset` | sci-rs `zscore` wrong at 40 of 69 (106) | scirs2-stats `normalize_inplace` wrong at 42 (223) |

- **Drafts 089 and 106 are approved**, both high as before and both extended: statrs also gives rank 1 to a sample that is a single NaN; sci-rs gives -1 as well as 1 for constant data, and loses digits in long samples near 0 too.
- **New, scirs2-stats: 223 (high).** `normalize_inplace` calls data with a standard deviation of 1.5e-8 or less constant and returns an error, so lengths in metres that differ by nanometres are refused; above about 1e154 every score is 0; and data far from 0 lose digits as in sci-rs.
- **What to use for ranks:** anofox-statistics `rank` for average ranks, right at every point and in both random scans. statrs is right for finite samples with every tie breaker, and for infinities only with `First`.
- **What to use for scores:** sci-rs `zscore` for ordinary data (none of 2,060 random samples fails), after subtracting a common value from data far from 0 and checking for constant samples. No crate here is right at every point.
- **SciPy** passes every point of `rankdata`, and fails 14 of `zscore` (sizes of 1e-160 and below, 1e160 and above) and 34 of `zscore_offset`.
- **No crate was added** (question 8, answered 2026-12-24: only where every crate checked is wrong on ordinary data). So peroxide `rank` (0-based, descending, no ties) and statify `z_scores` (sample standard deviation), the partial matches of part 62, are not checked.
- Not covered: `rankdata`'s dense ranks (no crate here has them), its axis and `nan_policy`; the empty sample (statrs returns no ranks, anofox-statistics an error; both are sensible); `zscore` with another `ddof`, an axis or infinite or NaN values, `zmap` and `gzscore` (no row asks for them);
  scirs2-stats `batch_normalize_simd` and scirs2-core `standardize_simd`, which always use the sample standard deviation; sci-rs `mod_zscore`.

### Effect on the scores

- `rankdata` (9 packages) and `zscore` (5) keep gap 3, their scores (13.5 and 7.5) and their ranks (17 and 44), and go to basis `dataset here, crate wrong` and next step `fix (verified)`. 83 rows, worth 715.0, now have that next step.
- The total stays 866.1 and step 4 (other array outputs) 109.5; 16 of its rows still wait for a dataset.

## Part 104: datasets for quad and dblquad

Part 104 (Milestone 11, roadmap step 4) built datasets for `quad` (97 points), for `quad` over infinite ranges (`quad_inf`, 24, apart because some crates take finite ranges only) and for `dblquad` over rectangles (`dblquad`, 40). Each point is an integral with a closed form: powers, waves, peaks, bell curves, kinks, jumps and
functions that are infinite at an end. Every function is asked for an accuracy of 1e-10, and an answer that meets it passes (tolerance 1e-9; `docs/conventions.md`, "A function that takes the accuracy as an argument").

| Dataset | Matched crate | Other crates |
|---|---|---|
| `quad` | quadrature `integrate` wrong at 20 of 97 (090) | **quad-rs `integrate_interval` right at all 97**; numeris `adaptive_simpson` wrong at 16 (224); scirs2-integrate `quad` at 7 (225), `tanhsinh` at 25 (227), `quad_vec` at 46 (226) |
| `quad_inf` | quadrature takes finite ranges only | scirs2-integrate `tanhsinh` wrong at 1 of 24 (227), `cubature` at all 24 (109) |
| `dblquad` | scirs2-integrate `nquad` wrong at 22 of 40 (109) | none |

- **What to use for `quad`:** quad-rs 0.5.0 (adaptive Gauss-Kronrod, as in SciPy), with `with_minimum_segment_width(1e-300)` and a higher `with_max_function_evalutions` (the crate's spelling). With its default smallest piece of 1e-12 it gives an error for functions that are infinite at an end or jump
  (8 of the 97 points). In 2,200 random integrals 11 were wrong, 10 jumps and a kink where all samples of a piece fell on one side; SciPy missed 39 of the same integrals.
- **For infinite ranges:** scirs2-integrate `tanhsinh`, to about 9 digits, for tails that fall like x^-2 or faster and nothing narrow far from 0. No crate checked here is right everywhere.
- **For `dblquad`:** no crate here; two nested calls of quad-rs are the way, not checked as such. `nquad` is right for polynomials up to degree 13 and nothing sharper than about one gentle bump, and never says when it is wrong.
- **Drafts 090 and 109 are approved**, both high as before. 090 now names kinks and jumps too, and says that most of its wrong values come with an error estimate above the target; at a target of 1e-6 it is silently wrong for 88 of 999 kinks. 109 now covers `cubature`, wrong on every infinite range.
- **New:** 224 (high: numeris `adaptive_simpson` gives 0 for the integral of sin^2(4 pi x) over [0, 1], which is 1/2, because its first five samples are equal), 225 (high: scirs2-integrate `quad`, the same with 20 periods), 226 (medium: `quad_vec` halves the piece with the smallest error instead of the largest; it says `success = false`),
  227 (high: `tanhsinh` leaves out both ends of the range, with errors of 5e-9 and `success = true` at a requested 1e-10).
- **SciPy** fails one peak of width 1e-6 (`quad` gives -2e-6 for 3.14, its extrapolation) and the two integrals of |x - y| (`dblquad`, 2.4e-8 off).
- **quad-rs was added** (question 8, answered 2026-12-24): the crates checked before it, quadrature, numeris and scirs2-integrate, are all wrong on ordinary data (|x - 0.3|, sin^2(4 pi x), sin^2(20 pi x)). With quad-rs right, the other matches of part 62 are not added: integrate 0.4.1, bacon-sci 0.16.2, peroxide 0.43.1 and gauss-quad's fixed rule.
  Leads from a scratch run on `quad`: integrate's `adaptive_simpson_method` has the fault of 224 and gives an error at 18 other points; bacon-sci gives an error at 32 and one wrong value; peroxide (`G10K21`) is wrong at 4 (three powers infinite at 0, and limits the other way round).
- Not covered: error estimates and convergence flags (question 9 for the owner, `docs/status.md`); other requested accuracies, except in the scans of 090 and 227; `dblquad` with curved inner limits (no crate takes them) or infinite ones; `quad`'s `points`, `weight` and `complex_func`; peaks so narrow that no sample meets them; the empty range (0 and an error are both sensible);
  scirs2-integrate's `romberg`, `multi_romberg` (a lead: 0.4% off for x^2 y on the unit square), its Gauss rules and Monte Carlo functions; `tplquad` and `fixed_quad` (one package each, no row).

### Effect on the scores

- `quad` (12 packages) and `dblquad` (4) keep gap 3, their scores (18.0 and 6.0) and their ranks (6 and 49), and go to basis `dataset here, crate wrong` and next step `fix (verified)`. 85 rows, worth 739.0, now have that next step. By the owner's answer to question 4 the row is scored by the most downloaded crate, with the right one named: for `quad` that is quad-rs.
- The total stays 866.1 and step 4 (other array outputs) 109.5; 14 of its rows still wait for a dataset.

## Part 105: datasets for trapezoid and simpson

Part 105 (Milestone 11, roadmap step 4) built datasets for `trapezoid` (40 points) and `simpson` (35, an odd number of samples) as SciPy takes them, equally spaced samples and a step, and for both rules on a function (`trapezoid_function` and `simpson_function`, 95 points each), as the crates take them.
The right answer is the value of the rule itself, not of the integral it approximates; the tolerance is 1e-13. No crate takes samples. The checks pass them as a function that looks up the nearest sample, which works for any equally spaced data.

| Dataset | Matched crate | Other crates here |
|---|---|---|
| `trapezoid` | gauss-quad `Trapezoid` wrong at 8 of 40 (107) | numeris `trapezoid` wrong at the same 8 (228), scirs2-integrate `trapezoid` too (229) |
| `simpson` | gauss-quad `Simpson` wrong at 7 of 35 (107) | numeris `simpson` wrong at 6 (228), scirs2-integrate `simpson` at 7 (229) |
| `trapezoid_function`, `simpson_function` | gauss-quad right at all 95 of each | numeris and scirs2-integrate too |

- **All three have one fault:** they add the values one after the other. In long runs of equal or repeating values the rounding errors pile up: 1.6e-13 at 10,000 samples of 0.1, 1.3e-11 at a million. And the sum can pass the largest double, 1.8e308, before the small step makes it a normal number again: the result is infinity (one point of each dataset; SciPy fails it too).
- **For ordinary data they are right.** Random samples and smooth functions of up to 2 million values stay within the tolerance, or 1.2e-13 at worst (300 scanned).
- **What to use:** any of the three, in pieces of about 1,000 steps whose results are added. No result was wrong that way in 700 random cases.
- **Draft 107 is approved and corrected:** it named `Simpson` alone, from 1.3 million intervals on. `Trapezoid`, which part 63 passed, has the same loss, and constant samples show it from about 7,000 on. Its severity goes from low to high for the infinity, by the grading used since finding 137, and low stays for the lost digits.
- **New:** 228 (numeris) and 229 (scirs2-integrate), the same fault and the same severity.
- **No crate was added** (question 8, answered 2026-12-24: only where every crate checked is wrong on ordinary data). integrate 0.4.1, the last partial match with fixed steps, adds up the same way: the same results in the scans as numeris to a digit or two (a lead, no finding).
- Not covered: unequal steps (SciPy's `x`), an even number of samples for `simpson` (SciPy's correction), which no crate here has; samples whose areas cancel to almost 0; infinite or NaN values; an axis; gauss-quad's parallel `par_integrate`, which depends on the number of threads and loses less (finding 107), its `Midpoint` and integrate's batch versions;
  `cumulative_trapezoid`, which no crate has.

### Effect on the scores

- `trapezoid` (12 packages) goes from gap 1 to 3 and from score 6.0 to 18.0 (rank 45 to 7), `simpson` (5) from gap 1 to 3 and from 2.5 to 7.5 (rank 98 to 44). Both go to basis `dataset here, crate wrong` and next step `fix (verified)`. 87 rows, worth 764.5, now have that next step.
- The total goes from 866.1 to 883.1, step 4 (other array outputs) from 109.5 to 126.5; 12 of its rows still wait for a dataset.
- **The whole rise comes from values near the largest double.** Without the infinity both rows would keep gap 1 and the total 866.1. The owner's answer to question 10 (`docs/status.md`) made that medium at most, and part 124 took both rows to gap 2 (section "Part 124").

## Part 106: datasets for CubicSpline, PchipInterpolator and interp1d

Part 106 (Milestone 11, roadmap step 4) built eight datasets, judged by rule C: four for `CubicSpline` (values inside the data, 103 points; extrapolated, 103; derivatives of order 1 to 3, 285; integrals, 103), two for `PchipInterpolator` (inside and extrapolated, 26 each) and two for `interp1d`
(inside and extrapolated, 240 each, nine kinds). One point is one curve at up to 13 places. The curves have 2 to 30 points, even and uneven steps, all end conditions of SciPy, and y and x at very small and large sizes and far from 0. Tolerance 1e-13 everywhere.

| Dataset | Matched crate | Other crates here |
|---|---|---|
| `cubic_spline` | ndarray-interp wrong at 27 of 99 (22 from 096, 5 from 230) | **scirs2-interpolate `CubicSpline` right at all 84** |
| `cubic_spline_extrapolate` | ndarray-interp wrong at 27 of 99 (the same) | **scirs2-interpolate `SciPyCubicSpline` right at all 84** |
| `cubic_spline_derivative`, `cubic_spline_integral` | ndarray-interp has neither | **scirs2-interpolate right at all 228 and 84** |
| `pchip` | scirs2-interpolate right at all 26 | none |
| `pchip_extrapolate` | scirs2-interpolate wrong at 3 of 26 (111) | none |
| `interp1d` | scirs2-interpolate right at all 240 | ndarray-interp `Linear` right at the 26 linear points it takes |
| `interp1d_extrapolate` | scirs2-interpolate wrong at 3 of 240 (231) | ndarray-interp `Linear` right at the same 26 |

- **What to use for `CubicSpline`: scirs2-interpolate.** `spline::CubicSpline` inside the data, `scipy_complete_parity::SciPyCubicSpline` to extrapolate. It takes the same type of condition at both ends only. In 1,200 random curves it was wrong nowhere.
- **ndarray-interp's default spline is wrong on ordinary uneven data** (096, approved, high): one entry of the equations takes the wrong interval. Even steps, or natural, clamped and periodic ends, are right.
- **For `PchipInterpolator` and `interp1d`: scirs2-interpolate.** Inside the data it is right everywhere. When extrapolating by 10 end intervals or more, first subtract y[0] from the data and add it to the result: that removes every error of 111 and 231.
- **Draft 111 is approved and corrected:** its example is within what rounding may cost by rule C, but data far from 0 lose digits (up to 3.6e-7 at 1,000 end intervals). The untested lead for its cause is confirmed.
- **New:** 230 (high: ndarray-interp's spline loses digits for steps below 1e-154 and gives NaN above 1e154; such data hardly occur, question 10) and 231 (low: `interp1d` cubic and quadratic, extrapolated far from 0; SciPy loses the same digits).
- **SciPy** fails 39 of the 1,126 points: x of size 1e-160 and 1e160 (squares of steps), its integral also at 1e-100 and 1e100, and the 3 points of 231.
- **No crate was added** beyond these two (question 8, answered 2026-12-24): for each function one of them is right on ordinary data. So ninterp 0.11.2, peroxide 0.43.1, numeris 0.7.1, bacon-sci 0.16.2, splines 5.0.0 and RustedSciThe 0.5.9 stay unchecked for these rows.
- Not covered: `interp1d` "quadratic" with x far from 0, where the breaks halfway between the data points are not exact (question 11 for the owner, `docs/status.md`; crate and SciPy agree there); several curves at once and an axis; roots, `solve` and antiderivatives; derivatives and integrals of `PchipInterpolator` (the crate's
  type has no method for them; its `symbolic_derivative` module turns it into a separate object) and derivatives and integrals outside the data; the default linear extrapolation of scirs2-interpolate's `PchipInterpolator` (SciPy has none); given end values with data of very small or large size; fill values and errors outside the data; points halfway between two data points where the half is not exact; NaN and infinite values.

### Effect on the scores

- `CubicSpline` (6 packages) keeps gap 3 and its score 9.0 (rank 29 to 30), `PchipInterpolator` (4) gap 1 and 2.0 (rank 99 to 100). Both go to basis `dataset here, crate wrong` and next step `fix (verified)`. By the owner's answer to question 4 `CubicSpline` is scored by its most downloaded crate, with the right one named: scirs2-interpolate.
- `interp1d` (24 packages, the most used row of step 4) goes from gap 0 to 1 and from score 0 to 12.0 (rank 124 to 20), through 231 alone: extrapolating the cubic or quadratic kind far outside data far from 0. Everything else about it is right.
- The total goes from 883.1 to 895.1, step 4 (other array outputs) from 126.5 to 138.5; 10 of its rows still wait for a dataset. 90 rows, worth 787.5, now have the next step `fix (verified)`.

## Part 107: datasets for UnivariateSpline, LSQUnivariateSpline and splprep

Part 107 (Milestone 11, roadmap step 4) built eight datasets, 456 points, judged by rule C: least squares on given knots (`lsq_spline` and, outside the data, `lsq_spline_extrapolate`, 72 points each), `UnivariateSpline` where s leaves no choice of knots (`univariate_spline` and
`univariate_spline_extrapolate`, 93 each: s = 0, which is also `InterpolatedUnivariateSpline`, and an s that a polynomial meets), smoothing with knots that the function chooses (`univariate_spline_smooth`, 30), and the same three for curves in 2 and 3 dimensions (`splprep` 40, `splprep_knots` 36, `splprep_smooth` 20).
Degrees 1 to 5. Tolerance 1e-13, for the two smoothing datasets 1e-3, the accuracy that their s asks for (`docs/conventions.md`).

| Dataset | rusty-fitpack 0.1.2 | splinify 0.2.2 | scirs2-interpolate 0.6.6 |
|---|---|---|---|
| `lsq_spline` | wrong at 1 of 72 (as SciPy) | equal steps only, below | matched: wrong at 2 of 72 (232) |
| `lsq_spline_extrapolate` | wrong at 3 of 72 (2 of them 234, all as SciPy) | holds the end value, not comparable | matched: wrong at 3 of 72 (231, 232) |
| `univariate_spline` | matched: right at all 93 | 10 of 10 linear interpolations refused (233), else right | s = 0: right at all 53 |
| `univariate_spline_extrapolate` | matched: wrong at 1 of 93 (234) | holds the end value, not comparable | s = 0: wrong at 1 of 53 (231) |
| `univariate_spline_smooth` | matched: **panics at all 30** (103) | right at 28 of 30, 2 linear ones refused (233) | has no such function |
| `splprep` | one dimension only | matched: right at all 28 of odd degree | s = 0: right at all 22, a spline for each coordinate |
| `splprep_knots` | one dimension only | matched: **wrong at 15 of the 21** with equal steps (138) | wrong at 2 of 36 (232), right at those 21 |
| `splprep_smooth` | one dimension only | matched: right at all 12 of odd degree | has no such function |

- **When this was written, only scirs2-interpolate ran in this repository's checks** (splinify does since part 125, section "Part 125"). rusty-fitpack is GPL-3.0 and splinify needs a Fortran compiler; by the owner's answers 12 and 13 (`docs/status.md`) rusty-fitpack stays out, and splinify gets a separate check in part 125. Both were run on the committed datasets from a scratch project with this repository's
  harness (Ubuntu 24.04, gfortran 13.3), so the weekly job does not watch them.
- **What to use:** for given knots and for a curve through the points, scirs2-interpolate (`make_lsq_bspline`, `make_interp_bspline`; for `splprep` one spline per coordinate). For smoothing with s, splinify, degree 2 or more, if a Fortran compiler is at hand. rusty-fitpack's smoothing never works where a knot is needed.
- **Draft 103 approved** (medium): rusty-fitpack panics whenever a smoothing fit needs an inner knot, 300 of 300 random fits. **Draft 138 approved** (high): splinify's `cardinal_spline` refuses fits whose parameter starts or ends at 0 or a negative multiple of the step and silently drops the last knot in others; it also affects `SplineCurveFit`.
- **New:** 232 (low: scirs2-interpolate loses digits when some weights are 1,000 times larger than others), 233 (medium: splinify refuses every interpolating linear spline), 234 (low: rusty-fitpack, extrapolating far from 0). **Extended:** 231 (low) to scirs2-interpolate's `make_interp_bspline` and `make_lsq_bspline`.
- **LSQUnivariateSpline's spot check** ("inaccurate" at one extrapolated point) was within rounding: by rule C such points pass, and the real faults are 231 and 232.
- **SciPy** fails 6 of the 456 points: 3 with weights 1 and 1000 (up to 4.1e-13) and 3 far outside data far from 0.
- Not covered: the smoothed curve between the data points (answer 14); the parameter u that `splprep` computes itself, except for one curve; closed curves (`per`); derivatives, integrals and roots; the boundary behaviours other than extrapolation; smoothing data of very small or large size; zero weights; data in which many points weigh more than 1,000 times the others;
  interpolation where rounding is magnified more than 30 times (steps that grow, one narrow step, high degree); `splinify::ClosedParameterSplineCurveFit` (part 66 found it right); scirs2-interpolate's `BSplineCurve::fit`, which picks parameters and knots of its own; NaN and infinite values.

### Effect on the scores

Part 107 was merged after part 110, so these numbers follow on that part's.

- `UnivariateSpline` (5 packages) keeps gap 2 and 5.0 (rank 66), `splprep` (4) gap 3 and 6.0 (rank 55), `LSQUnivariateSpline` (3) gap 1 and 1.5 (rank 112 to 114). All go to basis `dataset here, crate wrong`.
- `InterpolatedUnivariateSpline` (5) goes from gap 0 to 1, score 0 to 2.5 (rank 150 to 103), through 234, and `make_interp_spline` (4), whose matched function `make_interp_bspline` the s = 0 points check, from 0 to 2.0 (rank 159 to 106), through 231: extrapolating far outside data far from 0. Everything else about both is right.
- The total goes from 928.1 to 932.6, step 4 (other array outputs) from 171.5 to 176.0; none of its rows waits for a dataset any more. 104 rows, worth 858.5, now have the next step `fix (verified)`.

## Part 108: datasets for CloughTocher2DInterpolator and BPoly

Part 108 (Milestone 11, roadmap step 4) built seven datasets, judged by rule C, tolerance 1e-13 everywhere. Two for `CloughTocher2DInterpolator`: `clough_tocher` (31 clouds of 3 to 20 points near 0, also of very small and large size) and `clough_tocher_offset` (26 clouds far from 0). Five for `BPoly`: `bpoly`
(41: Bernstein coefficients given, values and two derivatives) and, for `BPoly.from_derivatives` with first or first and second derivatives, `bpoly_hermite` (42: values), `bpoly_hermite_extrapolate` (40), `bpoly_hermite_derivative` (120: orders 1 to 3) and `bpoly_hermite_integral` (42).

| Dataset | scirs2-interpolate 0.6.6 |
|---|---|
| `clough_tocher` | `TriangulationInterpolator` wrong at 4 of 31 (235: extreme sizes only) |
| `clough_tocher_offset` | wrong at 19 of 26 (130) |
| `bpoly` | **`BezierCurve` right at all 29** points with one interval from 0 to 1, all it can take |
| `bpoly_hermite` and its extrapolation, derivatives and integrals | **`HermiteSpline` right at all 244** |

- **For `CloughTocher2DInterpolator`: scirs2-interpolate, after subtracting the first point from all points and queries.** Then none of 180 random clouds far from 0 was wrong. Near 0 it is right as it is, and it agrees with SciPy to 2.2e-14 at the default accuracy too (300 clouds).
- **For `BPoly.from_derivatives`: scirs2-interpolate `HermiteSpline`**, cubic or quintic; 1,200 random curves without an error. For a polynomial given by its Bernstein coefficients: its `BezierCurve`, one interval at a time, with t = (x - x_i) / (x_(i+1) - x_i) worked out first.
- **Draft 130 is approved and lowered from medium to low:** the lost digits are real and their cause is proven, but at a distance of 1e6 widths they are the last five of sixteen.
- **New:** 235 (high by the grading, but only for distances below about 1e-103 or above 1e102; such data hardly occur, question 10): the cube of a distance leaves the range of numbers.
- **SciPy** fails 5 and 7 points of the two `clough_tocher` datasets. Far from 0 (from about 1e6 widths) its triangles are often not Delaunay's, and its values are off in the first digit, unlike the crate's. For `bpoly_hermite_derivative` it fails 18: with y far from 0 its derivatives lose digits (up to 7.3e-7), the crate's do not.
- **A trap that both share:** the accuracy `tol` of the gradients (1e-6 by default) is absolute for gradients below 1. Where the coordinates are large numbers and z is not, for example metres across a country, the iteration stops too early: with values near 1 on a cloud 900 km wide in metres both are 0.6% of the data's size off the exact limit, at 3,700 km 4%. Both document it, so it is not counted as wrong; scale the coordinates
  to a width near 1 first.
- **No crate was added:** scirs2-interpolate is right on ordinary data (question 8, answered 2026-12-24). spade 2.15.1 (another interpolant) and splines 5.0.0 (Bezier curves between keys) stay unchecked.
- Not covered: points on a lattice or with four on a circle, unless z is a plane, because several triangulations are equally right there and give different values; values between the default accuracy and the exact limit (the datasets ask for 1e-14); points outside the hull (NaN in both) and duplicated points; `rescale=True` (the crate has none); complex or several
  z at once; gradients given by the user (`with_gradients`; SciPy has no such call); `BPoly` with more than one interval for `BezierCurve`; `from_derivatives` with one, four or more derivatives per point or a different number at each; `BPoly` periodic, its antiderivative and its conversions; the crate's periodic Hermite spline and estimated derivatives; NaN and infinite values.

### Effect on the scores

- `CloughTocher2DInterpolator` (3 packages) goes from gap 2 to 3 and from 3.0 to 4.5 (rank 78 to 68), through 235 alone, so all of the change comes from extreme sizes (question 10); by 130 alone it would be gap 1. Basis `dataset here, crate wrong`, next step `fix (verified)`.
- `BPoly` (3) keeps gap 1 and 1.5 (rank 107), now only because the match is partial: basis `dataset here, passes; partial match`. The spot check's "inaccurate" (part 63d, 1.24e-13 for one derivative against its own value) is within what rounding may cost by rule C.
- The total goes from 895.1 to 896.6, step 4 (other array outputs) from 138.5 to 140.0; 8 of its rows still wait for a dataset. 91 rows, worth 792.0, now have the next step `fix (verified)`. (Part 107 is not in these numbers: it was merged later.)

## Part 109: datasets for linear_sum_assignment, boxcox and gaussian_kde

Part 109 (Milestone 11, roadmap step 4) built six datasets. `linear_sum_assignment` (76 matrices up to 30 x 30 with exactly one best assignment; the rows and columns must match exactly) and `linear_sum_assignment_cost` (21 matrices with several best ones; the total cost must match exactly). `boxcox` (116: three sets of 8 values at
a given lambda, 1e-13). `gaussian_kde` (30) and `gaussian_kde_offset` (18, data far from 0) in one dimension and `gaussian_kde_2d` (13) in two, with the bandwidth given, 1e-13.

| Dataset | Crate | Result |
|---|---|---|
| `linear_sum_assignment` | lsap 1.0.2 | wrong at 16 of 76: 11 with forbidden pairs (104), 4 beside large costs and 1 near the largest double (236) |
| `linear_sum_assignment_cost` | lsap | wrong at 2 of 21, both with forbidden pairs (104) |
| `boxcox` | u-numflow 0.17.0 | wrong at 20 of 116, all with 0 < \|lambda\| < 1e-10 (143) |
| | xsf 0.7.0 `boxcox` | **right at all 116** |
| | scirs2-special 0.6.6 `boxcox` | wrong at 49 (238) |
| `gaussian_kde` | statrs 0.19.1 `kde_pdf` | wrong at 1 of the 3 points it can take (241) |
| | scirs2-stats 0.6.6 `KernelDensityEstimate` | wrong at 4 of 30: 2 without a bandwidth, 2 long samples (239) |
| | scirs2-stats `KernelDensityEstimator` | wrong at 6 (240) |
| | scirs2-stats `kernel_density_estimation` | wrong at all 30 (240) |
| `gaussian_kde_offset` | scirs2-stats, the same three | **right at all 18**, **right at all 18**, wrong at all 18 (240) |
| `gaussian_kde_2d` | statrs `kde_pdf` | wrong at 1 of 2 (241) |
| | scirs2-stats `KDE2D` | **right at all 13** |
| | scirs2-stats `KernelDensityEstimator` | wrong at all 11 it can take (240) |

- **For `linear_sum_assignment`: lsap**, with a finite cost above the sum of all others in place of an infinite one, and a look at the result for such a pair. 1,500 random finite matrices without an error.
- **For `boxcox` at a given lambda: xsf**, one value at a time, or u-numflow, whose fault hardly ever matters (nobody asks for lambda = 5e-11).
- **For `gaussian_kde`: scirs2-stats `KernelDensityEstimate` in one dimension and `KDE2D` in two**, with the bandwidth SciPy would take: n^(-1/5) times the standard deviation in one dimension, n^(-1/6) times each coordinate's in two. Check first that it is not 0. Their own rules of thumb differ from SciPy's. For
  correlated coordinates SciPy also turns the kernel, and no crate does.
- **Drafts settled:** 104 approved as it was (medium), 143 approved as it was (low).
- **New:** 236 (lsap; high by the grading, but only for costs near the largest double, question 10; low otherwise, and SciPy has it too), 237 (u-numflow `skewness_moment` and `kurtosis_moment`, high), 238 (scirs2-special `boxcox`, low), 239 (scirs2-stats: a bandwidth of 0 becomes 1, high), 240 (scirs2-stats: the
  given bandwidth is not used, and the wrong constant from two dimensions on, high) and 241 (statrs: the bandwidth is taken for a squared distance, high).
- **SciPy** fails 5 points of `linear_sum_assignment` (as 236), 6 of `gaussian_kde` (extreme sizes and long samples) and 10 of 18 of `gaussian_kde_offset`, by up to 1.2e-3 at 1e12: it divides by the bandwidth before it subtracts.
- **u-numflow's `skewness_moment` and `kurtosis_moment`** ran against the datasets already here (237): wrong at 11 of `skew`, 30 of 60 of `skew_offset`, 11 of `kurtosis` and 29 of 60 of `kurtosis_offset`, the same three faults as ndarray-stats and scirs2-stats. So no crate is right far from 0 yet.
- **statrs `kde_pdf` is another estimator.** Its kernel is as wide as the distance of the farthest value within the bandwidth, so it agrees with SciPy's only where a value lies exactly at the bandwidth's distance; those points are checked. Part 63 passed it against its own formula, which had the squared distance in it too.
- **No crate was added beyond the two planned** (lsap, u-numflow): both are right on ordinary data (question 8, answered 2026-12-24). scirs2-optimize `hungarian_algorithm` was run in scratch only (finding 104): it takes infinite costs, but not costs below about 1e-10. kernel-density-estimation 0.2.0 stays unchecked.
- Not covered: the lambda that `boxcox` estimates (question 15), its confidence interval, and y = 0; for `gaussian_kde` SciPy's own choice of the bandwidth, weights, correlated data, three and more dimensions (only scratch runs, finding 240), integrals, `logpdf` and resampling; for assignments empty matrices, more than 30
  rows, and which of several best assignments is returned; `estimate_lambda`, `inverse_box_cox` and the adjusted `skewness` and `kurtosis` of u-numflow; `knn_pdf` of statrs, which shares 241's line.

### Effect on the scores

- `gaussian_kde` (11 packages) goes from gap 1 to 3 and from 5.5 to 16.5 (rank 62 to 14) through 241: statrs is the most downloaded match. scirs2-stats has right functions for it (above). Basis `dataset here, crate wrong`, next step `fix (verified)`.
- `linear_sum_assignment` (5) goes from gap 2 to 3 and from 5.0 to 7.5 (rank 64 to 47), through 236 alone, so all of the change comes from extreme sizes (question 10); by 104 alone it stays at gap 2. The same basis and next step.
- `boxcox` (3) keeps gap 1 and 1.5 (rank 113), now with basis `dataset here, crate wrong` and next step `fix (verified)`. `skew` and `kurtosis` do not change (their matched crates are statrs and ndarray-stats).
- The total goes from 896.6 to 910.1, step 4 (other array outputs) from 140.0 to 153.5; 5 of its rows still wait for a dataset. 94 rows, worth 817.5, now have the next step `fix (verified)`. (Part 107 is not in these numbers: it was merged later.)

## Part 110: what parts 103 to 109 left open, and the array functions in sum

Part 110 (Milestone 11's wrap-up) built datasets for the rows of step 4 that parts 103 to 109 had left with a spot check and that wait for nothing else: 11 datasets with 625 points. Three for B-splines with given knots and coefficients (`splev`, `BSpline`): `bspline` (71, values and derivatives), `bspline_extrapolate` (36), `bspline_integral` (19).
`rect_bivariate_spline` (64: degrees 1 to 5, values and derivatives). `interpn` (53: six methods in one to three dimensions) and `interpn_extrapolate` (47). `linear_nd` (30) and `linear_nd_offset` (20, far from 0) for `LinearNDInterpolator` and linear `griddata`, `nearest_nd` (38, exact) for `NearestNDInterpolator` and nearest `griddata`.
`rv_continuous_ppf` (232: quantiles of a distribution for which only the distribution function is written) and `linear_constraint` (15 linear programs with one best corner). Tolerance 1e-13, array outputs by rule C.

| Dataset | Matched crate | Other functions and crates here |
|---|---|---|
| `bspline`, `bspline_extrapolate`, `bspline_integral` | **scirs2-interpolate 0.6.6 `BSpline` right at all 71, 36 and 19** | none |
| `rect_bivariate_spline` | scirs2-interpolate `RectBivariateSpline` wrong at 9 of 64: 5 with values near 1e300 (243), 4 derivatives far from 0 (244) | none |
| `interpn` | **scirs2-interpolate `make_interp_nd` right at all 53** | none |
| `interpn_extrapolate` | the same, wrong at 3 of 47 (231, 111) | none |
| `linear_nd`, `linear_nd_offset` | **scirs2-interpolate `LinearNdInterpolator` right at all 30 and 20** | its `griddata` too; its `TriangulationInterpolator` at all 18 and 15 in two dimensions |
| `nearest_nd` | scirs2-interpolate `make_nearest_neighbor_interpolator` wrong at 4 of 38, extreme sizes only (245) | its `griddata`: the same 4 |
| `rv_continuous_ppf` | statrs 0.19.1 `inverse_cdf` wrong at 93 of 232 (117) | scirs2-stats 0.6.6 `ppf` wrong at 215 (246) |
| `linear_constraint` | **good_lp 1.16.0 with microlp right at all 15** | none |
| `dblquad` (part 104) | scirs2-integrate `nquad` wrong at 22 of 40 (109) | quad-rs 0.5.0, one integral inside another: wrong at 1 of 40 (242) |

- **For `splev`, `BSpline`, `LinearNDInterpolator` and linear `griddata`: scirs2-interpolate as it is.** The spot checks of part 63 hold on full datasets.
- **For `interpn`: scirs2-interpolate.** Inside the grid it is right at every point, where SciPy's cubic and quintic in two and three dimensions stop at about 1e-6. To extrapolate, first subtract one of the values from all of them.
- **For `RectBivariateSpline`: scirs2-interpolate**, with one of the values subtracted first if derivatives are wanted, and divided by their size if they are beyond 1e160.
- **For the nearest point: scirs2-interpolate**, unless distances are beyond about 1e154 or below 1e-160.
- **For `dblquad`: two nested calls of quad-rs.** Right at 39 of 40 points and 1.9e-9 off at the other (abs(x - y)), at a requested 1e-10. Split the inner range where the function has a kink.
- **For the quantile of a distribution of one's own: statrs's default**, for p from about 1e-10 up and a distribution whose size is near 1; divide by the size otherwise. Not scirs2-stats's default, which is wrong after 9 to 12 digits even for p = 0.75.
- **Draft 117 is approved**, high as before, and extended: a distribution in very small units gets wrong quantiles at every p. **231 and 111** (low) now cover `make_interp_nd`.
- **New:** 242 (high: quad-rs accepts about 1 kink in 60 with an error above the one asked for, up to 1.2e-6 for 1e-10; SciPy has the same weakness and larger errors), 243 (medium: an error for spline values above about 1e168), 244 (low: derivatives far from 0; SciPy loses the same digits),
  245 (medium: the first point instead of the nearest at extreme distances; SciPy fails there too) and 246 (high: scirs2-stats's default quantile). 243 and 245 need numbers beyond 1e150 or below 1e-150 and are graded by the owner's answer to question 10; older findings keep their grades until part 124.
- **SciPy** fails 132 of the 625 points: 75 of `rv_continuous_ppf` (its search stops at 1e-14), 29 of the two `interpn` datasets, 8 of `linear_nd_offset` (Qhull far from 0), the others at extreme sizes or far from 0.
- **good_lp was added** as a check crate: it is the matched crate of `LinearConstraint`. No other crate came in (question 8).

### Which crate is right for each row

"Right" means at every point of the row's datasets on `main`.

| Row | Score | Matched crate | Right at every point | Otherwise |
|---|---|---|---|---|
| `quad` | 18.0 | quadrature (090) | quad-rs `integrate_interval`, finite ranges | 242 for kinks; infinite ranges: scirs2-integrate `tanhsinh` to about 9 digits |
| `CubicSpline` | 9.0 | ndarray-interp (096, 230) | scirs2-interpolate `CubicSpline`, `SciPyCubicSpline` | |
| `boxcox` | 1.5 | u-numflow (143) | xsf `boxcox`, lambda given | |
| `trapezoid`, `simpson` | 18.0, 7.5 | gauss-quad (107) | none | any of gauss-quad, numeris, scirs2-integrate in pieces of 1,000 steps |
| `gaussian_kde` | 16.5 | statrs (241) | none; scirs2-stats `KDE2D` in two dimensions | scirs2-stats `KernelDensityEstimate` in one, with a bandwidth that is not 0 |
| `rankdata` | 13.5 | statrs (089) | none; anofox-statistics `rank` for average ranks | statrs for finite samples |
| `interp1d` | 12.0 | scirs2-interpolate (231) | none; ndarray-interp `Linear` for the linear kind | scirs2-interpolate, right at every point inside the data |
| `linear_sum_assignment` | 7.5 | lsap (104, 236) | none | lsap with a large finite cost for forbidden pairs |
| `zscore` | 7.5 | sci-rs (106) | none | sci-rs, after subtracting a common value and a look for constant data |
| `RectBivariateSpline` | 6.0 | scirs2-interpolate (243, 244) | none | the same, see above |
| `dblquad` | 6.0 | scirs2-integrate (109) | none | nested quad-rs (242) |
| `rv_continuous` | 6.0 | statrs (117) | none | statrs for ordinary p and sizes |
| `NearestNDInterpolator`, `griddata` | 5.0 each | scirs2-interpolate (245) | none; linear `griddata` is right | the same, sizes between 1e-150 and 1e150 |
| `CloughTocher2DInterpolator` | 4.5 | scirs2-interpolate (130, 235) | none | the same, after subtracting the first point |
| `PchipInterpolator`, `interpn` | 2.0 each | scirs2-interpolate (111, 231) | none | the same, right at every point inside the data |
| `splprep` | 6.0 | splinify (138, 233) | none | scirs2-interpolate, one spline per coordinate, for s = 0 and given knots (232); splinify, degree 2 or more, for smoothing |
| `UnivariateSpline` | 5.0 | rusty-fitpack (103, 234) | none | splinify, degree 2 or more, for smoothing |
| `InterpolatedUnivariateSpline` | 2.5 | rusty-fitpack (234) | none | scirs2-interpolate, right at every point inside the data |
| `make_interp_spline` | 2.0 | scirs2-interpolate (231) | none | the same, right at every point inside the data |
| `LSQUnivariateSpline` | 1.5 | scirs2-interpolate (231, 232) | none | the same, inside the data and with weights of similar size |
| `LinearConstraint`, `BPoly` | 2.0, 1.5 | good_lp, scirs2-interpolate | the matched crate, for what it can take | |
| `splev`, `BSpline`, `LinearNDInterpolator` | 0 | scirs2-interpolate | the matched crate | |

`cumulative_trapezoid`, `norm.expect` and `chi2.expect` have no crate.

### What stays uncovered, and why

| Left open by | Item | Now |
|---|---|---|
| 103 | dense ranks, axes, `nan_policy`, `ddof`, `zmap`, `gzscore` | open: no crate here has the first three; no row asks for the others |
| 104 | nested quad-rs for `dblquad` | checked (242) |
| 104 | error estimates | settled: the integral alone is judged (question 9) |
| 104 | other accuracies than 1e-10, curved or infinite inner limits, `points`, `weight`, peaks that no sample meets, Gauss rules, `romberg` | open: no crate takes the limits and options; no row asks for the others |
| 105 | unequal steps, an even number of samples, `cumulative_trapezoid` | open: no crate has them |
| 106 | quadratic `interp1d` with x far from 0 | settled: left out (question 11) |
| 106 | roots, antiderivatives, derivatives of `PchipInterpolator`, several curves at once, NaN | open: the crates have no counterpart, or no row asks |
| 107 | smoothing splines, `splprep`, `make_interp_spline` | done ("Part 107" above, with what it leaves out); splinify's own check is part 125 (done) |
| 108 | lattices with a z that is no plane, points outside the hull, `rescale`, weights | open: several answers are equally right, or the crate has no such option |
| 109 | the estimated Box-Cox lambda | part 137, by the rule of question 24 (part 116; picked 2026-12-25) |
| 109 | SciPy's own bandwidth, weights, correlated data, three dimensions; more than 30 rows | open: no crate has SciPy's rule or turns the kernel; the size limit keeps the lists small |
| 110 | cubic `griddata` | part 140, by the rule of question 24 (part 116; picked 2026-12-25): the crate fixes the accuracy of its iteration at 1e-6 and offers no way to ask for more |
| 110 | linear programs with sizes near a solver's own accuracy, whole-number variables, `linprog`, `nnls` | part 140, by the rule of question 24 (part 116; picked 2026-12-25): they turn on where a solver stops |
| 110 | integrals of B-splines beyond the knots, points outside the hull, equally near points, p = 1/2 for the user's quantiles | open: no row asks, or several answers are right; at p = 1/2 the logistic quantile is 0, for which no relative accuracy can be asked |
| 110 | the default `sf` of statrs and scirs2-stats, 1 - F | open: it loses the upper tail by design, and both crates let the user write a better one |

### Effect on the scores

- `RectBivariateSpline` (6 packages) goes from gap 0 to 2 and score 6.0 (rank 140 to 52), `NearestNDInterpolator` and `griddata` (5 each) to gap 2 and 5.0 (149 and 150 to 65 and 67), `interpn` (4) to gap 1 and 2.0 (158 to 104). All four go to basis `dataset here, crate wrong` and next step `fix (verified)`.
- `rv_continuous` (4) keeps gap 3 and 6.0, now verified. `LinearConstraint` (4) keeps gap 1 and 2.0, now only because the match is partial. `splev`, `BSpline` and `LinearNDInterpolator` pass a dataset: `none (no gap found)`.
- The total goes from 910.1 to 928.1, step 4 from 153.5 to 171.5. 99 rows, worth 841.5, have the next step `fix (verified)`. Three rows of step 4 still waited for a dataset, all part 107's, which was merged later and is not in these numbers.
- **Over the milestone the total rose from 866.1 to 932.6 with part 107,** all in step 4: `trapezoid` +12, `interp1d` +12, `gaussian_kde` +11, `RectBivariateSpline` +6, `simpson` +5, `NearestNDInterpolator` +5, `griddata` +5, `linear_sum_assignment` +2.5, `interpn` +2, `CloughTocher2DInterpolator` +1.5.
  `InterpolatedUnivariateSpline` +2.5 and `make_interp_spline` +2 are part 107's. 34.0 of the 66.5 come from very large or very small numbers alone (107, 235, 236, 243, 245), which hardly occur in real data; part 124 regrades the older of these.

## Part 111: the sci-rs patch

Part 111 (Milestone 12) wrote a patch for sci-rs 0.4.1 (`fixes/sci-rs/`, held).
No gap, score or total changes (932.6), because the map scores the published
crates; `butter`, `iirfilter` and `lfilter_zi` keep their next step `fix
(verified)` until a release has the fix.

- With the patch, `butter` (095), `iirfilter` with b, a output (095) and
  `lfilter_zi` (126) are right at every point of their datasets, and so is
  sci-rs's `resample` (145), the second match of a row that rubato holds
  (draft 098, part 119).
- `sosfiltfilt` (144): the patch adds `try_sosfiltfilt_dyn`, right at all 17 points; `sosfiltfilt_dyn` still panics on short signals (answer 16).

## Part 112: the scirs2-signal patch, first part

Part 112 (Milestone 12) wrote a patch for scirs2-signal 0.6.6
(`fixes/scirs2-signal/`, held); parts 113 and 114 extend it. No gap, score or
total changes (932.6), because the map scores the published crates.

- With the patch, `hilbert` (091) and `get_window` (092) are right at every point
  of their datasets, and `detrend` (127) on the long signals that its dataset cannot
  hold. The rows keep their next step `fix (verified)` until a release has the fix.
- The new finding 247 (`window::kaiser`) has no row of its own: the corpus asks for
  Kaiser windows through `get_window`.

## Part 113: the scirs2-signal patch, second part

Part 113 (Milestone 12) added `savgol_filter` and `resample_poly` to the held patch for
scirs2-signal 0.6.6. No gap, score or total changes (932.6), because the map scores the
published crates.

- With the patch, `savgol_filter` (099) is right at every point of its dataset. The row keeps
  its next step `fix (verified)` until a release has the fix.
- `resample_poly` (146, and the new 248 for factors above 100) is right too. Its row is
  scored by rubato (draft 098, part 119), with scirs2-signal as the second match.

## Part 114: the scirs2-signal patch, third part

Part 114 (Milestone 12) added the filter designs and the roots of polynomials to the held patch
for scirs2-signal 0.6.6. No gap, score or total changes (932.6), because the map scores the
published crates.

- With the patch, `freqz` (114), `cheby2` (123), `firwin` (124) and `tf2zpk` (125) are right at every
  point of their datasets. The rows keep their next step `fix (verified)` until a release has the fix.
- New datasets: `cheby2_band` (24 designs) for the bandpass and bandstop filters of the `cheby2` row, wrong
  at all in the release, and `cheby1` (48 designs), wrong at all. `cheby1` has no row in `scores.csv`.
- New findings 249 (`check_filter_stability`), 250 (`cheby1`), 251 (Butterworth bands) and 252 (`bessel`,
  not fixed) have no row of their own. The `butter` row is scored by sci-rs, whose band filters are right.

## Part 115: patches for five smaller signal crates

Part 115 (Milestone 12) wrote held patches for find_peaks 0.1.5, windowfunctions 0.1.1, butterworth 0.1.0,
welch-sde 0.1.0 and scirs2-stats 0.6.6. No gap, score or total changes (932.6), because the map scores the
published crates.

- With the patches, `find_peaks` and `argrelmax` (093), `windows.hann` (129), `filtfilt` (097), `welch` (094) and
  `periodogram` (128) are right at every point of their datasets, and so is `lfilter` on the designs of butterworth
  (`lfilter_butter`). The rows keep their next step `fix (verified)` until a release has the fix.
- The fault of 128 is also in scirs2-stats's `welch`, `bartlett` and `cross_spectral_density`, which score no row.

## Part 143: the scirs2-signal patch, last part

Part 143 (Milestone 12) added `bessel` (252), `kaiser_bessel_derived` (253), the spectral estimates (254),
`parallel_savgol_filter` (255) and the filter length of `resample_poly` (256) to the held patch for scirs2-signal 0.6.6. No gap, score
or total changes (932.6), because the map scores the published crates.

- `welch` and `periodogram` are scored by welch-sde and scirs2-stats. scirs2-signal, a further match ("partial") for
  both, is wrong at every point of the two datasets it can take (221 of 221 and 24 of 24, finding 254); with the patch it is right at
  all 255 and 24, for any sampling frequency, padding and scaling, but with symmetric windows only.
- New datasets: `bessel` (40 designs) and `kaiser_bessel_derived` (32 windows), wrong at all in the release. Neither
  function has a row in `scores.csv`.
- `resample_poly` with SciPy's own settings needs the patch for 256 as well when downsampling.

## Part 145: `zscore` in the sci-rs patch

Part 145 (Milestone 12) added `zscore` (106) to the held patch for sci-rs 0.4.1. No gap, score or total changes (932.6),
because the map scores the published crates.

- With the patch, `zscore` is right at every point of `zscore` and `zscore_offset`, 48 of which SciPy itself gets wrong. The row
  keeps its next step `fix (verified)` until a release has the fix. Until then the advice of part 103 stands: subtract a common value from
  data far from 0, and look for constant data first.
- `mean`, `variance`, `stdev` and `autocorr` of the same module had the same fault and are fixed too; none has a row.

## Part 146: the scirs2-signal patch, the transform length

Part 146 (Milestone 12) fixed the rest of finding 091 and finding 257 in the held patch for scirs2-signal 0.6.6. No gap, score or
total changes (932.6), because the map scores the published crates and none of the functions has a row in `scores.csv`.

- New datasets: `envelope` (104 signals; the release is wrong at 80) and `wiener_spectrum` (110 signals, for three functions; wrong at 54 of 110, 72 of 110 and
  36 of 55). SciPy has no function for the second: `scipy.signal.wiener` works on local means and variances.

## Part 147: xsf 0.8.0 and quad-rs 0.7.0

Part 147 (Milestone 12) moved `check-xsf` from xsf 0.7.0 to 0.8.0 and `check-quad-rs` from quad-rs 0.5.0 to 0.7.0. From here on the
rows of these crates are scored on the new releases. The tables of parts 62 to 110, `rust-match.csv`, `rust-crates.csv` and
`spot-checks.csv` keep the releases and line numbers they were made with.

### Effect on the scores

| Row | Packages | Before (xsf 0.7.0) | Now (xsf 0.8.0) |
|---|---|---|---|
| `polygamma` | 4 | gap 3, 12.0, rank 24 (141) | gap 0, 0.0, rank 162 |
| `inv_boxcox` | 3 | gap 1, 3.0, rank 85 (134) | gap 0, 0.0, rank 170 |
| `wofz` | 3 | gap 1, 3.0, rank 88 (140) | gap 0, 0.0, rank 174 |

- All three go to basis `dataset here, passes` and next step `none (no gap found)`. **The total goes from 932.6 to 914.6,** step 2 (special
  functions) from 102.0 to 84.0. 126 rows are gaps (129 before), and 101 rows, worth 840.5, have the next step `fix (verified)` (104 and 858.5 before).
  These are the first rows that a crate's own release has closed.
- **No other row moves.** xsf stays the matched crate, with a low-severity finding, of `binom` (087, 13.0), `hyp2f1` (151, 5.0), `k0` (147, 3.0), `chi2.isf` (085, 2.0),
  `beta.isf` (135, 1.0) and `gamma.isf` (116, 1.0). `quad` and `dblquad` are scored by quadrature and scirs2-integrate; quad-rs is only the right crate named beside them.
- `binom` at a negative whole n has a value where k is a whole number of 0 or more (owner, question 17). xsf 0.7.0 was NaN at those 22 points and 0.8.0 is right; the row's gap comes
  from the other 71, which have not changed.

### What to use

- **xsf 0.8.0 for `polygamma`, `wofz` and `inv_boxcox`:** right at every point, also where SciPy is not. scirs2-special stays a second right crate for `polygamma`.
- **For F quantiles xsf is nearly right now:** `fdtri` fails at 2 points of `f_ppf` by at most 5.6e-13 (10 before), at none of `f_isf` (7 before), apart from subnormal p and q (219, 220).

### Leads, not taken up

- **The 3 rows without a Rust crate stay without one:** neither release has `cumulative_trapezoid` or the expectation of a function under a distribution (`norm.expect`, `chi2.expect`).
- xsf 0.8.0 adds about 110 functions. The ones close to rows with a gap are the null distributions, without the statistic: `mannwhitneyu` and `mannwhitneyuc` (exact, for the row
  `mannwhitneyu`, 9.0), `kendalltau` and `kendalltauc` (exact without ties, for `kendalltau`, 18.0), and `kolmogn2` and `kolmogn2c` for the exact two-sample Kolmogorov-Smirnov test. A right p-value could be put
  together from them. `multivariate_normal_cdf` and `multivariate_t_cdf` are new too, but the row on the map is the density (`multivariate_normal.logpdf`).
- Of the functions Phase C lists as missing, 0.8.0 adds zeros of the Fresnel integrals, polylogarithms and Dirichlet functions; Fresnel, `expi`, `exp1`, `sici`, Struve and zeta were in 0.7.0 already.
- quad-rs 0.7.0 adds integration of periodic functions over closed contours and fixed rules with prepared nodes; no row needs either.

## Part 117: Milestone 12 in sum

Part 117 (the wrap-up of Milestone 12) added sci-rs `autocorr_fast32` (261), `rmssd` and `median` (106) and scirs2-signal `group_delay` (262) to the held patches. None has a row. No gap, score or total
changes (914.6).

Milestone 12 took the total from 932.6 to 914.6, all of it by xsf 0.8.0 ("Part 147"). The held patches move no row until a release has them. If their
authors took them, these 18 rows would close, worth 110.5:

- find_peaks: `find_peaks` (12.0), `argrelmax` (4.5);
- scirs2-signal: `get_window` (10.5), `hilbert` (10.5), `savgol_filter` (9.0), `freqz` (6.0), `cheby2`, `firwin` and `tf2zpk` (4.5 each), `detrend` (1.5);
- welch-sde: `welch` (10.5);
- butterworth: `filtfilt` (9.0);
- sci-rs: `zscore` (7.5), `lfilter_zi` (4.5), `butter` (3.5), `iirfilter` (2.0);
- scirs2-stats: `periodogram` (4.5);
- windowfunctions: `windows.hann` (1.5).

## Part 118: functions next to their zeros

Part 118 (Milestone 13) judged the points that waited for the owner's answers to questions 1 and 2: `wofz` below the real
axis, `loggamma` of a complex argument, `lambert_w` around its branch point, `polygamma` at negative x and `logsumexp` where it cancels (five datasets,
7,115 points; the rules are in `docs/conventions.md`, "Next to a zero").

### Effect on the scores

| Row | Packages | Before | Now |
|---|---|---|---|
| `loggamma` | 3 | gap 0, 0.0, rank 173 | gap 1, 3.0, rank 85 (269, low) |

- xsf's complex `loggamma` is up to 6.2e-5 off at 10 of 2,120 points, all with the imaginary part 5e-324 next to a pole, SciPy too. That is the
  size of fault that `k0` (147) and, until part 147, `wofz` (140) were scored for, so it counts the same. **The total goes from 914.6 to 917.6,** step 2 (special
  functions) from 84.0 to 87.0. 127 rows are gaps, and 102, worth 843.5, have the next step `fix (verified)`.
- **`wofz`, `polygamma` and `logsumexp` stay at gap 0:** xsf 0.8.0 is right at every new point. `lambertw` has no row (2 packages use it).

### What to use

| Function | xsf 0.8.0 | puruspe 0.4.4 | scirs2-special 0.6.6 | SciPy 1.18.1 |
|---|---|---|---|---|
| `wofz`, y < 0 (1,223 points) | right | 360 wrong, next to the real axis (061, 062) | 710 wrong (266) | right |
| complex `loggamma` (2,120) | 10 wrong (269) | - | 66 wrong, next to 1 and 2 (267) | 10 wrong |
| `lambert_w` around -1/e and 0 (1,910) | 14 wrong, at 5e-324 (268) | 179 wrong, 27 on another branch (263) | 929 wrong, many on another branch (265) | 130 wrong, next to -1/e |
| `polygamma`, x < 0 (1,576) | right | - | right | right |
| `logsumexp` near 0 (286) | right | - | right | right |

- **xsf is the crate to use for all five.** scirs2-stats's `logsumexp` is right at the 286 points too.
- **`polygamma` right next to a zero** is left out by the rule, but the crates are right there as well where it was tried: xsf 0.8.0 and scirs2-special give
  psi^(10)(-999.5) = -3.6e-25, where SciPy gives -1.3e-7.

## Part 119: rubato's resampler

Part 119 (Milestone 13) built the dataset that draft finding 098 waited for, by the owner's answer to question 3: `resample_bandlimited` (490 points, band-limited clips) with a limit of
8e-8 of full scale from the filter that rubato documents, and `resample_length` (440 points, the number of frames). The rule is in `docs/conventions.md`, "Resampling by a filter of the crate's own".

### Effect on the scores

| Row | Packages | Before | Now |
|---|---|---|---|
| `resample_poly` | 6 | gap 3, 9.0, spot check wrong (098, draft), next `dataset` | gap 3, 9.0, dataset here, crate wrong (098, 270, 271), next `fix (verified)` |
| `resample` | 5 | gap 3, 7.5, spot check wrong (098, draft), next `dataset` | gap 3, 7.5, dataset here, crate wrong (098, 270, 271), next `fix (verified)` |

- **The total stays 917.6,** and so do the ranks: the verdicts of part 63b are confirmed, not changed. 104 rows, worth 860.0, have the next step `fix (verified)` (102 and 843.5 before). No signal row waits for a dataset any more.
- rubato is wrong at 109 of the 490 clips (104 shifted by a fraction of a sample, 098; 5 without their end, 271) and at 16 of the 440 lengths (270, one frame too many). Everywhere else it keeps the accuracy that its filter promises, worst 2.6e-8.

### What to use

- **rubato is right with even FFT sizes** (`fft_size_in()` and `fft_size_out()` tell) and a fixed input or both sides fixed: 44100 to 48000 Hz in chunks of 2048 with both sides fixed, but not in chunks of 1024.
  From 11025, 22050, 44100 or 88200 Hz to 48000 Hz and its multiples and halves, cut the clip to ceil(n fs_out / fs_in) frames.
- For the exact definitions of SciPy: sci-rs's `resample` (145) and scirs2-signal's `resample_poly` (146, 248, 256) are wrong in their releases and right with the held patches.

## Part 120: less used crates

Part 120 (Milestone 13) carried out the owner's answer to question 8: a less used crate comes into the checks only for a function where every crate checked so far is wrong on ordinary data. Six crates came in and xsf's exact p-values are checked too.
Three datasets are new: `kendalltau_long` (12 points: samples of 100 to 8,000 values, written as a short sample and a number of repeats), `kendalltau_exact` (168: Kendall's exact p-value, 2 to 33 values without ties) and `savgol_filter_high` (21: windows up to 101 samples, degrees up to 7).

**"Ordinary data"** here means the points that have a value (no pole or overflow), sizes between 1e-150 and 1e150 (question 10), and none of the special cases that the rows' own sections set apart: data far from 0 compared with their spread, constant samples, points next to
a boundary, very long samples, determinants outside the double range. That is how parts 97, 102, 103 and 109 used the words.

### The rows that qualify, and the crates added

| Row | Score | Wrong so far | Added | Result |
|---|---|---|---|---|
| `kendalltau` | 18.0 | anofox-statistics (100, 170), scirs2-stats (171, 172) | kendalls 1.0.0 (tau-b and z; the p-value from xsf `ndtr`) | **right at all 149 tau-b points** of `kendalltau`; wrong at 5 of 12 of `kendalltau_long`, samples with ties from about 2,300 values on (272) |
| | | | xsf 0.8.0 `kendalltau`, `kendalltauc` (exact p-value; the check counts the pairs) | **right at all 168** of `kendalltau_exact` |
| `wilcoxon` | 12.0 | anofox-statistics (119, 184), scirs2-stats (193 to 195) | statskit 0.4.0 `wilcoxon` | the 10 exact p-values right, the 20 of the normal approximation wrong (275) |
| `mannwhitneyu` | 9.0 | statrs (050), anofox-statistics (119), scirs2-stats (221) | xsf 0.8.0 `mannwhitneyuc` (exact p-value; the check counts U) | **right at all 105 exact points** |
| | | | statskit 0.4.0 `mann_whitney` | wrong at all 65 (275) |
| `hilbert` | 10.5 | scirs2-signal (091) | hilbert_transform 0.1.2 | **right at all 157** |
| `get_window` | 10.5 | scirs2-signal (092), windowfunctions (129) | apodize 1.0.0 (Hann, Hamming, Blackman, Blackman-Harris, Nuttall, Bartlett, `triang`) | **right at all 183 points of these windows longer than one sample**; 6 points of length 1 wrong (277), and digits lost at the ends of triangular windows beyond about 1,900 samples (278) |
| `savgol_filter` | 9.0 | scirs2-signal (099, 255) | savgol-rs 0.1.0 (mode `interp` only) | **right at all 14 points** of `savgol_filter`; wrong at 18 of 21 of `savgol_filter_high`: degree 3 and more (273), derivatives two or more above the degree (274) |
| `freqz` | 6.0 | scirs2-signal (114) | idsp 0.23.1 (one frequency per call) | **right at all 16** |

- **Off the grid:** hilbert_transform on 3,000 random signals of up to 20,000 samples and idsp on 20,000 random filters are never wrong (worst 2.1e-16 and 1.5e-16; seeds 12010 and 12011). The other scans are in the findings.
- **All six crates** are published on crates.io, MIT or MIT/Apache-2.0, pinned to their newest release, and read before they were added: the archives have the SHA-256 of `rust-crates.csv`, and none has unsafe code, network access or a build script that
  runs anything (idsp's writes a sine table to its own build folder).
- **Older findings that now cover more:** 100 (11 of 12 points of `kendalltau_long`), 172 (the same 11: NaN, or an overflow from 400 values on) and 099 (19 of 21 of `savgol_filter_high`). The held patch of scirs2-signal is right at all 21, where SciPy is wrong at 9.

### Rows that qualify and have no other crate to add

`chi2_contingency` (9.0), `studentized_range.sf` and `.ppf` (9.0, 3.0), `welch` (10.5), `periodogram` (4.5), `resample` and `resample_poly` (7.5, 9.0), `cheby2`, `firwin`, `lfilter_zi`, `tf2zpk` and `argrelmax` (4.5 each), `binom.pmf` (6.0), `binom.isf` and `binom.ppf` (3.0 each), `beta.pdf` (3.0),
`f.ppf` (6.0), `hyp2f1` (5.0), `dblquad` (6.0), and a few points each of `RectBivariateSpline`, `CloughTocher2DInterpolator` and `LSQUnivariateSpline` (6.0, 4.5, 1.5). Part 62 lists no crate for them that isn't checked already,
or only one that doesn't compute the function: for `argrelmax` scirs2-ndimage calls its own version a placeholder.

### Crates left out, and why

| Crate | For | Why not |
|---|---|---|
| logaddexp 0.1.4, logsumexp 0.1.0 | `logsumexp` | **the rule doesn't let them in:** xsf is right at every point, near 0 too, and the row has no gap. In a scratch run logaddexp is right at all 582 points and logsumexp wrong at 8 |
| anofox-regression 0.12.2 | `linregress` | scirs2-stats is right on ordinary data; in a scratch run it is wrong at 18 of 66 points, for the reasons of the other crates |
| incr_stats 1.0.2 | `skew`, `kurtosis` | ndarray-stats is right on ordinary data; in a scratch run incr_stats fails where the others do (data far from 0, constant samples, extreme sizes) |
| nalgebra-mvn 0.17.0 | `multivariate_normal.logpdf` | scirs2-stats is right unless the determinant leaves the double range |
| iir_filters 0.1.3 | `butter` | sci-rs `iirfilter_dyn` is right at all 112 points |
| statify 0.2.0 | `iqr`, `zscore`, `skew`, `kurtosis` | other definitions (nearest-rank quartiles, sample standard deviation, adjusted moments); of `pearsonr` it gives the coefficient only |
| staged-sg-filter 0.2.3 | `savgol_filter` | weights from a table at compile time, and the edges are left as they were |
| the other partial matches of part 62 (peroxide, kernel-density-estimation, integrate, bacon-sci, ninterp, splines, spade, csaps, kiddo and others) | several | a checked crate is right on ordinary data, or the crate computes something else |
| scilib 1.0.0 | several | GPL (question 12) |
| splinify; the solver and optimizer crates | `splprep`; `minimize` and others | part 125 (done) and parts 136 to 140 |

### Effect on the scores

None: the score judges each row by its most downloaded crate (question 4), and that has not changed. **The total stays 917.6.** The right crate stands next to the gap instead:

| Row | Score | Matched crate (wrong) | Right here |
|---|---|---|---|
| `kendalltau` | 18.0 | anofox-statistics (100, 170) | kendalls `tau_b` with xsf `ndtr` for the normal approximation up to about 1,400 values with ties, far longer without; xsf `kendalltau` and `kendalltauc` for the exact p-value without ties |
| `hilbert` | 10.5 | scirs2-signal (091) | hilbert_transform `hilbert` |
| `get_window` | 10.5 | scirs2-signal (092) | apodize, for the seven windows above, longer than one sample |
| `mannwhitneyu` | 9.0 | statrs (050) | xsf `mannwhitneyuc` for the exact p-value without ties, U counted by the caller; none for the approximation |
| `savgol_filter` | 9.0 | scirs2-signal (099) | savgol-rs, mode `interp`, degree 2 or less |
| `freqz` | 6.0 | scirs2-signal (114) | idsp `iir::response::freqz` |
| `wilcoxon` | 12.0 | anofox-statistics (119, 184) | none. As before: anofox-statistics `wilcoxon_signed_rank` with `exact = true` without ties, scirs2-stats `wilcoxon_signed_rank` without the continuity correction for the rest ("Part 98"). statskit adds nothing to them |

- **Never for small p-values: statskit.** Its normal tail is good to about 7 decimals, so a p of 1e-9 is 0.4% off and one below 1e-16 is 0.
- **apodize's `nuttall_iter` and `blackman_iter` are not SciPy's `nuttall` and `blackman`:** the first has other coefficients, the second is `blackmanharris`. Give `cosine_iter` SciPy's coefficients for those two, as the check does.

### What stays uncovered, and why

- tau-a and tau-c in kendalls (it has neither); the exact p-values with ties (no crate here has them); one-sided tests in statskit (it has none); savgol-rs with even windows (it returns an error, by its documentation).
- savgol-rs has no spacing (`delta`): the check divides by delta^deriv.

## Part 124: the grades of findings that need extreme numbers

Part 124 (Milestone 13) carried out the owner's answer to question 10: a fault that shows only with numbers beyond 1e150 or below 1e-150 is graded medium at most. The rule is in `findings/README.md`, "Severity". Grades and scores changed, and nothing else: every wrong point is still wrong and listed.

### How the findings were sorted

- **What counts is the numbers given to the function.** An ordinary number whose square overflows inside the function is ordinary.
- All 202 findings graded high were gone through. The check crates' 47,137 failing points gave a first cut: 152 findings have a failing point with every input 0 or between 1e-150 and 1e150 in size and a wrong number more than 1e-6 off, an endless loop or a crash. 16 have no failing point in a dataset; their examples are ordinary numbers.
  The other 34 were read one by one: 15 were regraded, 6 are close calls (below), and 13 fail on ordinary numbers by their own text (010, 065, 072, 073, 105, 126, 178, 180, 185, 207, 211, 242, 272). Of the 152, those with few such points or a text about extreme sizes were read too; that gave 236, whose ordinary fault is only a rounding, and the other close calls.
- **Each of the 16 regraded findings was then run on ordinary numbers of every combination of sizes** (scratch scans, not committed, rule 6; seeds 12401 to 12403). That step mattered: four candidates (177, 183, 189 and 230) turned out to be silently wrong there too, because two inputs of ordinary size overflow or underflow together. They keep their grade, and their affected inputs are corrected.

### Regraded from high to medium: 16

| Finding | What | The numbers it takes |
|---|---|---|
| 035, 036 | statrs `Chi` cdf, sf, quantile | x below 2e-156 or above 1.34e154; p below 1e-157 |
| 042, 044, 045, 048, 049 | statrs `Gumbel`, `Laplace` and `Levy` cdf, sf, `Laplace` and `Levy` quantile | locations and scales near 1e308, or 1e-151 with x above 1e165 |
| 064 | puruspe `lambert_w` | sizes above 1.7e151 |
| 075 | statrs `Uniform` cdf, sf | a support wider than 1.8e308 |
| 107, 228, 229 | `trapezoid` and `simpson` of gauss-quad, numeris, scirs2-integrate | samples that add up to more than 1.8e308 |
| 169 | anofox-statistics `pearson` | deviations below 1e-155 or above 1e154 |
| 208 | scirs2-stats `iqr`, "midpoint" | values above 9e307 |
| 215 | cdflib `StudentsT` cdf, ccdf | abs(t) above 1.34e154 |
| 236 | lsap | costs above 1e308 |

### Close calls that stay high: 10

| Finding | Why |
|---|---|
| 177 (scirs2-stats `linregress`) | r = 0 and p = 1 instead of 0.8 and 0.10 for x and y of 1e77 each, or 1e100 and 1e60: **new**, the finding said above 1e154 |
| 183, 189 (Welch's t-test in anofox-statistics and scirs2-stats) | p up to 2.2 times too large for data of 2e-81 to 6e-79: **new**, the findings named only NaN and errors there |
| 230 (ndarray-interp's spline) | -0.04 instead of -1.13 for steps and values of 1e-110: **new**, the finding said that the size of y does not matter |
| 235 (scirs2-interpolate, Clough-Tocher) | wrong at distances of 1e-107 to 1e-103 and 1e102 to 1e103. Real data hardly ever have them, but they are inside the rule's limits |
| 212 (statrs, variance of Student's t) | infinite from a scale of 1e144 on, with 1e20 degrees of freedom |
| 041 (statrs `Pareto` quantile) | its one failing grid point has a scale of 3e-151, but a scale of 1e-10 fails too, with shape 0.032 and p = 1 - 1e-10 |
| 198 (cdflib binomial quantile) | named for q below 1e-162, but q = 1 gives 5 instead of 0 |
| 079, 089 (statrs `Dirac` at -inf; ranks of repeated infinities) | they need infinite values, and the rule speaks of sizes, which infinity is not one of (owner, 2026-12-28, question 27: "Keep both high") |

Findings that have an extreme fault beside an ordinary one of that weight keep their grade, for example 010, 037, 038, 043, 046, 047, 073, 074, 076 to 078, 102, 174, 175, 181, 223 and 237.

### Effect on the scores

| Row | Packages | Before | Now |
|---|---|---|---|
| `trapezoid` | 12 | gap 3, 18.0, rank 7 | gap 2, 12.0, rank 21 (107) |
| `simpson` | 5 | gap 3, 7.5, rank 45 | gap 2, 5.0, rank 62 (107) |
| `linear_sum_assignment` | 5 | gap 3, 7.5, rank 46 | gap 2, 5.0, rank 66 (104, medium by itself, and 236) |

- **The total goes from 917.6 to 906.6,** step 4 (other array outputs) from 176.0 to 165.0. Still 127 rows are gaps: 74 with gap 3 (77 before), 14 with gap 2 (11) and 39 with gap 1. 104 rows, worth 849.0 (860.0), have the next step `fix (verified)`.
- **No other row changes its score.** The other regraded findings belong to crates or functions that no row is matched to (035, 036, 042, 044, 045, 048, 049, 064, 075, 215, 228, 229), or stand beside an ordinary fault graded high (169 in `pearsonr`, 208 in `iqr`). The scores recomputed from the findings' grades agree with `scores.csv` in every other row.
- **What the grades no longer say:** that `trapezoid` and `simpson` give infinity without a warning, for data near the largest double. The finding, the failing points and the reports still do. On ordinary data these rows have low faults only (gap 1, 6.0 and 2.5), so a part of their score is still the extreme case.

## Part 125: a check of splinify

Part 125 (Milestone 13) carried out the owner's answer to question 13: splinify 0.2.2, the matched crate of `splprep`, has a check crate, `crates/check-splinify`. It compiles the Fortran library Dierckx, so the crate is outside the workspace, and a CI job of its own is the only one that
installs gfortran (`docs/guardrails.md`, "The crate outside the workspace"). Nobody who builds the workspace needs a Fortran compiler. Until now its results came from a scratch project (parts 66 and 107).

- **Versions:** splinify 0.2.2, dierckx-sys 0.1.1 and spliny 0.3.0 (which evaluates the curves) were the newest releases on 2026-12-26. gfortran is Ubuntu 24.04's, release 13.
- **Licences:** all three are MIT OR Apache-2.0. The Fortran files inside dierckx-sys come from netlib.org; its README says that they have no licence restrictions and asks to acknowledge Paul Dierckx's work. Nothing was copied here.

| Dataset | Function of splinify | Points | Right | Wrong |
|---|---|---|---|---|
| `univariate_spline` | `SplineCurveFit`, `interpolating_spline` and `smoothing_spline` | 83 | 73 | 10 (233: refuses every linear interpolation) |
| `univariate_spline_smooth` | `SplineCurveFit::smoothing_spline` | 30 | 28 | 2 (233: linear) |
| `lsq_spline` | `SplineCurveFit::cardinal_spline` | 20 | 0 | 20 (138: x starts and ends at a multiple of the step) |
| `splprep_knots` | `SplineCurveFit::cardinal_spline`, one coordinate at a time | 21 | 6 | 15 (138) |
| `splprep` | `ParameterSplineCurveFit`, `interpolating_spline` and `smoothing_spline` | 28 | 28 | 0 |
| `splprep_smooth` | `ParameterSplineCurveFit::smoothing_spline` | 12 | 12 | 0 |
| `splprep_knots` | `ParameterSplineCurveFit::cardinal_spline` | 21 | 6 | 15 (138) |
| All | | 215 | 153 | 62 |

- **Part 107's numbers are confirmed,** point for point. New are the two rows of `SplineCurveFit::cardinal_spline`. Every wrong point is explained by finding 138 or 233: 56 are refused with an error, and 6 are silently short of a knot (off by 5.9e-4 to 2.5e-2). Where splinify gives the documented curve, its worst error is
  1.9e-15 for the datasets with tolerance 1e-13.
- **What to use** stays as in part 107: scirs2-interpolate for a curve through the points and for given knots; splinify, degree 2 or more, for smoothing.
- **Left out, and not counted against splinify,** because its interface cannot express them or documents that it does not take them: 10 points of `univariate_spline` with repeated x; the even degrees of `splprep` and `splprep_smooth` (12 and 8 points); the points with given knots that are not the multiples of one step (52 of `lsq_spline`
  and 15 of `splprep_knots`); `lsq_spline_extrapolate` and `univariate_spline_extrapolate`, because outside the data splinify holds the end value.
- **Not covered,** besides what part 107 lists: `ClosedParameterSplineCurveFit` (part 66 found it right in a scratch check), `smoothing_spline_optimize`, end constraints.

**Effect on the scores:** none. `splprep` keeps gap 3 and 6.0, and the total stays 906.6.

## Part 126: more statrs densities

Part 126 (Milestone 14) gave the densities that statrs computes with code of its own a dataset each, and `harmonic_mean` too. All were wrong somewhere (findings 279 to 286).

| Dataset | SciPy's name | statrs 0.19.1 | SciPy fails |
|---|---|---|---|
| `expon_pdf` | `expon.pdf` | wrong at 20 of 176 (279) | 20 |
| `invgamma_pdf` | `invgamma.pdf` | 312 of 852 (280) | 72 |
| `chi_pdf` | `chi.pdf` | 76 of 469 (281) | 50 |
| `f_pdf` | `f.pdf` | 1,108 of 2,128 (282) | 507 |
| `dirichlet_logpdf` | `dirichlet.logpdf` | 9 of 62 (283) | 6 |
| `multivariate_t_logpdf` | `multivariate_t.logpdf` | 71 of 201 (284) | 84 |
| `hmean` | `hmean` | 24 of 66 (286) | 0 |

- **Effect on the scores:** none. No row stands for one of these functions, so the total stays 906.6. The held statrs patch, which fixes them all, would still close 40 rows worth 348.0.
- **What to use** until a release has the patch: statrs's `Exp::ln_pdf` is right everywhere. The F density is right at ordinary x for degrees of freedom whose sum is below about 130, `InverseGamma` for shapes below about 100 with x not close to 0, `Dirichlet` to 1e-10 for parameters up to 1e4, `MultivariateStudent` to 1e-10 for up to 50 variables of variance 1e-6 or more and up to 1e6 degrees of freedom.

## Part 127: logarithm of a binomial coefficient, multinomial coefficient, densities at 0

Part 127 (Milestone 14) checked two leads of statrs, which are both faults, and counts the density at an end of its support (owner, 2026-12-26, question 28).

| Dataset | SciPy's name | statrs 0.19.1 | SciPy fails |
|---|---|---|---|
| `log_binom` | none; `betaln` gives it | `ln_binomial` wrong at 90 of 397 (287) | 65 |
| `multinomial_coefficient` | none; a product of `binom` | `multinomial` 22 of 64 (288) | 8 |
| `chi_pdf`, x = 0 added | `chi.pdf` | 77 of 470 (281, and 289 for x = 0) | 50 |
| `f_pdf`, x = 0 added | `f.pdf` | 1,135 of 2,155 (282, and 289 for x = 0) | 508 |

- **Effect on the scores:** none. No row stands for one of these functions, so the total stays 906.6. The held patch also fixes statrs `ranks` (089) since this part; the row `rankdata` (13.5) keeps its score, because the scores judge published crates. With it the patch would close 41 rows worth 361.5 once a release has it (40 and 348.0 before).
- **What to use** until a release has the patch: the logarithm of statrs's `binomial` is no better (finding 153); xsf's `comb` and num-integer's `binomial` are right for whole numbers (finding 153).

## Part 128: the nearest-neighbour density

Part 128 (Milestone 14) fixed the statrs findings about hypothesis tests, gamma functions and density estimates in the held patch, and gave `knn_pdf` a dataset, which finding 241 named without one.

| Dataset | SciPy's name | statrs 0.19.1 | SciPy fails |
|---|---|---|---|
| `knn_density` | none; scikit-learn's `NearestNeighbors` gives the counts | `knn_pdf` wrong at 35 of 51 (241) | none (the formula in NumPy) |

- **Effect on the scores:** none. No row stands for `knn_pdf`, and the scores judge published crates, so the total stays 906.6.
- **With the patch,** once a release has it: `gaussian_kde` (16.5) would fall to gap 1, which is 5.5, because the match is partial (statrs's bandwidth is a radius, SciPy's a width). The rows `gamma` and `gammaln` belong to libm, and no row stands for the hypothesis tests of this part, so nothing else moves.

## Part 128: eight densities, a covariance, modes and moments

The second pull request of part 128 checked the leads of parts 126 and 127. All are faults of statrs 0.19.1 (findings 290 to 301), fixed in the held patch.

| Dataset | SciPy's name | statrs 0.19.1 is wrong at | SciPy fails at |
|---|---|---|---|
| `weibull_pdf`, `weibull_logpdf` | `weibull_min.pdf`, `.logpdf` | 160 of 701, 137 of 610 (290) | 42, 0 |
| `pareto_pdf`, `pareto_logpdf` | `pareto` | 130 of 512, 2 of 466 (291) | 4, 87 |
| `gumbel_pdf`, `gumbel_logpdf` | `gumbel_r` | 10 of 132, 40 of 125 (292) | 4, 0 |
| `laplace_pdf`, `laplace_logpdf` | `laplace` | 6 of 162, 52 of 162 (293) | 6, 48 |
| `cauchy_pdf`, `cauchy_logpdf` | `cauchy` | 6 of 146, 24 of 146 (294) | 6, 0 |
| `levy_pdf`, `levy_logpdf` | `levy` | 8 of 120, 1 of 107 (295) | 7, 25 |
| `triang_pdf`, `triang_logpdf` | `triang` | 22 of 120, 20 of 90 (296) | 0, 0 |
| `uniform_pdf`, `uniform_logpdf` | `uniform` | 3 of 36, 3 of 21 (301) | 4, 3 |
| `dirichlet_cov` | `dirichlet.cov` | 15 of 51 (297) | 8 |
| `hypergeom_mode` | none | 7 of 15 (298) | none |
| `randint_stats` | `randint.mean`, `.var` | 5 of 13 (299) | 0 |
| `nbinom_zero` | `nbinom` with n = 0 | 24 of 24 (300) | 24 (NaN) |

- **Effect on the scores:** none. No row stands for one of these functions, so the total stays 906.6.
- **The held statrs patch in sum** (`docs/status.md`, "The whole statrs patch in sum"): once a release has it, 40 rows with a full match go to gap 0 (355.5) and four partial ones from gap 3 to 1 (31.5 to 10.5), so 906.6 would become 530.1.
- **What to use** until then: `Weibull` and `Pareto` densities are right while scale^shape and x^shape stay between 1e-300 and 1e300. The other densities of the table are right at ordinary x.

## Part 129: correlations, regression line, tests and Student's t of scirs2-stats

Part 129 (Milestone 14) fixed the correlations and `linregress` of scirs2-stats 0.6.6 in the held patch. On the way it gave three functions or kinds of data a dataset, and checked `StudentT` on the ones that exist.

| Dataset | SciPy's name | scirs2-stats 0.6.6 is wrong at | SciPy fails at |
|---|---|---|---|
| `t_cdf`, `t_sf` | `t.cdf`, `t.sf` | 144 and 144 of 1,007 (302) | 5 and 5 |
| `pearsonr_offset` | `pearsonr`, `linregress` | 24 of 36, both functions (303) | 24 |
| `pointbiserialr` | `pointbiserialr` | 53 of 122 (171, 174, 302) | 0 |
| `partial_corr` | none; NumPy's least squares | `partial_corrr` 111 of 150 (171, 174, 304) | 39 (the formula in NumPy) |

- **Effect on the scores:** none. The scores judge published crates, so the total stays 906.6.
- **With the patch,** once a release has it, four rows with a full match would go to gap 0: `pearsonr` (39.0), `spearmanr` (24.0), `kendalltau` (18.0) and `linregress` (18.0), together 99.0. `t.sf` and `t.cdf` are among the rows that the statrs patch closes.
- **What to use** until then: scirs2-stats's `pearson_r`, `spearman_r` and `kendall_tau` ("b") are right for ordinary data. For p-values double the one-sided one on the side of the coefficient, or use the two-sided one, for four or more pairs without ties.

The second half of part 129 fixed the hypothesis tests in the same way. One dataset is new, and functions that had none of their own were checked on the ones that exist.

| Dataset | SciPy's name | scirs2-stats 0.6.6 is wrong at | SciPy fails at |
|---|---|---|---|
| `chi2_contingency_g` | `chi2_contingency`, `lambda_="log-likelihood"` | `chi2_contingency` 56 of 79 (187, 190, 309) | 26 |
| `gamma_cdf`, `gamma_sf` at df = 2a | `chi2.cdf`, `chi2.sf` | `ChiSquare` 79 and 22 of 538 (187, 306) | 2 and 2 |
| `ttest_1samp` | `ttest_rel` | `ttest_rel` 60 of 324 (188), `tests::ttest_rel` 258 (188, 305) | 0 |
| `ttest_ind` | `ttest_ind` | `tests::ttest_ind` 87 of 130 (188, 189, 305) | 10 |
| `mannwhitneyu` | `mannwhitneyu` | `mann_whitney_u` 2 of 390 (307) | 0 |
| `f_oneway` | `f_oneway` | `one_way_anova` 20 of 48 (308) | 4 |

- **Effect on the scores:** none; the total stays 906.6. **With the patch,** once a release has it, `ttest_ind` (15.0) and `chi2_contingency` (9.0) would go to gap 0 as well. `chisquare`, `ttest_1samp`, `mannwhitneyu`, `chi2.sf` and `chi2.cdf`, for which scirs2-stats
  would be right too, are rows that the statrs patch closes. `wilcoxon` (12.0) and `studentized_range.sf` (9.0) stay: scirs2-stats has no exact signed-rank test and no public function for the studentized range.
- **What to use** until then: for a chi-square p-value `scirs2_core::numeric::gammainc::chi2_sf` on the test's statistic. For `one_way_anova` the crate's F distribution (`F::sf`) on its F, for values near 0. Not `tukey_hsd`, `mann_whitney` or, with ties, `wilcoxon`;
  `mann_whitney_u` and `wilcoxon_signed_rank` without the correction are right for ordinary numbers.

## Part 130: distributions of scirs2-stats

Part 130 (Milestone 14) fixed the distributions of scirs2-stats 0.6.6 in the held patch. No dataset is new; three functions were checked for the first time on datasets that exist.

| Dataset | SciPy's name | scirs2-stats 0.6.6 is wrong at | SciPy fails at |
|---|---|---|---|
| `beta_cdf` | `beta.cdf` | `Beta::cdf` 153 of 1,895 (310) | 1 |
| `beta_sf` | `beta.sf` | `Beta::sf` 224 of 1,895 (310) | 1 |
| `betaincinv` | `beta.ppf`, `betaincinv` | `Beta::ppf` 1,287 of 1,620 (201) | 105 |

- **Effect on the scores:** none; the total stays 906.6.
- **What to use** until then: `Gamma::ppf` and `isf` of scirs2-stats with half the degrees of freedom, times two, for chi-square quantiles; `1 - Beta::cdf` instead of `Beta::sf` for small x.

## Part 130: summaries and density estimates of scirs2-stats

The second pull request of part 130 fixed the summaries and density estimates in the held patch. Two datasets are new, for things that finding 240 and finding 239 had left open.

| Dataset | What it holds | scirs2-stats 0.6.6 is wrong at | The plain formula in Python fails at |
|---|---|---|---|
| `kernel_density` | densities with a given bandwidth, five kernels, 1, 2, 3 and 5 dimensions | `KernelDensityEstimator` 78 of 155 (240) | 0 |
| `bandwidth_rules` | Silverman's and Scott's rule of thumb | `silverman_bandwidth`, `scott_bandwidth` 11 of 21 (239) | 9 |

- **Effect on the scores:** none; the total stays 906.6. With a release of scirs2-stats that has the patch, the row `scipy.stats.iqr` (9.0) would go to gap 0.
- **What to use** until then: `iqr` instead of `iqr_simd`, with "linear", "lower" or "higher"; `kde::KernelDensityEstimate` and `kde::KDE2D` instead of `KernelDensityEstimator`, with a bandwidth above 0 of your own.

## Part 130: the F distribution, more tests and the correlations with other names in scirs2-stats

The third pull request of part 130 followed the leads of part 129 in the held patch. Five datasets are new.

| Dataset | SciPy's name | scirs2-stats 0.6.6 is wrong at | SciPy fails at |
|---|---|---|---|
| `f_pdf`, `f_cdf`, `f_sf`, `f_ppf` | `f.pdf`, `f.cdf`, `f.sf`, `f.ppf` | `F` 514 of 2,155, 211 and 222 of 1,999, 1,509 of 1,620 (311) | 508, 6, 11 and 101 |
| `t_ppf`, `t_isf` | `t.ppf`, `t.isf` | `StudentT` 219 of 513 and 246 of 475 (312) | 36 and 65 |
| `kruskal`, `friedmanchisquare`, `normaltest`, `logrank` (new) | `kruskal`, `friedmanchisquare`, `normaltest`, `logrank` | `kruskal_wallis_h` 10 of 37 (316), `friedman` 6 and `friedman_test` 15 of 31 (316), `dagostino_k2` 26 of 28 (315), the two log-rank tests 32 and 26 of 32 (313) | 0, 0, 2 and 0 |
| `ks_2samp`, two-sided | `ks_2samp`, `mode="asymp"` | `ks_2samp` 90 and `nonparametric::ks_2samp` 4 of 97 (318) | 3 |
| `rank_tests_nan` (new) | `spearmanr`, `kendalltau`, `wilcoxon`, `mannwhitneyu`, `ks_2samp` | ten rank tests, all 18 points each (319) | 0 |
| `pearsonr`, `pearsonr_offset`, coefficients only | `pearsonr` | ten functions, 306 points with `partial_corr` (320) | 0 and 24 |

- **Effect on the scores:** none; the total stays 906.6. `f.sf`, `f.cdf`, `f.ppf` and `t.ppf` are rows that the statrs patch closes too. Which rows the whole scirs2-stats series would close is in `docs/status.md`, "The whole scirs2-stats series in sum".
- **What to use** until then: `kruskal_wallis` instead of `kruskal_wallis_h`; `pearson_r` instead of its copies; `nonparametric::ks_2samp` instead of `ks_2samp`, without NaN; `KaplanMeier::log_rank_test` instead of `LogRankTest`, for p-values above 1e-10. Look for NaN before any rank test.

## Part 150: noise filters, reassignment and spectra of the third order in scirs2-signal

Part 150 fixed findings 258 to 260 and 321 to 332 in the held patch for scirs2-signal 0.6.6. Thirteen datasets are new. None of the functions has a row: SciPy has no such function, or the row judges another function of the crate (`tf2zpk`, `kaiser`).

| Dataset | scirs2-signal 0.6.6 is wrong at |
|---|---|
| `wiener_filter` | `wiener_filter` 39 of 39, `wiener_filter_freq` 75 of 78, `iterative_wiener_filter` 156 of 156 (258), `denoise_wiener_1d` 16 of 19 (258) |
| `spectral_subtraction` | 24 of 24 (258) |
| `reassigned_spectrogram` | 18 of 18 (259) |
| `bispectrum`, `bicoherence`, `skewness_spectrum` | 24, 43 and 43 of 43 (321, 260) |
| `tf2zpk` | `TransferFunction::to_zpk` 31 of 41 (324), `pole_zero_analysis` 20 (325), the poles of `arma_spectrum_enhanced` 37 (328) |
| `minimum_phase` | `minimum_phase` 44 of 48 (249), `parallel_minimum_phase` 39 (327) |
| `stabilized_filter` | 48 of 48 (326) |
| `root_music` | 18 of 18 (329) |
| `kaiser_prototype` | `CosineModulatedFilterBank` 63 of 70, `batch_generate_windows` 70 of 70 (330) |
| `squeezed_transform` | three functions, 14 of 14 each (331) |
| `choi_williams`, `cohens_class` | 20 of 24, 18 of 18 (332) |

- **Effect on the scores:** none; the total stays 906.6.
- **What to use** until then: `wiener_filter_freq` with `noise_power` set to the noise's variance times the number of samples, for lengths that are a power of two; `spectral_subtraction` with a noise spectrum of your own; the plain spectrogram instead of `reassigned_spectrogram`; `MUSICEstimator` or `ESPRIT` instead of `RootMUSIC` and `TlsESPRIT`; `window::kaiser`, but for its two ends (247), instead of the windows of the filter banks; NumPy's `roots` for poles.

## Part 131: the integrals of scirs2-integrate

Part 131 fixed findings 109, 225, 226, 227 and 229 in a held patch for scirs2-integrate 0.6.6. Two datasets are new, for what `tanhsinh` does with infinite ranges and logarithms (finding 333).

| Dataset | scirs2-integrate 0.6.6 `tanhsinh` is wrong at |
|---|---|
| `quad_line` | 21 of 36: limits from infinity down, and a ripple that it takes for a bell curve (333) |
| `quad_log` | 11 of 25: every logarithm over the whole line (333), and three ranges whose ends matter (227) |

- **Effect on the scores:** none; the total stays 906.6. **With the patch,** once a release has it, the row `dblquad` would go from gap 3 to 1, because `nquad` takes rectangles only (6.0 to 2.0): 906.6 would become 902.6. The rows `quad`, `trapezoid` and `simpson` are scored by other crates
  (quadrature, gauss-quad); the patched `tanhsinh` would be the first function checked here that is right on finite and infinite ranges, which would let the row `quad` (18.0) name it and close.
- **What to use** until then: quad-rs `integrate_interval` for finite ranges, and `tanhsinh` for infinite ones with the smaller limit first and a function that is not within 1e-10 of e^(-x^2) at -2, -1, 0, 1 and 2.

Its second pull request fixed the 14 findings of scirs2-special 0.6.6 in held patches for scirs2-special and scirs2-core. No row is scored by these crates, so nothing changes in the scores, now or with a release.

- **What to use** until then: xsf for `hyp2f1`, `wofz`, `fresnel`, `lambertw`, `k0`, `loggamma`, `expit`, `logit` and the Box-Cox transformations.
- **Where scirs2-special with the patch is the better one:** `hyp2f1` (every point of the dataset is the nearest double; xsf is off by up to 1.3e-13 at 3 points, finding 151) and `inv_boxcox` for tiny lambda (finding 134).

Its third pull request fixed the 8 findings of scirs2-interpolate 0.6.6 in a held patch. The scores judge published crates, so the total stays 906.6.

- **With the patch,** once a release has it, nine rows worth 40.0 would go to gap 0: `interp1d` (12.0), `RectBivariateSpline` (6.0), `NearestNDInterpolator` and `griddata` (5.0 each), `CloughTocher2DInterpolator` (4.5), `PchipInterpolator`, `interpn` and `make_interp_spline` (2.0 each) and `LSQUnivariateSpline` (1.5). 906.6 would become 866.6.
- **With releases of all patched crates** (statrs, scirs2-stats, scirs2-signal, scirs2-integrate and scirs2-interpolate) 906.6 would become 275.1.
- **What to use** until then: subtract the first value from all values before making a curve or a surface and add it to the result, subtract the first point from all points of a scattered set, and divide lengths by the width of the data where they are above 1e100 or below 1e-100.

## Part 132: tests and correlations of anofox-statistics

- **Fixed in the held patch:** every wrong point of anofox-statistics on the 20 datasets of its functions (`docs/status.md`, part 132), with five small new ones: `ttest_1samp_wide` and `ttest_1samp_constant` (finding 334), `pearsonr_ci` (335), `mannwhitneyu_tied` (184) and `chi2_contingency_tiny` (186).
- **Effect on the scores:** none; the total stays 906.6. `ttest_1samp` and `mannwhitneyu`, for which anofox-statistics is another full match, are scored by other crates.
- **With the patch,** once a release has it, eight rows worth 129.0 would go to gap 0: `pearsonr` (39.0), `spearmanr` (24.0), `kendalltau` (18.0), `ttest_ind` (15.0), `wilcoxon` (12.0), `chi2_contingency` (9.0), `studentized_range.sf` (9.0) and `studentized_range.ppf` (3.0). 906.6 would become 777.6.
- **With releases of all patched crates** 275.1 would become 251.1: the scirs2-stats patch closes the other rows already, but not `wilcoxon` and the studentized range (24.0).
- **What to use** until then: subtract the first value from the samples before a t-test, and check that no sample is constant and no row or column of a table is empty. For critical values of Tukey's test, 0.95 and 0.99 with 5 or more degrees of freedom are right to 4 digits.

## Part 132: distributions of cdflib

- **Fixed in the held patch:** every wrong point of cdflib's beta, binomial, chi-squared, F, gamma, normal and t distributions on 24 datasets (`docs/status.md`, part 132), with a new finding for the lower quantiles (336).
- **Effect on the scores:** none; the total stays 906.6.
- **With the patch,** once a release has it, two rows would go down by 11.0: `f.isf` from 9.0 to 0, and `binom.isf` from 3.0 to 1.0, because cdflib's real-valued answer, which has to be rounded up, is only a partial match for SciPy's whole number. 906.6 would become 895.6.
- **With releases of all patched crates** 251.1 would become 240.1, since no other crate with a patch has these two functions.
- **Where cdflib with the patch is the better one:** `f.isf`, `beta.isf`, `gamma.isf` and `chi2.isf` at subnormal q, where xsf fails (findings 219, 135, 116 and 085).
- **What to use** until then: xsf for quantiles at normal probabilities, and for beta and F tails below 1e-250.

## Part 133: the special functions of puruspe

- **Fixed in the held patch:** every wrong point of puruspe on the 24 datasets of its Bessel functions, `erf` and its inverses, `beta`, `dawson`, `faddeeva` and Lambert W (`docs/status.md`, part 133), with new findings for K at large x (337), I_1 at negative x (338) and `ldexp` (339).
- **Effect on the scores:** none, now or with a release. No row is scored by puruspe: it is a further match for `erf`, `erfinv`, `erfc`, `gammainc`, `gammaincc`, `beta`, `iv`, `jv`, `j0`, `j1`, `k0` and `wofz`, which libm, statrs or xsf score. Of these `beta`, `gammainc` and `gammaincc` (9.0, 6.0 and 3.0) are open because of statrs, and puruspe with both patches is right on their datasets.
- **With releases of all patched crates** the total stays 240.1: the statrs patch closes those three rows.
- **What to use** until then: xsf for the Bessel functions, `wofz` and Lambert W, and libm for `erf`.

## Part 133: the special crate

- **Fixed in the held patch:** every wrong point of special on the 12 datasets of its incomplete beta and gamma functions, `ln_beta`, `digamma`, `trigamma` and Lambert W (`docs/status.md`, part 133), with a new finding for `ln_beta` (340).
- **Effect on the scores:** none, now or with a release. special is scored for one row, `ellipk`, which passes. For `betainc`, `betaincinv`, `betaln`, `gammainc`, `digamma` and `lambertw` it is a further match beside statrs, libm, xsf or scirs2-special. `digamma` and `betaln` (18.0 and 12.0) are open because of statrs; special with the patch is right on both datasets.
- **With releases of all patched crates** the total stays 240.1.
