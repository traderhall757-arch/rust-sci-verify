# Gap map

Milestone 6 (`docs/roadmap.md`): the commonly used SciPy functions that have
no trustworthy Rust implementation. It feeds Phases B (spectral analysis) and
C (missing special functions). Built in four parts:

| Part | Adds | Status |
|---|---|---|
| 61 | The commonly used SciPy functions in six modules, and how "commonly used" was judged | done (this file) |
| 62 | Each function's Rust counterpart (crate and function) or "none", and what this repository already checks | to do |
| 63 | Spot checks of Rust counterparts this repository has not tested | to do |
| 64 | A score per function and an order for Phases B and C | to do |

Desk research only: no code, data or checks in this repository changed for it.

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
- **64:** a score per name and the resulting order for Phases B and C.
