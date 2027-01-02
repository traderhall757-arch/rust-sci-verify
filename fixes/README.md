# Fixes

Fixes for bugs in target crates, ready to offer upstream. **None is submitted**
unless the owner approves that specific submission (CLAUDE.md rule 8).

Each fix has two parts that CI keeps identical:

- `fixes/<crate>/NNNN-*.patch`: a `git format-patch` against the pinned
  release, with a regression test in the upstream crate's own style. Apply it
  with `git am` in a clone of the upstream repository.
- `crates/<crate>-fix`: the patched items copied verbatim, verified by the
  harness against the reference data like any target crate (report in
  `reports/<crate>-fix-<version>.md`).

`scripts/check_fixes.py --run-tests` (CI `guardrails` job) applies the patches
of each fix crate, in order, to the pinned upstream source, checks that the copied items match it character
for character, and runs the patched crate's own test suite. The versions of its
dependencies come from the release's `Cargo.lock`; sci-rs, butterworth, lsap, linregress and quadrature ship none, so
a `Cargo.lock` in their folders here holds them (for this check only, not part of
the patch). `fixes/welch-sde/Cargo.lock` is the release's without the chart crate complot, which does not build in CI
and which no unit test uses. Of the suites of scirs2-signal, scirs2-stats, scirs2-integrate, scirs2-special, scirs2-core, scirs2-interpolate, anofox-statistics, find_peaks, windowfunctions, butterworth,
welch-sde and u-numflow the check runs the unit tests (`test_targets`); see the notes for the rest. All suites run with fixed seeds for
their random numbers ([docs/guardrails.md](../docs/guardrails.md), "Random numbers in the upstream tests").

Checked on 2026-12-25 (part 117; statrs again on 2026-12-26, parts 123 and 126 to 128): every patch applies to the release that its row names, and each of these nine releases is
still the newest one on crates.io, so no patch belongs to an old release.

| Fix | Findings | Upstream base | Status |
|---|---|---|---|
| [puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch](puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch) | [001](../findings/001-puruspe-betai.md) (`betai`), [033](../findings/033-puruspe-ln-gamma.md) (`ln_gamma`), [002](../findings/002-puruspe-gammp.md) and [034](../findings/034-puruspe-gammq.md) (`gammp`, `gammq`), [056](../findings/056-puruspe-invgammp.md) (`invgammp`), [057](../findings/057-puruspe-invbetai.md) (`invbetai`) | puruspe 0.4.4 = `main` at `f3eb94b` | revised (Milestone 5, part 60): one patch in place of the series of five from parts 56 to 59 (in git history, commit `ab6e5b7`), with the `betai` rounding for one small parameter and `gammq` for small a also fixed; every reference point of the six functions passes. Held: nothing is submitted until the project is finished and tested |
| [puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch](puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch) | [005](../findings/005-puruspe-jnu_ynu.md) (`Jnu_Ynu`, `besseljy`), [006](../findings/006-puruspe-jn.md) (`Jn`), [007](../findings/007-puruspe-in.md) and [338](../findings/338-puruspe-i1-negative.md) (`In`), [008](../findings/008-puruspe-inu_knu.md) and [337](../findings/337-puruspe-kn.md) (`Inu_Knu`, `besselik`, `Kn`), [339](../findings/339-puruspe-ldexp.md) (`ldexp`, `frexp`), [058](../findings/058-puruspe-erf.md) (`erf`, `inverfc`), [059](../findings/059-puruspe-inverf.md) (`inverf`), [060](../findings/060-puruspe-beta.md) (`beta`), [061](../findings/061-puruspe-dawson.md) (`dawson`), [062](../findings/062-puruspe-faddeeva.md) (`faddeeva`), [063](../findings/063-puruspe-lambert_w0.md) (`lambert_w0`, `lambert_wm1`, `sp_lambert_w0`, `sp_lambert_wm1`), [064](../findings/064-puruspe-lambert_w.md) and [263](../findings/263-puruspe-lambert_w-branches.md) (`lambert_w`) | puruspe 0.4.4, after the patch above | Milestone 14, part 133. Clears all 3,579 points of these findings, and 162 of `faddeeva_huge` (062), on which the release has no check. Held: nothing is submitted until the project is finished and tested |
| [statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch](statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) | [004](../findings/004-statrs-erfc.md), [009](../findings/009-statrs-normal.md) and [039](../findings/039-statrs-log-normal.md) (`erfc` and `Normal`, `LogNormal` through it); [026](../findings/026-statrs-ttest-onesample.md), [027](../findings/027-statrs-chisquare.md) and [050](../findings/050-statrs-mannwhitneyu.md) (test p-values); [031](../findings/031-statrs-digamma.md) (`digamma`); [012](../findings/012-statrs-gamma-cdf.md), [032](../findings/032-statrs-gamma-lr-zero.md), [024](../findings/024-statrs-inverse-gamma-cdf.md) and [035](../findings/035-statrs-chi-cdf.md) (incomplete gamma and its distributions); [019](../findings/019-statrs-beta-cdf.md), [010](../findings/010-statrs-students-t.md), [021](../findings/021-statrs-fisher-snedecor-cdf.md) and [070](../findings/070-statrs-negative-binomial.md) (incomplete beta and its distributions); [013](../findings/013-statrs-gamma-inverse-cdf.md) and [066](../findings/066-statrs-poisson-inverse-cdf.md) (gamma and discrete quantiles); [020](../findings/020-statrs-beta-inverse-cdf.md), [011](../findings/011-statrs-students-t-inverse-cdf.md) and [022](../findings/022-statrs-fisher-snedecor-inverse-cdf.md) (beta, t and F quantiles); [067](../findings/067-statrs-binomial.md) (`Binomial` and `Bernoulli` cdf, `pmf` and `ln_pmf`); [115](../findings/115-statrs-ln-beta.md) (`ln_beta`), [139](../findings/139-statrs-beta.md) (`beta`), [153](../findings/153-statrs-binomial.md) (`binomial`), [084](../findings/084-statrs-logistic.md) (`logistic`), [142](../findings/142-statrs-logit-near-half.md) (`logit`), [150](../findings/150-statrs-ln-gamma-subnormal.md) (`ln_gamma` for subnormal x); [082](../findings/082-statrs-chi-squared-pdf.md) and [162](../findings/162-statrs-gamma-ln-pdf.md) (`Gamma`, `ChiSquared` and `Erlang` densities), [083](../findings/083-statrs-students-t-pdf.md) and [163](../findings/163-statrs-students-t-pdf-digits.md) (`StudentsT`), [164](../findings/164-statrs-beta-pdf.md) (`Beta`): `pdf` and `ln_pdf`; [102](../findings/102-statrs-online-skewness.md) (`OnlineMoments` skewness), [118](../findings/118-statrs-geometric-mean.md) (`geometric_mean`), [137](../findings/137-statrs-multivariate-normal-ln-pdf.md) and [211](../findings/211-statrs-multivariate-normal-three-variables.md) (`MultivariateNormal` density), [212](../findings/212-statrs-students-t-variance.md) (`StudentsT` variance and standard deviation); [023](../findings/023-statrs-exp-cdf.md) (`Exp`), [037](../findings/037-statrs-weibull-cdf.md) and [038](../findings/038-statrs-weibull-inverse-cdf.md) (`Weibull`), [040](../findings/040-statrs-pareto-cdf.md) and [041](../findings/041-statrs-pareto-inverse-cdf.md) (`Pareto`), [042](../findings/042-statrs-gumbel-cdf.md) and [043](../findings/043-statrs-gumbel-inverse-cdf.md) (`Gumbel`), [044](../findings/044-statrs-laplace-cdf.md) and [045](../findings/045-statrs-laplace-inverse-cdf.md) (`Laplace`), [046](../findings/046-statrs-cauchy-cdf.md) and [047](../findings/047-statrs-cauchy-inverse-cdf.md) (`Cauchy`), [048](../findings/048-statrs-levy-cdf.md) and [049](../findings/049-statrs-levy-inverse-cdf.md) (`Levy`), [073](../findings/073-statrs-triangular-cdf.md) and [074](../findings/074-statrs-triangular-inverse-cdf.md) (`Triangular`), [075](../findings/075-statrs-uniform-cdf.md) and [076](../findings/076-statrs-uniform-inverse-cdf.md) (`Uniform`): cdf, sf and quantile; [025](../findings/025-statrs-inverse-gamma-inverse-cdf.md) and [036](../findings/036-statrs-chi-inverse-cdf.md) (`InverseGamma` and `Chi` quantiles), [117](../findings/117-statrs-continuous-inverse-cdf.md) (the default quantile, and with it [079](../findings/079-statrs-dirac-inverse-cdf.md), `Dirac` at -inf); [279](../findings/279-statrs-exp-pdf.md) (`Exp`), [280](../findings/280-statrs-inverse-gamma-pdf.md) (`InverseGamma`), [281](../findings/281-statrs-chi-pdf.md) (`Chi`), [282](../findings/282-statrs-fisher-snedecor-pdf.md) (`FisherSnedecor`), [283](../findings/283-statrs-dirichlet-ln-pdf.md) (`Dirichlet`), [284](../findings/284-statrs-multivariate-student-ln-pdf.md) (`MultivariateStudent`): `pdf` and `ln_pdf`; [285](../findings/285-statrs-multivariate-student-variance.md) (`MultivariateStudent` variance), [286](../findings/286-statrs-harmonic-mean.md) (`harmonic_mean`); [052](../findings/052-statrs-hypergeometric.md), [071](../findings/071-statrs-hypergeometric-ln-pmf.md) (`Hypergeometric`), [065](../findings/065-statrs-poisson-pmf.md) (`Poisson`), [068](../findings/068-statrs-geometric.md) (`Geometric`), [072](../findings/072-statrs-discrete-uniform.md) (`DiscreteUniform`), [077](../findings/077-statrs-categorical.md), [078](../findings/078-statrs-categorical-inverse-cdf.md) (`Categorical`), [080](../findings/080-statrs-empirical-inverse-cdf.md) (`Empirical`), [081](../findings/081-statrs-multinomial.md) (`Multinomial`): probabilities and quantiles; [287](../findings/287-statrs-ln-binomial.md) (`ln_binomial`), [288](../findings/288-statrs-multinomial-coefficient.md) (`multinomial`), [289](../findings/289-statrs-density-at-zero.md) (the `Chi` and `FisherSnedecor` densities at 0); [089](../findings/089-statrs-ranks.md) (`ranks`); [069](../findings/069-statrs-discrete-inverse-cdf-at-one.md) (a second quantile function, `try_inverse_cdf`); [003](../findings/003-statrs-gamma.md) (`gamma`), [030](../findings/030-statrs-ln-gamma.md) (`ln_gamma`); [028](../findings/028-statrs-f-oneway.md) (`f_oneway`), [029](../findings/029-statrs-skewtest.md) (`skewtest`), [051](../findings/051-statrs-fishers-exact.md) (`fishers_exact`), [053](../findings/053-statrs-ks-onesample.md) (`ks_onesample`), [054](../findings/054-statrs-ks-twosample.md) (`ks_twosample`), [055](../findings/055-statrs-anderson-darling.md) (`anderson_darling`): statistics and p-values; [241](../findings/241-statrs-kde-bandwidth.md) (`kde_pdf`, `knn_pdf`); [290](../findings/290-statrs-weibull-pdf.md) (`Weibull`), [291](../findings/291-statrs-pareto-pdf.md) (`Pareto`), [292](../findings/292-statrs-gumbel-ln-pdf.md) (`Gumbel`), [293](../findings/293-statrs-laplace-ln-pdf.md) (`Laplace`), [294](../findings/294-statrs-cauchy-pdf.md) (`Cauchy`), [295](../findings/295-statrs-levy-pdf.md) (`Levy`), [296](../findings/296-statrs-triangular-pdf.md) (`Triangular`), [301](../findings/301-statrs-uniform-pdf.md) (`Uniform`): densities; [297](../findings/297-statrs-dirichlet-variance.md) (`Dirichlet`), [298](../findings/298-statrs-hypergeometric-mode.md) (`Hypergeometric`), [299](../findings/299-statrs-discrete-uniform-moments.md) (`DiscreteUniform`): a variance, modes and moments; [300](../findings/300-statrs-negative-binomial-zero.md) (`NegativeBinomial` with r = 0) | statrs 0.19.1 (crates.io source) | Milestones 7 and 13, parts 73 to 79 and 121 to 123, and Milestone 14, parts 126 to 128: one patch in seventeen parts, in place of three (parts 1 to 7, 8 and 9, in git history at `508c000`; before part 79 the first was a series of six, at `07120f4`; parts 1 to 10 alone at `4156c74`, 1 to 12 at `6a18d03`, 1 to 13 at `32f5acb`, 1 to 15 at `9d75b3e`, 1 to 16 at `75846a6`). Clears 17,620 reference points: 6,826 in parts 1 to 7 (1: 1,697; 2: 331; 3: 1,475; 4: 900; 5: 581; 6: 1,422; 7: 420), 798 in part 8 (all 770 of its six findings and 28 of 052), all 1,795 in part 9, all 97 in part 10, 2,122 in part 11, all 1,623 in part 12 and 3,016 in part 13, less 2 quantiles at q = 5e-324 that part 13 turns wrong (066), 140 in part 14, 28 in part 15, 502 in part 16 and 675 in part 17. Left: the 77 points of 069, where `inverse_cdf` keeps its answer and the new `try_inverse_cdf` gives an error, and 21 of 066 at q = 5e-324. Held: nothing is submitted until the project is finished and tested |
| [sci-rs/0001-Fix-resample-b-a-lengths-lfilter_zi-and-zscore.patch](sci-rs/0001-Fix-resample-b-a-lengths-lfilter_zi-and-zscore.patch) | [145](../findings/145-sci-rs-resample-bins.md) (`resample`), [126](../findings/126-sci-rs-lfilter-zi-length-one.md) (`lfilter_zi_dyn`, `companion_dyn`), [095](../findings/095-sci-rs-butter-ba-length.md) (`butter_dyn`, `iirfilter_dyn`), [144](../findings/144-sci-rs-sosfiltfilt-short-signal.md) (the new `try_sosfiltfilt_dyn`), [106](../findings/106-sci-rs-zscore.md) (`zscore`, `mean`, `variance`, `stdev`, `autocorr`, `rmssd`, `median`), [261](../findings/261-sci-rs-autocorr-fast32.md) (`autocorr_fast32`) | sci-rs 0.4.1 (crates.io source) | Milestone 12, parts 111, 145 and 117: one patch, in place of part 145's (in git history at `493eb25`). Clears all 247 points of findings 145, 126, 095 and 106 (110, 2, 74 and 61), and 261, which no dataset holds. For 144 it adds a function that returns an error; `sosfiltfilt_dyn` still panics at its 2 points, so that no caller breaks (`docs/status.md`, answer 16). Held: nothing is submitted until the project is finished and tested |
| [scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch](scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch) | [091](../findings/091-scirs2-signal-hilbert.md) (`hilbert`), [092](../findings/092-scirs2-signal-get-window.md) (`get_window`, nine windows), [247](../findings/247-scirs2-signal-window-kaiser.md) (`window::kaiser`), [127](../findings/127-scirs2-signal-detrend-constant.md) (`detrend`, `detrend_axis`), [099](../findings/099-scirs2-signal-savgol-filter.md) (`savgol_filter`, `savgol_coeffs`), [146](../findings/146-scirs2-signal-resample-poly-phase.md) and [248](../findings/248-scirs2-signal-resample-poly-cutoff.md) (`resample_poly`), [114](../findings/114-scirs2-signal-frequency-response.md) (`frequency_response`), [123](../findings/123-scirs2-signal-cheby2.md) (`cheby2`), [124](../findings/124-scirs2-signal-firwin.md) (`firwin`), [125](../findings/125-scirs2-signal-tf-to-zpk.md) (`tf_to_zpk`), [249](../findings/249-scirs2-signal-find-polynomial-roots.md) (`check_filter_stability`, `find_poles_zeros`, `minimum_phase`), [250](../findings/250-scirs2-signal-cheby1.md) (`cheby1`), [251](../findings/251-scirs2-signal-butter-bands.md) (`butter_bandpass_bandstop`), [252](../findings/252-scirs2-signal-bessel.md) (`bessel`, `bessel_bandpass_bandstop`), [253](../findings/253-scirs2-signal-kaiser-bessel-derived.md) (`kaiser_bessel_derived`), [254](../findings/254-scirs2-signal-spectral-estimates.md) (`periodogram`, `welch`, `stft`, `spectrogram`, `estimate_frequency_response`), [255](../findings/255-scirs2-signal-parallel-savgol.md) (`parallel_savgol_filter`), [256](../findings/256-scirs2-signal-resample-poly-length.md) (`resample_poly`, downsampling), [257](../findings/257-scirs2-signal-wigner-ville-frequencies.md) (the Wigner-Ville distributions), [262](../findings/262-scirs2-signal-group-delay.md) (`group_delay`), [258](../findings/258-scirs2-signal-wiener-noise-power.md) (the noise's scale in five Wiener filters and `spectral_subtraction`), [259](../findings/259-scirs2-signal-reassigned-spectrogram.md) (`reassigned_spectrogram`), [260](../findings/260-scirs2-signal-bicoherence.md) (`bicoherence`, `skewness_spectrum`, `detect_phase_coupling`), [321](../findings/321-scirs2-signal-bispectrum-window.md) (`bispectrum`), [322](../findings/322-scirs2-signal-wiener-small-signals.md) (Wiener filters on small signals), [323](../findings/323-scirs2-signal-denoise-wiener-frequencies.md) (`denoise_wiener_1d`), [324](../findings/324-scirs2-signal-to-zpk.md) (`TransferFunction::to_zpk`), [325](../findings/325-scirs2-signal-pole-zero-analysis.md) (`pole_zero_analysis`, `root_locus`), [326](../findings/326-scirs2-signal-stabilize-filter.md) (`stabilize_filter`), [327](../findings/327-scirs2-signal-parallel-minimum-phase.md) (`parallel_minimum_phase`), [328](../findings/328-scirs2-signal-arma-poles.md) (the poles of ARMA and ARX models), [329](../findings/329-scirs2-signal-root-music.md) (`RootMUSIC`, `TlsESPRIT`), [330](../findings/330-scirs2-signal-kaiser-copies.md) (Kaiser windows of the filter banks), [331](../findings/331-scirs2-signal-synchrosqueezing.md) (synchrosqueezing), [332](../findings/332-scirs2-signal-cohens-class.md) (`choi_williams`, `cohens_class`); 091 also covers the spectral Wiener filters and the instantaneous amplitude and frequency | scirs2-signal 0.6.6 (crates.io source) | Milestone 12, parts 112 to 114, 143, 146 and 117, and Milestone 14, part 150: one patch, in place of part 117's (in git history at `00440a7`; without 332 at `64b822a`; part 146's at `493eb25`). Clears all 1,602 points of 091, 092, 247, 099, 146, 114, 123, 124, 125, 250, 251, 252, 253, 254 and 255 (346, 196, 26, 60, 222, 10, 168, 138, 31, 48, 32, 40, 32, 245 and 8), 249 on the points of 125 and 44 more, all 488 of 258, 259, 260 and 321 (360, 18, 86 and 24), all 368 of 324 to 331 (31, 20, 48, 39, 37, 18, 133 and 42), and all 38 of 332; and 127's long signal, 248's large factors, 256's short filter, 257's frequencies, 262's jumps, 322's small signals and 323's frequencies, which no dataset holds. Held: nothing is submitted until the project is finished and tested |
| [find_peaks/0001-Fix-steps-plateaus-and-the-order-of-distance-and-pro.patch](find_peaks/0001-Fix-steps-plateaus-and-the-order-of-distance-and-pro.patch) | [093](../findings/093-find-peaks-index-sets.md) (`PeakFinder::find_peaks`, `Peak::middle_position`) | find_peaks 0.1.5 (crates.io source) | Milestone 12, part 115. Clears all 14 points of 093 (7 of `find_peaks`, 7 of `argrelmax`); SciPy's `threshold` is a new method, and `with_min_difference` keeps its meaning. Held: nothing is submitted until the project is finished and tested |
| [windowfunctions/0001-Fix-symmetric-windows-of-length-0-and-1.patch](windowfunctions/0001-Fix-symmetric-windows-of-length-0-and-1.patch) | [129](../findings/129-windowfunctions-hann-short.md) (`window`, symmetric windows of length 0 and 1; `len` of its iterator) | windowfunctions 0.1.1 (crates.io source) | Milestone 12, parts 115 and 117. Clears both points of 129, and the same fault in the other windows; `len` counts the values that are left. Held: nothing is submitted until the project is finished and tested |
| [butterworth/0001-Fix-the-sign-of-even-order-high-pass-and-band-stop-f.patch](butterworth/0001-Fix-the-sign-of-even-order-high-pass-and-band-stop-f.patch) | [097](../findings/097-butterworth-filter.md) (`Filter::new`, `forward`, `bidirectional`, `bidirectional_with_padding`) | butterworth 0.1.0 (crates.io source) | Milestone 12, part 115. Clears all 13 points of 097. Held: nothing is submitted until the project is finished and tested |
| [welch-sde/0001-Fix-the-number-of-averaged-segments-and-the-frequenc.patch](welch-sde/0001-Fix-the-number-of-averaged-segments-and-the-frequenc.patch) | [094](../findings/094-welch-sde.md) (`SpectralDensity`, `PowerSpectrum`, `Periodogram::frequency`) | welch-sde 0.1.0 (crates.io source) | Milestone 12, part 115. Clears all 24 points of 094. Held: nothing is submitted until the project is finished and tested |
| [scirs2-stats/0001-Fix-the-last-bin-of-the-one-sided-densities-for-odd-.patch](scirs2-stats/0001-Fix-the-last-bin-of-the-one-sided-densities-for-odd-.patch) | [128](../findings/128-scirs2-stats-periodogram-odd-length.md) (`periodogram`, `welch`, `bartlett`, `cross_spectral_density`) | scirs2-stats 0.6.6 (crates.io source) | Milestone 12, part 115. Clears all 120 points of 128. Parts 129 and 130 add the rest of scirs2-stats, as further patches on top of this one. Held: nothing is submitted until the project is finished and tested |
| [scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch](scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch) | [171](../findings/171-scirs2-stats-correlation-p-value-one.md), [173](../findings/173-scirs2-stats-correlation-p-value-near-one.md), [174](../findings/174-scirs2-stats-pearsonr-scale.md) and [303](../findings/303-scirs2-stats-correlation-offset.md) (`pearson_r`, `pearsonr`, `spearmanr`, `kendalltau`, `point_biserialr`, `partial_corrr`), [172](../findings/172-scirs2-stats-kendalltau-ties.md) (`kendall_tau`, `kendalltau`), [304](../findings/304-scirs2-stats-partial-correlation-control.md) (`partial_corr`, `partial_corrr`), [177](../findings/177-scirs2-stats-linregress-size.md), [178](../findings/178-scirs2-stats-linregress-near-line.md) and [303](../findings/303-scirs2-stats-correlation-offset.md) (`linregress`), [302](../findings/302-scirs2-stats-student-t-cdf.md) (`StudentT::cdf`, `sf`) | scirs2-stats 0.6.6 (crates.io source), after the patch above | Milestone 14, part 129. Clears all 757 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch](scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch) | [187](../findings/187-scirs2-stats-chi-square-cdf.md) and [306](../findings/306-scirs2-stats-chi-square-sf.md) (`ChiSquare::cdf`, `sf`), [187](../findings/187-scirs2-stats-chi-square-cdf.md), [190](../findings/190-scirs2-stats-undefined-tests.md), [192](../findings/192-scirs2-stats-chi2-near-independence.md) and [309](../findings/309-scirs2-stats-g-test.md) (`chi2_contingency`, `chi2_independence`, `chi2_yates`, `chi2_gof`), [188](../findings/188-scirs2-stats-ttest-tail.md), [189](../findings/189-scirs2-stats-ttest-size.md), [190](../findings/190-scirs2-stats-undefined-tests.md), [191](../findings/191-scirs2-stats-ttest-offset.md) and [305](../findings/305-scirs2-stats-tests-module-ttest.md) (`ttest_ind`, `ttest_1samp`, `ttest_rel`, `ttest_ind_from_stats`), [193](../findings/193-scirs2-stats-wilcoxon-ties.md), [194](../findings/194-scirs2-stats-wilcoxon-continuity.md) and [195](../findings/195-scirs2-stats-wilcoxon-small-differences.md) (`wilcoxon`, `wilcoxon_signed_rank`), [221](../findings/221-scirs2-stats-mann-whitney.md) and [307](../findings/307-scirs2-stats-mann-whitney-u.md) (`mann_whitney`, `mann_whitney_u`), [308](../findings/308-scirs2-stats-one-way-anova.md) (`one_way_anova`), [205](../findings/205-scirs2-stats-tukey-hsd.md) (`tukey_hsd`) | scirs2-stats 0.6.6 (crates.io source), after the two patches above | Milestone 14, part 129. Clears all 1,344 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch](scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch) | [165](../findings/165-scirs2-stats-student-t-pdf.md) and [210](../findings/210-scirs2-stats-student-t-variance.md) (`StudentT::pdf`, `var`), [166](../findings/166-scirs2-stats-chi-square-pdf.md) and [200](../findings/200-scirs2-stats-chi-square-isf.md) (`ChiSquare::pdf`, `ppf`, `isf`), [167](../findings/167-scirs2-stats-beta-pdf.md), [201](../findings/201-scirs2-stats-beta-isf.md) and [310](../findings/310-scirs2-stats-beta-cdf.md) (`Beta::pdf`, `ppf`, `isf`, `cdf`, `sf`), [168](../findings/168-scirs2-stats-gamma-pdf-subnormal.md) and [202](../findings/202-scirs2-special-gammainccinv-subnormal.md) (`Gamma`; of 202 only the half in scirs2-stats), [209](../findings/209-scirs2-stats-multivariate-normal.md) (`MultivariateNormal`), [246](../findings/246-scirs2-stats-default-ppf.md) (the default `ppf`) | scirs2-stats 0.6.6 (crates.io source), after the three patches above | Milestone 14, part 130. Clears all 4,044 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch](scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch) | [121](../findings/121-scirs2-stats-iqr-nearest.md), [207](../findings/207-scirs2-stats-iqr-offset.md) and [208](../findings/208-scirs2-stats-iqr-midpoint.md) (`iqr`, `iqr_simd`), [206](../findings/206-scirs2-stats-iqr-simd.md) (`iqr_simd`, `quantile_simd`, `quantiles_simd`, `median_simd`, `mad_simd`, `gini_simd`), [179](../findings/179-scirs2-stats-skew.md) (`skew`), [222](../findings/222-scirs2-stats-kurtosis.md) (`kurtosis`), [223](../findings/223-scirs2-stats-normalize-inplace.md) (`normalize_inplace`), [239](../findings/239-scirs2-stats-kde-bandwidth-zero.md) (`KernelDensityEstimate`, `KDE2D`, the bandwidth rules), [240](../findings/240-scirs2-stats-kernel-density-estimator.md) (`KernelDensityEstimator`, `kernel_density_estimation`) | scirs2-stats 0.6.6 (crates.io source), after the four patches above | Milestone 14, part 130. Clears all 398 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch](scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch) | [311](../findings/311-scirs2-stats-f-distribution.md) (`F`), [312](../findings/312-scirs2-stats-student-t-quantile.md) (`StudentT::ppf`, `isf`), [313](../findings/313-scirs2-stats-log-rank.md) (`LogRankTest`, `KaplanMeier::log_rank_test`), [314](../findings/314-scirs2-stats-conditional-g-test.md) (`GSquaredTest`), [315](../findings/315-scirs2-stats-dagostino-k2.md) (`dagostino_k2`), [316](../findings/316-scirs2-stats-kruskal-friedman.md) (`kruskal_wallis_h`, `friedman`, `friedman_test`), [317](../findings/317-scirs2-stats-chi-square-p-values.md) (`HausmanTest`, the tests of over-identifying restrictions, `neutrality_test`), [318](../findings/318-scirs2-stats-ks-2samp.md) (both `ks_2samp`) | scirs2-stats 0.6.6 (crates.io source), after the five patches above | Milestone 14, part 130. Clears all 3,288 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [scirs2-stats/0007-Give-every-correlation-the-same-values-and-NaN-besid.patch](scirs2-stats/0007-Give-every-correlation-the-same-values-and-NaN-besid.patch) | [319](../findings/319-scirs2-stats-nan-order.md) (`spearmanr`, `kendalltau`, `mann_whitney`, `mann_whitney_u`, `wilcoxon`, `wilcoxon_signed_rank`, `iqr`, `iqr_simd`, `quantile_simd`, `quantiles_simd`), [320](../findings/320-scirs2-stats-correlation-copies.md) (`pearson_r_simd`, `pearson_r_simd_enhanced`, `corrcoef_simd`, `corrcoef_matrix_simd`, `corrcoef_parallel_simd`, `corrcoef_parallel_enhanced`, `simd_pearson_correlation_matrix`, `correlation_matrix_parallel_advanced`, `partial_correlation_simd`, `correlation_simd_enhanced`, `correlation_ultra_simd`), [317](../findings/317-scirs2-stats-chi-square-p-values.md) (the p-values in `advanced_bootstrap` and `bayesian_advanced`) | scirs2-stats 0.6.6 (crates.io source), after the six patches above | Milestone 14, part 130. Clears all 306 points of 320 and, with the patch above, the 180 of 319. Held: nothing is submitted until the project is finished and tested |
| [scirs2-integrate/0001-Fix-quad-quad_vec-tanhsinh-cubature-nquad-trapezoid-.patch](scirs2-integrate/0001-Fix-quad-quad_vec-tanhsinh-cubature-nquad-trapezoid-.patch) | [225](../findings/225-scirs2-integrate-quad.md) (`quad`), [226](../findings/226-scirs2-integrate-quad-vec.md) (`quad_vec`), [227](../findings/227-scirs2-integrate-tanhsinh.md) and [333](../findings/333-scirs2-integrate-tanhsinh-line.md) (`tanhsinh`, and `nsum` through it), [109](../findings/109-scirs2-integrate-nquad.md) (`cubature`, `nquad`), [229](../findings/229-scirs2-integrate-trapezoid-simpson-summation.md) (`trapezoid`, `simpson`) | scirs2-integrate 0.6.6 (crates.io source) | Milestone 14, part 131. Clears all 172 points of these findings (7, 46, 29, 29, 46 and 15). 108 and 110, the ODE solvers, are for part 136. Held: nothing is submitted until the project is finished and tested |
| [scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch](scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch) | [154](../findings/154-scirs2-special-hyp2f1.md) (`hyp2f1`), [266](../findings/266-scirs2-special-faddeeva_complex.md) (`faddeeva_complex`, and `voigt_profile` through it), [148](../findings/148-scirs2-special-fresnel.md) (`fresnel`, `fresnels`, `fresnelc`), [265](../findings/265-scirs2-special-lambert_w.md) (`lambert_w`, `lambert_w_real`), [158](../findings/158-scirs2-special-k0.md) (`k0`), [267](../findings/267-scirs2-special-loggamma_complex.md) (`loggamma_complex`), [161](../findings/161-scirs2-special-beta-overflow.md) (`beta`, `betaln`), [155](../findings/155-scirs2-special-expit.md) (`expit`), [156](../findings/156-scirs2-special-logit.md) (`logit`), [157](../findings/157-scirs2-special-inv-boxcox.md) (`inv_boxcox`), [238](../findings/238-scirs2-special-boxcox.md) (`boxcox`), [159](../findings/159-scirs2-special-logsumexp.md) (`logsumexp`), [160](../findings/160-scirs2-special-ellipk.md) (`ellipk`) | scirs2-special 0.6.6 (crates.io source) | Milestone 14, part 131. Clears all 6,362 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [scirs2-core/0001-Fix-the-gamma-quantiles-of-subnormal-probabilities-a.patch](scirs2-core/0001-Fix-the-gamma-quantiles-of-subnormal-probabilities-a.patch) | [202](../findings/202-scirs2-special-gammainccinv-subnormal.md) (`gammainccinv`, `gammaincinv`, `chi2_isf`, `chi2_ppf`, and scirs2-special's functions of these names), [168](../findings/168-scirs2-stats-gamma-pdf-subnormal.md) (a panic in `gammainc`, `gammaincc`, `chi2_cdf`, `chi2_sf` and `standard_density`) | scirs2-core 0.6.6 (crates.io source) | Milestone 14, part 131. Clears the 27 points of 202 in scirs2-special, and the rest of 168. Held: nothing is submitted until the project is finished and tested |
| [scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch](scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch) | [231](../findings/231-scirs2-interpolate-interp1d-extrapolation.md) (B-splines, `interp1d_scipy_with` and `make_interp_nd` outside the data), [111](../findings/111-scirs2-interpolate-pchip-extrapolation.md) (`PchipInterpolator` and `make_interp_nd` outside the data), [232](../findings/232-scirs2-interpolate-lsq-weights.md) (`make_lsq_bspline`), [130](../findings/130-scirs2-interpolate-clough-tocher-offset.md) and [235](../findings/235-scirs2-interpolate-clough-tocher-size.md) (Clough-Tocher), [243](../findings/243-scirs2-interpolate-rect-spline-huge-values.md) and [244](../findings/244-scirs2-interpolate-rect-spline-derivatives.md) (`RectBivariateSpline`), [245](../findings/245-scirs2-interpolate-nearest-huge-distances.md) (`make_nearest_neighbor_interpolator`, `griddata`) | scirs2-interpolate 0.6.6 (crates.io source) | Milestone 14, part 131. Clears all 57 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch](anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch) | [088](../findings/088-anofox-statistics-correlation-p-value.md), [169](../findings/169-anofox-statistics-pearson-scale.md), [170](../findings/170-anofox-statistics-correlation-constant.md) and [335](../findings/335-anofox-statistics-correlation-interval.md) (`pearson`, `spearman`), [100](../findings/100-anofox-statistics-kendall-p-value.md) (`kendall`), [120](../findings/120-anofox-statistics-chisq-yates.md) and [186](../findings/186-anofox-statistics-chisq-near-independence.md) (`chisq_test`), [105](../findings/105-anofox-statistics-t-test.md), [183](../findings/183-anofox-statistics-t-test-size.md), [185](../findings/185-anofox-statistics-t-test-offset.md) and [334](../findings/334-anofox-statistics-t-test-one-sample.md) (the t-tests), [119](../findings/119-anofox-statistics-wilcoxon.md) (`wilcoxon_signed_rank`, `mann_whitney_u`), [184](../findings/184-anofox-statistics-undefined-tests.md) (undefined tests), [122](../findings/122-anofox-statistics-tukey-distribution.md) and [204](../findings/204-anofox-statistics-tukey-one-df.md) (`ptukey`, `qtukey`) | anofox-statistics 0.10.1 (crates.io source) | Milestone 14, part 132. Clears all 1,839 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch](cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch) | [086](../findings/086-cdflib-fisher-snedecor-inverse-ccdf.md) (`FisherSnedecor::inverse_ccdf`), [196](../findings/196-cdflib-chi-squared-inverse-ccdf.md) (`ChiSquared::inverse_ccdf`), [197](../findings/197-cdflib-beta-inverse-ccdf.md) (`Beta::inverse_ccdf`), [198](../findings/198-cdflib-binomial-inverse-ccdf.md) (`Binomial::inverse_ccdf`), [199](../findings/199-cdflib-gamma-inverse-ccdf.md) (`Gamma::inverse_ccdf`), [213](../findings/213-cdflib-students-t-inverse-ccdf.md) (`StudentsT::inverse_ccdf`), [218](../findings/218-cdflib-normal-inverse-ccdf.md) (`Normal::inverse_ccdf`), [336](../findings/336-cdflib-inverse-cdf.md) (`inverse_cdf` of six of these), [214](../findings/214-cdflib-log-densities.md) (the densities), [215](../findings/215-cdflib-students-t-cdf-overflow.md), [216](../findings/216-cdflib-cdf-large-parameters.md) and [217](../findings/217-cdflib-cdf-zero.md) (`cdf` and `ccdf`) | cdflib 0.4.4 (crates.io source) | Milestone 14, part 132. Clears all 6,246 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [special/0001-Fix-the-incomplete-beta-and-gamma-functions-polygamm.patch](special/0001-Fix-the-incomplete-beta-and-gamma-functions-polygamm.patch) | [014](../findings/014-special-inc-beta.md) (`inc_beta`), [015](../findings/015-special-inv-inc-beta.md) (`inv_inc_beta`), [016](../findings/016-special-inc-gamma.md) (`inc_gamma`), [017](../findings/017-special-digamma.md) (`digamma`), [018](../findings/018-special-trigamma.md) (`trigamma`), [264](../findings/264-special-lambert_w0.md) (`lambert_w0`, `lambert_wm1`), [340](../findings/340-special-ln_beta.md) (`ln_beta`) | special 0.14.2 (crates.io source) | Milestone 14, part 133. Clears all 1,226 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [linregress/0001-Fit-in-twice-the-working-precision-at-every-size-and.patch](linregress/0001-Fit-in-twice-the-working-precision-at-every-size-and.patch) | [101](../findings/101-linregress-p-values.md), [175](../findings/175-linregress-extreme-size.md) and [176](../findings/176-linregress-constant-x.md) (`FormulaRegressionBuilder::fit`, `fit_low_level_regression_model` and the other fits) | linregress 0.5.4 (crates.io source) | Milestone 14, part 134. Clears all 22 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [ndarray-stats/0001-Fix-the-skewness-kurtosis-and-geometric-mean-of-ndar.patch](ndarray-stats/0001-Fix-the-skewness-kurtosis-and-geometric-mean-of-ndar.patch) | [180](../findings/180-ndarray-stats-skewness-correction.md) and [181](../findings/181-ndarray-stats-skewness-extreme-size.md) (`skewness`, `kurtosis`, `central_moment`, `central_moments`), [182](../findings/182-ndarray-stats-geometric-mean.md) (`geometric_mean`) | ndarray-stats 0.7.0 (crates.io source) | Milestone 14, part 134. Clears all 101 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [ndarray-interp/0001-Fix-the-not-a-knot-end-and-steps-of-any-size-in-Cubi.patch](ndarray-interp/0001-Fix-the-not-a-knot-end-and-steps-of-any-size-in-Cubi.patch) | [096](../findings/096-ndarray-interp-cubic-spline-not-a-knot.md) and [230](../findings/230-ndarray-interp-cubic-spline-size.md) (`CubicSpline`) | ndarray-interp 0.6.0 (crates.io source) | Milestone 14, part 134. Clears all 54 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [lsap/0001-Accept-infinite-costs-and-keep-small-costs-beside-la.patch](lsap/0001-Accept-infinite-costs-and-keep-small-costs-beside-la.patch) | [104](../findings/104-lsap-infinite-cost.md) and [236](../findings/236-lsap-path-lengths.md) (`solve`, `get_assigned_cost`) | lsap 1.0.2 (crates.io source) | Milestone 14, part 134. Clears all 18 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [u-numflow/0001-Fix-skewness-kurtosis-and-the-Box-Cox-transform-for-.patch](u-numflow/0001-Fix-skewness-kurtosis-and-the-Box-Cox-transform-for-.patch) | [237](../findings/237-u-numflow-skewness-kurtosis.md) (`skewness_moment`, `kurtosis_moment`, `skewness`, `kurtosis`), [143](../findings/143-u-numflow-box-cox-small-lambda.md) (`box_cox`), [341](../findings/341-u-numflow-inverse-box-cox.md) (`inverse_box_cox`) | u-numflow 0.17.0 (crates.io source) | Milestone 14, part 134. Clears all 300 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [quadrature/0001-Integrate-peaks-jumps-kinks-waves-and-strong-singula.patch](quadrature/0001-Integrate-peaks-jumps-kinks-waves-and-strong-singula.patch) | [090](../findings/090-quadrature-integrate.md) (`integrate`) | quadrature 0.1.2 (crates.io source) | Milestone 14, part 134. Clears all 20 points of this finding. Held: nothing is submitted until the project is finished and tested |
| [numeris/0001-Fix-adaptive_simpson-for-waves-jumps-and-infinite-en.patch](numeris/0001-Fix-adaptive_simpson-for-waves-jumps-and-infinite-en.patch) | [224](../findings/224-numeris-adaptive-simpson.md) (`quad::adaptive_simpson`), [228](../findings/228-numeris-trapezoid-simpson-summation.md) (`quad::trapezoid`, `simpson`) | numeris 0.7.1 (crates.io source) | Milestone 14, part 134. Clears all 30 points of these findings. Held: nothing is submitted until the project is finished and tested |
| [gauss-quad/0001-Keep-the-rounding-errors-of-long-sums-in-Trapezoid-S.patch](gauss-quad/0001-Keep-the-rounding-errors-of-long-sums-in-Trapezoid-S.patch) | [107](../findings/107-gauss-quad-simpson-summation.md) (`Trapezoid`, `Simpson`, `Midpoint`) | gauss-quad 0.3.2 (crates.io source) | Milestone 14, part 134. Clears all 15 points of this finding. Held: nothing is submitted until the project is finished and tested |
| [quad-rs/0001-See-jumps-and-kinks-wherever-they-are.patch](quad-rs/0001-See-jumps-and-kinks-wherever-they-are.patch) | [242](../findings/242-quad-rs-kinks.md) (`integrate_interval` and the other adaptive integrals) | quad-rs 0.7.0 (crates.io source) | Milestone 14, part 134. Clears the 1 point of this finding. Held: nothing is submitted until the project is finished and tested |

## Notes for submission (puruspe)

- Upstream CI runs `cargo fmt --check` and `cargo clippy -- -D warnings`. Both
  already fail on upstream `main` with Rust 1.97 (`src/beta.rs` formatting and
  `clippy::unnecessary_min_or_max` in `src/bessel.rs`), independently of this
  patch; the patch's own lines are formatted.
- The commit author is a placeholder (`Claude <noreply@anthropic.com>`); the
  owner would normally submit under their own name (`git am` then
  `git commit --amend --reset-author`).
- **The second patch** (part 133) goes on top of the first, whose `gammq`, `rgamma_scaled` and `sum_and_error` it uses. It can be offered later or as further
  commits of the same pull request.
- It changes two assertions of puruspe's own tests: `lambert_w0` and `lambert_wm1` at the double -0.36787944117144233 expected -1. That double is 1.2e-17 below -1/e,
  where no real W exists, so the answer is NaN, as for every other x below -1/e. It adds 11 tests and changes the lines on the Lambert W functions in `README.md`.
- **The Lambert W functions are the lambert_w crate's,** which has other authors. The fix is a module of puruspe in front of that crate, so that puruspe does not wait for it. puruspe
  may prefer a fix there; the series next to -1/e and 0 would fit into it unchanged. 2.0.5, its newest release, has the same faults (finding 264).
- **What users notice:** right values where there was an infinity, NaN, 0, a panic or another number; other last digits elsewhere. `inverfc(0.0)`, `inverfc(2.0)`, `inverf(1.0)` and `inverf(-1.0)` are infinite instead of 100 and -100. `sp_lambert_w0` and
  `sp_lambert_wm1` have every digit, not 7. `lambert_w0` and `lambert_wm1` give NaN at -0.36787944117144233, also through code that uses this double for -1/e. No signature changes, and no new dependency.
- **What it costs,** in ns a call: `beta` 169 instead of 62, `In` 440 instead of 230 for small orders and x from 2 on, `Inu_Knu` 390 instead of 300 (1,450 instead of 905 for the order 100), `Jnu_Ynu` 360 instead of 300 below x = 25, `lambert_w0` 11 instead of 9 and `sp_lambert_w0`
  11 instead of 6, `faddeeva` 51 instead of 46 on the real axis. Faster: `Jnu_Ynu` from x = 25 on (140 instead of 5,200 up to 1,000), `Jn` and `In` below 2 (58 and 54 instead of 116 and 230), `erf` below 1/2 (8 instead of 64), `inverf` and `inverfc` (156 instead of 250), `dawson` below 1/2 and from 7 on. `Kn`, `erfc` and the
  rest as before.
- **Not changed:** the orders above 1e7 of `besseljy` with x more than 9,800 above them still panic; `J_0`, `J_1`, `Y_0` and `Y_1` lose digits next to their zeros from about x = 1e5 on, within the tolerance that the argument's own rounding asks for; derivatives
  from `besseljy` and `besselik` that are subnormal numbers can be off in the tenth digit.

## Notes for submission (statrs)

- The patch is against the statrs 0.19.1 crates.io source, not a git clone:
  check that it applies to the upstream tag before offering it. statrs may
  prefer it split; the parts are separate patches in git history (1 to 6 at `07120f4`, 1 to 7 as one, 8 and 9 at `508c000`,
  10 at `3b1e4ba`, 1 to 10 as one at `4156c74`, 1 to 12 at `6a18d03`, 1 to 15 at `9d75b3e`), and the commit message has one section per part.
- Part 1 corrects four expected values in statrs's own tests that matched
  the old errors (three `LogNormal` sf values, one Mann-Whitney exact
  p-value); the commit message says why.
- Part 2 corrects one `Poisson` sf expected value (1.2e-15 off), turns four
  tests that expected an error at x = +inf into tests of the limits, and
  raises five `gamma_li` and `gamma_ui` tolerances at a = 2.5 and 5.5 that
  were below the error of statrs's own `gamma` there (2.8e-15 and 4.1e-15
  relative); the commit message says why.
- Part 5 replaces `test_integer_bisection` with `test_integral_search`,
  because the crate-private function it tested is replaced, and removes
  `prec::convergence`, which only the old gamma solver used.
- Part 7 replaces six exact expected values in the `Binomial` `test_pmf`
  and `test_ln_pmf` (n = 1, 3 and 10, p = 0.3, k = 0), which were the old
  code's rounding of (1 - p)^n, with the true values asserted to the
  relative tolerance of the other tests; the commit message says why.
- Part 3 corrects one `Binomial` sf expected value (n = 10, p = 0.3,
  k = 0: 0.9717524751000001, 1 ulp off, with a tolerance below an ulp) to
  0.9717524751, the true value at the double nearest 0.3 rounded; the commit
  message says why. It makes four private helpers of `function::gamma`
  `pub(crate)` for the prefactor.
- Parts 4 and 6 add tests and change none. statrs's own suite passes
  (814 tests in the library).
- Part 8 changes no existing test and adds three (817 in the library). What users notice: other (right) values of `beta`, `ln_beta` and
  `binomial`, and of what is made from them (`beta_inc`, the F density, the hypergeometric pmf, the Kolmogorov-Smirnov p-values);
  0 and -inf instead of NaN for `beta` and `ln_beta` with an infinite argument; and `binomial` gives +inf for some large n where it gave a wrong finite number. A call of `beta` takes 126 ns
  instead of 64, `ln_beta` 81 instead of 56, and `binomial` 10 instead of 20 at n = 20 and about 90 instead of 20 to 55 from n = 170 on. `logistic`, `logit` and `ln_gamma` take the same time to within 1 ns.
- Part 9 changes no existing test and adds three (820 in the library). What users notice: other (right) values of `pdf` and `ln_pdf` for `Gamma`, `ChiSquared`, `Erlang`, `StudentsT` and `Beta`, in the last digits for ordinary
  parameters and altogether for large ones and far out; numbers where there were infinities, zeros and NaN; Student's t with 1e8 degrees of freedom or more is no longer replaced by the normal density. A call takes about
  1.7 to 3 times as long: `Gamma` 74 ns instead of 42, `ChiSquared` 96 instead of 59, `StudentsT` 143 instead of 46, `Beta` 164 instead of 75 (`ln_pdf` about as long as `pdf`, where it took 20 to 57).
- Part 10 changes no existing test and adds seven (827 in the library). What users of `MultivariateNormal` notice: numbers where `ln_pdf` was infinite and `pdf` 0 or infinite (many variables, small or large variances), right digits for three strongly
  correlated variables, and other last digits elsewhere. `pdf` and `ln_pdf` take 26 to 33 ns for 2 variables instead of about 50, 105 to 117 instead of 82 for 10, and 1.6 us instead of 2.3 for 100; making the distribution takes 50 ns more for 2 or 3 variables and less from 10 on.
- Part 11 changes four expected values and removes one test of statrs's own: in `Weibull`'s `test_sf` two values for a scale of 0.1 were e^-10 and e^-100, which hold for one tenth and not for the double next to it; in `Cauchy`'s `test_sf`
  two were the old code's results in the upper tail (1.4e-15 and 6e-16 off); and `test_newton_raphson_quantile` goes with the crate-private function it tested. The library has 851 tests now, 24 more than before.
- What users of the distributions of part 11 notice: right probabilities and quantiles far out, next to an end and for large or small parameters, and other last digits elsewhere. `Laplace::inverse_cdf` gives -inf and +inf at p = 0 and 1 instead of a panic. The default `inverse_cdf`, which a user's
  own distribution takes, panics for a p outside [0, 1], where it gave a number or never returned, and `try_inverse_cdf` gives an error there; code that caught this itself still works. It finds quantiles of any size and calls the user's `cdf` 56 to 91 times (in 28 trials) instead of 49 to 101.
- Part 11 costs a few nanoseconds a call: `Exp::cdf` 5 instead of 4, `Weibull` 22 to 31 instead of 17 to 25, `Pareto` 15 to 18 instead of 12 to 13, `Gumbel` 11 to 19 instead of 9 to 12, `Laplace` 6 to 11 instead of 5 to 6, `Cauchy` 8 instead of 6 to 7, `Levy::cdf` 24 and `sf` 17 instead of 10, `Triangular` 3 and its
  quantile 9 instead of 1 and 3, `Uniform::inverse_cdf` 4 instead of 2. The quantiles that search: `InverseGamma` 1.76 us instead of 1.45, `Chi` 1.50 instead of 1.37, the default about 1.0 instead of 0.73.
- Part 12 changes the documentation examples of `Dirichlet` and `MultivariateStudent`, which compared with the old results to the last digit (7e-15 and 3e-15 off), and no test. It adds nine tests (860 in the library).
- What users of part 12's functions notice: numbers where `pdf` and `ln_pdf` of `InverseGamma`, `Chi`, `FisherSnedecor` and `MultivariateStudent` were infinite, 0 or NaN, right digits for large parameters (`Dirichlet` too), and other last digits elsewhere; `MultivariateStudent::variance` with infinite degrees of freedom is the scale
  matrix instead of NaN; `harmonic_mean` is right for long data and tiny values. What it costs: `Exp::pdf` 8 ns a call instead of 6, `InverseGamma` 67 to 89 instead of 45 to 53, `Chi` 52 to 77 instead of 22 to 39 (10 instead of 20 for one degree of freedom), `FisherSnedecor` 118 to 195 instead of 83 to 93, `Dirichlet` 286 instead of 71 for 3
  variables and 798 instead of 202 for 10, `MultivariateStudent` 32 instead of 35 for 2 variables, 105 instead of 70 for 10 and 1.26 us instead of 6.9 for 100, `harmonic_mean` 3.1 ns a value instead of 1.0.
- Part 13 changes these tests of statrs's own: `NegativeBinomial`'s `test_pmf` and `test_ln_pmf` expected NaN for no failures where every trial succeeds (the probability is 1); `Categorical`'s `test_inverse_cdf_input_low` and `_high` expected a panic at 0 and 1 and ask
  for -0.1 and 1.1 now; `Hypergeometric`'s `test_ln_pmf` compared ln(1/2) exactly and allows 2e-16. It adds 18 tests (878 in the library) and one documentation example (194).
- What users of the discrete distributions notice (part 13): right probabilities for large counts, small p and weights of all sizes, where digits were lost or the answer was 0, 1, NaN, infinite or a panic, and other last digits elsewhere. `Categorical::inverse_cdf` accepts 0 and 1. `Empirical::inverse_cdf` and `Empirical`'s random draws are data points, and a p outside [0, 1]
  panics there. `Categorical::new` and `Multinomial::new` refuse an infinite weight. `NegativeBinomial::pmf(0)` is 1 instead of NaN for p = 1. New: `DiscreteCDF::try_inverse_cdf` and `InverseCdfError::QuantileOutOfRange`; the enum is non-exhaustive, so a `match` on it has a fallback arm already. `inverse_cdf(1.0)` is still `u64::MAX` for `Poisson`, `Geometric` and `NegativeBinomial`.
  Two quantiles of `Hypergeometric` at p = 5e-324, the smallest double, are one count too small where they were right.
- What part 13 costs: `Poisson::pmf` 36 to 55 ns a call instead of 15 to 32 and `ln_pmf` 43 to 50 instead of 11 to 25; `Geometric::pmf` 17 to 41 instead of 3 to 16 and `ln_pmf` 11 instead of 1.3; `NegativeBinomial` 129 to 241 instead of 62 to 72; `Hypergeometric::pmf` 58 to 256 instead of 54 to 335 and `ln_pmf` 221 to 242 instead of 50 to 169;
  `Multinomial` 142 instead of 38 for 2 categories and 568 instead of 144 for 10; `Categorical::new` 98 instead of 38 for 4 weights. What gets faster: the cdf and sf of `Hypergeometric` 78 ns to 7 us instead of 208 ns to 5.8 ms, and `Empirical::inverse_cdf` 10 ns instead of 245 for 4 values and 1.4 us instead of 20 for 1,000. `DiscreteUniform` and the quantile of `Categorical` take the same time.
- Part 14 changes two of statrs's own tests: `Chi`'s `test_pdf` and `test_ln_pdf` expected 0 and minus infinity at x = 0 for one degree of freedom, where the density is sqrt(2/pi) = 0.798 (finding 289; the owner decided on 2026-12-26 that the formula's value counts). If upstream sees that 0 as a choice, the lines at 0 in `chi.rs` and `fisher_snedecor.rs` can be left out alone.
  It adds 2 tests (880 in the library) and lines to three others.
- What users notice (part 14): `ln_binomial` and `multinomial` are right for large counts; counts that add up to 2^64 or more are refused (`None`) instead of a panic or a wrong sum; at x = 0 `Chi::pdf` with one degree of freedom is 0.798, and `FisherSnedecor::pdf` infinite for fewer than two degrees of freedom in the numerator and 1 for two, instead of 0. A sum of
  log-likelihoods over data with an exact 0 can therefore be plus infinity where it was minus infinity, as with `Gamma`.
- What part 14 costs: `ln_binomial` 14 to 243 ns a call instead of 26 to 92 (145 instead of 26 at (170, 85)), `multinomial` 7 to 331 instead of 43 to 131 (faster for small results, slower for large ones). The two densities take the same time.
- What users of `ranks` notice (part 15): infinities of the same sign share their rank with `Average`, `Min` and `Max`, and a sample with a NaN gives NaN for every rank instead of a panic. Finite samples keep their ranks, and the time is the same. It adds one test (881 in the library) and changes none.
- Part 16 changes these tests of statrs's own: the symmetric samples of `skewtest` expected SciPy's z = 1.0108 and expect 0; the test of the published K(10, 0.274) asks the new function for 1 minus it, and two tests of the exact two-sample p-value pass the distance as a whole number; `ln_gamma(1.000001e-2)`,
  `ln_gamma(1.001e7)` and `ln_factorial(1 << 15)` were compared exactly and allow a relative 4e-16 (one ulp). It adds 12 tests (892 in the library, 893 with the feature `kde`) and two documentation examples (196).
- What users of `gamma` and `ln_gamma` notice (part 16): NaN from `gamma` at the negative integers and an infinity from `ln_gamma` at every pole, where there were finite numbers; finite values of `gamma` up to 171.62; right digits next to 1 and 2; and other last digits elsewhere, also in the quantiles of `Gamma`, `ChiSquared`, `Erlang`, `InverseGamma` and `Chi`, which start from `ln_gamma`.
- What users of the tests notice (part 16): right statistics and p-values, small ones above all, where `1 - cdf` left noise, 0 or a negative number. A symmetric sample has a skewness statistic of 0 and a two-sided p-value of 1, where statrs and SciPy give 1.01 and 0.31. `ks_twosample` returns for equal samples. `KSOneSampleAlternativeMethod::TwoSidedExact` no longer needs the feature `nalgebra`. `fishers_exact`
  gives an error where the four counts add up to 2^64 or more, instead of a panic or a wrong answer. New: `ContinuousCDF::ln_cdf` and `ln_sf`, provided methods, so a user's own distribution still compiles; a type that has methods of these names of its own keeps them. For distributions other than `Exp` and `Normal` the Anderson-Darling statistic is still infinite where a tail is below the smallest double.
- What users of `kde_pdf` and `knn_pdf` notice (part 16): the bandwidth is a distance, as documented, so every density with a bandwidth other than 1 can change. Code that passed the square of its radius to work around the fault has to pass the radius.
- What part 16 costs: `gamma` 36 to 46 ns a call instead of 24 to 34 (80 instead of 26 for a negative argument), `ln_gamma` 13 to 38 instead of 15 to 24 (about 100 instead of 23 for a negative one), `f_oneway` 3.9 us instead of 1.1 for two groups of 100, `skewtest` 3.7 instead of 0.4 for 100 values, `anderson_darling` 4.2 instead of 3.2 (`Exp`) and 10 instead of 4.1 (`Normal`).
  The exact `ks_onesample` takes 2.4 to 2.8 us for 10 values instead of 0.5 to 0.8, 122 to 295 instead of 5 to 134 for 100 and 390 to 710 instead of 26 to 627 for 160, and 7 us instead of 3 ms for a distance of 1/2 or more; the one-sided one 0.8 us instead of 0.2 for 10 values and 97 instead of 154 for 1,000; the exact `ks_twosample` 34 instead of 27 for 100 and 100.
  `fishers_exact` takes 1.4 us instead of 0.9 for a small table and is 3 to 900 times faster for large ones. The densities take the same time.
- Part 17 changes these tests of statrs's own: two `Weibull` densities for a scale of 0.1 expected the values for one tenth and expect those for the double next to it; `Gumbel`'s `ln_pdf(-5)` with scale 0.1 expected minus infinity and expects -5.184705528587072e21; two `Pareto` densities compared exactly with 128/243 and 1/78125000 allow the last digit. It adds 12 tests
  (904 in the library, 909 with every feature).
- What users notice (part 17): right densities for `Weibull` and `Pareto` with large shapes, where there was 0, NaN or infinity; finite `ln_pdf` far out for `Gumbel`, `Laplace` and `Cauchy`, where there was minus infinity, so a sum of logarithms over data with an outlier stays finite; 0 instead of NaN for `Gumbel::pdf` at minus infinity; a density for `Triangular` at a mode that is the minimum;
  modes and moments without an overflow; and answers for `NegativeBinomial` with r = 0. Elsewhere the last digits can differ. No signature changes.
- What part 17 costs, in ns a call: `pdf` of `Weibull` 42 instead of 23, `Pareto` 37 (14), `Gumbel` 40 (14), `Laplace` 19 (6), `Levy` 31 (18), `Triangular` 6 (1.4), `Uniform` 1.0 (0.7), `Cauchy` as before; `ln_pdf` of `Weibull` 52 (19), `Pareto` 47 (5), `Gumbel` 51 (21), `Laplace` 26 (14), `Levy` 39 (5), `Triangular` 15 (6), `Cauchy` 8 (7), `Uniform` 1.5 (1.0);
  `Dirichlet::variance` 66 (38) for 3 parameters and the same for 50; the modes and moments up to 12 (1.3).
- What users of `OnlineMoments::<3>::skewness` notice: right values for data of any size and position, and `Some(NaN)` instead of `Some(0.0)` when all observations are equal, so code that relied on the 0 has to look for NaN. Each observation takes 32 ns
  instead of 7, and the accumulator is larger (12 numbers instead of 4), also for order 2, whose time does not change. The struct has a new private field, which breaks no caller: it had one before.
- What users of `StudentsT` notice: a finite `variance` and `std_dev` for large scales; `std_dev` can be finite where `variance` is infinite. `geometric_mean` differs in the last digits, and from the 10th digit on for a million values. Both take the same time to within 0.5 ns.
- The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as
  for puruspe.

## Notes for submission (sci-rs)

- The patch is against the sci-rs 0.4.1 crates.io source, not a git clone. In
  the upstream repository the crate is in a subdirectory (its readme is
  `../README.md`), so `git am` needs `--directory=<that directory>`.
- One upstream test changes: `can_resample_like_scipy` was marked
  `#[should_panic]` ("Fails due to slight algorithmic differences"), that is,
  finding 145. It is an ordinary test now, with five cases, and its expected
  values have full precision: they had 8 decimals, which fails its own limit of
  1e-10 even for the right answer. No other expected value changes.
- What users notice: b and a from lowpass, highpass and analog bandpass
  designs get shorter (N + 1 instead of 2N + 1, for the analog bandpass b), so
  code that relies on the old length has to change; `resample` gives other
  (right) values for most lengths; `companion_dyn` panics where it wrote out of
  bounds. Everything that was right in these functions gives the same bits. New:
  `try_sosfiltfilt_dyn` and its error type `SignalTooShort`; no existing
  signature changes.
- What users of the statistics notice: for constant data `zscore` and `autocorr`
  give NaN, where they often gave 1 or -1 and a number, and `variance` and
  `stdev` give exactly 0, so code that relied on a tiny spread to divide by has to
  look for NaN. Scores of data far from 0, long, very large or very small
  change to the right ones; ordinary data change in the last digits at most.
  `zscore`, `stdev`, `variance` and `autocorr` take about 10 ns more per value,
  4 to 8 times as long as before, and `mean` 2 ns more, because they go through the
  iterator 5 or 6 times and add with a compensated sum. `mean` still overflows where the plain sum does.
- What users of `autocorr_fast32` notice: larger values (or of the other sign) at three lags in four, now the full sums; code that made up for the
  missing products must stop doing so. `rmssd` gives a number where it gave 0 or infinity for values below about 1e-162 or above
  1e154, and takes about 2 ns more per value. `median` gives a number where the sum of the two middle values overflowed.
- The release's own tests do not compile with the feature `std` alone (a test
  in `convolve.rs` calls the `plot` module), and the crate does not build
  without `alloc`; both as before the patch. The patched suite runs with
  `--features plot`: 69 unit tests (53 before).
- The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as
  for puruspe.

## Notes for submission (scirs2-signal)

- The patch is against the scirs2-signal 0.6.6 crates.io source, not a git
  clone. In the upstream repository the crate is in `scirs2-signal/`, so `git am`
  needs `--directory=scirs2-signal`.
- One upstream test becomes stricter: `test_root_music_single_source` took either sign of the direction and 10 degrees, and wants the
  right sign and 0.5 degrees now. No other expected value changes. The unit tests pass (1,927, of
  them 90 new), and so do the documentation tests of the changed modules (run by
  hand on 2026-12-24, 25 and 28; CI runs the unit tests only, because each of the 418
  documentation tests is linked by itself).
- What users notice: `hilbert`, `envelope` and the instantaneous phase and
  frequency give other (right) values for every length that is not a power of two,
  and so do nine windows and everything that uses them by name (spectra, short-time
  transforms). `get_window("lanczos")` is another window, not a more exact one:
  code that wants the interpolation kernel calls `lanczos(m, 2.0, sym)`.
  `kaiser_bessel_derived` is another window, and an error for odd lengths and for the periodic form (as
  `get_window("kaiser_bessel_derived", n, true)` asks for). `detrend` changes in the last digits above 128 samples.
- What users of `savgol_filter` and `savgol_coeffs` notice: most windows and orders that gave an
  error or a panic work, order 2 gives other (right) values, odd derivatives in the padded
  modes change sign, and `delta` and `pos` count for order 2 too. `parallel_savgol_filter` of
  `filter::parallel` calls it and changes with it. The other `parallel_savgol_filter`, of `parallel_filtering_v2` and exported at
  the top level, gives the same values now: half a window earlier than before, with fitted ends, and an error for a
  signal shorter than the window. Code that shifted the result back itself must stop doing so.
- What users of `resample_poly` and `resample` notice: other (right) values for all upsampling and
  every ratio such as 3/2, for factors above 90 (the default cutoff), and for all downsampling, whose filter is
  down / up times longer: frequencies above the new Nyquist frequency are gone, and strong downsampling takes longer. Code that raised
  `filter_half_length` for this can go back to the default. A `cutoff` of 0 or less is an error now.
- What users of the filter designs notice: `cheby1`, `cheby2` and the Butterworth bandpass and bandstop
  filters are other filters, now the ones that were asked for: their passband has a gain of about 1 (for `cheby1` it was anything from 1.4 to 1e10), and
  the band filters are stable. Code that divides by the gain itself still works. `firwin` changes for every odd length, and
  a highpass filter of even length is an error now. `butter` lowpass and highpass stay as they are. `bessel` has the gain 1 now
  (its was 2.6 to 3,498 times too large), and other poles at orders 3, 7, 8 and from 9.
- What users of `periodogram`, `welch` and `spectrogram` notice: densities 2 n times larger (n is the length of a segment), one bin
  more for even lengths, power at its own frequency for lengths that are not powers of two, and "spectrum" as SciPy
  defines it. Code that corrected the scale itself must stop doing so; thresholds on absolute values need new numbers, also
  for features built on them (`extract_spectral_features`). `stft` has other values for such lengths, the last frequency is
  fs / 2 instead of -fs / 2, and times start at 0. `estimate_frequency_response` works with even segments instead of
  panicking, and its H2 has the right sign of the phase.
- What users of `frequency_response`, `analyze_filter` and `group_delay` notice: other (right) phases for every filter whose
  two lengths differ, all FIR filters among them. Magnitudes stay, except where they were infinite without a reason. `group_delay` has no jumps of
  3.14e6 samples any more, and is not a number exactly where the response is 0 (for most lowpass filters at pi), so code that
  plots it up to there has to skip that value. Right next to such a zero it stays uncertain, as in SciPy (finding 262).
- What users of `tf_to_zpk`, `find_poles_zeros`, `check_filter_stability` and `minimum_phase` notice: as many roots as the
  degree says, in another order, and some filters that were called stable are not. `minimum_phase` keeps the magnitude, so its
  result is larger by the size of the zeros it reflects. Coefficients that are not finite are an error now.
- What users of `wiener_filter`, `wiener_filter_freq`, `iterative_wiener_filter`, `spectral_subtraction` and `psd_wiener_filter`
  notice: other (right) values for every length that is not a power of two. A noise or signal spectrum that was made for the padded length has to
  have n / 2 + 1 bins for the signal's own length n now.
- **The noise is taken out now** (finding 258): of white noise alone the filters leave a third to a half of the power instead of more than 99%, and they weaken weak parts of the signal
  with it. Code that multiplied `noise_power` by the number of samples itself must stop doing so. Without a noise power it is
  estimated from the median of the spectrum, also in `psd_wiener_filter`; for a signal that fills more than half of the frequencies the estimate is too high,
  and it is better to pass the noise power. `prior_snr` works the other way round than before (a cleaner signal is filtered less) and counts only without a
  `noise_power`; negative values are an error. `iterative_wiener_filter` with several iterations keeps strong parts of the signal instead of
  shrinking everything. `spectral_subtraction` without a noise spectrum takes the first 5% of the samples (at most 100) for noise in earnest: a signal that is
  there from the start is partly subtracted. A noise spectrum that is passed in works as before.
- What users of `denoise_enhanced::denoise_wiener_1d` notice: the default estimate comes from high frequencies now, so a slow signal is weakened less; `Constant` takes the variance of a sample.
- What users of `psd_wiener_filter`, `wiener_filter_2d` and `wiener_filter` with signals below about 1e-5 notice: a result, instead of zeros or a local mean.
- What users of `time_frequency::reassigned_spectrogram` notice: other (right) times and frequencies, a time axis half a sample earlier, energy in every bin counted, and an error for an empty window.
- What users of `bispectrum`, `cumulative_bispectrum`, `bicoherence`, `skewness_spectrum` and `detect_phase_coupling` notice: other (right) values. `bicoherence` is between 0 and 1, so thresholds need new
  numbers, and it is 1 everywhere for a signal with one segment, for which `detect_phase_coupling` is an error now. `bispectrum` with a window is larger, since the window counts once.
  Frequencies are right for odd `nfft`, also in `biamplitude`, and too many segments are no panic.
- What users of poles, directions and synchrosqueezed transforms notice (findings 324 to 331): other (right) values. `TransferFunction::is_stable` no longer calls stable systems of
  degree 3 or more unstable, and `pole_zero_analysis` no longer calls 1/s stable. `stabilize_filter` returns a filter as it was given if it is stable, highest power first. `RootMUSIC` has the sign of
  the crate's other estimators, and leaves out roots of 0, which have no angle. `synchrosqueezed_stft` refers its phases to the frame's centre, so that `sum(bins) * fs / (nfft / 2)` is about the signal there (half of the two end bins is too
  much). `synchrosqueezing::cwt_synchrosqueeze` is unchanged and was not checked. `MUSICEstimator` and `ESPRIT` give the same directions as before (200 random matrices, 9 digits).
- What users of `choi_williams` and `cohens_class` notice (finding 332): other (right) values. `choi_williams` keeps tones at their full power and takes cross terms out, and a smaller `sigma` smooths more, not less. `cohens_class`
  passes its kernel the frequency shift in radians per sample, from -pi to pi, and the lag in samples; a kernel written for cycles per sample needs `xi / (2 pi)`. `kernel_wigner_ville` gives `wigner_ville`. `kernel_born_jordan` is sin(xi tau / 2) / (xi tau / 2), for radians, where it was sin(pi xi tau) / (pi xi tau).
  Slower, because they add up all shifts now: `choi_williams` 1.2, 3 and 10 times as long for 64, 256 and 1,000 samples (0.09, 3.3 and 161 ms), `cohens_class` 3, 4 and 8 times (0.3, 7.1 and 235 ms).
- Speed (4,096 samples, release build): `wiener_filter` 0.74 times as long, five iterations 0.17, `psd_wiener_filter` 0.9, `spectral_subtraction` the same, `bispectrum` 0.53, `bicoherence` 0.36, `skewness_spectrum` 0.11, `reassigned_spectrogram` 0.94.
- Speed of the rest (release build, microseconds before and after): `RootMUSIC` with 8 sensors 52,000 and 74 (the old root finder ran to its limit), `TlsESPRIT` and `ESPRIT` 130 and 30, `MUSICEstimator` 188 and 85, `to_zpk` of degree 8 31 and 7, `pole_zero_analysis` 148 and 8,
  `synchrosqueezed_stft` of 4,096 samples 456 and 547, `stft_synchrosqueeze` 318 and 347, `reassignment::reassigned_spectrogram` 704 and 733. Slower, because they now do the work: `parallel_minimum_phase` (as `minimum_phase`: 7 for 9 coefficients, 870 for 64), `stabilize_filter` (0.07 and 8), `batch_generate_windows` (12 and 47 for 1,024 samples).
- What users of `instantaneous_amplitude`, `instantaneous_frequency` and the Wigner-Ville distributions of `time_frequency` notice: other (right)
  values for the same lengths, and `freq_axis` of the distributions runs from 0 to fs / 2: code that halved the frequencies itself must stop doing so.
- What users of the window type `KaiserBesselDerived` in `design_windowed_fir_filter` notice: a symmetric filter for even lengths, and an error for odd ones.
  `get_window_simd_ultra` gives 1 for one sample instead of NaN.
- Part of the cause of 091 is in scirs2-fft: `fft(x, None)` pads to a power of two.
  The patch leaves that crate alone; the maintainers may prefer to change it there,
  since NumPy and SciPy take the input's length.
- The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as
  for puruspe.

## Notes for submission (find_peaks, windowfunctions, butterworth, welch-sde, scirs2-stats)

- Each patch is against the crates.io source, not a git clone. For scirs2-stats `git am` needs
  `--directory=scirs2-stats`, because the upstream repository holds many crates. butterworth's sources
  have Windows line ends, so `git am` needs `--keep-cr`.
- The expected values of seven upstream tests change: `test_chi_square_pdf` of scirs2-stats asked for the density 0 at x = 0 with two degrees of freedom, against its own comment; it is 1/2 (the fourth patch). `test_kde_single_point` and `test_kde_constant_data` asked for a density where the data have no spread; there is none now (the fifth patch). `test_f_pdf` asked for the density 0 at 0 with two degrees of freedom above (it is 1), `test_f_ppf_edge_cases` for a finite quantile of 1, and `test_friedman_samedata` for a statistic of rows of equal values, which is 0 / 0 (the sixth). `test_jarque_bera_extremely_skewed_sample_p_value_near_zero` asked only for a p-value below 1e-9 and now for the value, 2.8e-43 (the seventh). The unit tests pass: find_peaks 17 (8 new),
  windowfunctions 23 (2 new), butterworth 21 (5 new), welch-sde 4 (all new; it had none) and scirs2-stats 2,479
  (2 new, and 2 more that it ignores), 2,488 with the second patch (9 new), 2,513 with the third (25 new), 2,524 with the fourth (11 new), 2,532 with the fifth (9 new, 1 gone with the private function it tested), 2,540 with the sixth (9 new, 1 gone likewise), 2,543 with the seventh (3 new). The documentation tests of find_peaks, windowfunctions and butterworth pass too (run by hand on
  2026-12-25). One of welch-sde's two fails on Rust 1.97 before and after the patch: it draws a chart with a crate that
  aborts there. Of scirs2-stats's 562 the 6 of the changed module
  were run, and pass.
- What users of find_peaks notice: on data with equal neighbours, fewer peaks (steps and plateaus at the ends are gone),
  the middle of an even plateau one index lower, and with a distance and a prominence together fewer peaks. Data without equal
  neighbours give the same as before, unless both limits are set. New: `with_min_threshold` and `with_max_threshold`.
- What users of windowfunctions notice: 1.0 instead of NaN for a symmetric window of length 1, and no panic for length 0. `len` of the
  iterator goes down with every value taken, as `size_hint` does; before the first `next` it is the length of the window, as before.
- What users of butterworth notice: `forward` with a highpass or bandstop filter of even order changes its sign, so code
  that turned it back has to stop. `bidirectional` gives the same values, and an error where it panicked.
- What users of welch-sde notice: every frequency but 0 is lower, by 3% for a transform of 64 and 0.05% for one of 4,096; for some
  signal lengths the density or the power is higher or lower, by the ratio of the two segment counts; and
  `n_segment` can differ from the number that was asked for.
- What users of scirs2-stats notice: twice the value in the last bin of `periodogram`, `welch`, `bartlett` and
  `cross_spectral_density` for odd lengths. Nothing else.
- What users of scirs2-stats notice in the correlations (the second patch): one-sided p-values against the sign of the coefficient are 0.5 to 1
  instead of always 1, tests of three pairs have a p-value, and so have partial correlations with one or two degrees of freedom. `kendalltau` with ties has another p-value, and
  tau-c another value. Data of any size and position give their coefficient where there was an error, 0, NaN or a wrong digit; the
  error "zero variance" is left for constant samples, now also for tau-c. `pearson_r`, `spearman_r`, tau-b and `corrcoef` do not change for ordinary data. The p-values of the
  other regressions, which use Student's t too, move by up to 1e-11, towards the true value.
  **Speed** for 10, 100 and 1,000 pairs, release and patch, in microseconds: `linregress` 0.33 and 0.64, 0.40 and 2.1, 1.8 and 19; `pearsonr` 0.27 and 0.54, 1.5 and 2.3,
  12 and 19; `spearmanr` 0.54 and 0.90, 4.3 and 4.8, 43 and 48; `kendalltau` 0.25 and 0.56, 24 and 7.7, 3,400 and 480;
  `pearson_r` 0.021 and 0.074, 1.5 and 0.31, 12 and 2.9. `StudentT::sf` takes 110 to 145 ns instead of 209 to 720.
- What users of scirs2-stats notice in the tests (the third patch): other p-values from nearly every chi-square, rank and Tukey test, and from t-tests and `one_way_anova` where p is below 1e-5, the values are far from 0 or beyond 1e153 or
  below 1e-157. `chi2_contingency` refuses a table with an empty row or column, as its two sisters do, and corrects the G-test if asked to. `tests::ttest_ind` and `tests::ttest_rel` heed the alternative and the NaN policy, and
  `ttest_rel` with "propagate" gives NaN for a pair with a NaN. Equal constant samples give NaN, Welch's test of different constant ones an infinite t where it gave an error, and the pooled t-test takes a sample of one value. `mann_whitney_u` of equal values without the correction gives
  NaN instead of 1. `tukey_hsd` takes more than six groups and every level. No signature changes.
  **Speed** for samples of 10, 100 and 1,000 values, release and patch, in microseconds: `ttest_ind` 0.78 and 0.97, 3.4 and 2.3, 25 and 17; `ttest_1samp` 0.44 and 0.58, 2.0 and 1.3, 13 and 8.6; `ttest_rel` 1.0 and 1.2, 3.5 and 4.3, 19 and 35; `wilcoxon` 0.19 and 0.38, 1.8 and
  2.2, 22 and 22; `mann_whitney` 0.32 and 0.43, 4.6 and 3.3, 57 and 43; `one_way_anova` 0.24 and 0.70, 2.3 and 2.9, 20 and 24. `chi2_contingency` takes 0.49 instead of 0.25 for 2 x 2 cells and 1.6 instead of 0.3 for 5 x 6. **`tukey_hsd` is much slower,** 0.08 to 0.13
  milliseconds for each pair of groups instead of 0.2 microseconds, because it integrates the distribution where a formula stood that is not that distribution.
- What users of scirs2-stats notice in the distributions (the fourth patch): other quantiles from every `ChiSquare::ppf` and `isf` (18.31 instead of 13.58 for the 5% critical value with 10 degrees of freedom), small quantiles of `Beta` and of every distribution of their own
  that relies on the default `ppf` where there was 4.6e-13 or a similar number, and infinity instead of a number for the default `ppf(1)` unless the distribution gives its `support`. The densities of Student's t, the chi-square and the beta distribution change where a parameter is above about 100, `ChiSquare::pdf(0)` for
  up to two degrees of freedom, and `MultivariateNormal` where the determinant is no double. `BetaBinomial::credible_interval` moves by up to 4e-6, towards the true value. No signature changes; the trait `ContinuousDistribution` gets two provided methods, `upper_tail` and `support`.
  **Speed,** release and patch, in microseconds: `ChiSquare` quantiles 0.06 and 0.8 to 3.6; `Beta::ppf` 7.9 and 2.7 for shapes of 2.5 and 1.5, 44 and 27 for 3,000 and 5,000; `Beta::cdf` 0.20 and 0.41, 1.4 and 7.7; the densities 0.02 to 0.06 and 0.02 to 0.26.
- What users of scirs2-stats notice in the summaries and density estimates (the fifth patch): other quartiles and medians from about every second call of `iqr_simd`, `median_simd` and `mad_simd` (5 instead of 7 for the median of 1 to 9 in a mixed order), other kurtoses for five values, NaN from `skew` for constant data where it was
  0, -1 or 1, and scores from `normalize_inplace` for small data that were refused. `KernelDensityEstimate` gives NaN for a bandwidth of 0 or data without spread, where it took a bandwidth of 1; `KDE2D::new` and `KernelDensityEstimator` give an error there. Densities of `KernelDensityEstimator` in two and more dimensions change by a
  constant factor (2.5 for the Gaussian kernel in the plane), and `kernel_density_estimation` uses the bandwidth it is given, so its results change wherever one was given. No signature changes. **Not changed:** Scott's and Silverman's factors in `KernelDensityEstimator` are not multiplied by the spread of the data; with `KDEConfig::default()` they replace a given bandwidth.
  **Speed,** release and patch, in microseconds for 100 values: `skew` 0.53 and 2.9, `kurtosis` 0.49 and 2.9, `iqr` 2.4 and 1.1, `iqr_simd` 1.0 and 0.8, `normalize_inplace` 0.85 and 2.4, one density of `KernelDensityEstimate` 0.94 and 1.2, of `KernelDensityEstimator` 1.7 and 1.4, `silverman_bandwidth` 1.3 and 2.2.
- The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe.
- What users of scirs2-stats notice in the F distribution and more tests (the sixth patch): `F::ppf` has 16 digits instead of 2 to 9, its density at 0 is infinite, 1 or 0 by the first degrees of freedom, and the quantile of 1 is infinite. `StudentT::ppf` returns for every probability. **Other p-values, often on the other side of 5%,**
  come from `LogRankTest`, `GSquaredTest`, `HausmanTest`, `dagostino_k2`, both `ks_2samp`, and with ties from `friedman` and `friedman_test`. P-values below 1e-16 are no longer 0 in `kruskal_wallis_h`, `friedman_test`, the log-rank tests, the tests of over-identifying restrictions and `neutrality_test`. The p-values of `linear_regression` and `one_way_anova` move by up to 2e-12, towards the true value.
  Friedman's statistic is NaN where no row has two different values. **Speed,** in microseconds, release and patch: `F::pdf` 0.11 and 0.31, `F::cdf` and `sf` 0.35 and 0.76, `F::ppf` 9.7 and 2.3, `StudentT::ppf` 0.97 and 2.2; `friedman_test` of 100 rows 2.9 and 8.6; the other tests 0.6 to 1.1 times.
- What users of scirs2-stats notice in the correlations with another name and with NaN (the seventh patch): `pearson_r_simd` and its ten sisters give the bits of `pearson_r` for data of every size and position. In a matrix, the correlation with a constant column is NaN instead of 0, and `corrcoef_parallel_enhanced` refuses such a column, as `corrcoef` does.
  `corrcoef_parallel_simd` refuses a method it does not have ("kendall"), where it gave a matrix of zeros. A sample with a NaN gives NaN from the rank tests, `iqr`, `quantile_simd` and Silverman's bandwidth, where it gave a number, a panic or an endless loop. **Speed** for 1,000 pairs: the Pearson correlations 0.2 to 0.3 times as long (3.7 microseconds), the matrices 0.3 to 0.9 times,
  the rank correlations and tests 0.7 times, `partial_correlation_simd` 1.2 times. No signature changes in either patch.

## Notes for submission (scirs2-integrate)

- The patch is against the crates.io source, not a git clone: `git am` needs `--directory=scirs2-integrate`, because the upstream
  repository holds many crates. The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe.
- The release's unit tests pass (1,720 with 7 new ones, and 4 that it ignores). One changed: `test_infinite_integral` tested a private function that is gone,
  and calls `tanhsinh` now, with the same expected value.
- What users notice: `nquad` and `cubature` give other values wherever one 7-point rule was not enough, take 529 evaluations or more in two dimensions
  instead of 49, keep to `max_evals`, and report `converged = false` where the accuracy is not met; in four and more dimensions that is so for most functions
  with the default options. `quad` integrates functions that are infinite at an end, with an accuracy of about 1e-8 with the default 500 evaluations, and refuses infinite limits, for which
  it gave NaN with `converged = true`. `quad_vec` converges. `tanhsinh` gives ranges from infinity down the right sign and value, refuses NaN limits, and takes `log` for
  every range. `trapezoid` and `simpson` move by a few units in the last digit. No signature changes.
  **Speed,** release and patch, in microseconds, for e^x and sqrt(x) on [0, 1] and cos(20 x): `quad` 0.65 and 0.31, 1.4 and 3.9, 16 and 1.3; `quad_vec` 0.50 and 0.37, 41 and 4.5, 1.4 and 1.4; `tanhsinh`
  6.1 and 8.4, 5.9 and 7.0, 24 and 17. `nquad` for e^(xy) 0.7 and 13, for sqrt(xy) 0.6 (and wrong) and 1,140. The rules with 1,000 steps 3.7 and 6.8.
- **Not changed, and wrong:** `nsum` leaves out the last term where the steps add up to a little more than the end (0 to 0.3 by 0.1), and gives 0 with `success = true` for a sum from minus to plus infinity; `quad` with
  `use_simpson` reports an error of 1e-8 and `converged = true` whatever comes out.

## Notes for submission (scirs2-special and scirs2-core)

- The patches are against the crates.io source, not a git clone: `git am` needs `--directory=scirs2-special` or `--directory=scirs2-core`, because the upstream
  repository holds many crates. The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe.
- The releases' unit tests pass: 1,185 of scirs2-special with 11 new ones, and 2,094 of scirs2-core with 2 new ones. No expected value changed.
- scirs2-stats works around the same two faults of scirs2-core in its fourth patch. With scirs2-core's patch that part is not needed, but it does no harm.
- What users notice: right values. `hyp2f1` returns an error for z > 1 unless a or b is 0, -1, -2, ..., because it is complex there, and where the terms cancel too far
  (at 64 of 5,417 random cases, each with a parameter of about 30 or more); the release gave a wrong number at both. At z = 1 it no longer refuses polynomials. `lambert_w` takes `tol` for
  a limit on the last step but gives every digit at any `tol` up to 1, and at infinity it has the imaginary part arg z + 2 pi k. No signature changes.
  **Speed,** release and patch, in nanoseconds: `hyp2f1` 270 and 15,000, `faddeeva_complex` 290 and 110, `fresnel` 62 and 80, `lambert_w` 1,200 and 310, `k0` 38 and 39, `loggamma_complex` 147 and 119,
  `expit` 20 and 22, `logit` 15 and 19, `boxcox` 28 and 30, `inv_boxcox` 25 and 28, `logsumexp` 35 and 34, `ellipk` 41 and 44, `beta` and `betaln` the same. A gamma quantile for a probability below 1e-290 takes 1.9 instead of 1.4 microseconds.
- **Not changed, and wrong:** `ellipe` (0.7% off at m = 0.3), `boxcox1p` and `inv_boxcox1p` (the loss of `boxcox` and `inv_boxcox`), `ellipkm1` (infinite below 1.1e-16), `k1`, `k1_prime` and `kv` of whole order from 1 on (up to 1.7e-7 off below 8), `wright_omega`, `wright_omega_real`,
  `mod_fresnel_plus` and `mod_fresnelminus` (few or no right digits), `erfc_complex` and `erfcx_complex` (5 digits at |z| = 4), and `logsumexp` of nothing but NaN (minus infinity).

## Notes for submission (scirs2-interpolate)

- The patch is against the crates.io source, not a git clone: `git am` needs `--directory=scirs2-interpolate`, because the upstream
  repository holds many crates. The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe.
- The release's unit tests pass (1,271 with 10 new ones, and one that it ignores), and so do its 69 files of integration tests. One unit test changed: it compared `BSpline::evaluate` bit by bit with
  de Boor's algorithm on the coefficients themselves, outside the data too, where the fix computes in another way; it does so inside the data now.
- What users notice: outside the data, curves and grids with values far from zero keep their digits. Inside the data every number of the splines and of PCHIP is the same as before, but for least-squares fits with uneven weights.
  Clough-Tocher surfaces move in the last digit, and so do the values of a `RectBivariateSpline` whose data are far from zero. No signature changes; a `BSpline` holds one more array when it was fitted with `ExtrapolateMode::Extrapolate`.
  **Speed,** release and patch: an interpolating spline of 100 points 9.5 and 13 microseconds, a least-squares one 13 and 20, with uneven weights 13 and 82; a point outside a spline 42 and 59 nanoseconds, outside a cubic grid 210 and 270; a Clough-Tocher surface of 200 points
  0.84 and 0.88 milliseconds; a `RectBivariateSpline` of 30 by 30 values 41 and 47 microseconds, its derivative at one point 1.5 and 3.0; the nearest of 200 points 113 and 121 nanoseconds. The rest is the same.
- **Not changed:** derivatives and integrals of splines through values far from zero lose digits outside the data as before; `tol` of Clough-Tocher is an absolute number, as in SciPy, so that values much smaller than 1 need a smaller one.

## Notes for submission (anofox-statistics)

- The patch is against the crates.io source, not a git clone. The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe.
- **Why the distributions are in the patch:** several of the findings come from statrs 0.18.0, whose normal and t tails have 10 to 11 digits and whose chi-squared tail is 1 below 1e-15. The fix of statrs (`fixes/statrs/`) is for 0.19.1 and not submitted, so a newer statrs would not help anofox-statistics today. The patch has
  its own normal and t distributions in `src/utils/dist.rs`, behind statrs's traits, so that the other files change their `use` lines only. If statrs releases its fix, those two can go again; the sums, the corrections, the undefined cases and the studentized range stay.
- The release's unit tests pass (264, 23 of them new), but for the four that compare with files of R's results: the published crate does not hold `R/data`, and they fail without the patch as well. So do 259 integration tests; with the patch the same ones fail and no others. **`ptukey_matches_r` and `qtukey_matches_r` are among them and could not be run:** they allow 1e-10 and 1e-8
  from R's values, which are themselves off by more in places ([finding 122](../findings/122-anofox-statistics-tukey-distribution.md)). Run them in the repository first; where they fail, the limits or the references have to change.
- Two unit tests changed: `test_mann_whitney_all_tied` and the one of issue 13 expected p = 1 where every value is tied. R and SciPy give NaN, and the release's own note says so of R.
- What users notice: NaN in place of a number for tests without an answer (a constant sample, an empty row, every value tied); p-values below 1e-16 and for data far from zero that are right. Every other test of the crate has the new distributions and moves by at most 1e-9. No signature changes.
  **Speed,** release and patch, in microseconds: `pearson` of 10 pairs 0.27 and 0.97, of 1,000 pairs 4.7 and 56; `spearman` of 1,000 pairs 42 and 106; a t-test with an interval 1.6 and 2.1 for 10 values a sample, 6.7 and 29 for 1,000; `chisq_test` 0.25 and 0.33; `ptukey` with 10 degrees of freedom 266 and 265, with 100 46 and 160; `qtukey` of 3 means 1,172 and 1,161, of 10 means 507 and 1,423. `kendall` and the rank tests are as fast as before.
- **Not changed:** `g_test`, `partial_cor`, the analyses of variance, Yuen's test and the equivalence tests keep their own sums, which lose digits far from zero and fail at sizes above 1e154 or below 1e-162 (`docs/status.md`, part 132).

## Notes for submission (cdflib)

- The patch is against the crates.io source, not a git clone. The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe.
- **The author may not want it as it is:** the crate reproduces CDFLIB's Fortran 90 on purpose ("every reference table bit for bit"), and the patch leaves that for the distributions' quantiles and densities. The kernels in `special` (`beta_inc`, `gamma_inc`, `gamma_inc_inv`, `dinvnr`) are unchanged, and so are the tables that test them.
  If the author wants the Fortran results by default, the new module `tails` can stand behind separate functions.
- Every test of the release passes. The ones that compared quantiles with the Fortran tables bit for bit allow the search's own tolerances now (1e-10 absolute, 1e-8 relative), because the tables hold its errors. Where CDFLIB's search loses the bracket the test asks only for an answer, and the trace test of `dzror` skips those rows.
- `dzror` compares the signs of two values where their product underflows to 0, as the one change to the search. It serves the parameter searches (`search_*`) and the inverses of the Poisson, negative binomial and noncentral distributions. Their results are the same bit for bit for probabilities above 1e-150. Below, the release is nearly always wrong, and the patch right within the search's tolerance
  but for answers near 0, noncentral lower tails, and a few beta searches below 1e-200 where `beta_inc` is wrong. This part is in the patch only, not in the fix crate; the tests in the patch cover it.
- What users notice: quantiles with 13 digits instead of 6 to 10, and answers in place of 0, 1 or an error for small ones and for tiny probabilities; tails and densities with their digits for large parameters. No signature changes, and no error is removed.
  **Speed,** release and patch, in microseconds: quantiles of F 1.7 and 2.6, beta 1.4 and 2.5, chi-squared 0.64 and 1.06, gamma 0.24 and 1.07, t 1.3 and 2.9, binomial 2.5 and 5.6, normal 0.1 and 0.2; densities 2.6 to 5 times as long (at most 0.5); tails the same to 1.15 times. For parameters 10,000 times larger: a gamma tail 0.08 and 3.1, beta 0.23 and 6.7, F 0.25 and 6.6,
  binomial 0.18 and 5.5; quantiles of gamma 0.15 and 14.6, beta 4.4 and 29, the binomial 5.1 and 160.
- **Not changed:** `FisherSnedecor::pdf`, `Poisson::pmf` and `NegativeBinomial::pmf`, which lose digits like the densities of finding 214; `Binomial::inverse_cdf`; the tolerances of the searches that stay (`docs/status.md`, part 132).

## Notes for submission (special)

- The patch is against the crates.io source, not a git clone. The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe.
- The methods are in a new private module, `src/internal/`, in double precision; the `f32` versions convert and call them, as most of libm's do. The traits keep their signatures. `inc_beta` and `inv_inc_beta` keep the argument `ln_beta` and ignore it: its rounding error is the main cause of finding 014. Callers can go on passing it.
- The patch changes the module of the `lambert_w` crate's functions from a direct call to series of special's own next to -1/e and 0, so special needs no release of that crate.
- The unit tests and the 27 documentation tests of the release pass with the default features and with all of them, and the crate builds with each pair of features its `Cargo.toml` allows. Two cases of the `inc_gamma` test expected 0 where the result is a subnormal number (2.08e-41 for `f32`, 3.5e-312 for `f64`), and expect that number now. Six tests are new.
- What users notice: an answer where `inv_inc_beta` never returned and `digamma` ended the process; `trigamma` infinite at its poles; NaN from Lambert W at -0.36787944117144233, the double just below -1/e, where it was -1. In optimized builds arguments outside the domains give NaN; debug builds assert as before.
  **Speed,** release and patch, in nanoseconds: `inc_beta` 122 and 400 at (2.5, 3.5), 51 and 630 at (30, 2), 273 and 480 at (0.3, 0.7), 387 and 380 at (100, 100), 12,700 and 1,170 at (1e5, 1e5); `inv_inc_beta` 742 and 1,800 at (2.5, 3.5), 794 and 1,940 at (0.5, 0.5), 1,048 and 1,865 at (100, 100), 8,171 and 4,285 at (1e4, 1e4); `inc_gamma` 90 and 141 at (2.5, 2), 188 and 207 at (100, 100), 1,499 and 206 at (1e5, 1e5); `ln_beta` 51 and 181; `digamma` 21 and 28; `trigamma` 40 and 12; `lambert_w0` 8 and 10.

## Notes for submission (linregress, ndarray-stats, ndarray-interp, lsap, u-numflow)

- The patches are against the crates.io sources, not git clones. The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as for puruspe. No public signature changes in any of the five, and no dependency.
- **linregress:** the unit tests and the 9 documentation tests pass. Three expected values are corrected, because they were rounding errors: two p-values of points on a line, 1.7e-28 and 2.5e-31, are 0; two parameters have the right last digit; and the example of the module documentation is an exact line, with
  parameters -1, 0, 0, standard errors 0 and p-values 0, 1, 1. Upstream's tests name `std::f64::NAN` and other constants that Rust 1.97 reports as deprecated, which are errors here; they are `f64::NAN` now. The private functions `checked_beta_reg` and `ln_gamma` go, and their tests with them. What users notice: an error where a regressor is the same for every observation and there is an intercept, where the release made up a slope; a fit takes
  1.1 to 1.2 times as long for 10 points and 2.2 to 2.6 times for 1,000. Six tests are new.
- **ndarray-stats:** all upstream tests pass unchanged. What users notice: NaN for the skewness and kurtosis of constant data, where the rounding of the mean made 1 or -1. `skewness` takes 1.1 times as long for 10 values and 2.6 times for 1,000, `geometric_mean` up to 1.25 times.
- **ndarray-interp:** all upstream tests pass unchanged; their uneven splines have natural or clamped ends. What users notice: another curve for uneven steps with a not-a-knot end on the right, which is the default. Three tests are new.
- **lsap:** all upstream tests pass unchanged. What users notice: `Infeasible` or an assignment where a matrix with infinity gave `Invalid`. Fractions take 1.7 to 2.1 times as long, whole numbers 1.2 to 1.7 times. The crate is a translation of SciPy's C++ code (BSD-3-Clause); the patch takes nothing more from it.
- **u-numflow:** the 408 unit tests pass unchanged. One test in `tests/`, `the_gamma_holds_its_digits_to_a_shape_of_1e10` in `large_shape_limits.rs`, fails here for the release as well, so the check runs the unit tests only. What users notice: `None` for all constant data; the skewness takes 4.2 times as long, `box_cox` the same time.

## Notes for submission (quadrature, numeris, gauss-quad, quad-rs)

- The patches are against the crates.io sources, not git clones. The commit author is a placeholder, as for puruspe. No public signature changes in any of the four, and no dependency.
- **quadrature:** BSD-2-Clause by its `Cargo.toml`; the release has no licence file. It is a port of John D. Cook's C++ code (BSD). All upstream tests pass unchanged, and six are new. `double_exponential_constants.py` in the release writes the table of nodes; the patch replaces it, because the nodes are now distances from the nearer end and reach further.
  What users notice: more than 385 evaluations where they are needed, and an error estimate that is above the target when the target is not met. The crate has had no release since 2017, so there may be nobody to merge it.
- **numeris:** all upstream tests pass unchanged, and nine are new. What users notice: results where there was `MaxDepthExceeded`, and 2 to 4 times the time for cheap smooth functions.
- **gauss-quad:** all upstream tests pass unchanged. `Midpoint` is in the patch and in no check here, because SciPy has no match for it. Its source files have Windows line endings, which the patch keeps.
- **quad-rs:** three tests in `tests/refinement_evidence.rs` change. They expect `UnresolvedRefinement` for a peak of width 1e-3 that only the midpoint meets; the samples next to the ends see it now and the integral comes out right, so the tests use a width of 1e-7. Its `evaluations_per_segment` is 2 larger, which the evaluation counts in the result show.
  The release ships a `rust-toolchain.toml` that asks for the newest Rust; the check here uses this repository's version instead (`scripts/check_fixes.py`).

## Draft pull request text (puruspe)

For the owner to post if approved; the commit message in the patch carries
the technical detail (each method, its source, and the checks).

> **Fix wrong answers and accuracy loss in `betai`, `ln_gamma`, `gammp`, `gammq`, `invgammp` and `invbetai`**
>
> Checking puruspe 0.4.4 against mpmath (arbitrary precision) turned up
> wrong answers in six functions, plus a general accuracy loss of about
> 1e-10. Examples, with the true values:
>
> - `betai(1e4, 1e4, 0.5)` is 0 (true 0.5); `betai(1e3, 500.0, 0.6)` is
>   1.05 (true 4.8e-8); `betai(1.0, 0.5, 0.9999999999)` is 0.197 (true
>   0.99999).
> - `ln_gamma(-5.25)` is NaN, `ln_gamma(1e-20)` is +inf, `ln_gamma(1.0)`
>   is -5.2e-12 (true 0).
> - `gammp(100.0, 50.0)` is NaN, as for every a >= 100 with
>   0.2a <= x < a; `gammq(1.0, 50.0)` is 0 (true 1.9e-22); `gammq(0.01, 1e-20)` is 1 (true
>   0.365).
> - `invgammp(0.1, 1000.0)` and `invbetai(0.5, 1e4, 1e4)` panic;
>   `invgammp(1e-50, 2.0)` is 1.9e-9 (true 1.4e-25).
>
> The patch keeps the public API and the Numerical Recipes structure where
> it works, and replaces the parts that fail with methods from published
> papers and the DLMF (DiDonato and Morris 1986 and 1992, Temme 1979 and
> 1996; cited in the code). No code is copied from any library.
>
> On 5,289 reference points for these functions (mpmath, 40 to 100
> digits), 0.4.4 is wrong or more than 1e-12 off at 3,321 (2e-13 for
> `ln_gamma` and the inverses); after the patch at none, and the worst
> relative error is 3.0e-13. The same holds for 20,000 random `betai`
> inputs with a and b from 0.01 to 1e5 (worst 3.0e-13) and 1,894 random
> `invbetai` quantiles (worst 2.7e-14). Regression inputs for each fix are
> added to `tests/beta_test.rs` and `tests/gamma_test.rs`; all existing
> tests pass.
>
> Not changed: `cargo fmt --check` and `cargo clippy -- -D warnings`
> already fail on `main` with current Rust (`src/beta.rs` formatting and
> one lint in `src/bessel.rs`); the patch's own lines are formatted and
> lint-free.
>
> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

The second patch, as a pull request of its own after the first:

> **Fix wrong answers in the Bessel functions, `erf`, `dawson`, `beta`, `faddeeva` and the Lambert W functions**
>
> Checking puruspe 0.4.4 against mpmath (arbitrary precision) turned up wrong answers in these functions. Examples, with the true values:
>
> - `Jn(500, 20.0)` is 1.8e90 (true value about 1e-632, so 0); `In(1, -20.0)` is -1.8e-10 (-4.2e7); `Kn(1000, 1000.0)` is 0 (1.3e-233);
>   `Jnu_Ynu(2.5, 1e4)` panics; `Inu_Knu(500.0, 720.0).0` is infinite (1.2e238).
> - `dawson(0.5)` is -1.0 (0.424); `erf(1e-17)` is 0 (1.1e-17); `inverf(1e-20)` is -2.0e-16 (8.9e-21); `inverfc(0.0)` is 100 (infinity).
> - `beta(4.5, 1e15)` is 144 times too large; `faddeeva(1e6, 1e-5).0` is -4.5e-12 (5.6e-18).
> - `lambert_w0(1e-20)` is -1.0e-17 (1e-20); `lambert_w(1, 0.5, -1e-8)` is W_0 and not W_1.
>
> Most of the Bessel faults come from `utils::ldexp`, which returns infinity where a result is too small. The patch corrects it, rescales the recurrences, and uses power
> series for small and Hankel's expansions for large arguments. The other functions get the series and asymptotic expansions of the DLMF where a difference cancelled.
> The Lambert W functions, which are re-exported from the lambert_w crate, get a module of their own in front of it. Each method is cited in the code; no code is copied from any library. No signature changes.
>
> On 11,882 reference points for these functions (mpmath, 50 and 100 digits), 0.4.4 is wrong at 3,805 (226 of them through `ln_gamma`, which the first patch fixes) and the patch at none. The same holds for about 15,000
> random inputs. Two existing assertions change: W at the double -0.36787944117144233, which is below -1/e, is NaN and not -1. Regression inputs for each fix are added; all other tests pass.
>
> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (statrs)

For the owner to post if approved; the commit message in the patch carries
the technical detail (each part, its method and source, the test changes
and the checks). statrs may prefer one pull request per part; the seventeen
sections of the commit message split cleanly, each part on top of the ones before it.

> **Fix wrong answers and accuracy loss in special functions, distributions, hypothesis tests, density estimates and sample moments**
>
> Checking statrs 0.19.1 against mpmath (arbitrary precision) turned up
> wrong answers and accuracy losses in the special functions under the
> distributions, in some densities and in two sample statistics. Examples, with the true values:
>
> - `Beta::new(1e4, 0.1)` cdf at x = 1 - 1e-15 is 1.0 (true 0.9165);
>   `StudentsT` (1 degree of freedom) cdf at -1e300 is 0 (true 3.2e-301).
> - `Beta::new(2.0, 1.0)` `inverse_cdf(1e-300)` panics (true 1e-150), and
>   `inv_beta_reg` loops forever where the density overflows (t with 1e8
>   degrees of freedom); `StudentsT` (1 degree of freedom)
>   `inverse_cdf(1e-20)` is -9.2e7 (true -3.2e19); `Gamma` (shape 1)
>   `inverse_cdf(1e-50)` is 9.3e-10 (true 1e-50).
> - `chisquare` of [492500, 506285] gives a p-value of 0 (true 2.8e-43);
>   the exact Mann-Whitney p-value is the complement of the right one when
>   the first sample is the shorter (0.944 instead of 1/18).
> - `Binomial::new(1e-17, 10^17)` `pmf(0)` is 1 (true 0.368), `ln_pmf(0)`
>   is 0 for every n when p < 1.1e-16, and `pmf` is 3.1e-7 off at n = 1e8.
> - `erfc` is up to 1.0e-10 off for x from 0.5 (its interval constants
>   were Boost's floats written as doubles), and so are the `Normal` and
>   `LogNormal` cdf and sf; the gamma cdf is 1.2e-9 off at shape 1e6.
> - `ln_beta(1e300, 0.5)` is 0 (true -344.8), and `beta(1.5, 1e300)` is 1
>   (true value below the smallest double, so 0).
> - `Gamma::new(150.0, 1.0)` has an infinite `pdf` at its mode (true
>   0.0326); the `StudentsT` density is 0 for |x| above 1.34e154 and that
>   of the normal distribution from 1e8 degrees of freedom on.
> - `MultivariateNormal` has an infinite `ln_pdf` for 100 variables with a
>   standard deviation of 0.01 (true 368.6), and one that is 1% off for 3
>   variables with correlations of 1 - 1e-10.
> - `OnlineSkewness` gives 0 for [0, 1e-110, 1e-109] (true 0.68) and for
>   constant data, where the skewness is undefined.
> - `Exp::new(1.0)` has a cdf of 0 at 1e-20 (true 1e-20); `Cauchy::new(0.0, 1.0)`
>   `inverse_cdf(1e-20)` is -1.6e16 (true -3.2e19); `InverseGamma` quantiles are
>   up to 46% off for shapes from 108 to 170; the default `inverse_cdf` cannot
>   go below about 1e-30 and never returns for p > 1.
> - `FisherSnedecor::new(80.0, 80.0)` has a `pdf` of 0 at x = 1 (true 1.78), and
>   NaN from 100 and 100 degrees of freedom on; `InverseGamma::new(150.0, 1.0)` is
>   infinite at its mode; `MultivariateStudent::ln_pdf` is infinite for 100
>   variables with a variance of 1e-4 (true 486.4).
> - `Hypergeometric::new(1900, 1000, 700)` has a `pmf` of NaN at its mode (true
>   0.038), and a cdf of 638 for a population of 1e18; `Geometric::new(0.5)`
>   has a `pmf` of 1 at 2^32 (true 0); the `Poisson` `pmf` is 3.8% off at a rate
>   of 1e14; `Empirical::inverse_cdf` never returns a data point.
> - `ln_binomial(10^18, 1)` is 0 (true 41.4), and `multinomial` of the counts
>   (10^12, 1) is 1.0018e12 (true 10^12 + 1). `Chi` with one degree of
>   freedom and `FisherSnedecor` with up to two have a `pdf` of 0 at x = 0, where
>   the formulas give 0.798, and infinity or 1.
> - `ranks` gives two infinities of the same sign different ranks, and panics
>   on a NaN.
> - `gamma(-1.0)` is -2.6e16 (a pole), `gamma(171.5)` is infinite (true 9.5e307),
>   and `ln_gamma` has no right digit next to 1 and 2.
> - `skewtest` reports the sample 1, 2, ..., 8 as skewed (z = 1.01, true 0);
>   `fishers_exact` gives a p-value of -2.1e-13 for a table of statrs's own tests
>   (true 9.0e-16); `f_oneway` has an F of 0.80014 for values near 1e5 (true
>   0.80000); `anderson_darling` is infinite for an exponential sample with one
>   value at 38 (true 8.98).
> - `ks_onesample` gives an exact p-value of NaN from 144 values on, and
>   `ks_twosample` never returns for two equal samples.
> - `kde_pdf` and `knn_pdf` with a bandwidth of 4 use the neighbours within 2.
> - `Weibull::new(103.0, 1000.0)` has a `pdf` of 0 at x = 1000 (true 0.0379),
>   `Pareto::new(1000.0, 102.0)` one of 0 at 1000 (true 0.102), and both are NaN
>   for larger shapes; `Gumbel::ln_pdf` is -inf 7 scales below the location (true
>   -1090); `Triangular::new(0.0, 5.0, 0.0)` has a `pdf` of NaN at 0 (true 0.4).
> - `Hypergeometric::new(10^10, 8 10^9, 6 10^9)` has a `mode` of 1110651186
>   (true 4800000000), and `NegativeBinomial` with r = 0 panics in `cdf`.
>
> The patch changes no signature. It adds three methods, `DiscreteCDF::try_inverse_cdf`
> and `ContinuousCDF::ln_cdf` and `ln_sf` (with a default), and one variant to the non-exhaustive `InverseCdfError`. Some results change in kind: the online
> skewness of constant data is NaN instead of 0, `StudentsT::std_dev`
> can be finite where the variance overflows, the default `inverse_cdf`
> and that of `Empirical` panic for a p outside [0, 1], as the other quantiles do (`try_inverse_cdf`
> gives an error), `Categorical::inverse_cdf` accepts 0 and 1, and `Categorical::new` and
> `Multinomial::new` refuse an infinite weight, and `Chi` and `FisherSnedecor` have the
> densities of their formulas at 0, and `ranks` gives NaN for a sample with a NaN,
> `gamma` is NaN at the negative integers, `skewtest` gives 0 for a symmetric sample (SciPy
> gives 1.01), and the bandwidth of the densities is a distance, as documented. Some functions are slower:
> `beta` and `ln_beta` up to 2 times, `ln_binomial` and `multinomial` up to 7 times for large results, the densities and discrete probabilities 1.2
> to 5 times (`Geometric`, which took 1 to 16 ns, up to 8 times), the online skewness 4 to 5 times, the skewness test 9 times, the analysis of variance 4 times, the exact Kolmogorov-Smirnov
> test up to 25 times (0.3 ms for 100 values), and the cdf and quantile of the
> simple distributions by a few nanoseconds. The hypergeometric cdf and sf are
> 1.6 to 850 times faster, and Fisher's test on large tables 3 to 900 times. It replaces the parts that fail with
> methods from published papers and the DLMF (DiDonato and Morris 1986
> and 1992, Temme 1979, 1987 and 1996, Loader 2000; cited in the code)
> and keeps statrs's own code where it works. No code is copied from any
> library.
>
> On the reference datasets for these functions (mpmath, 40 to 100
> digits), 0.19.1 is wrong or out of tolerance (1e-13 to
> 5e-12 depending on the function; 2e-10 for a normal density with
> correlations of 1 - 1e-6) at 17,620 points that pass after the
> patch; 2 hypergeometric quantiles at p = 5e-324 that were right are one
> count too small after it. Random off-grid checks of each part are in the commit message
> (for example 30,000 random beta, t and F quantiles, and 180,000 random
> binomial probabilities, down to 1e-323, all within 2e-13 of mpmath, and
> 255,000 random densities of part 9, 219,000 random inputs of part 11, 440,000
> of part 12, 755,000 of part 13, 80,000 of part 14, 50,000 of part 16 and 37,000 of part 17, with the exceptions named there).
> Regression tests for each fix are added in statrs's own style, and
> statrs's test suite passes; a few expected values that matched the old
> errors are corrected, with the reason in the commit message.
>
> Not changed: `inverse_cdf(1.0)` of `Poisson`, `Geometric` and
> `NegativeBinomial` returns `u64::MAX` where the true quantile is
> infinite, so that no caller breaks; the new `try_inverse_cdf` returns an error
> there. `MultivariateNormal::entropy` still forms the determinant
> that overflows, and `DiscreteUniform::median` still adds its bounds in 64 bits.
>
> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (sci-rs)

For the owner to post if approved; the commit message in the patch carries
the technical detail.

> **Fix `resample`'s middle frequency bin, `lfilter_zi_dyn` for a pure gain and the length of `b`, `a`**
>
> Checking sci-rs 0.4.1 against mpmath (arbitrary precision) and SciPy
> turned up four faults:
>
> - `resample` leaves out the middle frequency bin when the smaller of the
>   two lengths is odd, and half of it when reducing to an even length:
>   `resample(&[1.0], 3)` is [0, 0, 0] (true [1, 1, 1]), and 1 to 9
>   resampled to 5 samples starts with 3.5 (true 3).
> - `lfilter_zi_dyn(&[2.0], &[1.0])` panics in debug builds and writes out of
>   bounds in release builds (a segmentation fault here). A pure gain has no
>   state, so it now returns an empty `Vec`, as SciPy does.
> - `butter_dyn` and `iirfilter_dyn` return `b` and `a` with as many extra
>   trailing zeros as the order for lowpass and highpass filters.
> - `sosfiltfilt_dyn` panics on a signal not longer than its padding, where
>   SciPy raises an error. A new `try_sosfiltfilt_dyn` returns an error there;
>   `sosfiltfilt_dyn` keeps its signature and says in its documentation when
>   it panics.
>
> For the first three, 0.4.1 is wrong at 186 of 313 reference points, and at
> none after the patch; 15,000 random inputs agree for all four, and whatever was right gives the same
> bits. `b` and `a` get shorter, which code relying on the old length will
> notice. `can_resample_like_scipy`, which was marked `should_panic` because
> of the first fault, is an ordinary test now.
>
> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (scirs2-signal)

For the owner to post if approved; the commit message in the patch carries the technical detail.

> **Fix `hilbert` for lengths that are not a power of two, nine windows, `detrend` on long signals, `savgol_filter`, `resample_poly`, filter designs, polynomial roots, spectral estimates, Wiener filters, Wigner-Ville frequencies, reassignment, bicoherence, root-MUSIC, synchrosqueezing and Cohen's class**
>
> Checking scirs2-signal 0.6.6 against mpmath (arbitrary precision) and SciPy
> turned up these faults:
>
> - `hilbert` is wrong for every length that is not a power of two, because
>   `scirs2_fft::fft(x, None)` pads the signal: `hilbert(&[1., 0., 0.])` starts with
>   0.75 (true 1).
> - `get_window` gives other values than SciPy for bartlett and triang (even
>   lengths), parzen, nuttall, cosine, barthann, tukey, kaiser and lanczos:
>   `bartlett(4, true)` contains 4/3, and a short `tukey` window has no taper.
> - `window::kaiser` is 0 at both ends (true 1 / I0(beta)), and `kaiser_bessel_derived(4, 8.6, true)` is
>   [0.69, 0, 0, 0] (true [0.036, 0.999, 0.999, 0.036]).
> - `detrend` loses digits on long signals with a large offset: for 100,000 samples
>   near 1e12 the mean is off by 0.34.
> - `savgol_filter` turns a constant signal of 1 into 0.35 with a window of 9 and order 2,
>   returns "Matrix is singular" for most other orders and panics for order 1; odd derivatives
>   have the wrong sign in the padded modes.
> - `resample_poly` repeats samples when upsampling (`[1, 2, 3]` by 3 starts with 1.0006 three
>   times), keeps its cutoff at 0.01, too high for factors above 100 such as 160/147, and has too short a
>   filter for downsampling: at 1/16 up to 57% of a tone above the new Nyquist frequency is left.
> - `cheby1`, `cheby2` and `butter_bandpass_bandstop` return other filters than asked for: `cheby2(4,
>   40.0, 0.3, "lowpass")` passes every frequency with a gain of 1.003, and a Butterworth bandpass
>   of order 1 from 0.2 to 0.5 has a pole at 1.96. `bessel` has a gain of 2.6 to 3,498 and wrong poles from order 7.
> - `firwin` has a wrong middle tap for every odd length, and some highpass filters have the wrong sign.
> - `frequency_response` has the wrong phase when `b` and `a` differ in length.
> - `tf_to_zpk` and `find_poles_zeros` lose roots from degree 3 up, so `check_filter_stability(&[1.0,
>   -2.9, 2.6875, -0.95625, 0.1125])` calls a filter with a pole at 1.5 stable.
> - `periodogram`, `welch` and `spectrogram` return densities 2 n times too small, without the Nyquist bin, and put power at
>   the wrong frequency for lengths that are not a power of two: `periodogram(&[1., -0.5, -0.5, 1., -0.5, -0.5], ..)`
>   has 0.139 at 1/3 (true 3). `estimate_frequency_response` indexes the missing bin and panics.
> - `parallel_savgol_filter` gives its output half a window late.
> - The Wiener filters of `wiener` and the instantaneous amplitude and frequency of `time_frequency` have the fault of `hilbert`:
>   without any noise `psd_wiener_filter` changes five samples of size up to 9 by 2.5.
> - The Wigner-Ville distributions report a tone of 8 Hz at 16 Hz, because the lag is two samples per step.
> - `wiener_filter`, `iterative_wiener_filter` and `spectral_subtraction` leave more than 99% of white noise in, because the noise's variance is compared
>   with |X_k|^2, which is n times larger. `denoise_wiener_1d` estimates the noise from low frequencies instead of high ones. `psd_wiener_filter` returns zeros for signals below about 1e-5.
> - `time_frequency::reassigned_spectrogram` moves a tone of 20.5 Hz to -47 Hz: its derivative window is the window times time.
> - `bicoherence` is documented to be between 0 and 1 and reaches 1e10, and `bispectrum` applies the window twice.
> - Eight more modules have root finders that are wrong: `TransferFunction::to_zpk` gives poles of -0.33 +- 1.00i for 0.3 +- 0.6i and calls the system unstable, `pole_zero_analysis` keeps 5 digits or gives 0,
>   `IirStabilizer` turns `[1, -0.85, 0.6, -0.1125]` into `[1]`, `parallel_minimum_phase` returns the same filter for all inputs of 64 coefficients, and `RootMUSIC` finds a source of 15 degrees at 48.6.
> - The Kaiser windows of `CosineModulatedFilterBank` and `PerfectReconstructionFilterBank` have the square root in the wrong place (0.110 instead of 0.017 at the ends for 5 samples and beta = 5).
> - `reassignment::reassigned_spectrogram`, `synchrosqueezed_stft` and `stft_synchrosqueeze` divide the frequency correction by the transform's length, so nothing moves.
> - `cohens_class` with a kernel of 1 is not the Wigner-Ville distribution (1077 instead of 60 in the middle of two tones), and `choi_williams` weakens the tones as much as their cross term: both use the kernel's frequency shift as a shift in time.
>
> For the Wiener filters, the reassignment and the bicoherence there were several usual definitions. The patch takes the iteration of Lim and Oppenheim (1979) for the Wiener filters, the operators of Auger and Flandrin (1995) with central differences of the
> window's samples, and the bicoherence of Kim and Powers (1979). The kernels of `cohens_class` get radians per sample and lags in samples, as in Choi and Williams (1989). Tell me if you had others in mind.
>
> On 3,236 reference points 0.6.6 is wrong at 2,540, and none after the patch; more than 40,000
> random signals, windows and filters agree too. A highpass `firwin` filter of even length is now an error, and so is
> `kaiser_bessel_derived` for an odd length or in its periodic form, as in SciPy. `get_window("lanczos")` now gives the Lanczos
> window (`sinc_window`); the interpolation kernel stays available as `lanczos`.
>
> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (scirs2-integrate)

> **scirs2-integrate: fix quad, quad_vec, tanhsinh, cubature, nquad, trapezoid and simpson**
>
> Compared with mpmath, 0.6.6 gives 6e-30 with `converged = true` as `quad`'s integral of sin^2(20 pi x) over [0, 1], which is 1/2: its two sums sample a function with 20 periods at equal values.
> `quad_vec` splits the subinterval with the smallest error next and so does not converge. `cubature` and `nquad` apply one 7-point rule in each dimension and always report convergence (e^(-(x^2 + y^2)) over [-5, 5]^2 is 47% too large).
> `tanhsinh` leaves out a strip at each end (x^-0.5 on [0, 1] is 1.99999), gives the integral of the whole line for every range from infinity down, and sqrt(pi) for every function that equals e^(-x^2) at five points.
>
> `quad`, `quad_vec` and `cubature` now share a globally adaptive Gauss-Kronrod integration (the scheme of QUADPACK, with extra samples at the ends and finer steps towards a pole), and `tanhsinh` has nodes up to 1e-304 from the ends, its own change of variable for infinite ranges,
> and splits the range where finer steps do not help. `trapezoid` and `simpson` use compensated sums. On 3,630 random integrals asked for 1e-10, 0.6.6 is wrong at 3,917 of 9,330 results, the patch at 3.
> No signature changes. `nquad` takes at least 529 evaluations in two dimensions instead of 49; `max_evals` is a limit now, and `converged` can be false.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request texts (scirs2-special and scirs2-core)

> **scirs2-special: fix hyp2f1, faddeeva_complex, the Fresnel integrals, lambert_w, k0 and eight others**
>
> Compared with mpmath at 20,600 points, 0.6.6 is wrong at 6,362. The large errors: `hyp2f1(0.25, 0.5, 6.7, -10.0)` is 1.098 instead of 0.899, and so are most values for z < -1 and near 1; `faddeeva_complex(0.25 + 6.5i)` has no correct digit and it is NaN from |z| = 27 on, with
> `voigt_profile`; `fresnels(6.0)` is -2.4e15 instead of 0.447; `lambert_w(-0.5 - 0.25i, -1, 1e-8)` is a value of the branch 1. `beta(1e300, f64::MAX)` panics in debug builds. `k0`, `loggamma_complex`, `expit`, `logit`, `boxcox`, `inv_boxcox`, `logsumexp` and `ellipk` lose digits in places.
>
> `hyp2f1` is computed in double-double arithmetic now, with Pfaff's transformation and the series in 1 - z (DLMF 15.8.1 and 15.8.4). `faddeeva_complex` is the trapezoidal rule with the residue of the pole (Chiarella and Reichel 1968, Hunter and Regan 1972), and the Fresnel integrals use it.
> `lambert_w` starts closer and stays on its branch; `k0` has a power series and an integral; the others use `ln_1p`, `exp_m1` or a series where they lost digits. Every point is right to 4e-14, and so are 29,000 random arguments.
> No signature changes. `hyp2f1` takes 15 microseconds instead of 0.3, the others about as long as before or less; it returns an error for z > 1, where it is complex, and where its terms cancel beyond double-double arithmetic.

> **scirs2-core: fix the gamma quantiles of subnormal probabilities and a panic for tiny arguments**
>
> `gammainc(10.0, 5e-324)` and its relatives panic in debug builds ("attempt to negate with overflow"), because z / a rounds to 0 and its power of two becomes `i32::MIN`. `gammainccinv(100.0, 5e-324)` is 1076.44 instead of 1076.57 (mpmath): the iteration compares tails that are
> subnormal and have few digits. The logarithm is formed from ln z and ln a where the quotient is 0, and for probabilities below 1e-290 two steps of Newton's method with the logarithm of the tail follow. 1,351,005 other results are the same to the last bit. No signature changes.

> AI disclosure: the analysis and the patches were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (scirs2-interpolate)

> **scirs2-interpolate: keep the digits of splines, PCHIP, Clough-Tocher and RectBivariateSpline far from zero, and of nearest points at any size**
>
> Compared with mpmath, 0.6.6 loses digits in places where the data allow every one. Outside the data, curves and grids with values far from zero cancel (`PchipInterpolator` through 1000, 1001, 1002, 1003 at 0, 1, 2, 3 gives 101024 at 100003, not 101003). The derivatives of a `RectBivariateSpline` through values near 1e8
> have 7 digits left, a Clough-Tocher surface over points 1e8 widths from the origin 9, and `make_lsq_bspline` loses some with weights that differ by a factor of 1,000. Clough-Tocher is wrong by up to 13% where distances are near 1e103 or 1e-106, `RectBivariateSpline` refuses values above 1e168, and nearest points are wrong for distances beyond 1e154 or below 1e-162.
>
> The fixes compute on differences: from the smallest coefficient, one corner of the triangle or one of the values. What rounding left out of the coefficients of a spline is found from the residuals and used outside the data; uneven weights are fitted with twice the working precision; sums of squares and cubes are formed in units of their size.
> On 3,190 random cases 0.6.6 is wrong at 1,288, the patch at 3 (values of 1e-6 with Clough-Tocher's absolute `tol`). Inside the data the numbers of the splines and of PCHIP stay the same to the last bit. No signature changes. Making a spline takes 1.4 times as long, a fit with uneven weights 6 times.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (anofox-statistics)

> **Keep the digits of the t-tests, correlations, chi-squared and rank tests, and compute the studentized range for every number of degrees of freedom**
>
> Compared with mpmath, 0.10.1 is wrong in these places. Samples far from zero cancel: a t-test of values near 1e8 keeps about 6 digits. Values above 1e154 or below 1e-162 give NaN or p = 1. For a strong correlation the p-value loses its digits with 1 - r^2. Yates' correction is taken in full where |O - E| is smaller than 1/2, which
> gives a large statistic for a table that is nearly independent. Tests without an answer (two constant samples, an empty row, every value tied) return a number: 0.1 seven times against a mean of 0.1 gives p = 0.0498. `ptukey` and `qtukey` have about 5 digits for ordinary arguments, none for p-values below 1e-10 and NaN for one degree of freedom. The normal and t tails of statrs 0.18 have 10 to 11 digits.
>
> The fixes: sums about the first value with twice the working precision, in units of the size of the data; 1 - r^2 from the residuals; the correction of R and SciPy; NaN where R gives NaN; the studentized range by the trapezoidal rule with an integral for each tail; and normal and t distributions of the crate's own behind statrs's traits.
> On 3,132 reference points of these functions 0.10.1 is wrong at 1,839, the patch at none, with the worst error 2e-13. No signature changes. A t-test of 10 values takes 1.3 times as long, `pearson` of 1,000 pairs 12 times (56 microseconds).
>
> `ptukey` and `qtukey` now differ from R where R's own values are off. I could not run the tests against `R/data`, which the published crate leaves out; `ptukey_matches_r` and `qtukey_matches_r` may need wider limits. Two tests expected p = 1 for a Mann-Whitney test with every value tied; R and SciPy give NaN, and so does this patch.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (cdflib)

> **Compute the quantiles to full precision, and keep the digits of tails and densities**
>
> Compared with mpmath, 0.4.4 is faithful to CDFLIB and has its limits. The quantiles of the beta, chi-squared, F, t and binomial distributions come from a root search that stops within 1e-10 or a relative 1e-8: F(5, 10) at 0.95 has 11 digits, chi-squared(1) at 1e-6 is 0 instead of 1.57e-12. Below about 1e-158 the search loses its bracket, because it compares signs by a
> product that underflows, and returns a wrong value (1957.5 instead of 1427.8 for a chi-squared quantile at 1e-300) or an error. The gamma quantile fails below 2.2e-298. The logarithms of the densities cancel for large shapes (0.4% off at 1e12), and beta and F tails as large as 1e-262 come out as 0.
>
> The fixes, in a new module `tails`: the densities in Loader's saddle-point form; tails for parameters from 1000 on, and below 1e-200, by an integral without cancellation; quantiles by Newton's method on the logarithm of the smaller tail, which is concave; the binomial's count by bisection. `dzror` compares signs without a product.
> On 31,515 reference points 0.4.4 is wrong at 6,246, the patch at none (worst error 3.7e-13). No signature changes. A quantile takes 1.5 to 5 times as long (0.2 to 6 microseconds), and tails for parameters from 1000 on up to 7 microseconds instead of 0.25.
>
> I know that the crate aims to reproduce the Fortran results. The kernels in `special` still do. The quantile tests now allow the tolerance of the search that made the tables. If you would rather keep the Fortran values as the default, I can put the new ones behind separate functions.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request text (special)

> **Fix the incomplete beta and gamma functions, polygamma and Lambert W**
>
> Compared with mpmath, these functions of 0.14.2 have wrong values. `inc_gamma` is exactly 1 for every x above 1e8, whatever p is. `inv_inc_beta` never returns for probabilities below 1.5e-162 (it panics in debug builds) and is far off for quantiles below about 5e-17. `ln_beta(1, 1e20)` is 0 instead of -46.05.
> `digamma` overflows the stack below about -1e4 and has no right digit next to its zero at 1.46, `trigamma` is finite at its poles, and `lambert_w0(1e-20)` is -1.04e-17. `inc_beta` and `inc_gamma` lose up to 8 digits for large parameters.
>
> The fixes: the incomplete functions take their common factor in the form of DiDonato and Morris, where nothing cancels, with the expansions of Algorithm 708 and Temme's for large parameters. The quantile is Newton's method on the logarithm of the smaller tail, which is concave. `ln_beta` comes from the same factor. `digamma` has a Taylor series at its zero, and both polygamma functions take the exact distance to the nearest pole.
> Lambert W uses series next to -1/e and 0, where the `lambert_w` crate loses digits. On 6,398 reference points 0.14.2 is wrong at 1,226, the patch at none (worst error 3e-13), and neither on 33,000 random arguments.
>
> No signature changes. The argument `ln_beta` of `inc_beta` and `inv_inc_beta` is not used any more, because its rounding error was one of the causes. Two existing tests of `inc_gamma` expected 0 where the result is subnormal. `inc_beta` takes about 0.4 microseconds, 3 times as long as before for ordinary parameters and a tenth of the time for 1e5; `inv_inc_beta` takes about twice as long below 1,000 and half as long at 1e4.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request texts (find_peaks, windowfunctions, butterworth, welch-sde, scirs2-stats)

For the owner to post if approved, each with the disclosure at the end; the commit message in each patch carries the
technical detail.

> **find_peaks: fix steps, plateaus and the order of distance and prominence**
>
> Compared with `scipy.signal.find_peaks`, 0.1.5 gives other peaks on data with equal neighbours, and
> with a distance and a prominence together: `[0, 5, 3, 3, 1]` has a peak on the step (3, 3), `[5, 5, 4, 6, 2]` one at
> the start, the middle of `[0, 2, 2, 0]` is 2 (documented as rounded down: 1), and a first value of NaN removes every
> peak. After the patch 6,000 random series agree in positions, heights and prominences (before: 1,702 differ).
> `with_min_difference` stays as it is; SciPy's `threshold` is added as `with_min_threshold` and `with_max_threshold`.

> **windowfunctions: fix symmetric windows of length 0 and 1**
>
> The formulas divide by `length - 1`: NaN for length 1 and an overflow for length 0. They are `[1.0]` and `[]` now, as in SciPy,
> NumPy and MATLAB. Every other window is the same, bit for bit.

> **butterworth: fix the sign of even-order high-pass and band-stop filters**
>
> The gain was -1 / prod(p) instead of 1 / prod(-p), so `forward` returned the negated signal for every even order.
> `bidirectional` hid it and does not change. Data exactly as long as the padding are an `InsufficientData` error now instead of a panic.

> **welch-sde: fix the number of averaged segments and the frequencies**
>
> The rounded segment length can fit another number of segments than the builder was asked for, and the sum was divided by the requested
> number: 25% too low for 200 samples, 4 segments and an overlap of 0.1. The frequencies ended at half the sampling
> frequency, a bin that the periodogram does not have. After the patch 3,000 random estimates agree with `scipy.signal.welch` to 2e-15.

> **scirs2-stats: fix the last bin of the one-sided densities for odd lengths**
>
> `periodogram`, `welch`, `bartlett` and `cross_spectral_density` never double the last bin. That is right only for an even length, where it
> is the Nyquist frequency; for an odd length it was half of what it should be. The density of `[1, 0, 0, 0, 0]` without its mean is
> `[0, 0.4, 0.4]`, and was `[0, 0.4, 0.2]`.

> **scirs2-stats: fix the p-values of the correlations, `kendalltau` with ties and `linregress` at any size**
>
> Compared with mpmath, 0.6.6 returns p = 1 for every one-sided correlation test against the sign of the coefficient, for `spearmanr` and `kendalltau` with
> three pairs and for `partial_corrr` with one or two degrees of freedom (p = 1 instead of 1.3e-8 in one example). `kendalltau` leaves ties out of its variance. `pearsonr` and `linregress`
> give r = 0 and p = 1 for values around 1e77, an error for values around 1e-9, and lose the p-value of points close to a line. After the patch
> 18,000 random samples of all these kinds agree with mpmath to 1e-12. No signature changes; `linregress` takes 0.6 instead of 0.3 microseconds for 10 points and 19 instead of 1.8 for 1,000.

> **scirs2-stats: fix the p-values of the chi-square, t, rank, ANOVA and Tukey tests**
>
> Compared with mpmath, 0.6.6 gives wrong p-values for most chi-square tests (`ChiSquare::cdf` starts its continued fraction from the wrong value: 0.0089 instead of 0.0098 in one example), for `mann_whitney` and `wilcoxon` with ties, for one-sided
> tests of the larger sample, and for every `tukey_hsd` (p = 0 for equal groups with few values). The t-tests and `one_way_anova` give 0 for p-values below 1e-16, and t = 0 or infinite for very large or small values. After the patch 35,000 random tests of all these kinds agree
> with mpmath to 4e-13. No signature changes; `tukey_hsd` takes about 0.1 ms for each pair of groups, because it integrates the studentized range distribution.

> **scirs2-stats: fix the beta, chi-square and Student's t densities, tails and quantiles**
>
> Compared with mpmath, 0.6.6 gives quantiles of the chi-square distribution with 2 to 4 digits (13.58 instead of 18.31 for the 5% critical value with 10 degrees of freedom), 4.6e-13 for every small quantile of the beta distribution, and no digit for small quantiles from the default `ppf`.
> `Beta::sf(1e-20)` is 1 instead of 0.97 for shapes 0.1 and 10,000. The densities lose digits as their parameters grow, and `MultivariateNormal` is infinite as soon as the determinant is no double, for example with 100 variables with a standard deviation of 0.01. After the patch 7,500 random arguments agree with mpmath to 1.4e-13.
> No signature changes. A chi-square quantile takes 1 to 4 microseconds instead of 0.07, and the tails of the beta distribution 2 to 6 times as long.

> **scirs2-stats: fix the skewness, kurtosis, quartiles, standard scores and kernel densities**
>
> Compared with mpmath, 0.6.6 gives 7 as the `median_simd` of 1 to 9 in a mixed order: the selection stops at a pivot that is not in its place, and `iqr_simd`, `quantile_simd`, `quantiles_simd`, `mad_simd` and `gini_simd` share it. `kurtosis` is 1.7 for every five values. `skew`, `kurtosis` and `normalize_inplace` lose digits far from 0
> and fail for small or large data. `KernelDensityEstimator` is 2.5 times too large in the plane, `kernel_density_estimation` ignores the bandwidth it is given, and `KernelDensityEstimate` takes a bandwidth of 0 for 1. After the patch 7,500 random samples agree with mpmath to 3e-14. No signature changes; `skew` and `kurtosis` take 5 to 6 times
> as long (2.9 microseconds for 100 values).

> **scirs2-stats: fix the F distribution, Student's t quantiles, and tests with chi-square and Kolmogorov-Smirnov p-values**
>
> Compared with mpmath, 0.6.6 gives 2 to 9 digits for most quantiles of the F distribution, and `StudentT::ppf` does not return for some probabilities. Nine modules have their own chi-square tail: `LogRankTest` gives p = 0.020 instead of 0.048, `GSquaredTest` 0 instead of 0.045, `HausmanTest` is up to 16% off, and others are 0 below 1e-16. `dagostino_k2` can give negative
> p-values, `friedman` ignores ties, and `ks_2samp` gives p = 0 for eight values against the same eight moved by 1.5, where it is 0.96. After the patch 2,900 random arguments and samples agree with mpmath to 3e-13. No signature changes; `F::cdf` takes 0.76 instead of 0.35 microseconds, `F::ppf` a quarter of the time.

> **scirs2-stats: give every correlation the same values, and NaN beside NaN**
>
> The crate has the Pearson correlation in about 12 places. Eleven of them give 0 for samples around 1e100 and an error, or 0 in a matrix, for samples around 1e-9, where the correlation is 0.8, and `correlation_matrix_parallel` panics for 1,000 rows. The rank tests sort samples with a NaN and return a p-value that depends on its place (0.87, 0.19 or 0.0006 for the same data), panic with more
> than 20 values, or never return (`nonparametric::ks_2samp`). After the patch all of them share the code of `pearson_r`, and a sample with a NaN gives NaN. No signature changes; most of the functions become 1.5 to 5 times as fast.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request texts (linregress, ndarray-stats, ndarray-interp, lsap, u-numflow)

For the owner to post if approved, each with the disclosure at the end.

**linregress**

> **Fit in twice the working precision, at every size and offset of the data**
>
> The fit lost digits when a regressor is far from zero compared with its spread, or much larger or smaller than another one: for x = 1e8, 1e8 + 1, ... the p-value of a clear trend is 0.99997 instead of 5.5e-5, and for data of about 1e-160 the intercept is wrong. Points on a line got p-values from rounding errors, and a regressor that is the
> same everywhere got a slope, often a significant one.
>
> The columns are now taken relative to their first value and in units of their size, both exact, and made orthogonal with numbers of twice the digits of a double. The p-values come from a tail of Student's t distribution that keeps the digits of small values. On 600 random fits with one to four regressors, compared with mpmath, parameters, standard errors and sums of
> squares are right to 3e-16 and p-values to 6e-14.
>
> No signature changes. A regressor without variation beside an intercept is a `ModelFittingError` now. Regressors that depend on each other still give the smallest parameters. A few expected values in the tests and documentation were rounding errors and are corrected. A fit takes 1.1 times as long for 10 points and up to 2.6 times for 1,000.

**ndarray-stats**

> **Fix the skewness, kurtosis and geometric mean of ndarray arrays far from 1**
>
> `central_moment_coefficients` used the binomial coefficients of one order too high, so the correction for the rounded mean was wrong: with data at 1e8 times their spread the skewness is off by 1e-8, at 1e12 times by 1e-4. Powers of deviations below about 1e-100 or above 1e100 underflowed or overflowed to NaN, and constant data like `[0.1; 3]` had a skewness of 1 or -1.
> `geometric_mean` of a million values was off by up to 1e-9.
>
> The deviations are now in units of a power of two near the largest one, and the sums keep their rounding errors. On 1,200 random samples the moments agree with exact fractions to 2e-15. Skewness and kurtosis of constant data are NaN. They take 1.1 times as long for 10 values and 2.6 times for 1,000.

**ndarray-interp**

> **Fix the not-a-knot end and steps of any size in CubicSpline**
>
> The matrix entry for the not-a-knot condition at the right end was the last step instead of the second-to-last one, so every spline with that end, which is the default, is wrong for uneven x. Through four points the spline should be the cubic polynomial through them; for x = 0, 1, 2, 4 it was not. And products of steps and values overflowed or underflowed: steps and values of
> 1e-110 gave another curve, steps of 1e155 NaN.
>
> x is now in units of a power of two near its range, which is exact, and a step is divided by its neighbour first. The results match `scipy.interpolate.CubicSpline` and mpmath. All other splines are unchanged to 1e-14, and so is the speed.

**lsap**

> **Accept infinite costs, and keep small costs beside large ones**
>
> The comment above the validity test says that NaN and -inf are invalid, but +inf was rejected too. As in SciPy, it now marks a pair that must not be chosen, and a matrix that has no assignment without such a pair gives `Infeasible`. Also, a cost of 1e15 in a row rounded away the small differences between the others, so that the second-best assignment could
> win, and costs near the largest double overflowed.
>
> The path lengths now have twice the digits of a double, unless all costs are whole numbers, whose sums are exact anyway. On 3,200 random matrices the result is the best of all assignments every time. Costs with fractions take about twice as long, whole numbers 1.2 to 1.7 times.

**u-numflow**

> **Fix skewness, kurtosis and the Box-Cox transform for data of any size and a small lambda**
>
> The central moments took the deviations from the rounded mean: with data at 1e12 times their spread the skewness is off by 1e-4, and six times 0.1 had a skewness of -1. Very large or small data gave NaN. `box_cox` took the logarithm for every |lambda| below 1e-10, which is off by up to 3.6e-8, and `inverse_box_cox` lost digits in `1 + lambda * y`: 1e-8 at lambda = 1e-8.
>
> The moments are now taken in units of the data's size, from deviations corrected by their own mean, and the adjusted and unadjusted functions share them. The transforms use `exp_m1` and `ln_1p` down to |lambda| = 1e-25. Compared with mpmath, every result is right to 1e-13. The four moment functions take about 4 times as long, the transforms the same time.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.

## Draft pull request texts (quadrature, numeris, gauss-quad, quad-rs)

For the owner to post if approved, each with the disclosure at the end.

**quadrature**

> **Integrate peaks, jumps, kinks, waves and strong singularities**
>
> `integrate` applied the rule once to the whole range, with at most 385 evaluations. At a jump, a kink, a narrow peak or a wave with more than 65 periods it returned what it had then: 365 instead of 312 for 1/(1e-4 + x^2) on [-1, 1], and 0.28999 instead of 0.29 for |x - 0.3| on [0, 1] with a target of 1e-10. For a kink the error estimate was below the target in one case out of eleven.
>
> The part with the largest error is now split, up to 200 parts and without an allocation. The nodes are stored by their distance from the nearer end and reach as far as a double does, so x^-0.9 is integrated as well. On 3,600 random integrals of 12 kinds with a target of 1e-10 the release misses 1,456 and this version none. Smooth functions take 2 to 4 times as long.

**numeris**

> **Fix adaptive_simpson for waves, jumps and infinite ends, and the rounding of long sums**
>
> `adaptive_simpson` returns 8e-32 instead of 0.5 for sin^2(4 pi x) on [0, 1], because its first five samples are equal. And it returns `MaxDepthExceeded` for a step, for 1/sqrt(x) and for x^0.25 on [0, 1], because the tolerance falls faster than the error there.
>
> The first split is at an uneven place now, every piece is checked at one more place, and the halves share the tolerance by their errors. An infinite value at an end is left out, and the number of pieces is limited, so that a function that oscillates without end returns too. `trapezoid` and `simpson` keep the rounding errors of their sums: a constant 0.1 with a million steps was
> off by 1.3e-11. No signature changes. Cheap smooth functions take 2 to 4 times as long.

**gauss-quad**

> **Keep the rounding errors of long sums in Trapezoid, Simpson and Midpoint**
>
> In a long sum of nearly equal values every addition rounds the same way, so the errors add up: a constant 0.1 integrated with a million steps was off by 1.3e-11, and values of 1e306 gave infinity although the integral is finite. The sums now carry their rounding errors along (Ogita, Rump and Oishi, 2005), and the results are right to 3e-16. `par_integrate` does the same. The rules
> take 2.3 to 3 times as long where the function itself costs nothing.

**quad-rs**

> **See jumps and kinks wherever they are**
>
> The error estimate is QUADPACK's (200 d / s)^1.5 s. For some places of a jump or a kink the Gauss and the Kronrod sum agree by chance, and the power makes almost nothing of the small difference, so the piece is never split. Of 20,000 kinks |x - q| on [0, 2], 301 came out with more than the requested error of 1e-10, up to 1.1e-6; of 3,000 jumps 128, up to 1.8e-3.
>
> The estimate is d itself now, one more sample next to each end is compared with the polynomial through the nodes, and the change that a split makes counts as an error of its parts. All 23,000 are right. A piece takes 23 evaluations instead of 21, and smooth functions about 10% more in all. Three tests expected an error for a peak that is now found; they use a narrower one.

> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.
