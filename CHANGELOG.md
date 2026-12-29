# Changelog

Notable project changes are listed from newest to oldest.

## 2026-12-29 - R and Stata 2.2.2 and Python 3.2.3

- Extended the Python weight corrections contributed by @tomo3141592653 in [PR #16](https://github.com/nppackages/binsreg/pull/16). R and Python now use relative weights in bin selection, quantile knots, within-bin locations, control summaries and fitting. Zero-weight rows leave the sample before selection. R counts only observed cluster levels after filtering.
- Preserved exact rank ties in R and Python and full-precision cutpoints in Stata. Stata's `binsregselect` now returns evenly spaced knots over the full score range and uses the original score-weight pairs to reconstruct quantile knots after subsampling. Previously reported bin counts and IMSE constants can change.
- Corrected two-sided finite Lp statistics in `binspwc` across all three languages. Taking absolute deviations before raising them to a power makes results invariant to group order, including for fractional powers. Pairwise comparisons require overlapping score ranges.
- Corrected confidence limits for decreasing inverse links in all three languages. The fitted derivative retains its sign.
- R and Python warn when quantile inference ignores clustering. R supports clustered quantile inference with `vce="boot"`. Python retains converged quantile fits, retries failed fits with SciPy HiGHS and a warning, uses weighted spread estimates, and reduces out-of-range bandwidths near the tails.
- Python `binsglm` and `binsqreg` now return one-based bin IDs in plot data, consistent with their bin tables and `binsreg`.

## 2026-12-24 - R 2.2.1 and Python 3.2.2

- Fixed the fallback for regressors with few distinct values in `binsreg`, `binsglm`, and `binsqreg` ([#14](https://github.com/nppackages/binsreg/issues/14)). Each observed value gets its own dot, including when there is only one value. Grouped fits in Python now use each group's own outcomes.
- Corrected unclustered `HC0` standard errors in R by removing an unintended cluster adjustment. Clustered inference is unchanged.
- In R, `binsqreg` now returns the fitted dots for saturated models in this fallback and warns that requested confidence intervals are unavailable when there are no residual degrees of freedom.
- Added regression tests for discrete regressors, controls, grouped fits, confidence intervals, and small samples in R and Python.

## 2026-08-21 - Python 3.2.1 Evaluation and Prediction Corrections

- Fixed Python numeric `at` evaluation with multiple controls in `binsglm`, `binsqreg`, `binstest`, and `binspwc` by treating the supplied values as a vector and computing the intended control contribution as a dot product. Added defensive dimension checking in the shared prediction helper.
- Fixed the Python small-effective-sample plotting path in `binsreg`, `binsglm`, and `binsqreg`: category indicators are now passed as bin assignments, control-adjusted standard errors are computed rowwise, and NumPy-backed fitted coefficients are handled consistently.
- Fixed additional Python `binsglm` response-scale defects affecting small-sample dots, first-derivative global-polynomial fits, and global-polynomial confidence intervals.
- Replaced ambiguous scalar bitwise conditions with Boolean conditions in Python degree/smoothness handling, fitted-model reuse, and confidence-band knot masking.
- Added regression tests covering multiple-control numeric evaluation across the four affected commands, response-level and first-derivative GLM output, small-sample confidence intervals, and nonsmooth confidence-band knots; revalidated the corrected GLM output against Stata 16.

## 2026-08-20 - Nonlinear Corrections and Stata GLM Support

- Bumped release metadata to R `2.2`, Python `3.2.0`, and Stata `2.2`.
- Fixed R and Python `binstest` polynomial specification tests for generalized linear models so response-scale tests transform the polynomial null fit through the inverse link, including the chain-rule adjustment for first derivatives. Index-scale tests requested with `nolink=TRUE` are unchanged, and the corrected behavior now matches the nonlinear binscatter methodology and the Stata implementation.
- Added fixed-seed R and Python regression tests covering response-level, index-level, and response-scale first-derivative polynomial tests with covariate adjustment.
- Added Stata `binsglm`, extending nonlinear binscatter estimation and inference to the built-in Gaussian, binomial (including fractional-response), Poisson, gamma, inverse-Gaussian, and negative-binomial GLM families and supported built-in links, with response- and index-scale output.
- Extended Stata `binstest` and `binspwc` with `estmethod(glm)`, `family()`, and `link()` so specification, shape, and pairwise-comparison tests can use the same generalized linear models.
- Added exact inverse-link derivatives to the shared Stata Mata library, Stata 16 smoke and numerical alignment checks, updated Stata documentation and examples, and a generated PDF manual for `binsglm`.

## 2026-05-22 - Nonlinear Performance Follow-up

- Added a narrow R fast covariance path for internal fixed-dispersion GLM fits with `vce="HC1"` and one-way or no clustering, matching `sandwich::vcovCL()` to numerical precision while reducing `binsglm` logit/probit runtime.
- Trimmed unused R internal GLM metadata and avoided unnecessary confidence-band fit prediction work when only simulation standard errors are needed, preserving existing numerical output.
- Reduced Python quantile-regression fitting overhead by removing an unused per-iteration internal history statistic, preserving fitted coefficients and covariance calculations while lowering memory and arithmetic work in large `binsqreg` fits.
- Added a guarded Python fast path for unweighted binomial-logit generalized linear fits by using `statsmodels`' discrete `Logit` backend when it matches the previous GLM coefficients and robust covariance to machine precision; unsupported cases automatically fall back to the established GLM path.
- Fixed Python `binstest` and `binspwc` generalized-model family construction for non-default links such as `Binomial`/`Logit` and `Binomial`/`Probit`, and reused already-constructed family objects to avoid repeated parsing in GLM-heavy paths.
- Fixed Python `binsglm(..., nolink=True)` confidence-interval and confidence-band paths so linear-predictor fits and standard errors are used directly instead of relying on inverse-link branch temporaries.
- Guarded the R least-squares covariance fast path so generalized linear model objects always use the established GLM covariance backend.

## 2026-05-22 - Release Candidate: Precision Defaults And OLS Performance

- Bumped release metadata for this checkpoint: R `2.1`, Python `3.1.0`, and Stata command/help headers dated `22-MAY-2026` with distribution date `20260522`.
- Kept Stata `precision(double)` as the default so Stata uses double floating precision for internally generated variables whenever appropriate, better matching R and Python's double-precision numerical path.
- Backwards compatibility reference: Stata users who need to reproduce the legacy pre-double-precision numerical path should add `precision(single)` explicitly; this preserves the old Stata behavior that stored internally generated variables as `float`.
- Completed the OLS-focused speed checkpoint across R and Python for `binsreg`, `binsregselect`, `binstest`, and `binspwc`, including fast least-squares/covariance paths, covariance reuse, lower-allocation p-value simulation, and R spline-basis fast paths.
- Added a conservative Stata fast OLS path for unweighted double-precision robust least-squares testing in `binstest` and `binspwc`, with automatic fallback to the established regression path for unsupported cases and for `precision(single)`.
- Benchmarked a pure-R local/sparse basis prototype and left it out because dense BLAS remained faster; future sparse-basis gains should use compiled helpers rather than R-level bookkeeping.
- Revalidated the modernization round with local package checks, replication smoke checks, Stata package checks, and cross-language numerical/speed snapshots.

## 2026-05-19 - Numerical Precision And Cross-Language Alignment

- Added Stata `precision(single)` and `precision(double)` options across the public Stata commands and internal helpers.
- Backwards compatibility reference: use `precision(single)` in Stata to preserve the legacy Stata behavior that stored internally generated variables as `float`; use `precision(double)` to store those variables as `double` and better align Stata output with R and Python. The default is now `precision(double)`, so old replication scripts that need the previous Stata numerical path should add `precision(single)` explicitly.
- Rebuilt the Stata help files and help PDFs to document the new precision option, and regenerated the compiled Mata package artifacts needed by the Stata net-install package.
- Updated Stata numerical smoke fixtures for the new default double-precision path while keeping explicit `precision(single)` available for legacy comparisons.
- Aligned Python quantile calculations with Stata/R type-2 empirical quantiles for quantile-spaced knots, column medians, quantile-regression IQR calculations, and simulation critical values.
- Aligned Python interval/bin assignment at internal knots with Stata/R, assigning observations exactly on a knot to the bin on the left while keeping the right boundary in the final bin.
- Aligned Python `binsreg` plotting output bin IDs with Stata/R's one-based user-facing convention while keeping Python's internal zero-based indexing unchanged.
- Aligned the R spline basis constructor with the Stata/Python local B-spline basis, replacing the previous unsmoothed local power-basis shortcut so the three implementations share the same basis expansion contract.
- Aligned the R selector bias-location helper with Stata/Python knot-side conventions, so bias calculations use the same left-bin assignment at internal knots.
- Aligned R/Python DPI selector internals with Stata's `irecode()` bin assignment at quantile-knot boundaries, including the p=0 candidate bias and variance constants used during degree/smoothness selection.
- Optimized the R/Python spline basis constructors by vectorizing the final expansion from local nonzero basis values into the full design matrix, preserving numerical output while reducing p=2 and p=3 basis-construction overhead.
- Optimized OLS covariance paths without changing numerical output: Python now avoids statsmodels for unweighted and weighted `const`/`HC0`/`HC1`/`HC2`/`HC3` fits plus one-way clustered `HC1` fits, while R now fast-paths unweighted and weighted `const`/`HC1` fits plus one-way clustered `HC1` fits that match `vcov()`/`vcovCL()` exactly. GLM, quantile-regression, multiway-clustered, and non-`HC1` clustered variance paths continue to use the established package backends.
- Added Stata-generated fit/covariance alignment fixtures plus R and Python checkers for OLS coefficients, covariance matrices, fitted values, residuals, ranks, clustered sample counts, and rank-deficient estimable fitted-value variances including clustered designs.
- Optimized Python's internal OLS solver by reusing the rank returned by `numpy.linalg.lstsq()` and using a full-rank covariance inverse path, avoiding separate rank and pseudoinverse decompositions while preserving Stata/statsmodels-aligned numerical output.
- Reduced selector-loop bookkeeping in R/Python by reusing normalized selector inputs and local-mass knots across ROT/DPI calculations; Python also vectorizes the canonical p=0 bin projection with bin counts and sums.
- Reduced selector basis-construction work without changing numerical output: Python now reuses precomputed DPI basis objects within each selector calculation, and R adds a local basis cache for fixed-`nbinsrot` degree/smoothness sweeps with enough candidates to amortize cache overhead. R/Python also now mimic Stata's first-row tie behavior when all candidate distance measures are missing.
- Reduced repeated Python covariance extraction in variance-heavy plotting and testing paths by letting `binsreg_pred()` consume a precomputed covariance matrix, matching the existing R prediction helper pattern. Python `binsreg`, `binsqreg`, `binsglm`, `binstest`, and `binspwc` now reuse fitted-model covariance matrices across CI, CB, simulation, and test-statistic calculations when the underlying fitted model is unchanged.
- Reduced Python simulation memory pressure in confidence-band and testing p-value calculations by chunking `binsreg_pval()` and `binspwc_pval()` draws, matching R's streaming strategy while preserving the previous NumPy random-number draw order and numerical output.
- Reduced repeated Python simulation setup in `binstest` and `binspwc` by centralizing simulated numerator/denominator construction and reusing covariance square-root decompositions when shape, polynomial-model, and external-model tests share the same fitted model.
- Added Stata-generated low-level and command-level alignment fixtures plus R and Python checkers for knots, bin IDs, bin counts, grids, within-bin summaries, basis matrices, saved plotting data, and selected `binsregselect` outputs; regenerated Python and R numerical smoke fixtures for the intentional alignment changes.

## 2026-05-15 - Package Modernization

- Modernized release and repository infrastructure, including the Python 3.0.0 release metadata, PyPI publishing workflow safeguards, and the updated `setuptools` build requirement.
- Added top-level README function descriptions so users can quickly identify the main R, Python, and Stata commands.
- Added the Python package license file and standardized GitHub project maintenance files, including issue templates, security policy, pull request template, and CI workflow configuration.
- Removed retired development-only test scripts, stale fixtures, and obsolete generated artifacts that were no longer part of the active package validation workflow.
