# binsreg 2.2.2

* Apply relative weights to bin selection, quantile knots, within-bin locations
  and covariate summaries. Omit rows with zero or missing weights before
  selection. Count only observed clusters after filtering.
* Average adjacent scores at exact quantile boundaries. This correction can
  change selected bins and estimates even in unweighted analyses.
* Use absolute deviations in two-sided finite Lp comparisons in `binspwc()`.
  The result is invariant to the order of groups.
* Correct confidence limits for decreasing inverse links in `binsglm()`.
* Warn when the chosen quantile variance estimator ignores cluster IDs.
  Use `vce = "boot"` for clustered quantile inference.

# binsreg 2.2.1

* Correct the fallback for regressors with few distinct values and the
  unclustered HC0 variance adjustment.
* Return fitted quantile dots in saturated models and warn if there are no
  residual degrees of freedom for confidence intervals.
