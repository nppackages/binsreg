# BINSREG

The `binsreg` package provides tools for statistical analysis using the binscatter methods.

- `binsreg`: implements binscatter least squares regression with robust inference and plots, including curve estimation, pointwise confidence intervals and uniform confidence band.
- `binsqreg`: implements binscatter quantile regression with robust inference and plots, including curve estimation, pointwise confidence intervals and uniform confidence band.
- `binsglm`: implements binscatter generalized linear regression with robust inference and plots, including curve estimation, pointwise confidence intervals and uniform confidence band.
- `binstest`: implements binscatter-based hypothesis testing procedures for parametric specifications of and shape restrictions on the unknown function of interest.
- `binspwc`: implements hypothesis testing procedures for pairwise group comparison of binscatter estimators.
- `binsregselect`: implements data-driven number of bins selectors for binscatter implementation using either quantile-spaced or evenly-spaced binning/partitioning.

All commands allow for covariate adjustment and smoothness restrictions. Least squares and generalized linear models support cluster-robust inference. See Cattaneo, Crump, Farrell and Feng (2024, 2025, 2026) for references.

Website: [https://nppackages.github.io/](https://nppackages.github.io/).

Source code: [https://github.com/nppackages/binsreg](https://github.com/nppackages/binsreg).

## Weights and inference

Supply one nonnegative relative weight per observation. The commands omit rows with zero or missing weights before choosing the bins and fitting the model. Weights also enter the quantile knots, within-bin locations and control means and medians. At an exact cumulative-weight boundary, the quantile averages the two adjacent scores.

Quantile regression uses cluster IDs for bin selection only. If you specify clusters, the command warns that the quantile intervals and tests do not account for within-cluster dependence. When the iterative quantile fit fails to converge, the command warns and retries with SciPy HiGHS. For extreme quantiles, the bandwidth is halved until both probability limits lie inside (0, 1).

## Compatibility

Saved plot data from `binsglm` and `binsqreg` now number bins from 1, matching `binsreg` and the bin tables. Remove any adjustment that previously added 1 to those IDs. Earlier weighted analyses and analyses with observations exactly at quantile boundaries can give different results under the corrected rules.

## Authors

Matias D. Cattaneo (<matias.d.cattaneo@gmail.com>)

Richard K. Crump (<richard.crump@gmail.com>)

Max H. Farrell (<mhfarrell@gmail.com>)

Yingjie Feng (<fengyingjiepku@gmail.com>)

Ricardo Masini (<ricardo.masini@gmail.com>)


## Installation

To install/update use pip
```
pip install binsreg
```

# Usage
```
from binsreg import binsregselect, binsreg, binsqreg, binsglm, binstest, binspwc
```

- Replication: [binsreg illustration](https://github.com/nppackages/binsreg/blob/main/Python/binsreg_illustration.py), [plot illustration](https://github.com/nppackages/binsreg/blob/main/Python/binsreg_illustration_plot.py), [simulated data](https://github.com/nppackages/binsreg/blob/main/Python/binsreg_sim.csv).


## Dependencies

- numpy
- pandas
- scipy
- statsmodels
- plotnine

## References

For overviews and introductions, see [NP Packages website](https://nppackages.github.io/).

### Software and Implementation

- Cattaneo, Crump, Farrell and Feng (2025): [Binscatter Regressions](https://nppackages.github.io/references/Cattaneo-Crump-Farrell-Feng_2025_Stata.pdf).<br>
_Stata Journal_ 25(1): 3-50.

### Technical and Methodological

- Cattaneo, Crump, Farrell and Feng (2024): [On Binscatter](https://nppackages.github.io/references/Cattaneo-Crump-Farrell-Feng_2024_AER.pdf).<br>
_American Economic Review_ 114(5): 1488-1514.<br>
[Supplemental Appendix](https://nppackages.github.io/references/Cattaneo-Crump-Farrell-Feng_2024_AER--Supplemental.pdf)

- Cattaneo, Crump, Farrell and Feng (2026): [Nonlinear Binscatter Methods](https://nppackages.github.io/references/Cattaneo-Crump-Farrell-Feng_2026_RESTAT.pdf).<br>
_Review of Economics and Statistics_, revise and resubmit.<br>
[Supplemental Appendix](https://nppackages.github.io/references/Cattaneo-Crump-Farrell-Feng_2026_RESTAT--Supplemental.pdf)
