import numpy as np
import pytest

from binsreg import binsglm, binspwc, binsqreg, binsreg
from binsreg.funs import binsreg_fit, colWeightedMedians


def _sample(n=300):
    rng = np.random.default_rng(20261229)
    x = rng.uniform(size=n)
    w = np.column_stack((rng.exponential(size=n) + 5, rng.normal(size=n)))
    y = np.sin(4 * x) + 0.3 * w[:, 0] + rng.normal(size=n) * (0.3 + x)
    d = (rng.uniform(size=n) < 1 / (1 + np.exp(1 - 2 * x - 0.3 * w[:, 1]))).astype(int)
    # the weights depend on x, w and the outcomes: ignoring them moves every fit
    k = 1 + (y > np.median(y)) + 2 * d + (w[:, 0] > 6)
    return x, w, y, d, k


OPTIONS = dict(binspos="es", nbins=5, dots=(1, 1), line=(1, 1), polyreg=2, noplot=True)


@pytest.mark.parametrize("at", ["mean", "median"])
@pytest.mark.parametrize("command", ["reg", "logit", "probit", "poisson", "quantile"])
def test_integer_weights_equal_repeated_rows(command, at):
    x, w, y, d, k = _sample()
    run, outcome, extra = {
        "reg": (binsreg, y, {}),
        "logit": (binsglm, d, dict(dist="Binomial")),
        "probit": (binsglm, d, dict(dist="Binomial", link="Probit")),
        "poisson": (binsglm, d + (y > 2), dict(dist="Poisson")),
        "quantile": (binsqreg, y, dict(quantile=0.4)),
    }[command]
    extra = dict(extra, at=at, **OPTIONS)

    weighted = run(outcome, x, w, weights=k, **extra).data_plot[0]
    r = np.repeat(np.arange(len(x)), k)
    repeated = run(outcome[r], x[r], w[r], **extra).data_plot[0]

    # the quantile fit is iterative and stops at a tolerance
    atol = 2e-3 if command == "quantile" else 1e-7
    np.testing.assert_allclose(weighted.line["fit"], repeated.line["fit"], atol=atol, rtol=0)
    np.testing.assert_allclose(weighted.poly["fit"], repeated.poly["fit"], atol=atol, rtol=0)


def test_constant_weights_change_nothing():
    x, w, y, d, _ = _sample()
    for run, outcome, extra in (
        (binsglm, d, dict(dist="Binomial")),
        (binsqreg, y, dict(quantile=0.4)),
    ):
        extra = dict(extra, at="median", ci=(1, 1), **OPTIONS)
        plain = run(outcome, x, w, **extra).data_plot[0]
        constant = run(outcome, x, w, weights=np.full(len(x), 3.0), **extra).data_plot[0]
        np.testing.assert_allclose(constant.line["fit"], plain.line["fit"], atol=1e-5)
        if run is binsqreg:
            np.testing.assert_allclose(constant.ci["ci_l"], plain.ci["ci_l"], atol=1e-5)


def test_weighted_glm_covariance_matches_sandwich():
    x, _, _, d, k = _sample()
    X = np.column_stack((np.ones(len(x)), x))
    k = k / 2
    fit = binsreg_fit(d, X, weights=k.reshape(-1, 1), family="sm.families.Binomial()", cov_type="HC0")
    mu = 1 / (1 + np.exp(-X @ fit.params))
    np.testing.assert_allclose(X.T @ (k * (d - mu)), 0, atol=1e-7)
    bread = np.linalg.inv((X.T * (k * mu * (1 - mu))) @ X)
    meat = (X.T * (k * (d - mu)) ** 2) @ X
    np.testing.assert_allclose(fit.cov_params(), bread @ meat @ bread, rtol=1e-6)


def test_zero_weights_equal_dropped_rows_in_glm():
    x, w, _, d, k = _sample()
    k[::4] = 0
    x[1], x[2] = 0, 1  # rows that are kept set the range of the bins
    keep = k > 0
    # the default points are the means of x in each bin, over all rows
    options = dict(OPTIONS, dist="Binomial", ci=(1, 1), cigrid=3, cigridmean=False)
    zero = binsglm(d, x, w, weights=k, **options).data_plot[0]
    dropped = binsglm(d[keep], x[keep], w[keep], weights=k[keep], **options).data_plot[0]
    # the rows at the knots are empty
    inside = zero.ci["isknot"] == 0
    assert np.isfinite(zero.ci["ci_l"][inside]).all()
    np.testing.assert_allclose(zero.ci["ci_l"], dropped.ci["ci_l"], atol=1e-7)


@pytest.mark.parametrize("options", [
    dict(estmethod="reg"),
    dict(estmethod="glm", dist="Binomial"),
    dict(estmethod="qreg", quantile=0.4),
])
def test_binspwc_selects_bins_with_the_weights_and_clusters_of_each_group(options):
    x, w, y, d, k = _sample(600)
    outcome = d if options["estmethod"] == "glm" else y
    result = binspwc(outcome, x, w, by=np.arange(600) % 2, weights=k,
                     cluster=np.arange(600) // 4, simsseed=1, nsims=50, **options)
    assert np.isfinite(result.tstat).all()


def test_weighted_median():
    x = np.array([[1.0, 4.0], [2.0, 3.0], [3.0, 2.0], [4.0, 1.0]])
    np.testing.assert_allclose(colWeightedMedians(x, np.array([1, 1, 1, 1])), [2.5, 2.5])
    np.testing.assert_allclose(colWeightedMedians(x, np.array([5, 1, 1, 1])), [1, 4])
    np.testing.assert_allclose(colWeightedMedians(x, np.array([[0], [1], [0], [2]])), [4, 1])
    np.testing.assert_allclose(colWeightedMedians(x, None), [2.5, 2.5])
