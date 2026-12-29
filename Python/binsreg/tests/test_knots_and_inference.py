import warnings

import numpy as np
import pytest

from binsreg import binsglm, binspwc, binsqreg
from binsreg.funs import binsreg_qreg_fit, genKnot_qs


def test_quantile_knots_use_relative_weights_and_preserve_exact_rank_ties():
    x = np.arange(1, 201)
    k = np.where(x <= 100, 1, 3)
    for scale in (1, 0.002):
        np.testing.assert_array_equal(genKnot_qs(x, 2, scale * k), [1, 134, 200])
    expected = np.r_[1, 10 * np.arange(1, 10) + 0.5, 100]
    for weights in (None, np.full(100, 3)):
        np.testing.assert_array_equal(genKnot_qs(x[:100], 10, weights), expected)


def test_quantile_retry_matches_weighted_check_loss_minimum():
    x = np.ones((5, 1))
    y = np.array([1., 4., 9., 10., 15.])
    k = np.array([1., 6., 1., 1., 1.])
    with pytest.warns(Warning, match="Retrying with HiGHS"):
        fit = binsreg_qreg_fit(y, x, weights=k, max_iter=1)
    np.testing.assert_allclose(fit.params, [4.])


@pytest.mark.parametrize("q", [0.01, 0.99])
def test_tail_quantiles_and_one_based_plot_bins(q):
    rng = np.random.default_rng(293)
    x = rng.uniform(size=450)
    y = x + rng.normal(size=len(x))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Confidence intervals/bands")
        fit = binsqreg(y, x, quantile=q, nbins=3, ci=(1, 1), noplot=True).data_plot[0]
    assert np.isfinite(fit.ci[["ci_l", "ci_r"]]).all().all()
    np.testing.assert_array_equal(fit.ci.bin.unique(), [1, 2, 3])


def test_decreasing_link_intervals_and_one_based_plot_bins():
    rng = np.random.default_rng(292)
    x = rng.uniform(size=450)
    y = np.exp(x + rng.normal(scale=0.1, size=len(x)))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Confidence intervals/bands|The InversePower")
        fit = binsglm(y, x, dist="Gamma", nbins=4, ci=(1, 1), noplot=True).data_plot[0]
    assert (fit.ci.ci_l < fit.ci.ci_r).all()
    np.testing.assert_array_equal(fit.ci.bin.unique(), [1, 2, 3, 4])


def test_fractional_lp_is_invariant_to_group_order():
    rng = np.random.default_rng(445)
    x = rng.uniform(size=600)
    g = np.arange(len(x)) % 2
    y = (x - 0.5) * (2 * g - 1) + rng.normal(scale=0.2, size=len(x))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Testing procedures")
        values = [binspwc(y, x, by=group, bynbins=4, pwc=(1, 1), lp=1.5,
                          nsims=39, simsseed=123, masspoints="off").tstat[0, 0]
                  for group in (g, 1 - g)]
    assert np.isfinite(values[0]) and values[0] > 0
    np.testing.assert_allclose(values[0], values[1])
