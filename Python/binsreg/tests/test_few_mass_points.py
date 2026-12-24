"""Regression checks for discrete x and the small-sample fallback (issue #14)."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.stats import norm

from binsreg import binsglm, binsqreg, binsreg


pytestmark = pytest.mark.filterwarnings("ignore::UserWarning:binsreg")


def test_discrete_means_counts_and_intervals():
    rng = np.random.default_rng(1)
    x = rng.choice(np.arange(8, 22), 3000).astype(float)
    y = 0.05 * x + rng.normal(size=len(x))
    values, counts = np.unique(x, return_counts=True)
    means = np.array([y[x == v].mean() for v in values])
    ss = np.array([np.sum((y[x == v] - m)**2) for v, m in zip(values, means)])
    default = binsreg(y, x, noplot=True).data_plot[0]
    assert_allclose(default.dots.fit, means)
    for vce, scale in [("HC0", 1), ("HC1", len(y) / (len(y) - len(values)))]:
        plot = binsreg(y, x, ci=(0, 0), vce=vce, noplot=True).data_plot[0]
        arm = norm.ppf(0.975) * np.sqrt(scale * ss) / counts
        for frame in (plot.dots, plot.ci):
            assert_array_equal(frame.x, values)
            assert_array_equal(frame.n, counts)
        assert_allclose(plot.ci.ci_l, means - arm)
        assert_allclose(plot.ci.ci_r, means + arm)


@pytest.mark.parametrize("command", [binsreg, binsglm, binsqreg])
def test_grouped_discrete_fits_match_separate_fits(command):
    rng = np.random.default_rng(14)
    by = np.repeat([0, 1], [303, 505])
    x = np.r_[np.tile([2, 4, 8], 101), np.tile([0, 2, 4, 6, 8], 101)]
    w = rng.normal(size=(len(x), 2))
    y = x / 4 + by + w[:, 0] - w[:, 1] + rng.normal(size=len(x))
    kwargs = dict(ci=(0, 0), noplot=True, at=[0.1, -0.2])
    if command is binsglm:
        y = (y > 1.5).astype(float)
        kwargs.update(dist="Binomial", link="Logit")
    grouped = command(y, x, w=w, by=by, **kwargs).data_plot
    assert len(grouped) == 2
    for group, result in enumerate(grouped):
        keep = by == group
        separate = command(y[keep], x[keep], w=w[keep], **kwargs).data_plot[0]
        assert_array_equal(result.dots.x, np.unique(x[keep]))
        assert_array_equal(result.dots.n, np.repeat(101, len(result.dots)))
        assert_allclose(result.dots.fit, separate.dots.fit)
        assert_allclose(result.ci.ci_l, separate.ci.ci_l)
        assert_allclose(result.ci.ci_r, separate.ci.ci_r)


@pytest.mark.parametrize("command", [binsreg, binsglm, binsqreg])
def test_one_value_is_one_bin(command):
    y = np.random.default_rng(14).normal(size=201)
    expected = np.median(y) if command is binsqreg else y.mean()
    result = command(y, np.full(len(y), 7.0), ci=(0, 0), noplot=True).data_plot[0]
    assert_array_equal(result.dots.x, [7])
    assert_array_equal(result.dots.n, [len(y)])
    assert_allclose(result.dots.fit, [expected], atol=1e-5)
    assert result.ci.ci_l.iloc[0] < expected < result.ci.ci_r.iloc[0]
