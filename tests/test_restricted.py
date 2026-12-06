import itertools
import math

import numpy as np
import pytest

from zeta_explorer.elliptic import Curve
from zeta_explorer.restricted import (
    Spline,
    bspline,
    newton,
)

E11 = Curve(0, -1, 1, 0, 0)


def test_bspline_pieces():
    v = np.linspace(-1.2, 1.2, 25)
    assert np.allclose(bspline(2, v), np.maximum(1 - np.abs(v), 0), atol=1e-15)
    q = np.where(np.abs(v) <= 0.5, 0.75 - v * v, np.maximum(1.5 - np.abs(v), 0) ** 2 / 2)
    assert np.allclose(bspline(3, v), q, atol=1e-15)


@pytest.mark.parametrize("k, sigma", [(8, 0.5), (16, 2.0), (24, 1.5)])
def test_fhat_is_the_fourier_transform(k, sigma):
    h = Spline(k, sigma)
    x = np.linspace(-400, 400, 800_001)
    for u in (0.0, 0.17 * sigma, 0.6 * sigma, 0.97 * sigma):
        direct = np.trapezoid(h.f(x) * np.cos(2 * math.pi * x * u), x)
        assert abs(h.fhat(u) - direct) < 1e-10
    assert h.fhat(1.0001 * sigma) == 0
    u = np.linspace(-sigma, sigma, 40_001)
    assert abs(np.trapezoid(h.fhat(u), u) - 1) < 1e-9


def test_powers_and_reach():
    h = Spline(8, 0.4)
    x = np.linspace(-30, 30, 301)
    assert np.allclose(h.power(3).f(x), h.f(x) ** 3, rtol=1e-12, atol=1e-300)
    assert abs(h.f(h.reach(1e-12))) <= 1e-12


def test_newton_counts_distinct_tuples():
    v = np.random.default_rng(1).normal(size=7)
    p = [np.sum(v**m) for m in (1, 2, 3)]
    pairs_ = sum(v[i] * v[j] for i, j in itertools.permutations(range(7), 2))
    triples = sum(v[i] * v[j] * v[k] for i, j, k in itertools.permutations(range(7), 3))
    assert np.allclose(newton(p), [v.sum(), pairs_, triples], rtol=1e-12)
