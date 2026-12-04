import numpy as np
import pytest

from zeta_explorer.murmur import hurwitz_table
from zeta_explorer.newforms import trace_w
from zeta_explorer.zubrilina import (
    chebyshev_u,
    constants,
    density,
    murmuration,
    squarefree_levels,
    traces,
)


def test_chebyshev_u_matches_the_recurrence():
    x = np.array([-1.0, -0.6, 0.0, 0.3, 0.999, 1.0])
    prev, cur = np.zeros_like(x), np.ones_like(x)
    for w in range(9):
        assert np.allclose(chebyshev_u(w, x), cur, atol=1e-9)
        prev, cur = cur, 2 * x * cur - prev


@pytest.mark.parametrize("k", [2, 4, 6, 10])
def test_vectorized_traces_match_popa(k):
    N = np.array([11, 14, 26, 35, 97, 105, 142, 330])
    p = np.array([13, 41, 59, 211, 7, 31, 101, 7])
    H = hurwitz_table(int(4 * (N * p).max()))
    want = [(-1) ** (k // 2) * trace_w(k, int(q), int(n)) / q ** ((k - 2) / 2)
            for n, q in zip(N, p, strict=True)]
    assert np.allclose(traces(k, N, p, H), want, rtol=1e-12)


@pytest.mark.parametrize("k", [2, 4, 6])
def test_density_near_zero_and_continuity(k):
    alpha, beta, gamma = constants()
    y = np.array([0.01, 0.1, 0.24])
    assert np.allclose(density(k, y), beta * np.sqrt(y) / (k - 1) - gamma * (k == 2) * y)
    for edge in (0.25, 1.0, 2.25):
        lo, hi = density(k, np.array([edge - 1e-9, edge + 1e-9]))
        assert hi == pytest.approx(lo, abs=1e-3)


def test_constants_converge():
    assert constants(10**5) == pytest.approx(constants(), rel=2e-6)


@pytest.mark.parametrize("k,tol", [(2, 0.2), (4, 0.1), (6, 0.08)])
def test_squarefree_levels_follow_the_density(k, tol):
    edges = np.linspace(0, 2.5, 11)
    data, pred = murmuration(k, squarefree_levels(300, 150), edges)
    assert np.abs(data - pred).max() < tol
    assert pred.max() > 1
