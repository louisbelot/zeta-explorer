import math

import numpy as np
import pytest

from zeta_explorer.atkin import prime_levels
from zeta_explorer.explicit import primes
from zeta_explorer.hurwitz import table
from zeta_explorer.murmur import ARTIN
from zeta_explorer.newforms import trace_w
from zeta_explorer.zubrilina import (
    chebyshev_u,
    constants,
    density,
    murmuration,
    nu_prime,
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
    H = table(int(4 * (N * p).max()))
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


def local(q, D):
    v = 0
    while D % q == 0:
        D //= q
        v += 1
    if q > 2:
        e, chi = v // 2, (0 if v % 2 else (1 if pow(-D % q, (q - 1) // 2, q) == 1 else -1))
    elif v % 2:
        e, chi = (v - 3) // 2, 0
    elif D % 4 == 1:
        e, chi = v // 2 - 1, 0
    else:
        e, chi = v // 2, (1 if D % 8 == 7 else -1)
    return (1 + (q - chi) * (q**e - 1) / (q - 1)) / (q**e * (1 - chi / q))


@pytest.mark.parametrize("q,a", [(2, 16), (3, 9), (5, 6), (7, 5)])
@pytest.mark.parametrize("r", [1, 2, 3, 4, 6, 10])
def test_local_average_over_prime_pairs(q, a, r):
    Q = q**a
    vals = [local(q, (4 * u - r * r) % Q) for u in range(1, Q) if u % q and (4 * u - r * r) % Q]
    want = q * q / (q * q - 1) * (1 if r % q == 0 else 1 - 1 / (q * (q - 1)))
    assert np.mean(vals) == pytest.approx(want, abs=4 * q**3 / Q)


@pytest.mark.parametrize("r", [0, 1, 2, 3])
def test_class_number_average_over_prime_pairs(r):
    levels = prime_levels(300, 500)
    ps = primes(3 * 800)
    N, p = np.meshgrid(levels, ps, indexing="ij")
    keep = (r * r * N < 4 * p) & (p != N)
    N, p = N[keep], p[keep]
    D = N * (4 * p - r * r * N)
    H = table(int(D.max()))
    want = math.pi**2 / 6 * (1 if r == 0 else ARTIN * nu_prime(r))
    assert np.mean(math.pi * H[D] / np.sqrt(D)) == pytest.approx(want, rel=0.015)


@pytest.mark.parametrize("k", [2, 4])
def test_prime_density_near_zero(k):
    y = np.array([0.01, 0.1, 0.24])
    want = 2 * math.pi * np.sqrt(y) / (k - 1) - 12 * (k == 2) * y
    assert np.allclose(density(k, y, prime=True), want)


@pytest.mark.parametrize("k", [2, 4, 6])
def test_prime_levels_follow_the_prime_density(k):
    edges = np.linspace(0, 2.5, 11)
    levels = prime_levels(300, 400)
    data, sq = murmuration(k, levels, edges)
    _, pr = murmuration(k, levels, edges, prime=True)
    assert np.abs(data - pr).max() < 0.15
    assert np.sqrt(np.mean((data - pr) ** 2)) < 0.25 * np.sqrt(np.mean((data - sq) ** 2))
    assert data @ pr / (pr @ pr) == pytest.approx(1, abs=0.05)
