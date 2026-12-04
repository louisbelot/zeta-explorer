import math

import mpmath
import numpy as np
import pytest

from zeta_explorer import hecke
from zeta_explorer.atkin import (
    cutoff,
    density,
    kloosterman,
    kloosterman_row,
    murmuration,
    petersson,
    prime_levels,
    twisted,
)
from zeta_explorer.characters import totient
from zeta_explorer.explicit import mobius
from zeta_explorer.newforms import dimension, eigensystems

PS = [2, 3, 5, 7, 11, 13, 17, 19, 23]


def _forms(k, N, C=3000):
    ms = [m for m in range(1, 40) if math.gcd(m, N) == 1][: dimension(k, N)]
    ps = [p for p in PS if p != N]
    a, eta = eigensystems(k, N, ms + ps)
    lam = a / np.array(ms + ps) ** ((k - 1) / 2)
    d = len(ms)
    w = np.linalg.solve(lam[:, :d].T, [petersson(k, N, 1, m, C) for m in ms])
    return w, eta, lam[:, d:], ps


def test_kloosterman_matches_the_direct_sum():
    for m, n, c in ((1, 1, 1), (1, 5, 12), (3, 7, 30), (2, 9, 49), (5, 5, 97)):
        assert kloosterman(m, n, c) == pytest.approx(hecke.kloosterman(m, n, c), abs=1e-9)
    row = kloosterman_row(36)
    assert np.allclose(row, [kloosterman(1, a, 36) for a in range(36)], atol=1e-9)


@pytest.mark.parametrize("k,N", [(6, 7), (8, 7), (10, 11)])
def test_level_petersson_is_consistent_off_the_diagonal(k, N):
    w, _, lam, ps = _forms(k, N)
    for i, p in enumerate(ps[:4]):
        assert petersson(k, N, 1, p, 3000) == pytest.approx(w @ lam[:, i], abs=1e-9)
    assert petersson(k, N, ps[0], ps[1], 3000) == pytest.approx(
        w @ (lam[:, 0] * lam[:, 1]), abs=1e-9)
    assert np.all(w > 0)


@pytest.mark.parametrize("k,N", [(6, 5), (6, 7), (8, 7), (10, 11), (6, 13)])
def test_twisted_petersson_weights_root_numbers(k, N):
    w, eta, lam, ps = _forms(k, N)
    eps = (-1) ** (k // 2) * eta
    got = twisted(k, np.full(len(ps), N), np.array(ps), 400) / np.sqrt(ps)
    assert np.allclose(got, (w * eps) @ lam, atol=1e-9)


def test_cutoff_bounds_the_tail():
    N, p = np.array([101, 103, 997]), np.array([389, 211, 3001])
    for k, tol in ((6, 1e-5), (8, 1e-7)):
        C = cutoff(k, 4.0, tol)
        assert np.abs(twisted(k, N, p, C) - twisted(k, N, p, 3 * C)).max() < tol


@pytest.mark.parametrize("k", [6, 10])
def test_density_against_mpmath(k):
    for y in (0.3, 1.7):
        ref = sum(mpmath.besselj(k - 1, 4 * mpmath.pi * mpmath.sqrt(y) / c) / (c * totient(c))
                  for c in range(1, 300) if mobius(c))
        want = 2 * mpmath.pi * mpmath.sqrt(y) * ref
        assert density(k, np.array([y]))[0] == pytest.approx(float(want), abs=1e-12)


def test_level_murmuration_follows_the_density():
    edges = np.linspace(0.25, 3, 12)
    data, pred = murmuration(8, prime_levels(700, 400), edges)
    assert np.abs(data - pred).max() < 0.05
    assert pred.min() < -0.5 and pred.max() > 2
