import dataclasses
import math

import mpmath
import numpy as np
import pytest

from zeta_explorer.elliptic import Curve, EllipticL
from zeta_explorer.pairs import (
    Cheb2,
    bonferroni,
    densities,
    family_locals,
    log_a,
    one_sums,
    pair_model,
    rmt_two_level,
    two_sums,
    zeta_line,
)
from zeta_explorer.ratios import twist_arithmetic, twist_density
from zeta_explorer.rmt import gap, odd_orthogonal_n

E11 = Curve(0, -1, 1, 0, 0)


def so_odd(n, a, b):
    S = lambda x: np.sin(n * x) / (2 * np.pi * np.sin(x / 2))  # noqa: E731
    d = lambda x: n / np.pi - S(2 * x)  # noqa: E731
    return d(a) * d(b) - (S(a - b) - S(a + b)) ** 2


@pytest.mark.parametrize("n", [1, 2, 4, 7])
def test_recipe_is_exact_for_so_odd(n):
    th1 = np.linspace(0.1, 3.0, 7)
    th2 = np.linspace(0.13, 3.03, 9)
    W = rmt_two_level(n, th1, th2)
    assert np.abs(W - so_odd(n, th1[:, None], th2[None, :])).max() < 1e-11


def so_odd_grid(n, k):
    h = math.pi / (k + 1)
    th1 = (np.arange(k) + 0.5) * h
    th2 = (np.arange(k) + 1.0) * h
    w1 = (2 * n - np.sin(2 * n * th1) / np.sin(th1)) / (2 * math.pi)
    return h, w1, rmt_two_level(n, th1, th2)


def test_bonferroni_brackets_the_gap():
    n, k = 3, 400
    h, w1, w2 = so_odd_grid(n, k)
    lo, hi = bonferroni(w1, w2, h)
    s = np.array([0.3, 0.6, 0.9, 1.2])
    idx = np.rint(math.pi * s / n / h).astype(int) - 1
    exact = 1 - gap(odd_orthogonal_n(n), (idx + 1) * h * n / math.pi)
    assert np.all(lo[idx] - 1e-4 <= exact) and np.all(exact <= hi[idx] + 1e-4)
    assert hi[idx[0]] - lo[idx[0]] < 0.01 < hi[idx[-1]] - lo[idx[-1]]


def test_bonferroni_is_exact_for_one_eigenvalue():
    h, w1, w2 = so_odd_grid(1, 600)
    lo, hi = bonferroni(w1, w2, h)
    s = (np.arange(600) + 1) * h
    assert np.abs(lo - hi).max() < 1e-10
    assert np.abs(hi - (s - np.sin(s)) / math.pi).max() < 1e-5


@pytest.mark.parametrize("u", [0.3j, -2.2j, 7.9j, 1e-3j])
def test_zeta_line(u):
    z, dz, d2z = zeta_line(10.0)(np.array([u]))
    with mpmath.workdps(30):
        s = 1 + mpmath.mpc(u)
        f = mpmath.zeta(s)
        f1 = mpmath.zeta(s, derivative=1)
        f2 = mpmath.zeta(s, derivative=2)
        expected = complex(f), complex(f1 / f), complex(f2 / f - (f1 / f) ** 2)
    for got, want in zip((z[0], dz[0], d2z[0]), expected, strict=True):
        assert abs(got - want) < 1e-10 * max(1, abs(want))


@pytest.fixture(scope="module")
def loc():
    return family_locals(E11, -1, 600)


def test_log_a_vanishes_on_the_diagonal(loc):
    a = (0.4j, -1.7j)
    assert abs(log_a(loc, a, a)[0]) < 1e-13
    assert abs(log_a(loc, (0.4j, 0.9j), (0.9j, 0.4j))[0]) < 1e-13


def test_derivatives_match_finite_differences(loc):
    a1, a2 = 0.7j, -1.9j
    g = (a1, a2)
    h = 1e-4
    D12, S1, S2 = (z[0] for z in two_sums(loc, a1, a2))

    def f(b1, b2):
        return log_a(loc, (b1, b2), g)[0]

    fd12 = (f(a1 + h, a2 + h) - f(a1 + h, a2 - h) - f(a1 - h, a2 + h)
            + f(a1 - h, a2 - h)) / (4 * h * h)
    fd1 = (f(-a1, a2 + h) - f(-a1, a2 - h)) / (2 * h)
    fd2 = (f(a1 + h, -a2) - f(a1 - h, -a2)) / (2 * h)
    assert D12 == pytest.approx(fd12, abs=1e-5)
    assert S1 == pytest.approx(fd1, abs=1e-6)
    assert S2 == pytest.approx(fd2, abs=1e-5)


@pytest.mark.parametrize("eta", [1, -1])
def test_one_level_pieces_match_hks(eta):
    t = np.array([0.3, -1.1, 4.0])
    a, lk = one_sums(family_locals(E11, eta, 3000), 1j * t)
    ra, rA = twist_arithmetic(E11, t, eta, 3000)
    assert np.abs(a - ra).max() < 1e-12
    assert np.abs(np.exp(lk) - rA).max() < 1e-12


def test_mixed_derivative_does_not_see_the_bad_prime():
    D = [two_sums(family_locals(E11, eta, 600), 0.5j, 1.3j)[0] for eta in (1, -1)]
    assert D[0] == pytest.approx(D[1], abs=1e-14)


@pytest.fixture(scope="module")
def model():
    return pair_model(E11, 0.6, P=400)


def test_model_matches_direct_evaluation(model):
    L = EllipticL(E11, 5997)
    x1 = (np.arange(12) + 0.5) * 0.05
    x2 = (np.arange(12) + 1.0) * 0.05
    w1, w2 = densities(model, L, x1, x2)
    full = {eta: family_locals(E11, eta, 400) for eta in (1, -1)}
    direct = dataclasses.replace(
        model, small=full, one={k: 0 * v for k, v in model.one.items()},
        two={k: Cheb2(0 * v.c, v.T) for k, v in model.two.items()})
    d1, d2 = densities(direct, L, x1, x2)
    assert np.abs(w1 - d1).max() < 1e-8
    assert np.abs(w2 - d2).max() < 1e-6
    assert np.abs(w1 - twist_density(E11, [L.d], x1, P=400)).max() < 1e-6


def test_pair_density_is_symmetric(model):
    L = EllipticL(E11, 5997)
    x1 = (np.arange(12) + 0.5) * 0.05
    x2 = (np.arange(12) + 1.0) * 0.05
    _, w = densities(model, L, x1, x2)
    _, wt = densities(model, L, x2, x1)
    assert np.abs(w - wt.T).max() < 1e-9 * np.abs(w).max()


def test_model_refuses_short_range(model):
    with pytest.raises(ValueError):
        densities(model, EllipticL(E11, 8), [0.5], [1.0])
