import math

import mpmath
import numpy as np
import pytest

from zeta_explorer import murmur
from zeta_explorer.harmonic import (
    atoms,
    bessel_sums,
    gaussian,
    murmuration,
    natural_atom,
    nu,
    petersson_sums,
    predicted,
    sharp,
)
from zeta_explorer.hecke import eigenforms
from zeta_explorer.murmur import conductor
from zeta_explorer.symfamily import harmonic_weight
from zeta_explorer.sympower import petersson as delta_norm


def _one(v):
    return np.array([v]), np.ones(1)


@pytest.mark.parametrize("x", [5.0, 12.5, 700.0, 880.0, 899.5, 1000.0])
def test_bessel_window_against_mpmath(x):
    ls = np.array([11, 15, 899, 903, 1001])
    ref = sum(mpmath.besselj(int(v), x) for v in ls)
    assert bessel_sums(np.array([x]), (ls, np.ones(5)))[0] == pytest.approx(float(ref), abs=1e-15)


def test_bessel_survives_rescaling():
    ls = np.array([60, 80, 3001])
    for v, w in ((60, [1.0, 0, 0]), (80, [0, 1.0, 0])):
        got = bessel_sums(np.array([50.0]), (ls, np.array(w)))[0]
        assert got == pytest.approx(float(mpmath.besselj(v, 50)), rel=1e-13)


def test_delta_weight_from_its_norm():
    w = mpmath.gamma(11) / ((4 * mpmath.pi) ** 11 * delta_norm())
    assert petersson_sums(np.array([1]), _one(11))[0] == pytest.approx(float(w), rel=1e-13)


@pytest.mark.parametrize("k", [24, 30, 36, 46])
def test_signed_harmonic_sums_match_eigenforms(k):
    F = eigenforms(k)
    w = np.array([harmonic_weight(f) for f in F])
    ps = F[0].p[:30]
    lam = np.array([f.lam[:30] for f in F])
    ref = (-1) ** (k // 2) * (w[:, None] * lam).sum(axis=0)
    np.testing.assert_allclose(petersson_sums(ps, _one(k - 1)), ref, rtol=0, atol=1e-12)


def test_windows():
    ls, w = sharp(1001, 9, 1)
    assert list(ls + 1) == [994, 998, 1002, 1006, 1010] and w.sum() == 5
    ls, w = gaussian(1000, 10)
    assert ls[0] + 1 == 940 and ls[-1] + 1 == 1060 and w.max() == 1.0


def test_truncation_in_c_is_invisible():
    ps = np.array([10007, 50021, 99991])
    win = sharp(1000, 100)
    np.testing.assert_allclose(petersson_sums(ps, win, tol=1e-40),
                               petersson_sums(ps, win), rtol=0, atol=1e-15)


def test_silent_below_the_first_atom():
    m = murmuration(1000, sharp(1000, 100), [0.2, 0.6, 0.7])
    assert abs(m[0]) < 1e-15 and abs(m[1]) < 1e-9


@pytest.mark.parametrize(("K", "H", "delta", "tol"), [
    (1000, 100, None, 0.11),
    (4000, 300, 0, 0.06),
    (4000, 300, 1, 0.04),
    (4000, 300, None, 0.04),
])
def test_data_against_finite_window(K, H, delta, tol):
    e = np.arange(0.2, 2.0001, 0.1)
    m = murmuration(K, sharp(K, H, delta), e)
    p = predicted(K, sharp(K, H, delta), e)
    assert p.max() > 2.2 and np.abs(m - p).max() < tol


def test_cumulative_data_is_the_staircase():
    K, e = 2000, np.linspace(0, 40, 801)
    cm = np.cumsum(murmuration(K, sharp(K, 50), e) * np.diff(e))
    for y in (0.9, 1.2, 3.5, 4.5, 8.0, 10.0, 15.0, 30.0, 40.0):
        assert cm[round(y / 0.05) - 1] == pytest.approx(nu(0, y), abs=0.2)
    assert cm[round(0.9 / 0.05) - 1] < 1e-5


def test_gaussian_window():
    K, M = 1000, 40
    N = conductor(K)
    for A, B in ((0.005, 0.01), (0.01, 0.03)):
        e = np.array([A, B]) * K * K / N
        assert murmuration(K, gaussian(K, M), e)[0] == pytest.approx(
            predicted(K, gaussian(K, M), e)[0], rel=0.01)


def test_atoms():
    y, w = atoms(40)
    assert list(y) == [1, 4, 9, 25, 36]
    np.testing.assert_allclose(w, [1, 2, 1.5, 1.25, 3])
    assert nu(0.5, 1.5) == 1 and nu(10, 24) == 0 and nu(1, 4) == 1.5


def test_mean_density_is_one_over_two_root_y():
    for X in (1000, 10000):
        assert nu(0, X * X + 0.5) / X == pytest.approx(1, abs=4e-3)
    assert math.isclose(nu(0, 40), 8.75)


def test_natural_atoms_from_the_symmetric_square():
    y, w, _ = murmur.atoms(0.2, 4.5, 50)
    for q, a in [(1, 1), (2, 1), (1, 2), (3, 2), (2, 3), (6, 5)]:
        i = np.argmin(np.abs(y - (q / a) ** 2))
        assert natural_atom(q, a, 20000) == pytest.approx(w[i], abs=1e-6)
