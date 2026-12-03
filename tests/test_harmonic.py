import mpmath
import numpy as np
import pytest

from zeta_explorer.harmonic import (
    bessel_sums,
    gaussian,
    petersson_sums,
    sharp,
)
from zeta_explorer.hecke import eigenforms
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
