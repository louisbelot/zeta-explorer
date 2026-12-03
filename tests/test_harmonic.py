import mpmath
import numpy as np
import pytest

from zeta_explorer.harmonic import (
    bessel_sums,
    gaussian,
    sharp,
)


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


def test_windows():
    ls, w = sharp(1001, 9, 1)
    assert list(ls + 1) == [994, 998, 1002, 1006, 1010] and w.sum() == 5
    ls, w = gaussian(1000, 10)
    assert ls[0] + 1 == 940 and ls[-1] + 1 == 1060 and w.max() == 1.0
