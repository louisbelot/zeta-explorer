import math

import mpmath
import numpy as np
import pytest

from zeta_explorer import bogomolny as bk
from zeta_explorer.explicit import primes
from zeta_explorer.spacing import montgomery


def reference(x, L, P):
    with mpmath.workdps(40):
        L = mpmath.mpf(L)
        r = 2 * mpmath.pi * mpmath.mpf(x) / L
        s = mpmath.mpc(1, r)
        z0, z1, z2 = (mpmath.zeta(s, 1, k) for k in range(3))
        A, B = mpmath.mpf(1), mpmath.mpf(0)
        for p in primes(P).tolist():
            pr = mpmath.power(p, -1j * r)
            A *= (1 - pr / p) * (1 - 2 / mpmath.mpf(p) + pr / p) / (1 - 1 / mpmath.mpf(p)) ** 2
            B += (mpmath.log(p) / (p / pr - 1)) ** 2
        F = mpmath.re((z2 * z0 - z1**2) / z0**2 + mpmath.exp(-1j * r * L) * abs(z0) ** 2 * A - B)
        return float(1 + 2 * F / L**2)


@pytest.mark.parametrize("L", [20.0, 460.0])
@pytest.mark.parametrize("x", [3e-4, 0.01, 0.37, 1.8])
def test_matches_mpmath(x, L):
    got = bk.r2(np.array([x]), 2 * math.pi * math.exp(L), P=1000)[0]
    assert got == pytest.approx(reference(x, L, 1000), rel=1e-7, abs=1e-12)


@pytest.mark.parametrize("t", [1e6, 1e12, 1e100])
def test_vanishes_at_zero(t):
    x = np.array([0.0, 1e-4, 1e-3])
    v = bk.r2(x, t)
    assert v[0] == 0
    assert v[1] < 4e-8 and v[2] < 4e-6


def test_lambda():
    assert bk.lam() == pytest.approx(1.57314, abs=2e-5)


def test_effective_matrix_size():
    t = 1e300
    L = math.log(t / (2 * math.pi))
    x = np.array([1e-3])
    c = bk.r2(x, t) / montgomery(x)
    assert (1 - c[0]) * L**2 / 12 == pytest.approx(bk.lam(), rel=0.01)


def test_montgomery_limit():
    x = np.linspace(0.05, 3, 60)
    assert np.max(np.abs(bk.r2(x, 1e300) - montgomery(x))) < 1e-3
    assert np.max(np.abs(bk.r2(x, 1e12) - montgomery(x))) > 5e-3


def test_binned_is_bin_average():
    edges = np.array([0.1, 0.3, 0.8])
    got = bk.binned(edges, [1e9], P=10**4)
    for k in range(2):
        x = np.linspace(edges[k], edges[k + 1], 2001)
        assert got[k] == pytest.approx(np.trapezoid(bk.r2(x, 1e9, P=10**4), x) / np.ptp(x))


def test_number_variance_gue():
    x = np.linspace(0, 40, 40001)
    ell = np.array([0.3, 1, 2.5, 7, 20])
    got = bk.number_variance(ell, x, montgomery(x))
    assert got == pytest.approx(bk.gue_number_variance(ell), abs=1e-6)