import math

import mpmath
import numpy as np
import pytest

from zeta_explorer import bogomolny as bk
from zeta_explorer.explicit import primes
from zeta_explorer.spacing import gue_spacing, montgomery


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


def test_cue_two_is_exact():
    s = np.linspace(0.05, 1.95, 12)
    exact = np.sin(np.pi * s / 2) ** 2
    assert bk.cue_spacing(s, 2.0, s_max=1.999) == pytest.approx(exact, abs=1e-9)


def test_cue_tends_to_gue():
    s = np.linspace(0, 3.5, 15)
    assert np.max(np.abs(bk.cue_spacing(s, 400.0) - gue_spacing(s))) < 1e-5


def test_cue_spacing_normalized():
    s = np.linspace(0, 4, 4001)
    p = bk.cue_spacing(s, bk.n_eff(1e12))
    assert np.trapezoid(p, s) == pytest.approx(1, abs=1e-6)
    assert np.trapezoid(s * p, s) == pytest.approx(1, abs=1e-6)


def test_spacing_correction():
    s = np.array([0.05, 0.1])
    assert bk.spacing_correction(s) == pytest.approx(-(np.pi**2) / 3 * s**2, abs=2e-3)
    x = np.linspace(0, 4, 4001)
    q = bk.spacing_correction(x)
    assert abs(np.trapezoid(q, x)) < 1e-4
    assert abs(np.trapezoid(x * q, x)) < 1e-4
    p10 = bk.cue_spacing(x, 10.0)
    assert np.max(np.abs(gue_spacing(x) + q / 100 - p10)) < 5e-4


def test_n_eff():
    L = math.log(5e6 / (2 * math.pi))
    assert bk.n_eff(5e6) == pytest.approx(L / math.sqrt(12 * 1.57314), rel=1e-5)


def test_measure_small():
    m = bk.measure(10**6, 20_000, chunk=10_000, u_max=2.0, bins=20, ells=(1, 4), workers=2)
    assert m["zeros"] >= 19_990
    assert len(m["t"]) == 2
    x = (m["edges"][1:] + m["edges"][:-1]) / 2
    pred = bk.binned(m["edges"], m["t"].mean(), P=10**4)
    assert np.max(np.abs(m["density"] - pred)) < 0.1
    assert np.all(m["density"][:2] < 0.1)
    assert np.abs(m["density"][x > 1.2].mean() - 1) < 0.05
    assert np.all((m["s2"] > 0.2) & (m["s2"] < 0.6))
    widths = np.diff(m["gap_edges"])
    assert np.sum(m["gap_density"] * widths) == pytest.approx(1)
    assert len(m["gap_err"]) == len(widths)


def test_measure_segmented_matches():
    args = dict(chunk=5_000, u_max=2.0, bins=20, ells=(1, 4), workers=2)
    a = bk.measure(10**6, 10_000, **args)
    b = bk.measure(10**6, 10_000, segmented=True, **args)
    assert a["zeros"] == b["zeros"]
    assert b["density"] == pytest.approx(a["density"], abs=1e-12)
    assert b["s2"] == pytest.approx(a["s2"], abs=1e-12)


def test_q_constant():
    P = 10**6
    tail = (math.log(P) ** 2 + 2 * math.log(P) + 2) / P
    assert bk.q_const(P) + tail == pytest.approx(2.3158463849, abs=2e-6)


def test_kappa_from_r2():
    s = np.linspace(0.05, 2.45, 25)
    shape = -math.pi * s * np.sin(2 * math.pi * s) / 6
    fits = []
    for t in (1e200, 1e300):
        N = bk.n_eff(t)
        cue = 1 - np.sinc(s) ** 2 - np.sin(math.pi * s) ** 2 / (3 * N**2)
        d3 = (bk.r2(s, t) - cue) * N**3
        fits.append((N, d3 @ shape / (shape @ shape)))
    (n1, k1), (n2, k2) = fits
    assert (n2 * k2 - n1 * k1) / (n2 - n1) == pytest.approx(bk.kappa(), rel=1e-3)


def test_r2_not_determinantal_at_fourth_order():
    d4 = []
    for t in (1e200, 1e300):
        N = bk.n_eff(t)
        K = bk._rz_term(np.array([1.0]), bk.rz_beta(t)) / N**2
        d4.append(float((bk.r2(1.0, t) - 1 + K[0] ** 2) * N**4))
    assert d4[1] == pytest.approx(d4[0], rel=2e-3)
    assert d4[1] > 3


def test_rz_slope_is_derivative():
    beta, eps = 1.3, 1e-4
    for s in (0.4, 1.1, 2.7):
        up, down = (
            bk.kernel_gap(s, lambda d, e=e: np.sinc(d) + e * bk._rz_term(d, beta))
            for e in (eps, -eps)
        )
        assert bk.rz_gap_slope(s, beta) == pytest.approx((up - down) / (2 * eps), rel=1e-6)


def test_rescaled_correction():
    s = np.array([0.05, 0.1])
    assert bk.spacing_correction(s, 1.25) == pytest.approx(-1.25 * np.pi**2 / 3 * s**2, abs=3e-3)
    x = np.linspace(0, 4, 4001)
    q = bk.spacing_correction(x, 1.25)
    assert abs(np.trapezoid(q, x)) < 1e-4
    assert abs(np.trapezoid(x * q, x)) < 1e-4


def test_cue_fourth_order():
    s = np.linspace(0.05, 3.5, 70)
    for N in (20.0, 40.0):
        gap = bk.cue_spacing(s, N) - gue_spacing(s) - bk.spacing_correction(s) / N**2
        assert np.max(np.abs(gap)) * N**4 == pytest.approx(0.55, abs=0.01)


def test_rz_spacing():
    t = 1e12
    assert bk.rz_beta(t) == pytest.approx(1 + bk.kappa() / bk.n_eff(t))
    s = np.linspace(0, 4, 4001)
    p = bk.rz_spacing(s, t)
    assert np.trapezoid(p, s) == pytest.approx(1, abs=1e-6)
    assert np.trapezoid(s * p, s) == pytest.approx(1, abs=1e-6)
