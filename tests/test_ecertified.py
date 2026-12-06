import numpy as np
import pytest

from zeta_explorer.ecertified import Rule, certify, isolate, matches, refine
from zeta_explorer.elliptic import Curve, EllipticL, central, hardy_z, low_zeros
from zeta_explorer.selfdual import SelfDual, turing

E11 = Curve(0, -1, 1, 0, 0)
E37 = Curve(0, 0, 1, -1, 0)
LMFDB_11A = [6.362613894713089, 8.603539619290756, 10.035509097181079, 11.451258610345211,
             13.568639057129995, 15.914072603300384]
LMFDB_37A = [5.003170014006659, 6.870391216954432, 8.014330807872879]


@pytest.fixture(scope="module")
def cert11():
    return certify(EllipticL(E11), 16.0)


@pytest.fixture(scope="module")
def cert37():
    return certify(EllipticL(E37), 8.5)


@pytest.mark.parametrize("d", [1, 8, -3, 89])
def test_rule_against_hardy_z(d):
    L = EllipticL(E11, d)
    r = Rule(L, 12.0)
    t = np.array([0.4, 2.7, 6.1, 11.3])
    gamma = np.sqrt(np.pi * t / np.sinh(np.pi * t))
    z = np.array([2 * float(r.value(x)) for x in t]) / (float(r.A) * gamma)
    assert z == pytest.approx(hardy_z(t, L), abs=1e-9)
    assert r.hardy(t) == pytest.approx(z, abs=1e-8)


@pytest.mark.parametrize("d", [1, -7])
def test_ball_contains_float(d):
    r = Rule(EllipticL(E11, d), 12.0)
    for t in (1.3, 9.8):
        v = r.value(t)
        assert float(v.rad()) < 1e-25
        assert abs(float(v.mid()) - r.values(np.array([t]))[0]) < 1e-12


@pytest.mark.parametrize("E, d", [(E11, 1), (E11, 8), (E37, 1)])
def test_central_moment(E, d):
    L = EllipticL(E, d)
    r = Rule(L, 8.0)
    m, s, rad = r.central()
    assert m == (1 - L.root_number) // 2 and rad == 0
    mu = r.moment(m)
    assert float(mu) == pytest.approx(float(r.A) * central(L) / 2, rel=1e-10)
    assert s == np.sign(float(mu))


def test_rule_refuses_past_range():
    r = Rule(EllipticL(E11), 5.0)
    with pytest.raises(ValueError, match="past the range"):
        r.value(6.0)


def test_11a_against_lmfdb(cert11):
    assert cert11.complete and cert11.central == 0
    assert cert11.count(16.0) == 6
    for (lo, hi), g in zip(cert11.low(), LMFDB_11A, strict=True):
        assert lo <= g <= hi and hi - lo < 1e-9


def test_37a_rank_one(cert37):
    assert cert37.complete and cert37.central == 1
    assert cert37.count(8.5) == 3
    for (lo, hi), g in zip(cert37.low(), LMFDB_37A, strict=True):
        assert lo <= g <= hi


def test_count_rejects_bad_heights(cert11):
    with pytest.raises(ValueError, match="only up to"):
        cert11.count(cert11.t1 + 1)
    lo, hi = cert11.zeros[0]
    with pytest.raises(ValueError, match="inside"):
        cert11.count((lo + hi) / 2)


def test_dropped_zero_is_missing(cert11):
    L = cert11.L
    sd = SelfDual(L.an, L.conductor, (0.5, 1.5), eps=1, central=0)
    full = [hi for _, hi in cert11.zeros]
    t1, t2 = cert11.turing.t1, cert11.turing.t2
    base = turing(sd, full, t1, t2)
    cut = turing(sd, full[:3] + full[4:], t1, t2)
    assert base.complete
    assert cut.missing - base.missing == pytest.approx(1, abs=1e-12)
    assert not cut.complete


@pytest.mark.parametrize("d", [-7, 61, -95])
def test_twist_low_zeros_certified(d):
    L = EllipticL(E11, d)
    lz = low_zeros(L, 3.5)
    c = certify(L, float(lz.t[-1]) + 0.05, window=8.0)
    assert c.complete
    low = c.low()
    assert len(low) == len(lz.t)
    for (lo, hi), g in zip(low, lz.t, strict=True):
        assert lo - 1e-8 <= g <= hi + 1e-8


def test_isolating_intervals_alternate():
    L = EllipticL(E11, 5)
    r = Rule(L, 14.0)
    m, s0, _ = r.central()
    zs = isolate(r, s0, 14.0)
    for i, (lo, hi) in enumerate(zs):
        want = s0 * (-1) ** (i + 1)
        assert r.sign(hi) == want
        a, b = refine(r, lo, hi, -want, tol=1e-6)
        assert b - a <= 1e-6 and lo <= a < b <= hi



def test_rank_three_moment_contains_zero():
    L = EllipticL(E11, -824)
    for prec, tol in ((192, 1e-34), (256, 1e-48)):
        assert Rule(L, 6.0, prec=prec, tol=tol).moment(1).contains(0)


@pytest.mark.parametrize("d, rank", [(-47, 2), (-824, 3)])
def test_central_cluster_by_rouche(d, rank):
    L = EllipticL(E11, d)
    lz = low_zeros(L, 3.5)
    c = certify(L, float(lz.t[-1]) + 0.05, window=8.0)
    assert c.central == rank and c.cluster == 1e-8 and c.complete
    assert matches(c, lz.t) < 1e-8
