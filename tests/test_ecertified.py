import numpy as np
import pytest

from zeta_explorer.ecertified import Rule, isolate, refine
from zeta_explorer.elliptic import Curve, EllipticL, central, hardy_z

E11 = Curve(0, -1, 1, 0, 0)
E37 = Curve(0, 0, 1, -1, 0)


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
