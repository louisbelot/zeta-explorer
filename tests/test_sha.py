import math

import numpy as np
import pytest

from zeta_explorer.elliptic import Curve, EllipticL, low_zeros, zeros_below
from zeta_explorer.sha import (
    Twist,
    agm,
    bsd,
    compare,
    even_twists,
    family,
    period,
    profile,
    real_period,
    sha_test,
    tamagawa,
    torsion_bound,
)

E11 = Curve(0, -1, 1, 0, 0)
E11A1 = Curve(0, -1, 1, -10, -20)
E37 = Curve(0, 0, 1, -1, 0)


def test_agm_against_gauss():
    assert agm(1.0, math.sqrt(2)) == pytest.approx(1.1981402347355922, rel=1e-15)


@pytest.mark.parametrize("E, omega", [
    (E11, 6.3460465213977671),
    (E11A1, 1.2692093042795534),
    (E37, 5.9869172924639192),
])
def test_real_period_against_lmfdb(E, omega):
    assert real_period(E.c4, E.c6) == pytest.approx(omega, rel=1e-13)


def test_c6_of_11a3():
    assert E11.c4**3 - E11.c6**2 == 1728 * E11.discriminant


@pytest.mark.parametrize("d", [5, 13, 37, 89, 1201])
def test_real_twists_scale_the_period(d):
    assert period(EllipticL(E11, d)) * math.sqrt(d) == pytest.approx(
        period(EllipticL(E11)), rel=1e-12)


def test_imaginary_twists_share_one_period():
    ref = period(EllipticL(E11, -3)) * math.sqrt(3)
    for d in (-15, -23, -31, -59, -991):
        assert period(EllipticL(E11, d)) * math.sqrt(-d) == pytest.approx(ref, rel=1e-12)


def test_bsd_for_11a3_itself():
    b = bsd(EllipticL(E11), torsion=5)
    assert b.value == pytest.approx(0.2538418608559107, rel=1e-12)
    assert (b.tamagawa, b.sha) == (1, 1)


def test_bsd_for_11a1_itself():
    b = bsd(EllipticL(E11A1), torsion=5)
    assert (b.tamagawa, b.sha) == (5, 1)


def test_torsion_bound():
    assert torsion_bound(EllipticL(E11)) == 5
    assert torsion_bound(EllipticL(E11, -3)) == 1
    with pytest.raises(ValueError, match="bound"):
        bsd(EllipticL(E11))


def test_tamagawa_at_primes_dividing_d():
    assert tamagawa(EllipticL(E11, -91)) == 4
    assert tamagawa(EllipticL(E11, 53)) == 4
    assert tamagawa(EllipticL(E11, -67)) == 1


def test_tamagawa_counts_split_multiplicative():
    for d in (5, -3, 13, -15, 17, -19):
        L = EllipticL(E11A1, d)
        split = L.an(11)[11] == 1
        assert (tamagawa(L) % 5 == 0) == split


def test_even_d_periods():
    omega = period(EllipticL(E11))
    for d in (12, 28, 60, 1228):
        assert period(EllipticL(E11, d)) * math.sqrt(d) == pytest.approx(omega, rel=1e-12)
    for d in (8, 24, 40, 56):
        assert period(EllipticL(E11, d)) * math.sqrt(d) == pytest.approx(2 * omega, rel=1e-12)
    ref = period(EllipticL(E11, -3)) * math.sqrt(3)
    for d, k in ((-4, 1), (-20, 1), (-8, 2), (-24, 2)):
        assert period(EllipticL(E11, d)) * math.sqrt(-d) == pytest.approx(k * ref, rel=1e-12)


def test_even_twists_listed_on_request():
    odd = {L.d for L in even_twists(E11, 60)}
    both = {L.d for L in even_twists(E11, 60, even=True)}
    assert odd == {d for d in both if d % 2}
    assert {-4, 12, 56, -56, 60} <= both


def test_sha_is_a_square_for_even_d():
    bs = [bsd(L) for L in even_twists(E11, 1500, even=True) if L.d % 2 == 0]
    shas = [b.sha for b in bs if b.sha is not None]
    assert len(shas) > 80
    assert all(math.isqrt(s) ** 2 == s for s in shas)
    assert {1, 4, 9} <= set(shas)
    assert {b.tamagawa for b in bs if b.sha is not None} >= {1, 2, 4}


def test_even_d_isogeny_invariant():
    for L in even_twists(E11, 400, even=True):
        if L.d % 2 == 0:
            a, b = bsd(L), bsd(EllipticL(E11A1, L.d))
            if a.sha is not None:
                assert a.sha * a.omega * a.tamagawa == pytest.approx(
                    b.sha * b.omega * b.tamagawa, rel=1e-9)


def test_odd_sign_refused():
    with pytest.raises(ValueError, match="odd sign"):
        bsd(EllipticL(E11, -7))


def test_sha_is_a_square_in_every_rank_zero_twist():
    shas = [b.sha for L in even_twists(E11, 1200) if (b := bsd(L)).sha is not None]
    assert len(shas) > 150
    assert all(s > 0 and math.isqrt(s) ** 2 == s for s in shas)
    assert {4, 9, 25} <= set(shas)


def test_waldspurger_value_is_a_square():
    for L in even_twists(E11, 1200):
        b = bsd(L)
        if b.sha is not None:
            assert math.isqrt(b.n) ** 2 == b.n
            assert b.tamagawa in (1, 4, 16)


def test_family_matches_direct_zeros():
    tw = family(E11, 80, workers=2)
    assert [t.d for t in tw] == sorted((t.d for t in tw), key=abs)
    t = next(t for t in tw if t.d == -67)
    assert t.sha == 9
    assert np.allclose(t.x, low_zeros(EllipticL(E11, -67), 3.0).x)
    assert -47 not in [t.d for t in tw]
    assert min(abs(t.d) for t in tw) == 5


def test_rank_two_twists_have_no_sha():
    for d in (-47, -103):
        L = EllipticL(E11, d)
        assert bsd(L).sha is None
        assert zeros_below(L, 2.0).rank == 2


def test_bsd_is_isogeny_invariant():
    ratios = set()
    for L in even_twists(E11, 300):
        a, b = bsd(L), bsd(EllipticL(E11A1, L.d))
        if a.sha is not None:
            assert a.sha * a.omega * a.tamagawa == pytest.approx(
                b.sha * b.omega * b.tamagawa, rel=1e-9)
            ratios.add(round(a.omega / b.omega, 9))
    assert ratios == {1.0, 5.0}


def test_compare_finds_a_planted_shift():
    rng = np.random.default_rng(1)
    keys = rng.integers(0, 5, 800)
    lab = rng.random(800) < 0.3
    v = keys + rng.normal(0, 1, 800) + 0.4 * lab
    c = compare(v, lab, keys.tolist(), draws=2000)
    assert c.diff == pytest.approx(0.4, abs=0.2)
    assert c.p < 0.01
    assert (c.a, c.b) == (int((~lab).sum()), int(lab.sum()))


def test_compare_null_is_calibrated():
    rng = np.random.default_rng(2)
    ps = []
    for seed in range(40):
        keys = rng.integers(0, 4, 200)
        lab = rng.random(200) < 0.5
        v = 3.0 * keys + rng.normal(0, 1, 200)
        ps.append(compare(v, lab, keys.tolist(), draws=400, seed=seed).p)
    assert 0.3 < np.mean(ps) < 0.7


def test_strata_remove_a_confounder():
    rng = np.random.default_rng(3)
    keys = rng.integers(0, 3, 1500)
    lab = rng.random(1500) < 0.15 + 0.3 * keys
    v = keys + rng.normal(0, 0.5, 1500)
    assert compare(v, lab, [0] * 1500, draws=500).p < 0.01
    assert compare(v, lab, keys.tolist(), draws=500).p > 0.01


def test_sha_test_on_real_twists():
    tw = []
    for L in even_twists(E11, 400):
        b = bsd(L)
        if b.sha is not None:
            tw.append(Twist(b, np.array([1.0, 2.0, 3.0]) + (b.sha > 1)))
    c = sha_test(tw, by_value=False, draws=200)
    assert c.diff == pytest.approx(1.0)


def test_profile_groups_by_sign_and_value():
    tw = []
    for L in even_twists(E11, 2000):
        b = bsd(L)
        if b.sha is not None:
            tw.append(Twist(b, np.array([1.0, 2.0, 3.0]) + 0.1 * math.log(b.n)))
    prof = profile(tw, min_count=5)
    for p in prof.values():
        assert np.all(np.diff(p.value) > 0)
        assert np.all(p.count >= 5)
    lo, hi = prof[False], prof[True]
    assert hi.mean.mean() > lo.mean.mean()
