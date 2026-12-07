import numpy as np
import pytest

from zeta_explorer.characters import factor, is_fundamental, kronecker
from zeta_explorer.elliptic import Curve
from zeta_explorer.tate import change, reduce, tate, twist, twist_reduction, val

E11 = Curve(0, -1, 1, 0, 0)
E11A1 = Curve(0, -1, 1, -10, -20)


def test_val():
    assert val(96, 2) == 5
    assert val(7, 2) == 0


def test_change_keeps_c4_c6_up_to_u():
    E = change(E11A1, r=3, s=-2, t=5)
    assert (E.c4, E.c6, E.discriminant) == (E11A1.c4, E11A1.c6, E11A1.discriminant)
    big = Curve(*(a * 2**k for a, k in zip((0, -1, 1, -10, -20), (1, 2, 3, 4, 6), strict=True)))
    assert change(big, u=2) == E11A1
    with pytest.raises(ValueError, match="divide"):
        change(E11A1, u=2)


def test_twist_model_discriminant():
    for d in (-4, 8, -7, 13):
        assert twist(E11, d).discriminant == 4096 * d**6 * E11.discriminant


@pytest.mark.parametrize("E, p, kodaira, f, c", [
    (E11, 11, "I1", 1, 1),
    (E11A1, 11, "I5", 1, 5),
    (Curve(0, 0, 1, -1, 0), 37, "I1", 1, 1),
    (Curve(0, 0, 0, -1, 0), 2, "III", 5, 2),
    (Curve(0, 0, 1, 0, -7), 3, "IV*", 3, 3),
])
def test_known_curves(E, p, kodaira, f, c):
    loc = tate(E, p)
    assert (loc.kodaira, loc.f, loc.c, loc.scale) == (kodaira, f, c, 0)


@pytest.mark.parametrize("E, N", [
    (Curve(0, 0, 0, -1, 0), 32),
    (Curve(0, 0, 0, 0, 1), 36),
    (Curve(0, 0, 1, 0, -7), 27),
    (Curve(1, 0, 1, 4, -6), 14),
])
def test_conductors(E, N):
    assert reduce(E).conductor == N


def test_non_minimal_model_is_rescaled():
    big = Curve(*(a * 3**k for a, k in zip((0, -1, 1, -10, -20), (1, 2, 3, 4, 6), strict=True)))
    R = reduce(big)
    assert [(loc.p, loc.scale) for loc in R.locals] == [(3, 1), (11, 0)]
    assert (R.c4, R.c6) == (E11A1.c4, E11A1.c6)
    assert R.tamagawa == 5


def test_twist_conductor_is_11_d_squared():
    for d in range(-600, 601):
        if d not in (0, 1) and d % 11 and is_fundamental(d):
            assert twist_reduction(E11, d).conductor == 11 * d * d


def test_types_at_2():
    for d, kodaira, v in ((5, "I0", 0), (-4, "II*", 12), (12, "II*", 12), (8, "II", 6),
                          (-24, "II", 6)):
        loc = twist_reduction(E11, d).locals[0]
        assert (loc.p, loc.kodaira, loc.v, loc.c) == (2, kodaira, v, 1)


def test_i0_star_count_matches_the_cubic():
    b2, b4, b6, _ = E11.b
    for d in (-91, 53, -67, 1005, -4 * 71):
        R = twist_reduction(E11, d)
        for loc in R.locals:
            if loc.p > 2 and d % loc.p == 0:
                x = np.arange(loc.p)
                roots = np.count_nonzero((4 * x**3 + b2 * x**2 + 2 * b4 * x + b6) % loc.p == 0)
                assert (loc.kodaira, loc.f, loc.c) == ("I0*", 2, 1 + roots)


def test_in_star_loop():
    loc = tate(twist(E11A1, -11), 11)
    assert (loc.kodaira, loc.f) == ("I5*", 2)
    assert loc.v == 11
    assert loc.c in (2, 4)


def test_ogg_and_minimality_on_twists():
    for d in (-4, 8, -8, 12, -20, 24, 28, -40, 56, -84):
        R = twist_reduction(E11, d)
        u = 2 if d % 8 else 4
        assert R.discriminant == 4096 * d**6 * E11.discriminant // u**12
        for loc in R.locals:
            assert loc.components >= 1
        assert {p for p, _ in factor(abs(R.discriminant))} == {loc.p for loc in R.locals if loc.v}


@pytest.mark.parametrize("d, N, kodaira", [(-4, 112, "I10*"), (8, 448, "I14*"), (-8, 448, "I14*"),
                                           (-3, 126, "I6"), (5, 350, "I6")])
def test_multiplicative_at_2_twisted(d, N, kodaira):
    E14 = Curve(1, 0, 1, 4, -6)
    R = reduce(twist(E14, d), [2, 3, 5, 7])
    assert R.conductor == N
    assert R.locals[0].kodaira == kodaira
    assert (R.locals[-1].c == 3) == (kronecker(d, 7) == 1)
