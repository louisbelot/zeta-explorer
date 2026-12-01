import itertools
import random

import pytest

from zeta_explorer.conic import (
    Disc,
    bad_primes,
    crt,
    depth_at_infinity,
    discs,
    fval,
    lattice,
    legendre,
    parametrize,
    pmod,
    ppow,
    qform,
    reduce_point,
    solve,
    split_square,
    sqrt_mod,
    val,
    weak_popov,
    weight,
    xgcd,
)
from zeta_explorer.gf import deg, norm, padd, pgcd, pmul, primes_dividing, psub


def rand(n, p, rng):
    return norm([rng.randrange(p) for _ in range(n)] + [rng.randrange(1, p)], p)


def test_xgcd_and_crt():
    p, rng = 7, random.Random(1)
    for _ in range(50):
        a, b = rand(rng.randrange(1, 6), p, rng), rand(rng.randrange(1, 6), p, rng)
        g, x, y = xgcd(a, b, p)
        assert padd(pmul(a, x, p), pmul(b, y, p), p) == g == pgcd(a, b, p)
    m1, m2 = (1, 0, 1), (3, 1)
    x, M = crt([((2, 5), m1), ((4,), m2)], p)
    assert M == pmul(m1, m2, p)
    assert pmod(x, m1, p) == (2, 5) and pmod(x, m2, p) == (4,)


@pytest.mark.parametrize("p", [3, 5, 7])
def test_sqrt_mod(p):
    rng = random.Random(p)
    for P in primes_dividing(pmul(pmul((1, 1), (1, 0, 1), p), (2, 1, 0, 1), p), p):
        for _ in range(20):
            x = rand(rng.randrange(0, deg(P)), p, rng)
            r = sqrt_mod(pmul(x, x, p), P, p)
            assert pmod(pmul(r, r, p), P, p) == pmod(pmul(x, x, p), P, p)
    assert sqrt_mod((2,), (0, 1), 3) is None


def test_split_square():
    p = 5
    a = pmul(pmul((1, 1), (1, 1), p), pmul((2, 0, 1), (3,), p), p)
    core, m = split_square(a, p)
    assert m == (1, 1)
    assert pmul(core, pmul(m, m, p), p) == a


@pytest.mark.parametrize("p", [3, 5, 7, 11])
def test_legendre(p):
    rng, solved = random.Random(p), 0
    for _ in range(80):
        a, b = rand(rng.randrange(0, 7), p, rng), rand(rng.randrange(0, 7), p, rng)
        try:
            x, y, z = legendre(a, b, p)
        except ValueError:
            continue
        solved += 1
        assert any((x, y, z))
        assert padd(pmul(a, pmul(x, x, p), p), pmul(b, pmul(y, y, p), p), p) == pmul(z, z, p)
    assert solved > 15


def test_legendre_refuses_insoluble():
    with pytest.raises(ValueError):
        legendre((2,), (0, 1), 3)


def _conics(p, n, seed):
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        c = tuple(rand(rng.randrange(0, 4), p, rng) for _ in range(3))
        try:
            out.append((c, solve(c, p)))
        except ValueError:
            continue
    return out


@pytest.mark.parametrize("p", [3, 5])
def test_parametrization_lies_on_the_conic(p):
    rng = random.Random(0)
    for c, P0 in _conics(p, 15, p):
        assert not qform(c, P0, p)
        phi = parametrize(c, P0, p)
        for _ in range(10):
            s, r = rand(rng.randrange(0, 3), p, rng), rand(rng.randrange(0, 3), p, rng)
            U = tuple(fval(f, s, r, p) for f in phi)
            assert any(U) and not qform(c, U, p)


def _inside(d: Disc, P, s, r, p):
    Pk = ppow(P, d.k, p)
    if d.chart == 0:
        return d.k == 0 or (not pmod(psub(r, pmul(d.center, s, p), p), Pk, p) and pmod(s, P, p))
    return not pmod(psub(s, pmul(d.center, r, p), p), Pk, p) and bool(pmod(r, P, p))


@pytest.mark.parametrize("p", [3, 5])
def test_discs_give_the_exact_common_factor(p):
    checked = 0
    for c, P0 in _conics(p, 6, 10 + p):
        phi = parametrize(c, P0, p)
        bad = bad_primes(phi, p)
        local = {P: discs(phi, P, p) for P in bad}
        for s, r in itertools.product(itertools.product(range(p), repeat=3), repeat=2):
            s, r = norm(s, p), norm(r, p)
            if not s and not r or deg(pgcd(s, r, p)) > 0:
                continue
            g = pgcd(fval(phi[0], s, r, p), fval(phi[1], s, r, p), p)
            g = pgcd(g, fval(phi[2], s, r, p), p)
            assert set(primes_dividing(g, p)) <= set(bad)
            for P in bad:
                ds = [d for d in local[P] if _inside(d, P, s, r, p)]
                assert max(ds, key=lambda d: d.k).e == val(g, P, p)
                checked += 1
    assert checked > 500


def test_depth_at_infinity_bounds_degrees():
    p, rng = 3, random.Random(4)
    for c, P0 in _conics(p, 10, 7):
        phi = parametrize(c, P0, p)
        beta = tuple(rng.randrange(0, 6) for _ in range(3))
        rho = depth_at_infinity(phi, beta, p)
        tight = False
        for s, r in itertools.product(itertools.product(range(p), repeat=3), repeat=2):
            s, r = norm(s, p), norm(r, p)
            if not s and not r:
                continue
            m = max(deg(x) for x in (s, r) if x)
            h = max(deg(fval(f, s, r, p)) - b for f, b in zip(phi, beta, strict=True))
            assert h >= 2 * m - rho
            tight |= h == 2 * m - rho
        assert tight


def test_weak_popov():
    p = 5
    rows = weak_popov([((1, 2, 3), (4, 0, 1)), ((2, 1), (1, 1, 1)), ((0, 0, 1), (1,))], p)
    assert len(rows) == 2
    lead = [max(range(2), key=lambda i: (deg(r[i]), i)) for r in rows]
    assert len(set(lead)) == 2


def test_lattice_is_the_congruence_class():
    p = 3
    P1, P2 = (1, 1), (1, 0, 1)
    conds = [(P1, Disc(0, (2,), 2, 1)), (P2, Disc(1, (0, 0, 1), 1, 1))]
    rows = lattice(conds, p)
    M1, M2 = ppow(P1, 2, p), P2

    def ok(s, r):
        return (not pmod(psub(r, pmul((2,), s, p), p), M1, p)
                and not pmod(psub(s, pmul((0, 0, 1), r, p), p), M2, p))

    assert all(ok(*v) for v in rows)
    (a, b), (c, d) = rows
    det = psub(pmul(a, d, p), pmul(b, c, p), p)
    assert deg(det) == deg(M1) + deg(M2)
    assert sum(max(deg(x) for x in v if x) for v in rows) == deg(det)


def test_reduce_point_stays_on_the_conic():
    p = 3
    for c, P0 in _conics(p, 10, 21):
        R = reduce_point(c, P0, p)
        assert not qform(c, R, p) and any(R)
        assert weight(c, R) <= weight(c, P0)
