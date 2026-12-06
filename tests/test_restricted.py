import itertools
import math

import numpy as np
import pytest

from zeta_explorer import pairs, restricted
from zeta_explorer.elliptic import Curve, EllipticL, zeros_below
from zeta_explorer.restricted import (
    PrimeTable,
    Spline,
    bspline,
    central_order,
    exact,
    gamma_term,
    newton,
    ratio_sums,
    so_closed,
    so_sums,
    zero_sum,
)

E11 = Curve(0, -1, 1, 0, 0)


@pytest.fixture(scope="module")
def table():
    return PrimeTable.build(EllipticL(E11, 89), 1 << 23)


def test_bspline_pieces():
    v = np.linspace(-1.2, 1.2, 25)
    assert np.allclose(bspline(2, v), np.maximum(1 - np.abs(v), 0), atol=1e-15)
    q = np.where(np.abs(v) <= 0.5, 0.75 - v * v, np.maximum(1.5 - np.abs(v), 0) ** 2 / 2)
    assert np.allclose(bspline(3, v), q, atol=1e-15)


@pytest.mark.parametrize("k, sigma", [(8, 0.5), (16, 2.0), (24, 1.5)])
def test_fhat_is_the_fourier_transform(k, sigma):
    h = Spline(k, sigma)
    x = np.linspace(-400, 400, 800_001)
    for u in (0.0, 0.17 * sigma, 0.6 * sigma, 0.97 * sigma):
        direct = np.trapezoid(h.f(x) * np.cos(2 * math.pi * x * u), x)
        assert abs(h.fhat(u) - direct) < 1e-10
    assert h.fhat(1.0001 * sigma) == 0
    u = np.linspace(-sigma, sigma, 40_001)
    assert abs(np.trapezoid(h.fhat(u), u) - 1) < 1e-9


def test_powers_and_reach():
    h = Spline(8, 0.4)
    x = np.linspace(-30, 30, 301)
    assert np.allclose(h.power(3).f(x), h.f(x) ** 3, rtol=1e-12, atol=1e-300)
    assert abs(h.f(h.reach(1e-12))) <= 1e-12


def test_newton_counts_distinct_tuples():
    v = np.random.default_rng(1).normal(size=7)
    p = [np.sum(v**m) for m in (1, 2, 3)]
    pairs_ = sum(v[i] * v[j] for i, j in itertools.permutations(range(7), 2))
    triples = sum(v[i] * v[j] * v[k] for i, j, k in itertools.permutations(range(7), 3))
    assert np.allclose(newton(p), [v.sum(), pairs_, triples], rtol=1e-12)


@pytest.mark.parametrize("d", [89, -47, -824])
def test_explicit_formula_against_zeros(table, d):
    L = EllipticL(E11, d)
    la = math.log(L.A)
    hs = [Spline(16, 1.0), Spline(16, 1.25)]
    D = zero_sum(table, L, hs)
    T = max(h.reach(1e-14) for h in hs) * math.pi / la
    z = zeros_below(L, T).t
    for h, Dh in zip(hs, D, strict=True):
        assert abs(Dh - central_order(L) - 2 * np.sum(h.f(z * la / math.pi))) < 1e-10


def test_central_orders():
    assert [central_order(EllipticL(E11, d)) for d in (89, -47, 8, -824)] == [0, 2, 1, 3]


def test_short_table_is_refused(table):
    with pytest.raises(ValueError, match="too short"):
        zero_sum(table, EllipticL(E11, 5777), [Spline(8, 1.0)])


@pytest.mark.parametrize("d, extra", [(89, 0), (-47, 1)])
def test_exact_pairs_and_triples(table, d, extra):
    L = EllipticL(E11, d)
    la = math.log(L.A)
    h = Spline(16, 0.6)
    z = zeros_below(L, h.reach(1e-11) * math.pi / la).t
    g = np.concatenate([h.f(z * la / math.pi), np.ones(extra)])
    assert np.allclose(exact(table, L, h, 3), newton([np.sum(g**m) for m in (1, 2, 3)]),
                       atol=1e-8)


@pytest.mark.parametrize("parity", [1, -1])
@pytest.mark.parametrize("sigma", [0.5, 0.3])
def test_so_sums_restricted_support(parity, sigma):
    h = Spline(8, sigma)
    assert np.allclose(so_sums(h, parity, 2), so_closed(h, parity), atol=1e-9)


def test_so_one_level_beyond_one_half():
    h = Spline(8, 0.9)
    assert abs(so_sums(h, -1, 1)[0] - so_closed(h, -1)[0]) < 1e-9


def test_ratio_quadrature_with_flat_densities(monkeypatch):
    monkeypatch.setattr(pairs, "densities",
                        lambda model, L, x1, x2: (np.ones(len(x1)), np.ones((len(x1), len(x2)))))
    L = EllipticL(E11, 1393)
    h = Spline(8, 0.5)
    s1, s2 = ratio_sums(None, L, [h], 10.0)[0]
    assert abs(s1 - gamma_term(h, math.log(L.A)) / 2) < 1e-9
    assert abs(s2 - s1 * s1) < 1e-9


def test_family_matches_single_twists(table):
    Ls = [EllipticL(E11, d) for d in (89, -47)]
    hs = [Spline(8, 0.5)]
    out = restricted.family(Ls, hs, 1 << 23, workers=2)
    for tw, L in zip(out, Ls, strict=True):
        assert tw.d == L.d and tw.rank == central_order(L)
        assert np.allclose(tw.exact[0], exact(table, L, hs[0]), atol=1e-12)
