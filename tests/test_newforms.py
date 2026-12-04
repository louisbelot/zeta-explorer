import math

import numpy as np
import pytest

from zeta_explorer.explicit import primes
from zeta_explorer.newforms import dimension, eigensystems, hurwitz_level, trace, trace_w

CURVES = {
    "11a": (0, -1, 1, -10, -20),
    "37a": (0, 0, 1, -1, 0),
    "37b": (0, 1, 1, -23, -50),
    "14a": (1, 0, 1, 4, -6),
    "15a": (1, 1, 1, -10, -10),
    "26a": (1, 0, 1, -5, -8),
    "26b": (1, -1, 1, -3, 3),
}


def _ap(curve, p):
    a1, a2, a3, a4, a6 = CURVES[curve]
    x, y = np.arange(p)[:, None], np.arange(p)[None, :]
    lhs = y * y + a1 * x * y + a3 * y
    affine = np.count_nonzero((lhs - (x**3 + a2 * x * x + a4 * x + a6)) % p == 0)
    return p - affine


def test_level_11_is_11a():
    for p in primes(60):
        if p != 11:
            assert trace(2, int(p), 11) == _ap("11a", int(p))
    assert trace_w(2, 1, 11) == -1


def test_level_37_splits_into_37a_and_37b():
    ps = [int(p) for p in primes(40) if p != 37]
    a, eta = eigensystems(2, 37, ps)
    order = np.argsort(eta)
    want = np.array([[_ap(c, p) for p in ps] for c in ("37b", "37a")])
    assert np.allclose(a[order], want, atol=1e-9)
    assert np.allclose(eta[order], [-1, 1], atol=1e-9)


@pytest.mark.parametrize("N,curves", [(14, ["14a"]), (15, ["15a"]), (26, ["26a", "26b"])])
def test_squarefree_rank_zero_levels(N, curves):
    assert dimension(2, N) == len(curves)
    assert trace_w(2, 1, N) == -len(curves)
    for p in primes(50):
        if N % p:
            assert trace_w(2, int(p), N) == -sum(_ap(c, int(p)) for c in curves)


def test_new_dimensions_at_composite_levels():
    got = {N: dimension(2, N) for N in (6, 10, 21, 30, 35, 39, 42)}
    assert got == {6: 0, 10: 0, 21: 1, 30: 1, 35: 3, 39: 3, 42: 1}
    assert dimension(4, 6) == 1
    with pytest.raises(ValueError):
        dimension(2, 12)


@pytest.mark.parametrize("k", [2, 4, 6, 8, 12, 14, 24])
def test_trace_of_identity_is_the_dimension(k):
    for N in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 101):
        assert trace(k, 1, N) == dimension(k, N)


def _brute_level(D, N):
    total = 0.0
    for a in range(1, D + 1):
        for b in range(-a + 1, a + 1):
            if (b * b + D) % (4 * a) or (b * b + D) // (4 * a) < a:
                continue
            c = (b * b + D) // (4 * a)
            if b < 0 and c == a:
                continue
            w = 1 / 3 if a == b == c else 1 / 2 if b == 0 and a == c else 1
            roots = (a % N == 0) + sum((a * x * x + b * x + c) % N == 0 for x in range(N))
            total += w * roots
    return total


@pytest.mark.parametrize("N", [3, 5, 7])
def test_hurwitz_level_counts_projective_roots(N):
    for D in (3, 4, 7, 8, 11, 12, 15, 16, 19, 20, 27, 36, 44, 75, 147, 196, 300):
        assert float(hurwitz_level(D, N)) == pytest.approx(_brute_level(D, N), abs=1e-12)


@pytest.mark.parametrize("k,N", [(4, 5), (6, 5), (4, 7), (8, 3), (12, 3)])
def test_one_dimensional_spaces_are_multiplicative(k, N):
    assert dimension(k, N) == 1
    a = {n: trace(k, n, N) for n in range(1, 60) if n % N}
    for m in range(2, 8):
        for n in range(2, 8):
            if math.gcd(m, n) == 1 and m * n in a:
                assert a[m * n] == a[m] * a[n]
    for p in {2, 3, 5} - {N}:
        assert a[p * p] == a[p] ** 2 - p ** (k - 1)
    for p in primes(59):
        if p != N:
            assert abs(a[int(p)]) <= 2 * p ** ((k - 1) / 2)


@pytest.mark.parametrize("k,N", [(4, 13), (6, 11), (8, 7), (12, 5), (2, 67)])
def test_eigensystems_are_hecke_eigenforms(k, N):
    a, eta = eigensystems(k, N, [2, 3, 4, 6, 9])
    assert a.shape[0] == dimension(k, N)
    assert np.allclose(np.abs(eta), 1, atol=1e-8)
    assert round(eta.sum()) == trace_w(k, 1, N)
    assert np.allclose(a[:, 3], a[:, 0] * a[:, 1], rtol=1e-8, atol=1e-6)
    assert np.allclose(a[:, 2], a[:, 0] ** 2 - 2 ** (k - 1), rtol=1e-8, atol=1e-6)
    assert np.all(np.abs(a[:, :2]) <= 2 * np.array([2, 3]) ** ((k - 1) / 2) + 1e-9)


def test_level_must_be_coprime():
    with pytest.raises(ValueError):
        trace(4, 14, 7)
    with pytest.raises(ValueError):
        trace(2, 1, 15)
