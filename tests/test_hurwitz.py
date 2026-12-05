import math
from fractions import Fraction

import numpy as np
import pytest

from zeta_explorer.hecke import hurwitz
from zeta_explorer.hurwitz import divisor_sums, eichler, series_divide, table, table12, theta


def reduced_forms(N):
    H = np.zeros(N + 1)
    for a in range(1, math.isqrt(N // 3) + 1):
        for b in range(1 - a, a + 1):
            c = a if b >= 0 else a + 1
            n = 4 * a * c - b * b
            if n <= N:
                H[n : N + 1 : 4 * a] += 1
        if 4 * a * a <= N:
            H[4 * a * a] -= 0.5
        H[3 * a * a] -= 2 / 3
    return H


def test_exact_against_form_count():
    L = table12(3000)
    assert all(Fraction(int(L[n]), 12) == hurwitz(n) for n in range(3001))


def test_matches_reduced_form_enumeration():
    M = 200_000
    D = np.arange(1, M + 1)
    np.testing.assert_allclose(table(M)[D], reduced_forms(M)[1:], rtol=0, atol=1e-9)


@pytest.mark.parametrize("D,h", [(23, 3), (31, 3), (47, 5), (71, 7), (79, 5), (103, 5),
                                 (127, 5), (167, 11), (191, 13), (199, 9), (239, 15)])
def test_class_numbers_one_mod_eight(D, h):
    assert table12(1000)[D] == 12 * h


def test_late_stages_at_one_million():
    M = 10**6
    L = table12(M)
    rng = np.random.default_rng(7)
    picks = [8 * j + 7 for j in rng.integers(100_000, M // 8, 4)]
    picks += [4 * (8 * j + 7) for j in rng.integers(20_000, M // 32, 3)]
    picks += [int(n) for n in rng.integers(M - 5000, M, 6) if n % 4 in (0, 3)]
    assert all(Fraction(int(L[n]), 12) == hurwitz(n) for n in picks)


def test_kronecker_hurwitz():
    n = np.arange(1, 4001)
    L = table12(4 * 4001)
    lhs = np.convolve(L, theta(4 * 4001))[4 * n]
    sigma, lam = divisor_sums(4002)
    np.testing.assert_array_equal(lhs, 24 * sigma[n] - 12 * lam[n])


def test_divisor_sums():
    sigma, lam = divisor_sums(500)
    for n in range(1, 500):
        ds = [d for d in range(1, n + 1) if n % d == 0]
        assert sigma[n] == sum(ds)
        assert lam[n] == sum(min(d, n // d) for d in ds)


def test_eichler_sieve():
    sigma, lam = divisor_sums(8 * 3000)
    n = 8 * np.arange(3000) + 7
    np.testing.assert_array_equal(eichler(3000), 4 * sigma[n] - 6 * lam[n])


def test_eichler_relation_at_every_odd_n():
    N = 20_000
    L = table12(N)
    n = np.arange(1, N, 2)
    sigma, lam = divisor_sums(N)
    np.testing.assert_array_equal(np.convolve(L, theta(N))[n], 4 * sigma[n] - 6 * lam[n])


def test_lookup_matches_dense_table():
    M = 50_000
    H = table(M)
    D = np.random.default_rng(3).integers(0, M + 1, 4000)
    np.testing.assert_array_equal(H.h12(D), table12(M)[D])
    deep = [d * 4**e for d in (3, 7, 4, 8, 11, 15, 20, 24) for e in range(7) if d * 4**e <= M]
    assert [Fraction(int(x), 12) for x in H.h12(deep)] == [hurwitz(d) for d in deep]


def test_compact_storage():
    H = table(10**6)
    assert H.nbytes < 1.6 * 10**6
    assert all(b.dtype == np.int32 for b in H.base)


@pytest.mark.parametrize("B", [1, 7, 64, 1000])
def test_blocked_division(B):
    S = theta(1000)
    X = np.random.default_rng(B).integers(-10**6, 10**6, 1000)
    R = np.convolve(X, S)[:1000]
    np.testing.assert_array_equal(series_divide(R, S, B), X)
