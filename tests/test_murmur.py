import math

import numpy as np
import pytest

from zeta_explorer.explicit import primes
from zeta_explorer.hecke import eigenforms, hurwitz, trace
from zeta_explorer.murmur import (
    ARTIN,
    atoms,
    coefficients,
    conductor,
    hurwitz_table,
    murmuration,
    nu,
    nu_fourier,
    predicted,
    trace_sums,
    weights,
)


def test_hurwitz_table_matches_form_count():
    H = hurwitz_table(2500)
    assert all(H[n] == pytest.approx(float(hurwitz(n)), abs=1e-12) for n in range(1, 2501))


def test_window_sum_is_the_exact_trace():
    for k0, J in [(12, 1), (16, 4), (38, 5), (90, 3)]:
        ps, S = trace_sums(80, k0, J)
        exact = [sum(trace(k0 + 4 * j, int(p)) / int(p) ** ((k0 + 4 * j - 1) / 2)
                     for j in range(J)) for p in ps]
        np.testing.assert_allclose(S, exact, rtol=0, atol=1e-12)


def test_window_sum_equals_eigenvalue_sum():
    fs = eigenforms(36)
    ps, S = trace_sums(30, 36, 1)
    lam = sum(f.lam[np.searchsorted(f.p, ps)] for f in fs)
    np.testing.assert_allclose(S, lam, rtol=0, atol=1e-12)


def test_flat_angles_at_p_2():
    ps, S = trace_sums(2, 20, 7)
    exact = sum(trace(20 + 4 * j, 2) / 2 ** ((19 + 4 * j) / 2) for j in range(7))
    assert S[0] == pytest.approx(exact, abs=1e-12)


def test_weights_pick_one_class():
    assert weights(1000, 100, 0) == (900, 51)
    assert weights(1000, 100, 1) == (902, 50)
    assert weights(999, 10, 1) == (990, 5)


def test_conductor_is_the_analytic_conductor():
    assert conductor(1000) == pytest.approx((999 / (4 * math.pi)) ** 2, rel=1e-6)


def test_artin_constant():
    p = primes(10**6).astype(float)
    assert ARTIN == pytest.approx(np.prod(1 - 1 / (p * (p - 1))), abs=1e-7)


def test_density_tends_to_one_half_near_zero():
    assert nu(0.0005, 0.001) / 0.0005 == pytest.approx(0.5, abs=0.002)
    assert nu(2.5, 3.5) < 0.1


def test_atoms_sit_at_squares_of_rationals():
    y, w, rest = atoms(1, 1.2, 300)
    q_over_a = np.sqrt(y)
    assert np.all((y >= 1) & (y <= 1.2)) and np.all(w > 0) and 0 < rest < 1e-2
    assert all(any(abs(q_over_a[i] * a - round(q_over_a[i] * a)) < 1e-9 for a in range(1, 300))
               for i in range(0, len(y), 97))


def test_atom_at_one():
    assert nu(0.99, 1.01) - nu(0.99, 0.999) - nu(1.001, 1.01) == pytest.approx(
        6 / math.pi**2, abs=1e-3)


def test_endpoints_count_half():
    assert nu(1, 1.1) + nu(0.9, 1) == pytest.approx(nu(0.9, 1.1), abs=1e-12)


def test_coefficients():
    c = coefficients(30)
    assert c[0] == 1
    assert c[1] == ARTIN
    assert c[6] == pytest.approx(ARTIN * 2 * 6 / 5)
    assert c[12] == c[6]


@pytest.mark.parametrize("u, v", [(0.5, 1.5), (0.3, 0.45), (1.7, 2.2)])
def test_both_sides_of_the_density_agree(u, v):
    exact = nu(u, v)
    coarse, fine = nu_fourier(u, v, 2000) - exact, nu_fourier(u, v, 6000) - exact
    assert abs(fine) < 2e-4 and abs(fine) < abs(coarse) / 2


def test_murmuration_follows_the_prediction():
    edges = np.arange(0.2, 2.0001, 0.1)
    P = predicted(4000, 300, 0, edges)
    for delta in (0, 1):
        r = murmuration(4000, 300, delta, edges)
        assert np.max(np.abs(r - P)) < 0.06


def test_sign_follows_the_root_number():
    edges = np.array([0.8, 1.2])
    even = murmuration(1000, 60, 0, edges)[0]
    odd = murmuration(1000, 60, 1, edges)[0]
    assert even > 1 and odd > 1
