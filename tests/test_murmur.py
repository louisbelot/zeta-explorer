import math

import numpy as np
import pytest

from zeta_explorer.hecke import eigenforms, hurwitz, trace
from zeta_explorer.murmur import (
    conductor,
    hurwitz_table,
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
