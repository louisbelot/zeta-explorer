import math
import random

import mpmath
import numpy as np
import pytest

from zeta_explorer.gram import good_gram
from zeta_explorer.multieval import ZWindow
from zeta_explorer.segmented import (
    LIMB,
    SegmentedWindow,
    blocks,
    gram_exact,
    horner,
    moments,
    phase,
    plan,
    split,
    taylor_terms,
    zeros_near,
)

T22 = 1370919909931995308227
ODLYZKO_BASE = 267653395647
ODLYZKO_1E12 = [
    1.8475231278, 2.3623669687, 2.6816309165, 2.8619899438, 3.1576654790,
    3.4342666839, 3.5808912999, 3.8344795320, 4.0584820011, 4.3570661334,
]


def _siegelz(t0, u):
    with mpmath.workdps(40):
        return float(mpmath.siegelz(mpmath.mpf(t0) + mpmath.mpf(u)))


def _turn_error(f, t0, n):
    with mpmath.workdps(30 + len(str(t0))):
        exact = float(mpmath.frac(mpmath.mpf(t0) * mpmath.log(n) / (2 * mpmath.pi)))
    return abs((f - exact + 0.5) % 1 - 0.5)


def test_horner_is_exact_mod_one():
    rng = random.Random(1)
    m, bits = 4, 4 * LIMB
    coef = [[rng.getrandbits(bits) for _ in range(2)] for _ in range(4)]
    js = np.array([0, 1, 777, 2**14 - 1], dtype=np.uint64)
    limbs = [[x[:, None] for x in split(np.array(c, dtype=object), m)] for c in coef]
    h = horner(limbs, js[None, :])
    for b in range(2):
        for i, j in enumerate(js.tolist()):
            want = 0
            for c in reversed(coef):
                want = (want * j + c[b]) % (1 << bits)
            got = sum(int(h[k][b, i]) << (LIMB * (m - 1 - k)) for k in range(m))
            assert got == want


@pytest.mark.parametrize("t0", [10**12, 15202440115920747272, T22])
@pytest.mark.parametrize("n0, L", [(5, 1), (12345, 3), (10**7, 7000), (14 * 10**9, 2**14)])
def test_phase_matches_mpmath(t0, n0, L):
    starts = n0 + L * np.arange(3, dtype=np.int64)
    f = phase(t0, starts, L)
    for b, j in [(0, 0), (1, L // 2), (2, L - 1)]:
        assert _turn_error(f[b, j], t0, int(starts[b]) + j) < 3e-16


def test_plan_keeps_enough_bits():
    p = plan(T22, 7000, 10**7)
    assert p.reduced == 6
    assert LIMB * p.limbs >= p.reduced * math.log2(7000) + 64
    assert T22 / (2 * math.pi) * (6999 / 10**7) ** (p.terms + 1) / (p.terms + 1) < 2.0**-60


def test_blocks_tile_the_range():
    width = 37.5
    n0s, Ls = [], []
    for starts, L in blocks(3, 200_000, width):
        n0s.extend(starts.tolist())
        Ls.extend([L] * len(starts))
        assert L == 1 or L <= starts[0] / width
    ends = np.array(n0s) + np.array(Ls)
    assert n0s[0] == 3 and ends[-1] == 200_001
    assert np.array_equal(ends[:-1], np.array(n0s[1:]))


def test_moments_reproduce_the_block_sum():
    t0, L = 10**10, 400
    starts = np.array([50_000, 50_400], dtype=np.int64)
    c, mu = moments(t0, starts, L, taylor_terms(60 * L / 2 / 50_000))
    n = np.arange(50_000, 50_800)
    with mpmath.workdps(30):
        a = np.array([complex(mpmath.expjpi(-2 * mpmath.frac(t0 * mpmath.log(int(k))
                                                             / (2 * mpmath.pi))))
                      for k in n]) / np.sqrt(n)
    for u in (-60.0, 13.7, 60.0):
        direct = (a * np.exp(-1j * u * np.log(n))).sum()
        r = np.arange(mu.shape[1])
        fac = np.array([math.factorial(k) for k in r])
        approx = (np.exp(-1j * u * c)[:, None] * mu * (-1j * u) ** r / fac).sum()
        assert abs(approx - direct) < 1e-12


@pytest.mark.parametrize("T", [1e6, 1e10, 1e12])
def test_window_matches_zwindow(T):
    ref = ZWindow(T - 50, T + 50)
    win = SegmentedWindow(int(ref.t0), ref.u_lo, ref.u_hi)
    u = np.linspace(ref.u_lo, ref.u_hi, 501)
    assert np.abs(win.z(u) - ref.z(u)).max() < 3e-12


def test_window_matches_mpmath():
    win = SegmentedWindow(10**10, -40.0, 40.0)
    for u in (-31.2, 0.4, 25.0):
        assert win.z(u)[0] == pytest.approx(_siegelz(10**10, u), abs=2e-12)


def test_window_across_a_change_in_the_number_of_terms():
    k = 200
    t0 = round(2 * math.pi * k * k)
    win = SegmentedWindow(t0, -300.0, 300.0)
    assert (win.n_min, win.n) == (k - 1, k)
    edge = 2 * math.pi * k * k - t0
    for u in edge + np.array([-200.0, -0.01, 0.01, 150.0]):
        assert win.z(u)[0] == pytest.approx(_siegelz(t0, u), abs=1e-12)


def test_window_rejects_bad_offsets():
    with pytest.raises(ValueError):
        SegmentedWindow(10**8, 1.0, 5.0)


def test_workers_agree():
    one = SegmentedWindow(10**11, -30.0, 30.0)
    two = SegmentedWindow(10**11, -30.0, 30.0, workers=2)
    u = np.linspace(-29, 29, 101)
    assert np.abs(one.z(u) - two.z(u)).max() < 1e-13


def test_gram_exact_far_up():
    assert gram_exact(10**22) == T22
    with mpmath.workdps(60):
        lo, hi = (mpmath.siegeltheta(T22 + mpmath.mpf(d)) / mpmath.pi for d in (-0.5, 0.5))
    assert lo < 10**22 < hi
    assert gram_exact(10**12) == 267653395649


def test_good_gram_takes_huge_indices():
    z = np.array([1.0, -1.0, 1.0])
    assert good_gram(z, n0=10**22).all()
    assert not good_gram(z, n0=10**22 + 1).any()


def test_zeros_near_the_trillionth_match_odlyzko():
    n = 10**12
    win, u = zeros_near(n - 2, n + 10)
    assert win.first == n
    gamma = (win.t0_int - ODLYZKO_BASE) + u
    assert gamma[1:11] == pytest.approx(ODLYZKO_1E12, abs=5e-9)


def test_zero_near_n_1e16_matches_mpmath_root():
    win, u = zeros_near(10**16, 10**16 + 40)
    gamma = (win.t0_int - 1941393531395158) + u
    assert gamma[np.argmin(np.abs(gamma - 0.59))] == pytest.approx(0.592121501419, abs=1e-10)
