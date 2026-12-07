import math

import numpy as np
import pytest

from zeta_explorer.conditional import (
    Ladder,
    by_percentile,
    by_value,
    centered,
    effective_n,
    euler,
    ladder,
    predict,
    slices,
    unconditional,
)
from zeta_explorer.elliptic import Curve, EllipticL
from zeta_explorer.ratios import twist_effective_n
from zeta_explorer.rmt import even_orthogonal_n, gap
from zeta_explorer.sha import Twist, bsd, even_twists

E11 = Curve(0, -1, 1, 0, 0)


@pytest.fixture(scope="module")
def ladders():
    return {n: ladder(n, 100_000, seed=n) for n in range(1, 5)}


def test_so2_ladder_is_the_uniform_quantile(ladders):
    lad = ladders[1]
    for lo, hi in ((0.0, 0.1), (0.3, 0.35), (0.9, 1.0)):
        assert lad.band(lo, hi) == pytest.approx((lo + hi) / 2, abs=2e-3)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_ladder_mean_against_fredholm(ladders, n):
    s = np.linspace(0, n, 801)
    E = gap(even_orthogonal_n(n), s)
    mean = float(np.sum((E[1:] + E[:-1]) / 2 * np.diff(s)))
    assert ladders[n].mean == pytest.approx(mean, abs=5e-3)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_first_angle_rises_with_the_value(ladders, n):
    e = np.linspace(0, 1, 11)
    b = [ladders[n].band(lo, hi) for lo, hi in zip(e[:-1], e[1:], strict=True)]
    assert np.all(np.diff(b) > 0)
    assert np.mean(b) == pytest.approx(ladders[n].mean, rel=1e-9)


def test_band_never_empty():
    lad = Ladder(1, np.cumsum([0.0, 1.0, 2.0, 3.0, 4.0]))
    assert lad.band(0.5, 0.5) == 3.0
    assert lad.band(1.0, 1.0) == 4.0


def test_effective_n_matches_ratios():
    ds = [89, 1201, -67]
    got = effective_n(E11, ds, 2**12)
    for d, nu in zip(ds, got, strict=True):
        assert nu == pytest.approx(twist_effective_n(EllipticL(E11, d), 2**12), rel=1e-14)


def test_euler_by_hand():
    assert euler(E11, 5, 1) == 1.0
    assert euler(E11, 5, 3) == pytest.approx(2.0)
    assert euler(E11, -15, 3) == pytest.approx(1 / (1 + 2 / 2 + 1 / 2))
    assert euler(E11, 13, 11) == pytest.approx(
        euler(E11, 13, 7) / (1 + 1 / 11), rel=1e-14)


def test_slices_put_vanishing_twists_at_the_bottom():
    ds = [1001, 1005, 1009, -1003]
    values = np.array([3.0, 1.0, 2.0, 5.0])
    uv = slices(ds, values, [1013, 1017])
    assert uv.tolist() == [[4 / 5, 1.0], [2 / 5, 3 / 5], [3 / 5, 4 / 5], [0.0, 1.0]]


def test_slices_tile_each_stratum():
    Ls = even_twists(E11, 1500, 5)
    bs = [bsd(L) for L in Ls]
    ds = [b.d for b in bs if b.sha is not None]
    van = [b.d for b in bs if b.sha is None]
    uv = slices(ds, np.array([b.value for b in bs if b.sha is not None]), van)
    assert len(van) > 0
    assert np.all(uv[:, 1] > uv[:, 0])
    widths = {}
    for d, (lo, hi) in zip(ds, uv, strict=True):
        widths.setdefault((np.sign(d), math.floor(2 * math.log2(abs(d)))), []).append(hi - lo)
    for w in widths.values():
        assert sum(w) <= 1 + 1e-12


def test_predict_interpolates_in_n(ladders):
    uv = np.array([[0.2, 0.3], [0.2, 0.3], [0.2, 0.3], [0.2, 0.3]])
    nu = np.array([2.0, 2.25, 3.0, 0.5])
    p = predict(uv, nu, ladders)
    assert p[0] == ladders[2].band(0.2, 0.3)
    assert p[1] == pytest.approx(0.75 * p[0] + 0.25 * p[2])
    assert math.isnan(p[3])
    flat = unconditional(nu, ladders)
    assert flat[2] == ladders[3].mean
    assert math.isnan(flat[3])


def test_full_range_reproduces_the_unconditional_mean(ladders):
    nu = np.array([2.5, 3.0])
    assert predict(np.array([[0.0, 1.0]] * 2), nu, ladders) == pytest.approx(
        unconditional(nu, ladders), rel=1e-12)


def test_centered_by_stratum():
    ds = [1001, 1005, -1003, -1007]
    out = centered(np.array([1.0, 3.0, 10.0, 20.0]), ds)
    assert out.tolist() == [-1.0, 1.0, -5.0, 5.0]


def test_by_percentile_chi2_zero_on_the_model():
    rng = np.random.default_rng(0)
    lo = rng.random(500) * 0.9
    uv = np.column_stack([lo, lo + 0.05])
    pred = uv.mean(axis=1)
    x1 = pred + rng.normal(0, 0.1, 500)
    b = by_percentile(x1, pred, uv)
    assert np.all(np.diff(b.at) > 0)
    assert b.count.sum() == 500
    assert by_percentile(pred + 0 * x1, pred, uv).chi2 == 0.0


def test_by_value_groups_cells():
    tw = []
    for L in even_twists(E11, 2000, 5):
        b = bsd(L)
        if b.sha is not None:
            tw.append(Twist(b, np.array([1.0, 2.0, 3.0])))
    x1 = np.array([0.1 * math.log(t.bsd.n) for t in tw])
    b = by_value(tw, x1, x1, min_count=5)
    assert np.all(np.diff(b.at) > 0)
    assert b.data == pytest.approx(b.model)
