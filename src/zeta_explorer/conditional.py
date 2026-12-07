from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np

from zeta_explorer.characters import kronecker
from zeta_explorer.elliptic import Curve, EllipticL
from zeta_explorer.explicit import primes
from zeta_explorer.ratios import twist_r1
from zeta_explorer.rmt import char_poly_at_one, so_angles
from zeta_explorer.sha import Twist, stratum


@dataclass(frozen=True)
class Ladder:
    n: int
    cum: np.ndarray

    @property
    def size(self) -> int:
        return len(self.cum) - 1

    @property
    def mean(self) -> float:
        return float(self.cum[-1] / self.size)

    def band(self, lo: float, hi: float) -> float:
        i = min(round(lo * self.size), self.size - 1)
        j = max(i + 1, round(hi * self.size))
        return float((self.cum[j] - self.cum[i]) / (j - i))


def ladder(n: int, size: int, seed: int = 0) -> Ladder:
    theta = so_angles(n, size, seed)
    order = np.argsort(char_poly_at_one(theta), kind="stable")
    x = n * theta[order, 0] / math.pi
    return Ladder(n, np.concatenate([[0.0], np.cumsum(x)]))


def effective_n(E: Curve, ds: Sequence[int], P: int = 10**5) -> np.ndarray:
    r1 = {eta: twist_r1(E, eta, P) for eta in (1, -1)}
    return np.array([(math.log(EllipticL(E, d).A) - np.euler_gamma)
                     / (2 * r1[kronecker(d, E.conductor)]) for d in ds])


def euler(E: Curve, d: int, X: int) -> float:
    a = EllipticL(E).an(max(X, 2))
    v = 1.0
    for p in primes(X).tolist():
        c = kronecker(d, p)
        v /= 1 - c * a[p] / p + (c * c / p if E.conductor % p else 0)
    return v


def _groups(ds: Sequence[int]) -> dict:
    out: dict = {}
    for i, d in enumerate(ds):
        out.setdefault(stratum(d), []).append(i)
    return out


def slices(ds: Sequence[int], values: np.ndarray, vanishing: Sequence[int]) -> np.ndarray:
    zero = {k: len(v) for k, v in _groups(vanishing).items()}
    out = np.zeros((len(ds), 2))
    for k, idx in _groups(ds).items():
        z = zero.get(k, 0)
        m = z + len(idx)
        for r, i in enumerate(sorted(idx, key=lambda i: values[i])):
            out[i] = (z + r) / m, (z + r + 1) / m
    return out


def _mix(nu: float, ladders: dict[int, Ladder], f: Callable[[Ladder], float]) -> float:
    a = math.floor(nu)
    w = nu - a
    return (1 - w) * f(ladders[a]) + (w * f(ladders[a + 1]) if w else 0.0)


def predict(uv: np.ndarray, n_eff: np.ndarray, ladders: dict[int, Ladder]) -> np.ndarray:
    return np.array([_mix(nu, ladders, lambda lad, lo=lo, hi=hi: lad.band(lo, hi))
                     if nu >= 1 else np.nan for nu, (lo, hi) in zip(n_eff, uv, strict=True)])


def unconditional(n_eff: np.ndarray, ladders: dict[int, Ladder]) -> np.ndarray:
    return np.array([_mix(nu, ladders, lambda lad: lad.mean) if nu >= 1 else np.nan
                     for nu in n_eff])


def centered(v: np.ndarray, ds: Sequence[int]) -> np.ndarray:
    out = np.array(v, dtype=float)
    for idx in _groups(ds).values():
        out[idx] -= out[idx].mean()
    return out


@dataclass(frozen=True)
class Binned:
    at: np.ndarray
    data: np.ndarray
    se: np.ndarray
    model: np.ndarray
    count: np.ndarray

    @property
    def chi2(self) -> float:
        return float(np.sum(((self.data - self.model) / self.se) ** 2))


def _binned(cells: dict, at: np.ndarray, x: np.ndarray, model: np.ndarray,
            min_count: int) -> Binned:
    rows = []
    for idx in cells.values():
        if len(idx) >= min_count:
            rows.append((at[idx].mean(), x[idx].mean(), x[idx].std(ddof=1) / math.sqrt(len(idx)),
                         model[idx].mean(), len(idx)))
    rows.sort()
    return Binned(*(np.array(col) for col in zip(*rows, strict=True)))


def by_percentile(x1: np.ndarray, pred: np.ndarray, uv: np.ndarray, bins: int = 10) -> Binned:
    mid = uv.mean(axis=1)
    cell = np.minimum((mid * bins).astype(int), bins - 1)
    cells: dict = {}
    for i, c in enumerate(cell):
        cells.setdefault(c, []).append(i)
    return _binned(cells, mid, x1, pred, 2)


def by_value(tw: Sequence[Twist], x1: np.ndarray, pred: np.ndarray,
             min_count: int = 20) -> Binned:
    ds = [t.d for t in tw]
    cells: dict = {}
    for i, t in enumerate(tw):
        cells.setdefault((np.sign(t.d), t.bsd.n), []).append(i)
    at = np.array([t.bsd.value * math.sqrt(abs(t.d)) for t in tw])
    return _binned(cells, at, centered(x1, ds), centered(pred, ds), min_count)
