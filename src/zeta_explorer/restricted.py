from __future__ import annotations

import math
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike

from zeta_explorer import pairs, rmt
from zeta_explorer.elliptic import EllipticL, central
from zeta_explorer.explicit import primes
from zeta_explorer.zeta import digamma


@dataclass(frozen=True)
class Spline:
    k: int
    sigma: float

    @property
    def a(self) -> float:
        return 2 * self.sigma / self.k

    def f(self, x: ArrayLike) -> np.ndarray:
        return np.sinc(self.a * np.asarray(x, dtype=float)) ** self.k

    def fhat(self, u: ArrayLike) -> np.ndarray:
        return bspline(self.k, np.asarray(u, dtype=float) / self.a) / self.a

    def power(self, m: int) -> Spline:
        return Spline(m * self.k, m * self.sigma)

    def reach(self, tol: float = 1e-15) -> float:
        return self.k / (2 * math.pi * self.sigma) * tol ** (-1 / self.k)


def bspline(k: int, v: ArrayLike) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    shifts = np.arange(k) - (k - 1) / 2
    M = ((v[..., None] + shifts >= -0.5) & (v[..., None] + shifts < 0.5)).astype(float)
    for j in range(2, k + 1):
        z = v[..., None] + (np.arange(k - j + 1) - (k - j) / 2)
        M = ((j / 2 + z) * M[..., 1:] + (j / 2 - z) * M[..., :-1]) / (j - 1)
    return M[..., 0]


def newton(p: Sequence) -> list:
    out = [p[0]]
    if len(p) > 1:
        out.append(p[0] * p[0] - p[1])
    if len(p) > 2:
        out.append(p[0] ** 3 - 3 * p[0] * p[1] + 2 * p[2])
    return out


def _panels(X: float, n: int, width: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    m = max(1, math.ceil(X / width))
    y, w = np.polynomial.legendre.leggauss(n)
    edges = np.linspace(0, X, m + 1)
    h = np.diff(edges)[:, None] / 2
    return ((edges[:-1, None] + h * (y + 1)).ravel(), (h * w).ravel())


def gamma_term(h: Spline, la: float, n: int = 16) -> float:
    x, w = _panels(h.reach() + 10, n)
    psi = np.real(digamma(1 + 1j * math.pi * x / la))
    return float(h.fhat(0.0) + 2 / la * np.sum(w * h.f(x) * psi))


@dataclass(frozen=True)
class PrimeTable:
    N: int
    p: np.ndarray
    lp: np.ndarray
    lam: np.ndarray
    bad: int

    @classmethod
    def build(cls, L: EllipticL, N: int) -> PrimeTable:
        p = primes(N)
        a = EllipticL(L.E).an(N)[p]
        return cls(N, p, np.log(p), a / np.sqrt(p), L.E.conductor)

    def reach(self, L: EllipticL) -> float:
        return math.log(self.N) / (2 * math.log(L.A))


def prime_term(table: PrimeTable, L: EllipticL, hs: Sequence[Spline]) -> np.ndarray:
    la = math.log(L.A)
    top = max(h.sigma for h in hs)
    if top > table.reach(L) + 1e-12:
        raise ValueError("the prime table is too short for this support")
    keep = table.lp <= 2 * la * top
    p, lp, lam = table.p[keep], table.lp[keep], table.lam[keep]
    chi = L._chi[p % abs(L.d)].astype(float)
    good = (p != table.bad).astype(float)
    out = np.zeros(len(hs))
    s_prev, s = 2 * good, lam.copy()
    m = 1
    while (live := m * lp <= 2 * la * top).any():
        u = m * lp[live] / (2 * la)
        c = (s * chi**m * lp * np.exp(-m * lp / 2))[live]
        for i, h in enumerate(hs):
            out[i] -= np.sum(c * h.fhat(u)) / la
        s_prev, s = s, lam * s - good * s_prev
        m += 1
    return out


def zero_sum(table: PrimeTable, L: EllipticL, hs: Sequence[Spline]) -> np.ndarray:
    la = math.log(L.A)
    return np.array([gamma_term(h, la) for h in hs]) + prime_term(table, L, hs)


def central_order(L: EllipticL, tol: float = 1e-6) -> int:
    return int(L.root_number == -1) + 2 * (abs(central(L)) < tol)


def exact(table: PrimeTable, L: EllipticL, h: Spline, n: int = 3) -> list[float]:
    forced = int(L.root_number == -1)
    D = zero_sum(table, L, [h.power(m) for m in range(1, n + 1)])
    return newton([(Dm - forced) / 2 for Dm in D])


def so_sums(h: Spline, parity: int, n: int = 3, m: int = 24) -> list[float]:
    kernel = rmt.even_orthogonal if parity == 1 else rmt.symplectic
    x, w = _panels(h.reach(1e-13), m)
    s = np.sqrt(w * h.f(x))
    A = s[:, None] * kernel(x[:, None], x[None, :]) * s[None, :]
    ev = np.linalg.eigvalsh(A)
    return newton([float(np.sum(ev**j)) for j in range(1, n + 1)])


def so_closed(h: Spline, parity: int) -> tuple[float, float]:
    f0 = float(h.f(0.0))
    u, w = _panels(h.sigma, 32, h.a)
    one = (float(h.fhat(0.0)) + parity * f0 / 2) / 2
    tr2 = float(np.sum(w * h.fhat(u) ** 2 * (1 - u))) + parity * f0 * f0 / 4
    return one, one * one - tr2


def _tail(h: Spline, t0: float, la: float, n: int = 16) -> float:
    x, w = _panels(h.reach() + 10, n)
    t = t0 + math.pi * x / la
    return float(np.sum(w * h.f(t * la / math.pi) * pairs.dtheta(t, la)) / la)


def ratio_sums(model: pairs.PairModel, L: EllipticL, hs: Sequence[Spline], X: float,
               n1: int = 12, n2: int = 13) -> np.ndarray:
    la = math.log(L.A)
    T = math.pi * X / la
    xmax = float(pairs.theta(T, la)) / math.pi
    x1, w1 = _panels(xmax, n1)
    x2, w2 = _panels(xmax, n2)
    W1, W2 = pairs.densities(model, L, x1, x2)
    t1, t2 = pairs.t_of_x(x1, la), pairs.t_of_x(x2, la)
    out = np.zeros((len(hs), 2))
    for i, h in enumerate(hs):
        g1 = w1 * h.f(t1 * la / math.pi)
        g2 = w2 * h.f(t2 * la / math.pi)
        tail = _tail(h, T, la)
        inner = float(g1 @ W1)
        out[i] = inner + tail, float(g1 @ W2 @ g2) + 2 * inner * tail + tail * tail
    return out


@dataclass(frozen=True)
class Twist:
    d: int
    eps: int
    la: float
    rank: int
    exact: np.ndarray
    ratios: np.ndarray | None


def _levels(table: PrimeTable, L: EllipticL, h: Spline, n: int = 3) -> int:
    return min(n, int(table.reach(L) / h.sigma + 1e-12))


def twist(L: EllipticL, table: PrimeTable, hs: Sequence[Spline], X: float = 10.0,
          model: pairs.PairModel | None = None) -> Twist:
    ex = np.full((len(hs), 3), np.nan)
    for i, h in enumerate(hs):
        n = _levels(table, L, h)
        ex[i, :n] = exact(table, L, h, n)
    rat = None if model is None else ratio_sums(model, L, hs, X)
    return Twist(L.d, L.root_number, math.log(L.A), central_order(L), ex, rat)


_STATE: dict = {}


def _init(kw: dict) -> None:
    _STATE.update(kw)


def _job(L: EllipticL) -> Twist:
    return twist(L, **_STATE)


def family(Ls: Sequence[EllipticL], hs: Sequence[Spline], N: int, X: float = 10.0,
           model: pairs.PairModel | None = None, workers: int = 8) -> list[Twist]:
    table = PrimeTable.build(Ls[0], N)
    kw = {"table": table, "hs": hs, "X": X, "model": model}
    with ProcessPoolExecutor(workers, initializer=_init, initargs=(kw,)) as pool:
        return list(pool.map(_job, Ls, chunksize=8))
