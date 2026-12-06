from __future__ import annotations

import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import cache, partial
from itertools import pairwise

import numpy as np
from flint import arb, arb_poly, ctx

from zeta_explorer.elliptic import EllipticL, ec_theta, t_of_x
from zeta_explorer.selfdual import SelfDual, Turing, turing

MU = (0.5, 1.5)
PREC = 192
TOL = 1e-34
STRIP = 1.0
T1 = 6.5


class Uncertified(ValueError):
    pass


@cache
def _gauss(n: int, prec: int) -> tuple[tuple[arb, arb], ...]:
    with ctx.workprec(prec):
        return tuple(arb.legendre_p_root(n, k, weight=True) for k in range(n))


def _sum_nq(q: arb) -> arb:
    return q / (1 - q) ** 2


def _tail_nq(M: int, q: arb) -> arb:
    return q ** (M + 1) * ((M + 1) * (1 - q) + q) / (1 - q) ** 2


def _log_tail(M: int, q: float) -> float:
    return (M + 1) * math.log(q) + math.log((M + 1) * (1 - q) + q) - 2 * math.log1p(-q)


def _terms(q: float, tol: float) -> int:
    lo, hi = 1, 2
    target = math.log(tol / math.sqrt(3))
    while _log_tail(hi, q) > target:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if _log_tail(mid, q) > target else (lo, mid)
    return hi


@dataclass(frozen=True)
class Panel:
    lo: float
    hi: float
    n: int
    rho: arb
    mg: arb
    radius: arb

    @property
    def half(self) -> tuple[arb, arb]:
        lo, hi = arb(self.lo), arb(self.hi)
        return (hi - lo) / 2, (hi + lo) / 2

    @property
    def factor(self) -> arb:
        h = self.half[0]
        return h * 64 / 15 * self.mg / ((self.rho**2 - 1) * self.rho ** (2 * self.n))


class Rule:
    def __init__(self, L: EllipticL, t2: float, prec: int = PREC, tol: float = TOL,
                 b: float = STRIP):
        self.L, self.t2, self.prec, self.b = L, float(t2), prec, b
        self.w = L.root_number
        with ctx.workprec(prec):
            self.A = arb(L.conductor).sqrt() / (2 * arb.pi())
            A = float(self.A)
            V = A * (math.log(math.sqrt(3) * A / tol) + 2)
            while float(self._tail(arb(V), 0)) > tol:
                V *= 1.1
            U = math.log(V)
            edges = np.linspace(0.0, U, math.ceil(U) + 1)
            self.V = arb(edges[-1]).exp()
            share = tol / len(edges)
            self.panels = [self._panel(lo, hi, share) for lo, hi in pairwise(edges)]
            self._nodes(tol)
            self.kq = sum((p.factor for p in self.panels), arb(0))
            self.tail0 = self._tail(self.V, 0)
        self.uf = np.array([float(u) for u in self.u])
        self.cf = np.array([float(c) for c in self.c])

    def _tail(self, V: arb, k: int) -> arb:
        y = (-V / self.A).exp()
        return arb(3).sqrt() * self.A * V**k / (1 - k * self.A / V) * y / (1 - y)

    def _panel(self, lo: float, hi: float, tol: float) -> Panel:
        h, mid = (arb(hi) - arb(lo)) / 2, (arb(hi) + arb(lo)) / 2
        r = self.b / h
        rho = r + (1 + r * r).sqrt()
        a = (h * h + arb(self.b) ** 2).sqrt()
        X = mid - a
        y = (-X.exp() * arb(self.b).cos() / self.A).exp()
        mg = arb(3).sqrt() * X.exp() * _sum_nq(y)
        base = float(h * 64 / 15 * mg / (rho**2 - 1)) * math.exp(self.t2 * self.b)
        n = max(4, math.ceil(math.log(base / tol) / (2 * math.log(float(rho)))))
        return Panel(lo, hi, n, rho, mg, mid.abs_upper() + a + self.b)

    def _nodes(self, tol: float):
        A = float(self.A)
        sizes = [_terms(math.exp(-math.exp(p.lo) / A), tol) for p in self.panels]
        a = self.L.an(max(sizes)).tolist()
        self.u, self.c = [], []
        for p, M in zip(self.panels, sizes, strict=True):
            poly = arb_poly(a[: M + 1])
            h, mid = p.half
            for x, wt in _gauss(p.n, self.prec):
                u = mid + h * x
                v = u.exp()
                q = (-v / self.A).exp()
                e = arb(3).sqrt() * _tail_nq(M, q)
                self.u.append(u)
                self.c.append(h * wt * v * (poly(q) + e.union(-e)))

    def value(self, t: float) -> arb:
        if abs(t) > self.t2:
            raise ValueError("t lies past the range the rule was built for")
        with ctx.workprec(self.prec):
            ta = arb(t)
            trig = arb.cos if self.w == 1 else arb.sin
            s = sum((c * trig(ta * u) for c, u in zip(self.c, self.u, strict=True)), arb(0))
            e = self.tail0 + (abs(ta) * self.b).exp() * self.kq
            return s + e.union(-e)

    def moment(self, k: int) -> arb:
        with ctx.workprec(self.prec):
            s = sum((c * u**k for c, u in zip(self.c, self.u, strict=True)), arb(0))
            e = self._tail(self.V, k) + sum((p.factor * p.radius**k for p in self.panels), arb(0))
            return s + e.union(-e)

    def values(self, t: np.ndarray) -> np.ndarray:
        trig = np.cos if self.w == 1 else np.sin
        return trig(np.outer(t, self.uf)) @ self.cf

    def hardy(self, t: np.ndarray) -> np.ndarray:
        t = np.asarray(t, dtype=float)
        pt = np.pi * t
        gamma = np.sqrt(np.where(t == 0, 1.0, pt / np.sinh(np.where(t == 0, 1.0, pt))))
        return 2 * self.values(t) / (float(self.A) * gamma)

    def sign(self, t: float) -> int:
        z = self.value(t)
        return 1 if z > 0 else -1 if z < 0 else 0

    def central(self, r: float = 1e-8, k_max: int = 5) -> tuple[int, int, float]:
        p = (1 - self.w) // 2
        with ctx.workprec(self.prec):
            mus = []
            for k in range(p, k_max + 1, 2):
                mu = self.moment(k)
                if mu > 0 or mu < 0:
                    s = (1 if mu > 0 else -1) * (-1) ** (k // 2)
                    if k == p:
                        return k, s, 0.0
                    if self._rouche(mus, mu, k, arb(r)):
                        return k, s, r
                    break
                mus.append((k, mu))
        raise Uncertified(f"no certified central order for d = {self.L.d}")

    def _rouche(self, mus: list[tuple[int, arb]], mu: arb, k: int, r: arb) -> bool:
        lead = abs(mu).lower() * r**k / arb.fac_ui(k)
        lower = sum((abs(m).upper() * r**j / arb.fac_ui(j) for j, m in mus), arb(0))
        U = self.V.log()
        y = (-1 / self.A).exp()
        mass = arb(3).sqrt() * self.A * y / (1 - y)
        rest = (r * U).exp() * U ** (k + 1) * mass + self._tail(self.V, k + 2)
        tail = r ** (k + 1) / arb.fac_ui(k + 1) * rest
        return bool(lower + tail < lead)


def _density(L: EllipticL, t: float) -> float:
    return SelfDual(L.an, L.conductor, MU).density(t)


def isolate(rule: Rule, s0: int, T: float, per_gap: int = 8,
            r: float = 0.0) -> list[tuple[float, float]]:
    step = 1 / (max(_density(rule.L, T), 0.25) * per_gap)
    ts = step * np.arange(1, math.ceil(T / step) + 1)
    ts = ts[ts <= rule.t2]
    s = np.sign(rule.values(ts))
    flips = np.flatnonzero(s[:-1] != s[1:])
    pts = set(ts[flips].tolist()) | set(ts[flips + 1].tolist())
    if s[0] != s0:
        pts.add(float(ts[0]))
    out, prev_t, prev_s = [], r, s0
    for t in sorted(pts):
        sg = rule.sign(t)
        if sg == 0:
            t -= step / 7
            sg = rule.sign(t)
        if sg == 0:
            continue
        if sg != prev_s:
            out.append((prev_t, t))
        prev_t, prev_s = t, sg
    return out


def refine(rule: Rule, a: float, b: float, sa: int, tol: float = 1e-10) -> tuple[float, float]:
    while b - a > tol:
        m = (a + b) / 2
        sm = rule.sign(m)
        if sm == 0:
            break
        if sm == sa:
            a = m
        else:
            b = m
    return a, b


@dataclass(frozen=True)
class Certificate:
    L: EllipticL
    central: int
    cluster: float
    zeros: tuple[tuple[float, float], ...]
    turing: Turing
    T: float

    @property
    def t1(self) -> float:
        return self.turing.t1

    @property
    def complete(self) -> bool:
        return self.turing.complete

    def count(self, T: float) -> int:
        if not self.complete or T > self.t1:
            raise ValueError("the count is certified only up to t1")
        if any(lo < T < hi for lo, hi in self.zeros):
            raise ValueError(f"T = {T} falls inside an isolating interval")
        return sum(hi <= T for _, hi in self.zeros)

    def gammas(self) -> np.ndarray:
        return np.array([(lo + hi) / 2 for lo, hi in self.zeros])

    def low(self) -> list[tuple[float, float]]:
        return [z for z in self.zeros if z[0] < self.T]

    def x(self) -> np.ndarray:
        return np.asarray(ec_theta(self.gammas(), self.L)) / math.pi


def certify(L: EllipticL, T: float, window: float = 10.0, per_gap: int = 8,
            max_per_gap: int = 64, tol: float = 1e-10) -> Certificate:
    t1 = max(T1, float(T))
    t2 = t1 + window
    rule = Rule(L, t2)
    m, s0, r = rule.central()
    sd = SelfDual(L.an, L.conductor, MU, eps=rule.w, central=m)
    while True:
        zeros = isolate(rule, s0, t2, per_gap, r)
        tur = turing(sd, [hi for _, hi in zeros], t1, t2)
        if tur.complete or per_gap >= max_per_gap:
            break
        per_gap *= 2
    signs = [s0 * (-1) ** i for i in range(len(zeros))]
    fine = tuple(refine(rule, lo, hi, sa, tol) if lo < T else (lo, hi)
                 for (lo, hi), sa in zip(zeros, signs, strict=True))
    return Certificate(L, m, r, fine, tur, float(T))


def certify_low(L: EllipticL, x_max: float = 3.5, **kw) -> Certificate:
    return certify(L, t_of_x(x_max, L), **kw)


def _job(L: EllipticL, x_max: float) -> Certificate | None:
    try:
        return certify_low(L, x_max)
    except Uncertified:
        return None


def certify_family(Ls: list[EllipticL], x_max: float = 3.5,
                   workers: int = 8) -> list[Certificate | None]:
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(partial(_job, x_max=x_max), Ls, chunksize=4))


def matches(cert: Certificate, t: np.ndarray) -> float:
    low = cert.low()
    t = np.sort(np.asarray(t, dtype=float))
    if len(low) != len(t):
        raise ValueError(f"{len(t)} zeros against {len(low)} certified for d = {cert.L.d}")
    gap = [max(lo - x, x - hi, 0.0) for (lo, hi), x in zip(low, t, strict=True)]
    return max(gap, default=0.0)
