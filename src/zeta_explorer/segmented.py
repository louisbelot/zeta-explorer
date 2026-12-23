from __future__ import annotations

import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import mpmath
import numpy as np
from flint import arb, ctx
from numpy.typing import ArrayLike

from zeta_explorer.gram import good_gram
from zeta_explorer.multieval import BandSum, ZWindow, gram_offsets, nufft, theta_reference
from zeta_explorer.riemann_siegel import TWO_PI, rs_series
from zeta_explorer.spacing import gram_block_zeros

LIMB = 32
MASK = np.uint64((1 << LIMB) - 1)
_CHUNK = 1 << 14


def fixed(v: arb, bits: int) -> int:
    man, exp = (v * arb(2) ** bits).mid().man_exp()
    man, exp = int(man), int(exp)
    q = man << exp if exp >= 0 else man >> -exp
    return q % (1 << bits)


def split(q: np.ndarray, m: int) -> list[np.ndarray]:
    return [
        np.array([(int(x) >> (LIMB * (m - 1 - i))) & 0xFFFFFFFF for x in q], dtype=np.uint64)
        for i in range(m)
    ]


def horner(coef: list[list[np.ndarray]], j: np.ndarray) -> list[np.ndarray]:
    h = [c + np.zeros_like(j) for c in coef[-1]]
    for c in reversed(coef[:-1]):
        carry = np.uint64(0)
        for i in reversed(range(len(h))):
            v = h[i] * j + c[i] + carry
            h[i] = v & MASK
            carry = v >> np.uint64(LIMB)
    return h


def turns(h: list[np.ndarray]) -> np.ndarray:
    return h[0] * 2.0**-LIMB + h[1] * 2.0**-(2 * LIMB)


@dataclass(frozen=True)
class Plan:
    reduced: int
    terms: int
    limbs: int


def plan(t0: int, L: int, n0: int) -> Plan:
    scale = t0 / TWO_PI
    x = (L - 1) / n0
    k = 1
    while x > 0 and scale * x**k / k > 2.0**-8:
        k += 1
    reduced = k - 1
    terms = reduced
    while x > 0 and scale * x ** (terms + 1) / (terms + 1) > 2.0**-60:
        terms += 1
    bits = reduced * math.log2(max(L, 2)) + 64
    return Plan(reduced, terms, max(2, math.ceil(bits / LIMB)))


def anchors(t0: int, n0: np.ndarray, p: Plan) -> list[list[np.ndarray]]:
    bits = LIMB * p.limbs
    coef = []
    with ctx.workprec(bits + 2 * t0.bit_length() + 64):
        scale = arb(t0) / (2 * arb.pi())
        for k in range(p.reduced + 1):
            q = []
            for n in n0.tolist():
                if k == 0:
                    v = scale * arb(n).log()
                else:
                    v = scale / (k * arb(n) ** k)
                    if k % 2 == 0:
                        v = -v
                q.append(fixed(v, bits))
            coef.append(split(np.array(q, dtype=object), p.limbs))
    return [[c[:, None] for c in limbs] for limbs in coef]


def phase(t0: int, n0: np.ndarray, L: int) -> np.ndarray:
    p = plan(t0, L, int(n0[0]))
    j = np.arange(L, dtype=np.uint64)[None, :]
    f = turns(horner(anchors(t0, n0, p), j))
    if p.terms > p.reduced:
        x = np.arange(L, dtype=float)[None, :] / n0[:, None]
        tail = np.zeros_like(x)
        for k in range(p.terms, p.reduced, -1):
            tail = tail * x + (1 if k % 2 else -1) / k
        f = f + (t0 / TWO_PI) * tail * x ** (p.reduced + 1)
    return f


def blocks(lo: int, hi: int, width: float):
    n0 = lo
    while n0 <= hi:
        L = min(max(1, int(n0 // width)), _CHUNK)
        nb = min(max(1, _CHUNK // L), (hi - n0 + 1) // L)
        if nb == 0:
            L, nb = hi - n0 + 1, 1
        yield n0 + L * np.arange(nb, dtype=np.int64), L
        n0 += nb * L


def moments(t0: int, n0: np.ndarray, L: int, R: int) -> tuple[np.ndarray, np.ndarray]:
    f = phase(t0, n0, L)
    j = np.arange(L, dtype=float)
    a = np.exp(-2j * math.pi * f) / np.sqrt(n0[:, None] + j)
    mid = (L - 1) / 2
    cen = n0 + mid
    d = np.log1p((j - mid) / cen[:, None])
    mu = np.empty((len(n0), R), dtype=complex)
    for r in range(R):
        mu[:, r] = a.sum(axis=1)
        if r + 1 < R:
            a *= d
    return np.log(cen), mu


def _piece(args) -> np.ndarray:
    t0, lo, hi, width, R, delta, m, tol = args
    cs, mus = [], []
    for n0, L in blocks(lo, hi, width):
        c, mu = moments(t0, n0, L, R)
        cs.append(c)
        mus.append(mu)
    x = delta * np.concatenate(cs)
    mu = np.concatenate(mus)
    return np.stack([nufft(x, mu[:, r], m, tol) for r in range(R)])


def taylor_terms(rho: float, eps: float = 2.0**-60) -> int:
    R, term = 1, 1.0
    while term > eps:
        term *= rho / R
        R += 1
    return R


class SegmentedWindow(ZWindow):
    def __init__(self, t0: int, u_lo: float, u_hi: float, oversample: float = 2.0,
                 tol: float = 1e-12, block: int = 1 << 13, workers: int = 1):
        if not u_lo < 0 < u_hi:
            raise ValueError("need u_lo < 0 < u_hi")
        self.t0_int = t0 = int(t0)
        self.t0 = float(t0)
        self.u_lo, self.u_hi = u_lo, u_hi
        with mpmath.workdps(30 + len(str(t0))):
            T = mpmath.mpf(t0)
            a0 = mpmath.sqrt(T / (2 * mpmath.pi))
            self.n_min = int(mpmath.floor(mpmath.sqrt((T + u_lo) / (2 * mpmath.pi))))
            self.n = n = int(mpmath.floor(mpmath.sqrt((T + u_hi) / (2 * mpmath.pi))))
            self.a_int = int(mpmath.floor(a0))
            self.a_frac = float(a0 - self.a_int)
            self.a0 = float(a0)
            self.jumps = [
                (k, math.log(k), complex(mpmath.expjpi(-2 * mpmath.frac(T * mpmath.log(k)
                                                                         / (2 * mpmath.pi))))
                 / math.sqrt(k))
                for k in range(self.n_min + 1, n + 1)
            ]
        self.n_ref, self.theta_base = theta_reference(t0)
        self.sum = BandSum.empty(n, u_lo, u_hi, oversample, tol)
        U = self.sum.half * self.sum.delta
        width = max(8 * U, n / block)
        R = taylor_terms(U / (2 * width))
        cuts = np.unique(np.linspace(0, n, 4 * workers + 1).astype(np.int64))
        jobs = [(t0, int(a) + 1, int(b), width, R, self.sum.delta, self.sum.m, tol / 1000)
                for a, b in zip(cuts[:-1], cuts[1:], strict=False)]
        if workers > 1:
            with ProcessPoolExecutor(workers) as ex:
                G = sum(ex.map(_piece, jobs))
        else:
            G = sum(map(_piece, jobs))
        m = self.sum.m
        u = self.sum.delta * np.arange(-m // 2, m // 2)
        F = np.zeros(m, dtype=complex)
        for r in reversed(range(R)):
            F = F * (-1j * u) / (r + 1) + G[r]
        self.sum.samples = F * np.exp(1j * self.sum.beta * u)
        self.R, self.width = R, width
        self.corrections = min(4, math.ceil(18 / math.log10(self.a0)))

    def main_sum(self, u: ArrayLike) -> np.ndarray:
        u = np.atleast_1d(np.asarray(u, dtype=float))
        out = self.sum(u)
        if self.jumps:
            N = self.a_int + np.floor(self.a_frac + self._da(u)).astype(np.int64)
            for k, lk, b in self.jumps:
                extra = N < k
                out[extra] -= b * np.exp(-1j * u[extra] * lk)
        return out

    def _da(self, u: np.ndarray) -> np.ndarray:
        return self.a0 * np.expm1(0.5 * np.log1p(u / self.t0))

    def z(self, u: ArrayLike) -> np.ndarray:
        u = np.atleast_1d(np.asarray(u, dtype=float))
        th = self.theta_offset(u) + math.pi * (self.n_ref % 2)
        main = 2 * (np.exp(1j * th) * self.main_sum(u)).real
        da = self._da(u)
        p = self.a_frac + da
        fl = np.floor(p)
        odd = (self.a_int + fl.astype(np.int64)) % 2 == 1
        return main + rs_series(self.a0 + da, p - fl - 0.5, odd, self.corrections)


def gram_exact(n: int) -> int:
    with mpmath.workdps(30 + len(str(n))):
        x = n + mpmath.mpf(1) / 8
        t = 2 * mpmath.pi * x / mpmath.lambertw(x / mpmath.e).real
        target = n * mpmath.pi
        for _ in range(8):
            t -= (mpmath.siegeltheta(t) - target) / (mpmath.log(t / (2 * mpmath.pi)) / 2)
        return int(mpmath.nint(t))


def zeros_near(n_lo: int, n_hi: int, atol: float = 1e-10, **window
               ) -> tuple[SegmentedWindow, np.ndarray]:
    t0 = gram_exact((n_lo + n_hi) // 2)
    n_ref, base = theta_reference(t0)
    g = gram_offsets(float(t0), 0, base, [n_lo - n_ref, n_hi - n_ref])
    win = SegmentedWindow(t0, g[0] - 1, g[1] + 1, **window)
    ks = np.arange(n_lo - n_ref, n_hi - n_ref + 1)
    g = gram_offsets(win.t0, 0, win.theta_base, ks)
    win.first = n_lo + int(np.flatnonzero(good_gram(win.z(g), n0=n_lo))[0]) + 2
    u = gram_block_zeros(g, n_lo, win.z, win.z, atol=atol)
    return win, u
