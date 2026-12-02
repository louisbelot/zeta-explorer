from __future__ import annotations

import math

import mpmath
import numpy as np

from zeta_explorer.explicit import primes
from zeta_explorer.hecke import dimension

ARTIN = 0.37395581361920228805
ZETA2 = math.pi**2 / 6


def hurwitz_table(N: int) -> np.ndarray:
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


def weights(K: int, H: int, delta: int) -> tuple[int, int]:
    k0 = math.ceil((K - H - 2 * delta) / 4) * 4 + 2 * delta
    return k0, (K + H - k0) // 4 + 1


def conductor(K: float) -> float:
    return float(mpmath.exp(mpmath.digamma(K / 2))) ** 2 / (4 * math.pi**2)


def trace_sums(P: int, k0: int, J: int) -> tuple[np.ndarray, np.ndarray]:
    ps = primes(P)
    tmax = np.floor(2 * np.sqrt(ps) - 1e-9).astype(np.int64)
    counts = 2 * tmax + 1
    owner = np.repeat(np.arange(len(ps)), counts)
    start = np.cumsum(counts) - counts
    t = np.arange(counts.sum()) - np.repeat(start + tmax, counts)
    p = ps[owner]
    D = 4 * p - t * t
    phi = np.arccos(t / (2 * np.sqrt(p)))
    s2 = np.sin(2 * phi)
    flat = np.abs(s2) < 1e-9
    ratio = np.where(flat, J * np.cos(2 * J * phi) / np.cos(2 * phi),
                     np.sin(2 * J * phi) / np.where(flat, 1, s2))
    kernel = np.sin((k0 - 1 + 2 * (J - 1)) * phi) * ratio
    H = hurwitz_table(int(D.max()))
    S = -np.bincount(owner, H[D] * kernel / np.sqrt(D), len(ps))
    j = np.arange(J)
    S -= (ps[:, None] ** (-(k0 - 1 + 4 * j[None, :]) / 2)).sum(axis=1)
    return ps, S


def murmuration(K: int, H: int, delta: int, edges: np.ndarray) -> np.ndarray:
    k0, J = weights(K, H, delta)
    N = conductor(K)
    edges = np.asarray(edges, dtype=float)
    ps, S = trace_sums(int(edges[-1] * N), k0, J)
    dim = sum(dimension(k0 + 4 * i) for i in range(J))
    y = ps / N
    keep = (y >= edges[0]) & (y < edges[-1])
    b = np.digitize(y[keep], edges) - 1
    lp = np.log(ps[keep])
    num = np.bincount(b, lp * S[keep], len(edges) - 1)
    den = np.bincount(b, lp, len(edges) - 1) * dim
    return (-1) ** delta * math.sqrt(N) * num / den


def _arith(Q: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    phi = np.arange(Q + 1, dtype=float)
    sigma = np.ones(Q + 1)
    sqfree = np.ones(Q + 1, dtype=bool)
    for p in primes(Q):
        phi[p::p] *= 1 - 1 / p
        sigma[p::p] *= p + 1
        sqfree[p * p :: p * p] = False
    return phi, sigma, sqfree


def _residual(Q: int, phi: np.ndarray, sigma: np.ndarray, sqfree: np.ndarray) -> float:
    q = np.flatnonzero(sqfree[1 : Q + 1]) + 1
    return 0.5 - float(np.sum(1 / (2 * ZETA2 * phi[q] * sigma[q])))


def atoms(u: float, v: float, Q: int = 2000) -> tuple[np.ndarray, np.ndarray, float]:
    phi, sigma, sqfree = _arith(Q)
    lo_s, hi_s = math.sqrt(u), math.sqrt(v)
    ys, ws = [], []
    for q in np.flatnonzero(sqfree[1:]) + 1:
        a = np.arange(max(1, math.ceil(q / hi_s - 1e-12)), math.floor(q / lo_s + 1e-12) + 1)
        a = a[np.gcd(a, q) == 1]
        ys.append((q / a) ** 2)
        ws.append((q / a) ** 3 / (ZETA2 * phi[q] ** 2 * sigma[q]))
    y, w = np.concatenate(ys), np.concatenate(ws)
    order = np.argsort(y)
    return y[order], w[order], _residual(Q, phi, sigma, sqfree)


def nu(u: float, v: float, Q: int = 2000) -> float:
    y, w, rest = atoms(u, v, Q)
    half = np.isclose(y, u, rtol=1e-12) | np.isclose(y, v, rtol=1e-12)
    return float(np.sum(np.where(half, 0.5, 1.0) * w)) + (v - u) * rest


def predicted(K: int, H: int, delta: int, edges: np.ndarray, Q: int = 2000) -> np.ndarray:
    k0, J = weights(K, H, delta)
    ks = k0 + 4 * np.arange(J)
    dims = np.array([dimension(int(k)) for k in ks], dtype=float)
    r = conductor(K) / np.array([conductor(int(k)) for k in ks])
    edges = np.asarray(edges, dtype=float)
    y, w, rest = atoms(edges[0] * r.min(), edges[-1] * r.max(), Q)
    cw = np.concatenate([[0.0], np.cumsum(w)])
    out = np.zeros(len(edges) - 1)
    for dk, rk in zip(dims, r, strict=True):
        x = edges * rk
        F = cw[np.searchsorted(y, x)] + x * rest
        out += dk * np.diff(F) / (np.diff(edges) * math.sqrt(rk))
    return out / dims.sum()


def coefficients(T: int) -> np.ndarray:
    c = np.full(T + 1, ARTIN)
    for p in primes(T):
        c[p::p] *= p * (p - 1) / (p * p - p - 1)
    c[0] = 1.0
    return c


def _cos_integral(t: int, u: float, v: float) -> float:
    w = 2 * math.pi * t

    def F(s: float) -> float:
        return float(-math.cos(w * s) / s**2 + w * math.sin(w * s) / s - w * w * mpmath.ci(w * s))

    return F(1 / math.sqrt(u)) - F(1 / math.sqrt(v))


def nu_fourier(u: float, v: float, T: int = 4000) -> float:
    c = coefficients(T)
    s = sum(c[t] * (1 - t / (T + 1)) * _cos_integral(t, u, v) for t in range(1, T + 1))
    return 0.5 * (v - u) + s
