from __future__ import annotations

import math

import numpy as np

from zeta_explorer.explicit import primes
from zeta_explorer.harmonic import bessel_sums
from zeta_explorer.murmur import arith


def _units(c: int) -> tuple[np.ndarray, np.ndarray]:
    x = np.flatnonzero(np.gcd(np.arange(c), c) == 1)
    return x, np.array([pow(int(a), -1, c) for a in x], dtype=np.int64)


def kloosterman(m: int, n: int, c: int) -> float:
    x, xi = _units(c)
    return float(np.cos(2 * math.pi * ((m * x + n * xi) % c) / c).sum())


def kloosterman_row(c: int) -> np.ndarray:
    x, xi = _units(c)
    a = np.arange(c)[:, None]
    return np.cos(2 * math.pi * ((x[None, :] + a * xi[None, :]) % c) / c).sum(axis=1)


def _J(k: int, x: np.ndarray) -> np.ndarray:
    return bessel_sums(np.asarray(x, dtype=float), (np.array([k - 1]), np.ones(1)))


def petersson(k: int, N: int, m: int, n: int, C: int) -> float:
    c = N * np.arange(1, C // N + 1)
    S = np.array([kloosterman(m, n, int(q)) for q in c])
    x = 4 * math.pi * math.sqrt(m * n) / c
    tail = 2 * math.pi * (-1) ** (k // 2) * float(np.sum(S / c * _J(k, x)))
    return (m == n) + tail


def twisted(k: int, N: np.ndarray, p: np.ndarray, C: int) -> np.ndarray:
    N = np.asarray(N, dtype=np.int64)
    p = np.asarray(p, dtype=np.int64)
    y = p / N
    out = np.zeros(len(p))
    for c in range(1, C + 1):
        ok = np.gcd(N, c) == 1
        if not ok.any():
            continue
        x, xi = _units(c)
        inv = np.zeros(c, dtype=np.int64)
        inv[x] = xi
        a = (p[ok] % c) * inv[N[ok] % c] % c
        out[ok] += kloosterman_row(c)[a] / c * _J(k, 4 * math.pi * np.sqrt(y[ok]) / c)
    return 2 * math.pi * np.sqrt(y) * out


def cutoff(k: int, y: float, tol: float) -> int:
    nu = k - 1
    lead = 8 * math.pi * (2 * math.pi * math.sqrt(y)) ** nu / math.factorial(nu) / (nu - 5 / 6)
    return max(8, math.ceil((lead / tol) ** (1 / (nu - 5 / 6))))


def density(k: int, y: np.ndarray, C: int = 300) -> np.ndarray:
    y = np.asarray(y, dtype=float)
    phi, _, sqfree = arith(C)
    c = np.flatnonzero(sqfree[1:]) + 1
    x = 4 * math.pi * np.sqrt(y)[:, None] / c[None, :]
    J = _J(k, x.ravel()).reshape(x.shape)
    return 2 * math.pi * np.sqrt(y) * (J / (c * phi[c])).sum(axis=1)


def pairs(levels: np.ndarray, lo: float, hi: float) -> tuple[np.ndarray, np.ndarray]:
    ps = primes(int(hi * levels.max()) + 1)
    N, p = np.meshgrid(levels, ps, indexing="ij")
    y = p / N
    keep = (y >= lo) & (y < hi) & (N % p != 0)
    return N[keep], p[keep]


def prime_levels(X: int, Y: int) -> np.ndarray:
    ps = primes(X + Y)
    return ps[ps >= X]


def murmuration(k: int, levels: np.ndarray, edges: np.ndarray,
                tol: float = 1e-6) -> tuple[np.ndarray, np.ndarray]:
    edges = np.asarray(edges, dtype=float)
    N, p = pairs(levels, edges[0], edges[-1])
    y = p / N
    data = twisted(k, N, p, cutoff(k, edges[-1], tol))
    b = np.digitize(y, edges) - 1
    n = np.bincount(b, minlength=len(edges) - 1)
    mean = np.bincount(b, data, len(edges) - 1) / n
    return mean, np.bincount(b, density(k, y), len(edges) - 1) / n
