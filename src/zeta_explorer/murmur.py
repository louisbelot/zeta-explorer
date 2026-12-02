from __future__ import annotations

import math

import mpmath
import numpy as np

from zeta_explorer.explicit import primes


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
