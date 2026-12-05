from __future__ import annotations

import functools
import math

import numpy as np

from zeta_explorer.atkin import pairs
from zeta_explorer.characters import factor
from zeta_explorer.explicit import primes
from zeta_explorer.hurwitz import table
from zeta_explorer.murmur import ARTIN, arith
from zeta_explorer.newforms import dimension


@functools.cache
def constants(P: int = 10**7) -> tuple[float, float, float]:
    p = primes(P).astype(float)
    alpha = 2 * math.pi * np.exp(np.log1p((1 - 2 * p) / (p**4 - 2 * p * p + p)).sum())
    beta = 2 * math.pi * np.exp(np.log1p((p - 1) / (p**3 + p * p - p)).sum())
    gamma = 12 * np.exp(np.log1p(1 / (p * p + p - 1)).sum())
    return float(alpha), float(beta), float(gamma)


def nu(r: int) -> float:
    return math.prod(1 + q * q / (q**4 - 2 * q * q - q + 1) for q, _ in factor(r))


def nu_prime(r: int) -> float:
    return math.prod(q * (q - 1) / (q * q - q - 1) for q, _ in factor(r))


def chebyshev_u(w: int, x: np.ndarray) -> np.ndarray:
    theta = np.arccos(np.clip(x, -1, 1))
    s = np.sin(theta)
    flat = s < 1e-12
    ratio = np.sin((w + 1) * theta) / np.where(flat, 1, s)
    return np.where(flat, (w + 1) * np.cos(theta) ** w, ratio)


def density(k: int, y: np.ndarray, prime: bool = False) -> np.ndarray:
    y = np.asarray(y, dtype=float)
    if prime:
        alpha, beta, gamma, weight = 2 * math.pi * ARTIN, 2 * math.pi, 12.0, nu_prime
    else:
        alpha, beta, gamma, weight = *constants(), nu
    out = beta * np.sqrt(y) / (k - 1) - gamma * (k == 2) * y
    sign = (-1) ** (k // 2 - 1)
    for r in range(1, math.isqrt(int(4 * y.max())) + 1):
        inside = 4 * y > r * r
        ys = np.where(inside, y, r * r)
        term = np.sqrt(4 * ys - r * r) * chebyshev_u(k - 2, r / (2 * np.sqrt(ys)))
        out += sign * alpha / (k - 1) * weight(r) * np.where(inside, term, 0.0)
    return out


def traces(k: int, N: np.ndarray, p: np.ndarray, H: np.ndarray) -> np.ndarray:
    N = np.asarray(N, dtype=np.int64)
    p = np.asarray(p, dtype=np.int64)
    w = k - 2
    even = N % 2 == 0

    def h(D):
        return H[D] - np.where(even, H[D // 4], 0.0)

    s = h(4 * p * N) * chebyshev_u(w, np.zeros(len(p)))
    for r in range(1, math.isqrt(int((4 * p // N).max())) + 1):
        inside = r * r * N < 4 * p
        D = np.where(inside, 4 * p * N - r * r * N * N, 0)
        s += 2 * np.where(inside, h(D) * chebyshev_u(w, r * np.sqrt(N / p) / 2), 0.0)
    return (-1) ** (k // 2) * (-s / 2 + (k == 2) * (p + 1))


def squarefree_levels(X: int, Y: int) -> np.ndarray:
    levels = np.arange(X, X + Y + 1)
    return levels[arith(X + Y)[2][levels]]


def murmuration(k: int, levels: np.ndarray, edges: np.ndarray,
                prime: bool = False) -> tuple[np.ndarray, np.ndarray]:
    edges = np.asarray(edges, dtype=float)
    N, p = pairs(levels, edges[0], edges[-1])
    keep = p > 2
    N, p = N[keep], p[keep]
    H = table(int(4 * (p * N).max()))
    level, at = np.unique(N, return_inverse=True)
    dims = np.array([dimension(k, int(n)) for n in level], dtype=float)[at]
    b = np.digitize(p / N, edges) - 1
    total = np.bincount(b, dims, len(edges) - 1)
    data = np.bincount(b, traces(k, N, p, H), len(edges) - 1) / total
    return data, np.bincount(b, dims * density(k, p / N, prime), len(edges) - 1) / total
