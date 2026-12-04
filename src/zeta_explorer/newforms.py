from __future__ import annotations

import functools
import math
from fractions import Fraction

import numpy as np

from zeta_explorer.characters import factor, kronecker
from zeta_explorer.explicit import primes
from zeta_explorer.hecke import dimension as level_one
from zeta_explorer.hecke import gegenbauer, hurwitz
from zeta_explorer.hecke import trace as level_one_trace

H = functools.cache(hurwitz)


def _full_dimension(k: int, M: int) -> Fraction:
    qs = [q for q, _ in factor(M)]
    psi = math.prod(q + 1 for q in qs)
    nu2 = math.prod(1 + kronecker(-4, q) for q in qs)
    nu3 = math.prod(1 + kronecker(-3, q) for q in qs)
    d = Fraction((k - 1) * psi, 12) - Fraction(2 ** len(qs), 2) + (k == 2)
    d += (k // 4 - Fraction(k - 1, 4)) * nu2 + (k // 3 - Fraction(k - 1, 3)) * nu3
    return d


def dimension(k: int, N: int) -> int:
    if any(e > 1 for _, e in factor(N)):
        raise ValueError("level must be squarefree")
    total = sum((-2) ** len(factor(N // M)) * _full_dimension(k, M) for M in _divisors(N))
    return _integral(total, f"dim S_{k}({N})^new")


def hurwitz_level(D: int, N: int) -> Fraction:
    deep = H(D // (N * N)) if D % (N * N) == 0 else Fraction(0)
    return (1 + kronecker(-D, N)) * (H(D) - deep) + (N + 1) * deep


def _divisors(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def _integral(x: Fraction, what: str) -> int:
    if x.denominator != 1:
        raise ArithmeticError(f"{what} came out as {x}")
    return int(x)


@functools.cache
def trace(k: int, n: int, N: int) -> int:
    if factor(N) != [(N, 1)]:
        raise ValueError("plain traces are only implemented at prime level")
    if math.gcd(n, N) != 1:
        raise ValueError("n must be prime to the level")
    t_max = math.isqrt(4 * n)
    s = sum(gegenbauer(k, t, n) * hurwitz_level(4 * n - t * t, N) for t in range(-t_max, t_max + 1))
    hyper = sum(min(d, n // d) ** (k - 1) for d in _divisors(n))
    total = -s / 2 - hyper + (k == 2) * sum(_divisors(n))
    if level_one(k):
        total -= 2 * level_one_trace(k, n)
    return _integral(total, f"trace of T_{n} on S_{k}({N})^new")


@functools.cache
def trace_w(k: int, n: int, N: int) -> int:
    if math.gcd(n, N) != 1:
        raise ValueError("n must be prime to the level")
    r_max = math.isqrt(4 * n // N)
    s = Fraction(0)
    for r in range(-r_max, r_max + 1):
        D = 4 * N * n - N * N * r * r
        h = H(D) - (H(D // 4) if N % 2 == 0 else 0)
        s += gegenbauer(k, N * r, N * n) * h
    total = -s / (2 * N ** ((k - 2) // 2)) + (k == 2) * sum(_divisors(n))
    return _integral(total, f"trace of T_{n} W_{N} on S_{k}({N})")


def _pair(k: int, m: int, n: int, N: int) -> int:
    g = math.gcd(m, n)
    return sum(e ** (k - 1) * trace(k, m * n // (e * e), N) for e in _divisors(g))


def _triple(k: int, q: int, m: int, n: int, N: int) -> int:
    g = math.gcd(m, n)
    return sum(e ** (k - 1) * _pair(k, q, m * n // (e * e), N) for e in _divisors(g))


def eigensystems(k: int, N: int, ns: list[int]) -> tuple[np.ndarray, np.ndarray]:
    d = dimension(k, N)
    ms = [m for m in range(1, 4 * d + 8) if math.gcd(m, N) == 1][:d]
    G = np.array([[_pair(k, a, b, N) for b in ms] for a in ms], dtype=float)
    qs = [int(q) for q in primes(50) if q != N][:3]
    T = sum(c * np.array([[_triple(k, q, a, b, N) for b in ms] for a in ms], dtype=float)
            for c, q in zip((1, 3, 7), qs, strict=True))
    _, V = np.linalg.eig(np.linalg.solve(G, T))
    W = np.linalg.inv(V).real
    A = (W / W[:, :1]).T
    a = np.array([np.linalg.solve(A, [_pair(k, n, m, N) for m in ms]) for n in ns]).T
    eta = np.linalg.solve(A, [trace_w(k, m, N) for m in ms])
    return a, eta
