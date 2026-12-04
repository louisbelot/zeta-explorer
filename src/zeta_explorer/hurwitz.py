from __future__ import annotations

import math

import flint
import numpy as np

P = 998244353


def conv(a: np.ndarray, b: np.ndarray, n: int) -> np.ndarray:
    L = 1 << (len(a) + len(b) - 2).bit_length()
    c = np.fft.irfft(np.fft.rfft(a, L) * np.fft.rfft(b, L), L)[:n]
    return np.rint(c).astype(np.int64)


def triangular(n: int, step: int = 1) -> np.ndarray:
    i = np.arange(math.isqrt(2 * n) + 2)
    T = step * (i * (i + 1) // 2)
    out = np.zeros(n, dtype=np.int64)
    out[T[T < n]] = 1
    return out


def theta(n: int) -> np.ndarray:
    s = np.arange(math.isqrt(n - 1) + 1)
    out = np.zeros(n, dtype=np.int64)
    out[s * s] = 2
    out[0] = 1
    return out


def divisor_sums(n: int) -> tuple[np.ndarray, np.ndarray]:
    sigma = np.zeros(n, dtype=np.int64)
    lam = np.zeros(n, dtype=np.int64)
    for d in range(1, math.isqrt(n - 1) + 1):
        e = np.arange(d, (n - 1) // d + 1)
        sigma[d * d :: d] += d + e
        lam[d * d :: d] += 2 * d
        sigma[d * d] -= d
        lam[d * d] -= d
    return sigma, lam


def scale(e: int, chi: int) -> int:
    return 1 + (2 - chi) * (2**e - 1)


def assemble(M: int, c3: np.ndarray, c4: np.ndarray, c8: np.ndarray, U: np.ndarray) -> np.ndarray:
    L = np.zeros(M + 1, dtype=np.int64)
    L[0] = -1
    for start, step, base, chi in ((3, 8, 4 * c3, -1), (7, 8, 12 * U, 1),
                                   (4, 16, 6 * c4, 0), (8, 16, 12 * c8, 0)):
        e = 0
        while start << 2 * e <= M:
            n = (M - (start << 2 * e)) // (step << 2 * e) + 1
            L[start << 2 * e :: step << 2 * e] = base[:n] * scale(e, chi)
            e += 1
    return L


def table12(M: int) -> np.ndarray:
    K = max((M + 1) // 8, 1)
    nabla = triangular(M // 8 + 1)
    c3 = conv(conv(nabla, nabla, len(nabla)), nabla, len(nabla))
    m = M // 16 + 1
    th, n2 = theta(m), triangular(m, 2)
    c4 = conv(n2, conv(th, th, m), m)
    c8 = conv(conv(n2, n2, m), th, m)

    psi = triangular(K)
    inv = flint.nmod_poly(psi.tolist(), P).inverse_series_trunc(K)
    sigma, lam = divisor_sums(2 * K + 1)
    U = np.zeros(K, dtype=np.int64)
    J = 0
    while J < K:
        hi = min(K, max(1, 4 * J))
        L4 = assemble(8 * hi, c3, c4, c8, U)[::4]
        k = np.arange(J + 1, hi + 1)
        rhs = 24 * sigma[2 * k] - 12 * lam[2 * k] - conv(L4, theta(2 * hi + 1), 2 * hi + 1)[2 * k]
        if J:
            rhs -= 24 * conv(U[:J], psi[:hi], hi)[J:hi]
        W = inv.mul_low(flint.nmod_poly((rhs % P).tolist(), P), hi - J)
        w = np.array([int(x) for x in W.coeffs()] + [0] * (hi - J - W.length()), dtype=object)
        U[J:hi] = np.where(w > P // 2, w - P, w).astype(np.int64) // 24
        J = hi
    return assemble(M, c3, c4, c8, U)


def table(M: int) -> np.ndarray:
    return table12(M) / 12
