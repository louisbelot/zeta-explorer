from __future__ import annotations

import math

import flint
import numpy as np

P = 998244353


def conv(a: np.ndarray, b: np.ndarray, n: int) -> np.ndarray:
    L = 1 << (len(a) + len(b) - 2).bit_length()
    f = np.fft.rfft(a, L)
    f *= np.fft.rfft(b, L)
    c = np.fft.irfft(f, L)[:n]
    del f
    return np.rint(c, out=c).astype(np.int64)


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


def eichler(K: int) -> np.ndarray:
    R = np.zeros(K, dtype=np.int64)
    for d in range(1, math.isqrt(8 * K - 1) + 1, 2):
        e0 = d + 6 * d % 8
        k0 = (d * e0 - 7) // 8
        R[k0::d] += 4 * e0 - 8 * d + 32 * np.arange(len(R[k0::d]))
    return R


def series_divide(R: np.ndarray, S: np.ndarray, B: int = 1 << 23) -> np.ndarray:
    n = len(R)
    B = min(B, n)
    inv = flint.nmod_poly(S[:B].tolist(), P).inverse_series_trunc(B)
    X = np.zeros(n, dtype=np.int64)
    for s in range(0, n, B):
        e = min(n, s + B)
        rhs = R[s:e] - conv(X[:s], S[:e], e)[s:] if s else R[:e]
        W = inv.mul_low(flint.nmod_poly((rhs % P).tolist(), P), e - s)
        w = np.zeros(e - s, dtype=np.int64)
        w[: W.length()] = np.fromiter(map(int, W.coeffs()), dtype=np.int64, count=W.length())
        X[s:e] = np.where(w > P // 2, w - P, w)
    return X


def bases(M: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    K = M // 8 + 1
    nabla = triangular(K)
    c3 = 4 * conv(conv(nabla, nabla, K), nabla, K)
    del nabla
    m = M // 16 + 1
    th, n2 = theta(m), triangular(m, 2)
    c4 = 6 * conv(n2, conv(th, th, m), m)
    c8 = 12 * conv(conv(n2, n2, m), th, m)
    del th, n2

    R = eichler(K)
    for r in range(4):
        n = len(R[r::4])
        R[r::4] -= 2 * conv(c3[r::4], triangular(n), n)
    half = theta((K + 1) // 2)
    c7 = np.empty(K, dtype=np.int64)
    c7[0::2] = series_divide(R[0::2], half)
    c7[1::2] = series_divide(R[1::2], half)
    return tuple(c.astype(np.int32) for c in (c3, c4, c8, c7))


def scale(e, chi: int):
    return 1 + (2 - chi) * (2**e - 1)


class Table:
    def __init__(self, M: int):
        self.M = M
        self.base = bases(M)

    def h12(self, D) -> np.ndarray:
        D = np.asarray(D, dtype=np.int64)
        v = np.frexp(np.where(D == 0, 1, D & -D))[1] - 1
        u = D >> v
        a, odd = v // 2, v % 2 == 1
        c3, c4, c8, c7 = self.base
        out = np.where(D == 0, -1, 0).astype(np.int64)
        for s, base, i, e, chi in ((~odd & (u % 8 == 3), c3, (u - 3) // 8, a, -1),
                                   (~odd & (u % 8 == 7), c7, (u - 7) // 8, a, 1),
                                   (~odd & (u % 4 == 1) & (a > 0), c4, (u - 1) // 4, a - 1, 0),
                                   (odd & (a > 0), c8, (u - 1) // 2, a - 1, 0)):
            out[s] = base[i[s]] * scale(e[s], chi)
        return out

    def __getitem__(self, D) -> np.ndarray:
        return self.h12(D) / 12

    @property
    def nbytes(self) -> int:
        return sum(b.nbytes for b in self.base)


def table12(M: int) -> np.ndarray:
    return Table(M).h12(np.arange(M + 1))


def table(M: int) -> Table:
    return Table(M)
