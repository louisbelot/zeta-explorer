from __future__ import annotations

import math

import numpy as np

from zeta_explorer.hecke import kloosterman

Window = tuple[np.ndarray, np.ndarray]


def sharp(K: int, H: int, delta: int | None = None) -> Window:
    lo = K - H + (K - H) % 2
    ks = np.arange(lo, K + H + 1, 2)
    if delta is not None:
        ks = ks[(ks // 2) % 2 == delta]
    return ks - 1, np.ones(len(ks))


def gaussian(K: int, M: float, width: float = 6.0) -> Window:
    ks = np.arange(max(2, math.ceil((K - width * M) / 2) * 2), math.floor(K + width * M) + 1, 2)
    return ks - 1, np.exp(-(((ks - K) / M) ** 2))


def debye(nu: float, x: np.ndarray) -> np.ndarray:
    r = np.minimum(np.asarray(x, dtype=float) / nu, 1.0)
    s = np.sqrt(1 - r * r)
    with np.errstate(divide="ignore"):
        return np.exp(nu * (s - np.log((1 + s) / r)))


def bessel_sums(x: np.ndarray, window: Window, chunk: int = 4096) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    ls, w = window
    want = np.zeros(int(ls.max()) + 1)
    want[ls] = w
    out = np.empty_like(x)
    idx = np.argsort(x)
    for part in np.array_split(idx, max(1, -(-len(x) // chunk))):
        xs = x[part]
        top = max(float(xs.max()), float(ls.max()))
        L = math.ceil(top + 12 * top ** (1 / 3) + 40)
        nxt, cur = np.zeros_like(xs), np.ones_like(xs)
        win, norm = np.zeros_like(xs), np.zeros_like(xs)
        for v in range(L, 0, -1):
            if v < len(want) and want[v]:
                win += want[v] * cur
            if v % 2 == 0:
                norm += 2 * cur
            nxt, cur = cur, (2 * v / xs) * cur - nxt
            big = np.abs(cur) > 1e250
            if big.any():
                s = np.where(big, 1e-250, 1.0)
                nxt *= s
                cur *= s
                win *= s
                norm *= s
        win += want[0] * cur
        norm += cur
        out[part] = win / norm
    return out


def petersson_sums(n: np.ndarray, window: Window, tol: float = 1e-18) -> np.ndarray:
    n = np.asarray(n, dtype=np.int64)
    ls, w = window
    signs = np.where(((ls + 1) // 2) % 2 == 0, 1.0, -1.0)
    out = np.where(n == 1, np.sum(w * signs), 0.0)
    x0 = 4 * math.pi * np.sqrt(n.astype(float))
    v0 = float(ls.min())
    c = 1
    while True:
        x = x0 / c
        keep = (x >= v0) | (debye(v0, x) * w.sum() > tol)
        if not keep.any():
            return out
        S = np.array([kloosterman(1, a, c) for a in range(c)])
        out[keep] += 2 * math.pi * S[n[keep] % c] / c * bessel_sums(x[keep], window)
        c += 1
