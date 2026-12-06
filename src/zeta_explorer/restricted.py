from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike


@dataclass(frozen=True)
class Spline:
    k: int
    sigma: float

    @property
    def a(self) -> float:
        return 2 * self.sigma / self.k

    def f(self, x: ArrayLike) -> np.ndarray:
        return np.sinc(self.a * np.asarray(x, dtype=float)) ** self.k

    def fhat(self, u: ArrayLike) -> np.ndarray:
        return bspline(self.k, np.asarray(u, dtype=float) / self.a) / self.a

    def power(self, m: int) -> Spline:
        return Spline(m * self.k, m * self.sigma)

    def reach(self, tol: float = 1e-15) -> float:
        return self.k / (2 * math.pi * self.sigma) * tol ** (-1 / self.k)


def bspline(k: int, v: ArrayLike) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    shifts = np.arange(k) - (k - 1) / 2
    M = ((v[..., None] + shifts >= -0.5) & (v[..., None] + shifts < 0.5)).astype(float)
    for j in range(2, k + 1):
        z = v[..., None] + (np.arange(k - j + 1) - (k - j) / 2)
        M = ((j / 2 + z) * M[..., 1:] + (j / 2 - z) * M[..., :-1]) / (j - 1)
    return M[..., 0]


def newton(p: Sequence) -> list:
    out = [p[0]]
    if len(p) > 1:
        out.append(p[0] * p[0] - p[1])
    if len(p) > 2:
        out.append(p[0] ** 3 - 3 * p[0] * p[1] + 2 * p[2])
    return out


def _panels(X: float, n: int, width: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    m = max(1, math.ceil(X / width))
    y, w = np.polynomial.legendre.leggauss(n)
    edges = np.linspace(0, X, m + 1)
    h = np.diff(edges)[:, None] / 2
    return ((edges[:-1, None] + h * (y + 1)).ravel(), (h * w).ravel())
