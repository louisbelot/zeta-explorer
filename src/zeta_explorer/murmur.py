from __future__ import annotations

import math

import numpy as np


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
