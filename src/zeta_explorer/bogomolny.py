from __future__ import annotations

import functools
import math

import mpmath
import numpy as np
from numpy.polynomial import Chebyshev
from numpy.typing import ArrayLike

from zeta_explorer.explicit import primes
from zeta_explorer.spacing import gue_spacing

TWO_PI = 2 * math.pi


@functools.cache
def _primes(P: int) -> tuple[np.ndarray, np.ndarray]:
    p = primes(P).astype(float)
    return p, np.log(p)


def _log1p(z: np.ndarray) -> np.ndarray:
    return 0.5 * np.log1p(2 * z.real + abs(z) ** 2) + 1j * np.arctan2(z.imag, 1 + z.real)


def arithmetic(r: ArrayLike, P: int = 10**6, block: int = 64) -> tuple[np.ndarray, np.ndarray]:
    r = np.atleast_1d(np.asarray(r, dtype=float))
    p, lp = _primes(P)
    logA = np.empty(len(r), dtype=complex)
    B = np.empty(len(r), dtype=complex)
    for i in range(0, len(r), block):
        phi = np.outer(r[i : i + block], lp)
        one_minus = 2 * np.sin(phi / 2) ** 2 + 1j * np.sin(phi)
        logA[i : i + block] = _log1p(-(one_minus**2) / (p - 1) ** 2).sum(axis=1)
        B[i : i + block] = ((lp / (p * np.exp(1j * phi) - 1)) ** 2).sum(axis=1)
    return logA, B


def zeta_terms(r: ArrayLike, dps: int = 30) -> tuple[np.ndarray, np.ndarray]:
    r = np.atleast_1d(np.asarray(r, dtype=float))
    d = np.empty(len(r))
    s = np.empty(len(r))
    with mpmath.workdps(dps):
        for i, ri in enumerate(r):
            z0, z1, z2 = (mpmath.zeta(mpmath.mpc(1, ri), 1, k) for k in range(3))
            pole = 1 / mpmath.mpf(ri) ** 2
            d[i] = float(mpmath.re((z2 * z0 - z1**2) / z0**2) + pole)
            s[i] = float(abs(z0) ** 2 - pole)
    return d, s


def _re_expm1(z: np.ndarray) -> np.ndarray:
    return np.expm1(z.real) * np.cos(z.imag) - 2 * np.sin(z.imag / 2) ** 2


def r2(x: ArrayLike, t: float, P: int = 10**6) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    L = math.log(t / TWO_PI)
    r = TWO_PI * np.abs(x.ravel()) / L
    out = np.zeros(len(r))
    nz = r > 0
    r = r[nz]
    d, s = zeta_terms(r)
    logA, B = arithmetic(r, P)
    w = logA - 1j * r * L
    F = d + s * np.exp(w).real + _re_expm1(w) / r**2 - B.real
    out[nz] = 1 + 2 * F / L**2
    return out.reshape(x.shape)


def lam(P: int = 10**6) -> float:
    s0 = zeta_terms([1e-6])[1][0]
    return float(s0 + arithmetic([0.0], P)[1][0].real)


def bin_average(edges: ArrayLike, f, nodes: int = 4) -> np.ndarray:
    edges = np.asarray(edges, dtype=float)
    g, w = np.polynomial.legendre.leggauss(nodes)
    mid, half = (edges[1:] + edges[:-1]) / 2, np.diff(edges) / 2
    return f(mid[:, None] + half[:, None] * g) @ w / 2


def binned(edges: ArrayLike, ts: ArrayLike, nodes: int = 4, P: int = 10**6) -> np.ndarray:
    ts = np.atleast_1d(ts)
    return sum(bin_average(edges, functools.partial(r2, t=t, P=P), nodes) for t in ts) / len(ts)


def number_variance(ell: ArrayLike, x: ArrayLike, R: ArrayLike) -> np.ndarray:
    x, R = np.asarray(x, dtype=float), np.asarray(R, dtype=float)
    dx = x[1] - x[0]
    h = 1 - R
    m0 = np.concatenate(([0.0], np.cumsum((h[1:] + h[:-1]) / 2) * dx))
    xh = x * h
    m1 = np.concatenate(([0.0], np.cumsum((xh[1:] + xh[:-1]) / 2) * dx))
    ell = np.asarray(ell, dtype=float)
    return ell - 2 * (ell * np.interp(ell, x, m0) - np.interp(ell, x, m1))


def gue_number_variance(ell: ArrayLike) -> np.ndarray:
    ell = np.asarray(ell, dtype=float)
    u = TWO_PI * ell
    ci = np.array([float(mpmath.ci(v)) for v in u.ravel()]).reshape(u.shape)
    si = np.array([float(mpmath.si(v)) for v in u.ravel()]).reshape(u.shape)
    log_part = np.log(u) + np.euler_gamma + 1 - np.cos(u) - ci
    return log_part / math.pi**2 + ell * (1 - 2 * si / math.pi)


def n_eff(t: float, P: int = 10**6) -> float:
    return math.log(t / TWO_PI) / math.sqrt(12 * lam(P))


def cue_gap(s: float, N: float, m: int = 40) -> float:
    if s <= 0:
        return 1.0
    x, w = np.polynomial.legendre.leggauss(m)
    x = s * (x + 1) / 2
    w = np.sqrt(s * w / 2)
    d = x[:, None] - x[None, :]
    with np.errstate(invalid="ignore"):
        K = np.where(d == 0, 1.0, np.sin(math.pi * d) / (N * np.sin(math.pi * d / N)))
    return float(np.linalg.det(np.eye(m) - w[:, None] * K * w[None, :]))


@functools.cache
def _cue_interpolant(N: float, s_max: float = 4.0, deg: int = 70) -> Chebyshev:
    return Chebyshev.interpolate(np.vectorize(lambda s: cue_gap(s, N)), deg, domain=[0, s_max])


def cue_spacing(s: ArrayLike, N: float, s_max: float | None = None) -> np.ndarray:
    s = np.asarray(s, dtype=float)
    s_max = min(4.0, 0.9 * N) if s_max is None else s_max
    p = _cue_interpolant(float(N), s_max).deriv(2)(np.clip(s, 0, s_max))
    return np.where(s < s_max, p, 0.0)


def spacing_correction(s: ArrayLike) -> np.ndarray:
    s = np.asarray(s, dtype=float)
    p = gue_spacing(s)
    q40, q80 = (N**2 * (cue_spacing(s, N) - p) for N in (40.0, 80.0))
    return (4 * q80 - q40) / 3