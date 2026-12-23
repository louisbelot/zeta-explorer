from __future__ import annotations

import functools
import math
import os
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor

import mpmath
import numpy as np
from numpy.polynomial import Chebyshev
from numpy.typing import ArrayLike

from zeta_explorer.explicit import primes
from zeta_explorer.multieval import zeros_fast
from zeta_explorer.segmented import zeros_near
from zeta_explorer.spacing import gue_spacing, pair_correlation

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


def q_const(P: int = 10**6) -> float:
    p, lp = _primes(P)
    return float((lp**3 / (p - 1) ** 2).sum())


def kappa(P: int = 10**6) -> float:
    return q_const(P) / (math.sqrt(3) * lam(P) ** 1.5)


def rz_beta(t: float, P: int = 10**6) -> float:
    return 1 + kappa(P) / n_eff(t, P)


def _nodes(s: float, m: int) -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(m)
    return s * (x + 1) / 2, np.sqrt(s * w / 2)


def _cue_kernel(d: np.ndarray, N: float) -> np.ndarray:
    with np.errstate(invalid="ignore"):
        return np.where(d == 0, 1.0, np.sin(math.pi * d) / (N * np.sin(math.pi * d / N)))


def _rz_term(d: np.ndarray, beta: float) -> np.ndarray:
    return math.pi * d * np.sin(math.pi * beta * d) / 6


def kernel_gap(s: float, k: Callable[[np.ndarray], np.ndarray], m: int = 40) -> float:
    if s <= 0:
        return 1.0
    x, w = _nodes(s, m)
    d = x[:, None] - x[None, :]
    return float(np.linalg.det(np.eye(m) - w[:, None] * k(d) * w[None, :]))


def cue_gap(s: float, N: float, m: int = 40) -> float:
    return kernel_gap(s, functools.partial(_cue_kernel, N=N), m)


def rz_gap_slope(s: float, beta: float, m: int = 40) -> float:
    if s <= 0:
        return 0.0
    x, w = _nodes(s, m)
    d = x[:, None] - x[None, :]
    I_K = np.eye(m) - w[:, None] * np.sinc(d) * w[None, :]
    L = w[:, None] * _rz_term(d, beta) * w[None, :]
    return float(-np.linalg.det(I_K) * np.trace(np.linalg.solve(I_K, L)))


@functools.cache
def _cue_interpolant(N: float, s_max: float = 4.0, deg: int = 70) -> Chebyshev:
    return Chebyshev.interpolate(np.vectorize(lambda s: cue_gap(s, N)), deg, domain=[0, s_max])


@functools.cache
def _rz_interpolant(beta: float, s_max: float = 4.0, deg: int = 70) -> Chebyshev:
    f = np.vectorize(lambda s: rz_gap_slope(s, beta))
    return Chebyshev.interpolate(f, deg, domain=[0, s_max]).deriv(2)


def cue_spacing(s: ArrayLike, N: float, s_max: float | None = None) -> np.ndarray:
    s = np.asarray(s, dtype=float)
    s_max = min(4.0, 0.9 * N) if s_max is None else s_max
    p = _cue_interpolant(float(N), s_max).deriv(2)(np.clip(s, 0, s_max))
    return np.where(s < s_max, p, 0.0)


def spacing_correction(s: ArrayLike, beta: float = 1.0) -> np.ndarray:
    s = np.asarray(s, dtype=float)
    return np.where(s < 4.0, _rz_interpolant(float(beta))(np.clip(s, 0, 4.0)), 0.0)


def rz_spacing(s: ArrayLike, t: float, P: int = 10**6) -> np.ndarray:
    N = n_eff(t, P)
    return gue_spacing(s) + spacing_correction(s, rz_beta(t, P)) / N**2


def _chunk(args: tuple[int, int, float, int, np.ndarray], workers: int = 0) -> dict:
    n_lo, n_hi, u_max, bins, ells = args
    if workers:
        win, u = zeros_near(n_lo, n_hi, workers=workers)
    else:
        win, u = zeros_fast(n_lo, n_hi)
    x = win.unfold(u)
    starts = int(np.count_nonzero(x <= x[-1] - u_max))
    gaps = np.histogram(np.diff(x), np.linspace(0, 4, round(4 * bins / u_max) + 1))[0]
    _, dens = pair_correlation(x, u_max, bins)
    s2 = np.empty(len(ells))
    for k, ell in enumerate(ells):
        s = np.arange(x[0], x[-1] - ell, 0.25)
        n = np.searchsorted(x, s + ell) - np.searchsorted(x, s)
        s2[k] = np.mean((n - ell) ** 2)
    return {
        "zeros": len(u),
        "starts": starts,
        "density": dens,
        "gaps": gaps,
        "s2": s2,
        "t": win.t0 + float(np.median(u)),
    }


def measure(
    n0: int,
    count: int,
    chunk: int = 200_000,
    u_max: float = 3.0,
    bins: int = 150,
    ells: ArrayLike = (0.5, 1, 2, 4, 8, 16, 32),
    workers: int | None = None,
    segmented: bool = False,
) -> dict:
    ells = np.asarray(ells, dtype=float)
    end = n0 + count
    jobs = [(n, min(n + chunk, end), u_max, bins, ells) for n in range(n0, end, chunk)]
    if segmented:
        parts = [_chunk(job, workers or os.cpu_count()) for job in jobs]
    else:
        with ProcessPoolExecutor(workers) as pool:
            parts = list(pool.map(_chunk, jobs))
    w = np.array([p["starts"] for p in parts], dtype=float)
    dens = np.array([p["density"] for p in parts])
    mean = w @ dens / w.sum()
    spread = np.sqrt(w @ (dens - mean) ** 2 / w.sum() / (len(parts) - 1))
    edges = np.linspace(0, u_max, bins + 1)
    gaps = np.array([p["gaps"] for p in parts], dtype=float)
    gap_edges = np.linspace(0, 4, gaps.shape[1] + 1)
    gap_density = gaps / gaps.sum(axis=1, keepdims=True) / np.diff(gap_edges)
    return {
        "edges": edges,
        "density": mean,
        "err": spread,
        "gap_edges": gap_edges,
        "gap_density": gaps.sum(axis=0) / gaps.sum() / np.diff(gap_edges),
        "gap_err": np.std(gap_density, axis=0, ddof=1) / math.sqrt(len(parts)),
        "ells": ells,
        "s2": np.mean([p["s2"] for p in parts], axis=0),
        "s2_err": np.std([p["s2"] for p in parts], axis=0, ddof=1) / math.sqrt(len(parts)),
        "t": np.array([p["t"] for p in parts]),
        "zeros": sum(p["zeros"] for p in parts),
    }
