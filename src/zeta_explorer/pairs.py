from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.polynomial import chebyshev as cheb
from numpy.typing import ArrayLike

from zeta_explorer.characters import kronecker
from zeta_explorer.elliptic import Curve, EllipticL
from zeta_explorer.explicit import primes
from zeta_explorer.symsquare import SymSquare
from zeta_explorer.zeta import digamma, loggamma, zeta

Triple = Callable[[np.ndarray], tuple[np.ndarray, np.ndarray, np.ndarray]]
_CHI = np.array([-1.0, 0.0, 1.0])


@dataclass(frozen=True)
class Line:
    c: np.ndarray
    Y: float
    pole: bool

    def __call__(self, u: ArrayLike) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        u = np.asarray(u, dtype=complex)
        y = u.imag / self.Y
        if np.abs(y).max(initial=0) > 1:
            raise ValueError("u is outside the fitted line")
        d1 = cheb.chebder(self.c)
        f = cheb.chebval(y, self.c)
        fu = -1j * cheb.chebval(y, d1) / self.Y
        fuu = -cheb.chebval(y, cheb.chebder(d1)) / self.Y**2
        dlog = fu / f
        d2log = fuu / f - dlog * dlog
        if self.pole:
            return f / u, dlog - 1 / u, d2log + 1 / (u * u)
        return f, dlog, d2log


def line(fn: Callable[[np.ndarray], np.ndarray], Y: float, pole: bool = False,
         deg: int = 31, max_deg: int = 511) -> Line:
    def values(y):
        r, inv = np.unique(np.round(np.abs(y), 14), return_inverse=True)
        z = np.asarray(fn(1 + 1j * Y * r))[inv]
        return np.where(y < 0, np.conj(z), z)

    while deg <= max_deg:
        c = cheb.chebinterpolate(values, deg)
        if np.abs(c[-4:]).max() <= 1e-13 * np.abs(c).max():
            return Line(c, Y, pole)
        deg = 2 * deg + 1
    raise RuntimeError("the Chebyshev series did not converge")


def zeta_line(Y: float) -> Line:
    return line(lambda s: (s - 1) * zeta(s), Y, pole=True)


def sym_line(E: Curve, Y: float) -> Line:
    return line(SymSquare(E), Y)


@dataclass(frozen=True)
class Locals:
    p: np.ndarray
    lp: np.ndarray
    lam: np.ndarray
    sq: np.ndarray
    w: np.ndarray
    c: np.ndarray

    def chunks(self, size: int):
        for i in range(0, len(self.lp), size):
            sl = slice(i, i + size)
            yield (self.lp[sl][None, :], self.lam[sl][None, :, None], self.sq[sl][None, :, None],
                   self.w[sl][None], self.c[sl].T[:, None, :])

    def select(self, mask: np.ndarray) -> Locals:
        return Locals(self.p[mask], self.lp[mask], self.lam[mask], self.sq[mask], self.w[mask],
                      self.c[mask])


def family_locals(E: Curve, eta: int, P: int = 10**4) -> Locals:
    M = E.conductor
    p = primes(P)
    a = EllipticL(E).an(P)[p].astype(float)
    pf = p.astype(float)
    lam = a / np.sqrt(pf)
    good = p != M
    e = lam * lam - 1
    w = np.stack([pf / (2 * (pf + 1)), 1 / (pf + 1), pf / (2 * (pf + 1))], axis=1)
    c = np.stack([-e, e, -np.ones_like(e)], axis=1)
    w[~good] = [eta == -1, 0, eta == 1]
    c[~good, 0] = -lam[~good] ** 2
    c[~good, 1:] = 0
    return Locals(p, np.log(pf), lam, good.astype(float), w, c)


def _u(x, lam, sq):
    return 1 - lam * _CHI * x + sq * _CHI * _CHI * x * x


def _d(x, lp, lam, sq):
    return -lp[..., None] * x * (lam * _CHI - 2 * sq * _CHI * _CHI * x) / _u(x, lam, sq)


def _q(X, c):
    return 1 + X * (c[0] + X * (c[1] + X * c[2]))


def _logzq(X, c):
    return -np.log(1 - X), -np.log(_q(X, c))


def _phi(X, lp, c):
    q = _q(X, c)
    dq = c[0] + X * (2 * c[1] + 3 * X * c[2])
    d2q = 2 * c[1] + 6 * X * c[2]
    fz, fq = 1 / (1 - X), -dq / q
    hz, hq = fz * fz, (dq * dq - d2q * q) / (q * q)
    return -lp * X * fz, -lp * X * fq, lp * lp * (X * (fz + fq) + X * X * (hz + hq))


def _powers(a, lp):
    return np.exp(-(0.5 + a[:, None]) * lp), np.exp(-(0.5 - a[:, None]) * lp)


def log_a(loc: Locals, a: tuple[ArrayLike, ArrayLike], g: tuple[ArrayLike, ArrayLike],
          chunk: int = 128) -> np.ndarray:
    a1, a2, g1, g2 = (np.atleast_1d(np.asarray(z, dtype=complex)) for z in (*a, *g))
    a1, a2, g1, g2 = np.broadcast_arrays(a1, a2, g1, g2)
    out = np.zeros(a1.shape, dtype=complex)
    for lp, lam, sq, w, c in loc.chunks(chunk):
        x1, x2, y1, y2 = (_powers(z.ravel(), lp)[0] for z in (a1, a2, g1, g2))
        E = (w * _u(y1[..., None], lam, sq) * _u(y2[..., None], lam, sq)
             / (_u(x1[..., None], lam, sq) * _u(x2[..., None], lam, sq))).sum(-1)
        Y = 0
        for X, s in ((x1 * x1, (0, 1)), (x2 * x2, (0, 1)), (x1 * x2, (1, 1)),
                     (y1 * y1, (1, 0)), (y2 * y2, (1, 0)), (y1 * y2, (1, 1)),
                     (x1 * y1, (-1, -1)), (x1 * y2, (-1, -1)), (x2 * y1, (-1, -1)),
                     (x2 * y2, (-1, -1))):
            lz, lq = _logzq(X, c)
            Y = Y + s[0] * lz + s[1] * lq
        out += (np.log(E) - Y).sum(axis=1).reshape(a1.shape)
    return out


def one_sums(loc: Locals, a: ArrayLike, chunk: int = 512) -> tuple[np.ndarray, np.ndarray]:
    a = np.atleast_1d(np.asarray(a, dtype=complex))
    a1 = np.zeros(a.shape, dtype=complex)
    lk = np.zeros_like(a1)
    for lp, lam, sq, w, c in loc.chunks(chunk):
        x, xb = _powers(a.ravel(), lp)
        fz, fq, _ = _phi(x * x, lp, c)
        a1 += ((w * _d(x[..., None], lp, lam, sq)).sum(-1) - fq + fz).sum(axis=1).reshape(a.shape)
        E = (w * _u(x[..., None], lam, sq) / _u(xb[..., None], lam, sq)).sum(-1)
        Y = _logzq(xb * xb, c)[1] + _logzq(x * x, c)[0] - sum(_logzq(np.exp(-lp), c))
        lk += (np.log(E) - Y).sum(axis=1).reshape(a.shape)
    return a1, lk


def two_sums(loc: Locals, a1: ArrayLike, a2: ArrayLike,
             chunk: int = 128) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    a1, a2 = np.broadcast_arrays(np.atleast_1d(np.asarray(a1, dtype=complex)),
                                 np.atleast_1d(np.asarray(a2, dtype=complex)))
    shape = a1.shape
    a1, a2 = a1.ravel(), a2.ravel()
    D12 = np.zeros(len(a1), dtype=complex)
    S1 = np.zeros_like(D12)
    S2 = np.zeros_like(D12)
    for lp, lam, sq, w, c in loc.chunks(chunk):
        x1, xb1 = _powers(a1, lp)
        x2, xb2 = _powers(a2, lp)
        d1 = _d(x1[..., None], lp, lam, sq)
        d2 = _d(x2[..., None], lp, lam, sq)
        e1, e2 = (w * d1).sum(-1), (w * d2).sum(-1)
        D12 += ((w * d1 * d2).sum(-1) - e1 * e2 - _phi(x1 * x2, lp, c)[2]).sum(axis=1)
        for S, x, xb, xo, do in ((S1, x1, xb1, x2, d2), (S2, x2, xb2, x1, d1)):
            r = w * _u(x[..., None], lam, sq) / _u(xb[..., None], lam, sq)
            fz, fq, _ = _phi(xo * xo, lp, c)
            cz, cq, _ = _phi(xb * xo, lp, c)
            dz, dq, _ = _phi(x * xo, lp, c)
            S += ((r * do).sum(-1) / r.sum(-1)
                  - (2 * fq + cz + cq - dz - dq - fz - fq)).sum(axis=1)
    return D12.reshape(shape), S1.reshape(shape), S2.reshape(shape)


def _trivial(u):
    one = np.ones_like(u)
    return one, 0 * one, 0 * one


def j_terms(a1: np.ndarray, a2: np.ndarray, X1: np.ndarray, X2: np.ndarray, eps: int,
            zeta_f: Triple, sym_f: Triple | None = None,
            one1: tuple = (0, 1), one2: tuple = (0, 1), two: tuple = (0, 0, 0, 1)) -> np.ndarray:
    sym_f = sym_f or _trivial
    u, v = a1 + a2, a1 - a2

    def zq(s):
        z, sym = zeta_f(s), sym_f(s)
        return z[0] * sym[0], z[1] + sym[1], z[2] + sym[2]

    z1, dz1, _ = zeta_f(2 * a1)
    z2, dz2, _ = zeta_f(2 * a2)
    _, dq1, _ = sym_f(2 * a1)
    _, dq2, _ = sym_f(2 * a2)
    q0 = sym_f(np.zeros(1, dtype=complex))[0]
    k1 = sym_f(-2 * a1)[0] * z1 / q0
    k2 = sym_f(-2 * a2)[0] * z2 / q0
    c1, c2 = dq1 - dz1, dq2 - dz2
    zu, lu, dlu = zq(u)
    zv, lv, _ = zq(v)
    zmv, lmv, _ = zq(-v)
    D12, S1, S2, A12 = two
    J0 = dlu + D12 + (c1 + one1[0]) * (c2 + one2[0])
    J1 = -eps * X1 * k1 * one1[1] * (c2 + S1 + lmv - lu)
    J2 = -eps * X2 * k2 * one2[1] * (c1 + S2 + lv - lu)
    J12 = X1 * X2 * k1 * k2 * A12 * zu * zq(-u)[0] / (zv * zmv)
    return J0 + J1 + J2 + J12


def b_term(a: np.ndarray, X: np.ndarray, eps: int, zeta_f: Triple, sym_f: Triple | None = None,
           one: tuple = (0, 1)) -> np.ndarray:
    sym_f = sym_f or _trivial
    z, dz, _ = zeta_f(2 * a)
    _, dq, _ = sym_f(2 * a)
    k = sym_f(-2 * a)[0] * z / sym_f(np.zeros(1, dtype=complex))[0]
    return dq - dz + one[0] - eps * X * k * one[1]


def rmt_zeta(u: ArrayLike) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    u = np.asarray(u, dtype=complex)
    em = np.expm1(u)
    return -1 / np.expm1(-u), -1 / em, (em + 1) / (em * em)


def rmt_two_level(n: int, th1: ArrayLike, th2: ArrayLike) -> np.ndarray:
    th1 = np.asarray(th1, dtype=float)[:, None]
    th2 = np.asarray(th2, dtype=float)[None, :]

    def X(a):
        return np.exp(-(2 * n + 1) * a)

    h = n + 0.5
    a1 = 1j * th1
    b1 = b_term(a1, X(a1), -1, rmt_zeta)
    b2 = b_term(1j * th2, X(1j * th2), -1, rmt_zeta)
    J = sum(j_terms(a1, a2, X(a1), X(a2), -1, rmt_zeta) for a2 in (1j * th2, -1j * th2))
    return (h * h + h * (b1.real + b2.real) + 0.5 * J.real) / math.pi**2


@dataclass(frozen=True)
class Cheb2:
    c: np.ndarray
    T: float

    def __call__(self, t1: np.ndarray, t2: np.ndarray) -> np.ndarray:
        V1 = cheb.chebvander(2 * np.asarray(t1) / self.T - 1, self.c.shape[1] - 1)
        V2 = cheb.chebvander(np.asarray(t2) / self.T, self.c.shape[2] - 1)
        return np.einsum("ia,kab,jb->kij", V1, self.c, V2)


def _tail(c: np.ndarray, axis: int) -> float:
    return float(np.abs(np.take(c, [-3, -2, -1], axis=axis)).max())


def _cheb2(f: Callable, T: float, n1: int, n2: int, tol: float = 1e-7,
           n_max: int = 256) -> Cheb2:
    while True:
        y1, y2 = cheb.chebpts1(n1), cheb.chebpts1(n2)
        vals = np.stack(f(T * (y1 + 1) / 2, T * y2))
        V1 = np.linalg.inv(cheb.chebvander(y1, n1 - 1))
        V2 = np.linalg.inv(cheb.chebvander(y2, n2 - 1))
        c = np.einsum("ai,kij,bj->kab", V1, vals, V2)
        ok1, ok2 = _tail(c, 1) <= tol, _tail(c, 2) <= tol
        if ok1 and ok2:
            return Cheb2(c, T)
        if max(n1, n2) >= n_max:
            raise RuntimeError("the arithmetic factor did not converge on the grid")
        n1, n2 = (n1 if ok1 else 2 * n1), (n2 if ok2 else 2 * n2)


def _cheb1(f: Callable, T: float, n: int = 64, tol: float = 1e-9, n_max: int = 4096):
    while n <= n_max:
        y = cheb.chebpts1(n)
        c = np.linalg.solve(cheb.chebvander(y, n - 1), np.stack(f(T * y)).T).T
        if _tail(c, 1) <= tol:
            return c
        n *= 2
    raise RuntimeError("the one-level factor did not converge")


@dataclass(frozen=True)
class PairModel:
    E: Curve
    T: float
    zeta: Line
    sym: Line
    small: dict[int, Locals]
    one: dict[int, np.ndarray]
    two: dict[int, Cheb2]

    def one_level(self, eta: int, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        loc = self.small[eta]
        a, lk = one_sums(loc, 1j * t)
        big = cheb.chebval(t / self.T, self.one[eta].T)
        return a + big[0], np.exp(lk + big[1])

    def arithmetic(self, eta: int, t1: np.ndarray, t2: np.ndarray) -> tuple:
        a1, a2 = np.meshgrid(1j * t1, 1j * t2, indexing="ij")
        loc = self.small[eta]
        D12, S1, S2 = two_sums(loc, a1, a2)
        lA = log_a(loc, (-a1, -a2), (a1, a2))
        big = self.two[eta](t1, t2)
        return D12 + big[0], S1 + big[1], S2 + big[2], np.exp(lA + big[3])


def pair_model(E: Curve, T: float, P: int = 10**4, p0: int = 50) -> PairModel:
    Y = 2.05 * T
    small, one, two = {}, {}, {}
    for eta in (1, -1):
        loc = family_locals(E, eta, P)
        big = loc.select(loc.p > p0)
        small[eta] = loc.select(loc.p <= p0)

        def pieces(t1, t2, loc=big):
            a1, a2 = np.meshgrid(1j * t1, 1j * t2, indexing="ij")
            return (*two_sums(loc, a1, a2), log_a(loc, (-a1, -a2), (a1, a2)))

        two[eta] = _cheb2(pieces, T, 64, 128)
        one[eta] = _cheb1(lambda t, loc=big: one_sums(loc, 1j * t), T)
    return PairModel(E, T, zeta_line(Y), sym_line(E, Y), small, one, two)


def t_of_x(x: ArrayLike, la: float) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    t = math.pi * x / (la - np.euler_gamma)
    for _ in range(40):
        t = t - (theta(t, la) - math.pi * x) / dtheta(t, la)
    return t


def theta(t: ArrayLike, la: float) -> np.ndarray:
    t = np.asarray(t, dtype=float)
    return t * la + np.imag(loggamma(1 + 1j * t.ravel())).reshape(t.shape)


def dtheta(t: ArrayLike, la: float) -> np.ndarray:
    t = np.asarray(t, dtype=float)
    return la + np.real(digamma(1 + 1j * t.ravel())).reshape(t.shape)


def _x_factor(a: np.ndarray, la: float) -> np.ndarray:
    lg = loggamma(np.concatenate([(1 - a).ravel(), (1 + a).ravel()])).reshape(2, *a.shape)
    return np.exp(-2 * a * la + lg[0] - lg[1])


def densities(model: PairModel, L: EllipticL, x1: ArrayLike,
              x2: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
    la = math.log(L.A)
    eps = L.root_number
    eta = kronecker(L.d, model.E.conductor)
    t1, t2 = t_of_x(x1, la), t_of_x(x2, la)
    if max(t1.max(), t2.max()) > model.T:
        raise ValueError("the model's t range is too short for this twist")
    dth1, dth2 = dtheta(t1, la)[:, None], dtheta(t2, la)[None, :]
    a1 = 1j * t1[:, None]
    X1 = _x_factor(a1, la)
    p1 = tuple(z[:, None] for z in model.one_level(eta, t1))
    b1 = b_term(a1, X1, eps, model.zeta, model.sym, p1)
    J = 0
    for sgn in (1, -1):
        a2 = sgn * 1j * t2[None, :]
        X2 = _x_factor(a2, la)
        p2 = tuple(z[None, :] for z in model.one_level(eta, sgn * t2))
        if sgn == 1:
            b2 = b_term(a2, X2, eps, model.zeta, model.sym, p2)
        J = J + j_terms(a1, a2, X1, X2, eps, model.zeta, model.sym, p1, p2,
                        model.arithmetic(eta, t1, sgn * t2))
    w2 = (dth1 * dth2 + dth2 * b1.real + dth1 * b2.real + 0.5 * J.real) / (dth1 * dth2)
    return 1 + b1[:, 0].real / dth1[:, 0], w2


def bonferroni(w1: np.ndarray, w2: np.ndarray, h: float) -> tuple[np.ndarray, np.ndarray]:
    first = h * np.cumsum(w1)
    C = np.cumsum(np.cumsum(w2, axis=0), axis=1)
    k = np.arange(len(w1))
    edge = C[k, k]
    inner = np.where(k > 0, C[k, k - 1], 0.0)
    second = h * h * (inner + edge) / 2
    return first - second / 2, first
