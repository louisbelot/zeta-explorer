from __future__ import annotations

import itertools
import math
from dataclasses import dataclass

from zeta_explorer.gf import (
    Poly,
    deg,
    norm,
    padd,
    pdivmod,
    pgcd,
    pmul,
    ppowmod,
    primes_dividing,
    pscale,
    psub,
)

Form = tuple[Poly, Poly, Poly]
Vec = tuple[Poly, Poly, Poly]


def pmod(a: Poly, f: Poly, p: int) -> Poly:
    return pdivmod(a, f, p)[1]


def pexact(a: Poly, b: Poly, p: int) -> Poly:
    q, r = pdivmod(a, b, p)
    if r:
        raise ArithmeticError("inexact division")
    return q


def xgcd(a: Poly, b: Poly, p: int) -> tuple[Poly, Poly, Poly]:
    r0, r1, s0, s1, t0, t1 = a, b, (1,), (), (), (1,)
    while r1:
        q, r = pdivmod(r0, r1, p)
        r0, r1 = r1, r
        s0, s1 = s1, psub(s0, pmul(q, s1, p), p)
        t0, t1 = t1, psub(t0, pmul(q, t1, p), p)
    c = pow(r0[-1], -1, p)
    return pscale(r0, c, p), pscale(s0, c, p), pscale(t0, c, p)


def crt(parts: list[tuple[Poly, Poly]], p: int) -> tuple[Poly, Poly]:
    x, M = (), (1,)
    for r, m in parts:
        u = xgcd(M, m, p)[1]
        Mm = pmul(M, m, p)
        x = pmod(padd(x, pmul(pmul(M, u, p), psub(r, x, p), p), p), Mm, p)
        M = Mm
    return x, M


def residues(P: Poly, p: int):
    for c in itertools.product(range(p), repeat=deg(P)):
        yield norm(c, p)


def sqrt_mod(b: Poly, P: Poly, p: int) -> Poly | None:
    b = pmod(b, P, p)
    if not b:
        return ()
    Q = p ** deg(P)
    if ppowmod(b, (Q - 1) // 2, P, p) != (1,):
        return None
    S, T = 0, Q - 1
    while T % 2 == 0:
        S, T = S + 1, T // 2
    z = next(z for z in residues(P, p) if z and ppowmod(z, (Q - 1) // 2, P, p) != (1,))

    def mul(x, y):
        return pmod(pmul(x, y, p), P, p)

    m, c, t, R = S, ppowmod(z, T, P, p), ppowmod(b, T, P, p), ppowmod(b, (T + 1) // 2, P, p)
    while t != (1,):
        i, tt = 0, t
        while tt != (1,):
            tt, i = mul(tt, tt), i + 1
        h = c
        for _ in range(m - i - 1):
            h = mul(h, h)
        m, c = i, mul(h, h)
        t, R = mul(t, c), mul(R, h)
    return R


def split_square(a: Poly, p: int) -> tuple[Poly, Poly]:
    core, m = a, (1,)
    for P in primes_dividing(a, p):
        P2 = pmul(P, P, p)
        while True:
            q, r = pdivmod(core, P2, p)
            if r:
                break
            core, m = q, pmul(m, P, p)
    return core, m


def primitive(v: Vec, p: int) -> Vec:
    g = pgcd(pgcd(v[0], v[1], p), v[2], p)
    return tuple(pexact(x, g, p) for x in v)


def _fp_sqrt(a: int, p: int) -> int | None:
    return next((z for z in range(p) if z * z % p == a % p), None)


def _legendre(a: Poly, b: Poly, p: int) -> Vec:
    if deg(a) < deg(b):
        y, x, z = _legendre(b, a, p)
        return x, y, z
    if deg(a) == 0:
        for x, y in itertools.product(range(p), repeat=2):
            z = _fp_sqrt(a[0] * x * x + b[0] * y * y, p)
            if (x, y) != (0, 0) and z is not None:
                return norm((x,), p), norm((y,), p), norm((z,), p)
    parts = []
    for P in primes_dividing(a, p):
        r = sqrt_mod(b, P, p)
        if r is None:
            raise ValueError("conic has no point")
        parts.append((r, P))
    r = crt(parts, p)[0]
    a2 = pexact(psub(pmul(r, r, p), b, p), a, p)
    if not a2:
        return (), (1,), r
    core, m = split_square(a2, p)
    X, Y, Z = _legendre(core, b, p)
    Y, Z = pmul(m, Y, p), pmul(m, Z, p)
    return pmul(a2, X, p), padd(Z, pmul(r, Y, p), p), padd(pmul(r, Z, p), pmul(b, Y, p), p)


def legendre(a: Poly, b: Poly, p: int) -> Vec:
    (a, ma), (b, mb) = split_square(a, p), split_square(b, p)
    x, y, z = _legendre(a, b, p)
    return primitive((pmul(x, mb, p), pmul(y, ma, p), pmul(pmul(z, ma, p), mb, p)), p)


def qform(c: Vec, v: Vec, p: int) -> Poly:
    out: Poly = ()
    for ci, vi in zip(c, v, strict=True):
        out = padd(out, pmul(ci, pmul(vi, vi, p), p), p)
    return out


def solve(c: Vec, p: int) -> Vec:
    a, b, cc = c
    x, y, z = legendre(pscale(pmul(a, cc, p), -1, p), pscale(pmul(b, cc, p), -1, p), p)
    return primitive((pmul(cc, x, p), pmul(cc, y, p), z), p)


def fval(f: Form, s: Poly, r: Poly, p: int) -> Poly:
    return padd(padd(pmul(f[0], pmul(s, s, p), p), pmul(f[1], pmul(s, r, p), p), p),
                pmul(f[2], pmul(r, r, p), p), p)


def parametrize(c: Vec, P0: Vec, p: int) -> tuple[Form, Form, Form]:
    k = max(range(3), key=lambda i: (bool(P0[i]), -deg(P0[i])))
    i, j = (m for m in range(3) if m != k)
    g, d = pscale(pmul(c[i], P0[i], p), 2, p), pscale(pmul(c[j], P0[j], p), 2, p)
    phi: list[Form] = [((), (), ())] * 3
    phi[k] = (pmul(P0[k], c[i], p), (), pmul(P0[k], c[j], p))
    phi[i] = (psub(pmul(P0[i], c[i], p), g, p), pscale(d, -1, p), pmul(P0[i], c[j], p))
    phi[j] = (pmul(P0[j], c[i], p), pscale(g, -1, p), psub(pmul(P0[j], c[j], p), d, p))
    content: Poly = ()
    for f in phi:
        for x in f:
            content = pgcd(content, x, p)
    return tuple(tuple(pexact(x, content, p) for x in f) for f in phi)


def weight(c: Vec, U: Vec) -> int:
    return max(2 * deg(u) + deg(ci) for u, ci in zip(U, c, strict=True) if u)


def reduce_point(c: Vec, P0: Vec, p: int) -> Vec:
    small = [norm(x, p) for x in itertools.product(range(p), repeat=2)]
    while True:
        phi = parametrize(c, P0, p)
        best = min((primitive(tuple(fval(f, s, r, p) for f in phi), p)
                    for s, r in itertools.product(small, repeat=2) if s or r),
                   key=lambda U: weight(c, U))
        if weight(c, best) >= weight(c, P0):
            return P0
        P0 = best


def resultant(f: Form, g: Form, p: int) -> Poly:
    (a1, b1, c1), (a2, b2, c2) = f, g
    ac = psub(pmul(a1, c2, p), pmul(a2, c1, p), p)
    ab = psub(pmul(a1, b2, p), pmul(a2, b1, p), p)
    bc = psub(pmul(b1, c2, p), pmul(b2, c1, p), p)
    return psub(pmul(ac, ac, p), pmul(ab, bc, p), p)


def bad_primes(phi: tuple[Form, ...], p: int) -> list[Poly]:
    f1, f2, f3 = phi
    pairs = [(f1, f2), (f1, f3), (f2, f3)]
    pairs += [(f1, tuple(padd(x, pscale(y, lam, p), p) for x, y in zip(f2, f3, strict=True)))
              for lam in range(1, p)]
    g: Poly = ()
    for f, h in pairs:
        g = pgcd(g, resultant(f, h, p), p)
    if not g:
        raise ValueError("forms share a common zero")
    return primes_dividing(g, p)


def val(c: Poly, P: Poly, p: int) -> float:
    if not c:
        return math.inf
    v = 0
    while True:
        q, r = pdivmod(c, P, p)
        if r:
            return v
        c, v = q, v + 1


@dataclass(frozen=True)
class Disc:
    chart: int
    center: Poly
    k: int
    e: int


Quad = tuple[Poly, Poly, Poly]


def _shift(f: Quad, c: Poly, P: Poly, p: int) -> Quad:
    f0, f1, f2 = f
    a0 = padd(padd(f0, pmul(f1, c, p), p), pmul(f2, pmul(c, c, p), p), p)
    a1 = pmul(padd(f1, pscale(pmul(f2, c, p), 2, p), p), P, p)
    return a0, a1, pmul(f2, pmul(P, P, p), p)


def ppow(P: Poly, k: int, p: int) -> Poly:
    out: Poly = (1,)
    for _ in range(k):
        out = pmul(out, P, p)
    return out


def _explore(fs: list[Quad], P: Poly, p: int, chart: int, center: Poly, k: int,
             out: list[Disc]) -> None:
    vals = [[val(x, P, p) for x in f] for f in fs]
    e = min(min(v) for v in vals)
    out.append(Disc(chart, center, k, e))
    Pe = ppow(P, e, p)
    low = [tuple(pmod(pexact(x, Pe, p), P, p) if v == e else () for x, v in zip(f, vs, strict=True))
           for f, vs in zip(fs, vals, strict=True) if min(vs) == e]
    Pk = ppow(P, k, p)
    for c in residues(P, p):
        if all(not pmod(fval(f, (1,), c, p), P, p) for f in low):
            _explore([_shift(f, c, P, p) for f in fs], P, p, chart,
                     padd(center, pmul(Pk, c, p), p), k + 1, out)


def discs(phi: tuple[Form, ...], P: Poly, p: int) -> list[Disc]:
    out: list[Disc] = []
    _explore(list(phi), P, p, 0, (), 0, out)
    _explore([_shift((f[2], f[1], f[0]), (), P, p) for f in phi], P, p, 1, (), 1, out)
    return out


def depth_at_infinity(phi: tuple[Form, ...], beta: tuple[int, int, int], p: int) -> int:
    L = max(0, *(deg(x) - b for f, b in zip(phi, beta, strict=True) for x in f if x))
    psi = [tuple(pmul(norm(x[::-1], p), ppow((0, 1), b + L - deg(x), p), p) if x else ()
                 for x in f)
           for f, b in zip(phi, beta, strict=True)]
    return max(d.e for d in discs(psi, (0, 1), p)) - L


def weak_popov(rows: list[tuple[Poly, Poly]], p: int) -> list[tuple[Poly, Poly]]:
    rows = [r for r in rows if r[0] or r[1]]

    def lead(r):
        d = max(deg(x) for x in r if x)
        return 1 if r[1] and deg(r[1]) == d else 0, d

    while True:
        seen: dict[int, int] = {}
        clash = None
        for i, r in enumerate(rows):
            pos, _ = lead(r)
            if pos in seen:
                clash = (seen[pos], i)
                break
            seen[pos] = i
        if clash is None:
            return rows
        i, j = clash
        if lead(rows[i])[1] < lead(rows[j])[1]:
            i, j = j, i
        pos, di = lead(rows[i])
        dj = lead(rows[j])[1]
        c = rows[i][pos][-1] * pow(rows[j][pos][-1], -1, p) % p
        mono = (0,) * (di - dj) + (c,)
        new = tuple(psub(x, pmul(mono, y, p), p) for x, y in zip(rows[i], rows[j], strict=True))
        rows = [r for k, r in enumerate(rows) if k != i]
        if new[0] or new[1]:
            rows.append(new)


def lattice(conds: list[tuple[Poly, Disc]], p: int) -> list[tuple[Poly, Poly]]:
    gs, ds = [], []
    for P, d in conds:
        Pk = (1,)
        for _ in range(d.k):
            Pk = pmul(Pk, P, p)
        g, h = ((pscale(d.center, -1, p), (1,)) if d.chart == 0
                else ((1,), pscale(d.center, -1, p)))
        gs.append((pmod(g, Pk, p), Pk))
        ds.append((pmod(h, Pk, p), Pk))
    g, M = crt(gs, p)
    h, _ = crt(ds, p)
    return weak_popov([(M, ()), ((), M), (h, pscale(g, -1, p))], p)
