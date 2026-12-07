from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from zeta_explorer.characters import factor
from zeta_explorer.elliptic import Curve


def val(n: int, p: int) -> int:
    if n == 0:
        return 10**9
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def change(E: Curve, r: int = 0, s: int = 0, t: int = 0, u: int = 1) -> Curve:
    a1, a2, a3, a4, a6 = E.a1, E.a2, E.a3, E.a4, E.a6
    n = (a1 + 2 * s,
         a2 - s * a1 + 3 * r - s * s,
         a3 + r * a1 + 2 * t,
         a4 - s * a3 + 2 * r * a2 - (t + r * s) * a1 + 3 * r * r - 2 * s * t,
         a6 + r * a4 + r * r * a2 + r**3 - t * a3 - t * t - r * t * a1)
    w = (1, 2, 3, 4, 6)
    if any(c % u**k for c, k in zip(n, w, strict=True)):
        raise ValueError(f"u = {u} does not divide the model")
    return Curve(*(c // u**k for c, k in zip(n, w, strict=True)))


def twist(E: Curve, d: int) -> Curve:
    b2, b4, b6, _ = E.b
    return Curve(0, b2 * d, 0, 8 * b4 * d * d, 16 * b6 * d**3)


def _roots(coeffs: list[int], p: int) -> list[int]:
    c = [x % p for x in coeffs]
    if p < 64:
        xs = range(p)
        return [x for x in xs if sum(ci * x**i for i, ci in enumerate(c)) % p == 0]
    x = np.arange(p, dtype=np.int64)
    f = np.zeros(p, dtype=np.int64)
    for ci in reversed(c):
        f = (f * x + ci) % p
    return np.flatnonzero(f == 0).tolist()


def _quadratic(a: int, b: int, p: int) -> tuple[bool, int]:
    if p == 2:
        if a % 2:
            return False, int(b % 2 == 0)
        return True, b % 2
    disc = (a * a - 4 * b) % p
    if disc == 0:
        return True, -a * pow(2, -1, p) % p
    return False, 2 if pow(disc, (p - 1) // 2, p) == 1 else 0


def _split(a: int, b: int, p: int) -> bool:
    double, n = _quadratic(a, b, p)
    return double or n > 0


def _singular_point(E: Curve, p: int) -> tuple[int, int]:
    a1, a2, a3, a4, a6 = E.a1, E.a2, E.a3, E.a4, E.a6
    if p <= 3:
        for x in range(p):
            for y in range(p):
                F = y * y + a1 * x * y + a3 * y - x**3 - a2 * x * x - a4 * x - a6
                Fx = a1 * y - 3 * x * x - 2 * a2 * x - a4
                Fy = 2 * y + a1 * x + a3
                if F % p == Fx % p == Fy % p == 0:
                    return x, y
        raise ValueError(f"no singular point mod {p}")
    b2, b4, b6, _ = E.b
    g, dg = [b6, 2 * b4, b2, 4], [2 * b4, 2 * b2, 12]
    x0 = next(x for x in _roots(g, p) if sum(c * x**i for i, c in enumerate(dg)) % p == 0)
    return x0, -(a1 * x0 + a3) * pow(2, -1, p) % p


def _cubic(a: int, b: int, c: int, p: int) -> tuple[int, int, int]:
    disc = a * a * b * b - 4 * b**3 - 4 * a**3 * c - 27 * c * c + 18 * a * b * c
    roots = _roots([c, b, a, 1], p)
    if disc % p:
        return 1, len(roots), 0
    for r in roots:
        shifted = (3 * r + a, 3 * r * r + 2 * a * r + b)
        if shifted[1] % p == 0:
            return (3 if shifted[0] % p == 0 else 2), len(roots), r
    raise ValueError("repeated root not found")


@dataclass(frozen=True)
class Local:
    p: int
    kodaira: str
    f: int
    c: int
    v: int
    scale: int
    model: Curve

    @property
    def components(self) -> int:
        return self.v - self.f + 1


def tate(E: Curve, p: int) -> Local:
    scale = 0
    while True:
        out = _tate(E, p, scale)
        if isinstance(out, Local):
            return out
        E, scale = out, scale + 1


def _tate(E: Curve, p: int, scale: int) -> Local | Curve:
    vD = val(E.discriminant, p)

    def done(kodaira: str, f: int, c: int, model: Curve) -> Local:
        return Local(p, kodaira, f, c, vD, scale, model)

    if vD == 0:
        return done("I0", 0, 1, E)
    x0, y0 = _singular_point(E, p)
    E = change(E, r=x0, t=y0)
    b2, _, b6, b8 = E.b
    if b2 % p:
        split = _split(E.a1, -E.a2, p)
        return done(f"I{vD}", 1, vD if split else 2 - vD % 2, E)
    if E.a6 % p**2:
        return done("II", vD, 1, E)
    if b8 % p**3:
        return done("III", vD - 1, 2, E)
    if b6 % p**3:
        return done("IV", vD - 2, 3 if _split(E.a3 // p, -E.a6 // p**2, p) else 1, E)
    if p == 2:
        s, t = E.a2 % 2, 2 * (E.a6 // 4 % 2)
    else:
        h = pow(2, -1, p)
        s, t = -E.a1 * h % p, -E.a3 * h % p**2
    E = change(E, s=s, t=t)
    kind, nroots, r = _cubic(E.a2 // p, E.a4 // p**2, E.a6 // p**3, p)
    if kind == 1:
        return done("I0*", vD - 4, 1 + nroots, E)
    if kind == 2:
        E = change(E, r=r * p)
        mx = my = p * p
        n = 1
        while True:
            if n % 2:
                double, k = _quadratic(E.a3 // my, -(E.a6 // (mx * my)), p)
            else:
                w = pow(E.a2 // p, -1, p)
                double, k = _quadratic(E.a4 // (p * mx) * w, E.a6 // (mx * my) * w, p)
            if not double:
                return done(f"I{n}*", vD - 4 - n, 4 if k else 2, E)
            if n % 2:
                E = change(E, t=k * my)
                my *= p
            else:
                E = change(E, r=k * mx)
                mx *= p
            n += 1
    E = change(E, r=r * p)
    double, k = _quadratic(E.a3 // p**2, -E.a6 // p**4, p)
    if not double:
        return done("IV*", vD - 6, 3 if k else 1, E)
    E = change(E, t=k * p**2)
    if E.a4 % p**4:
        return done("III*", vD - 7, 2, E)
    if E.a6 % p**6:
        return done("II*", vD - 8, 1, E)
    return change(E, u=p)


@dataclass(frozen=True)
class Reduction:
    c4: int
    c6: int
    locals: tuple[Local, ...]

    @property
    def conductor(self) -> int:
        return math.prod(loc.p**loc.f for loc in self.locals)

    @property
    def tamagawa(self) -> int:
        return math.prod(loc.c for loc in self.locals)

    @property
    def discriminant(self) -> int:
        return (self.c4**3 - self.c6**2) // 1728


def reduce(E: Curve, ps: list[int] | None = None) -> Reduction:
    if ps is None:
        ps = [p for p, _ in factor(abs(E.discriminant))]
    out = tuple(tate(E, p) for p in sorted(ps))
    u = math.prod(loc.p**loc.scale for loc in out)
    return Reduction(E.c4 // u**4, E.c6 // u**6, out)


def twist_reduction(E: Curve, d: int) -> Reduction:
    ps = {2} | set(E.bad_primes) | {p for p, _ in factor(abs(d))}
    return reduce(twist(E, d), sorted(ps))
