from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np

from zeta_explorer.characters import factor, is_fundamental, kronecker
from zeta_explorer.elliptic import Curve, EllipticL, central, low_zeros
from zeta_explorer.explicit import primes


def agm(a: float, b: float) -> float:
    while abs(a - b) > 1e-15 * a:
        a, b = (a + b) / 2, math.sqrt(a * b)
    return a


def real_period(c4: int, c6: int) -> float:
    e = np.roots([4.0, 0.0, -c4 / 12, -c6 / 216])
    if c4**3 - c6**2 > 0:
        e1, e2, e3 = sorted(e.real, reverse=True)
        return 2 * math.pi / agm(math.sqrt(e1 - e3), math.sqrt(e1 - e2))
    e1 = e[np.argmin(np.abs(e.imag))].real
    a0 = np.sqrt(e1 - e[np.argmin(e.imag)])
    return float(math.pi / agm(a0.real, abs(a0)))


def period(L: EllipticL) -> float:
    d = L.d
    if d % 2 == 0:
        raise ValueError("odd d only, the twist must stay minimal at 2")
    return real_period(L.E.c4 * d * d, L.E.c6 * d**3)


def _valuation(n: int, p: int) -> int:
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def tamagawa(L: EllipticL) -> int:
    E, d = L.E, L.d
    if d % 2 == 0:
        raise ValueError("odd d only")
    b2, b4, b6, _ = E.b
    c = 1
    for p, _ in factor(abs(d)):
        x = np.arange(p, dtype=np.int64)
        f = (((4 * x + b2) % p * x + 2 * b4) % p * x + b6) % p
        c *= 1 + int(np.count_nonzero(f == 0))
    for p in E.bad_primes:
        n = _valuation(E.discriminant, p)
        split = E.ap(p) * kronecker(d, p) == 1
        c *= n if split else 2 - n % 2
    return c


def torsion_bound(L: EllipticL, P: int = 400) -> int:
    a = L.an(P)
    bad = L.E.conductor * abs(L.d)
    g = 0
    for p in primes(P).tolist():
        if bad % p:
            g = math.gcd(g, p + 1 - int(a[p]))
    return g


@dataclass(frozen=True)
class Bsd:
    d: int
    value: float
    omega: float
    tamagawa: int
    torsion: int
    sha: int | None

    @property
    def n(self) -> int:
        return self.sha * self.tamagawa


def bsd(L: EllipticL, torsion: int | None = None, tol: float = 1e-6) -> Bsd:
    if L.root_number != 1:
        raise ValueError("odd sign, L(E, 1) = 0")
    if torsion is None:
        torsion = torsion_bound(L)
        if torsion != 1:
            raise ValueError(f"point counts only bound the torsion by {torsion}, pass it")
    value, omega, c = central(L), period(L), tamagawa(L)
    if abs(value) < tol:
        return Bsd(L.d, value, omega, c, torsion, None)
    s = value * torsion**2 / (omega * c)
    if abs(s - round(s)) > tol * max(1.0, s):
        raise ValueError(f"BSD gives {s} for d = {L.d}, not an integer")
    return Bsd(L.d, value, omega, c, torsion, round(s))


def even_twists(E: Curve, X: int, lo: int = 3) -> list[EllipticL]:
    N = E.conductor
    out = []
    for m in range(lo | 1, X + 1, 2):
        for d in (m, -m):
            if d % 4 == 1 and math.gcd(d, N) == 1 and is_fundamental(d):
                L = EllipticL(E, d)
                if L.root_number == 1:
                    out.append(L)
    return out


@dataclass(frozen=True)
class Twist:
    bsd: Bsd
    x: np.ndarray

    @property
    def d(self) -> int:
        return self.bsd.d

    @property
    def sha(self) -> int:
        return self.bsd.sha


def _job(args: tuple[EllipticL, float]) -> Twist | None:
    L, x_max = args
    b = bsd(L)
    if b.sha is None:
        return None
    return Twist(b, low_zeros(L, x_max).x)


def family(E: Curve, X: int, lo: int = 5, x_max: float = 3.0,
           workers: int = 8) -> list[Twist]:
    Ls = sorted(even_twists(E, X, lo), key=lambda L: -abs(L.d))
    with ProcessPoolExecutor(workers) as pool:
        out = pool.map(_job, [(L, x_max) for L in Ls], chunksize=4)
        return sorted((t for t in out if t is not None), key=lambda t: abs(t.d))


@dataclass(frozen=True)
class Comparison:
    diff: float
    se: float
    p: float
    strata: int
    a: int
    b: int

    @property
    def z(self) -> float:
        return self.diff / self.se


def compare(values: np.ndarray, labels: np.ndarray, keys: Sequence, draws: int = 4000,
            seed: int = 0) -> Comparison:
    rng = np.random.default_rng(seed)
    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels, dtype=bool)
    groups: dict = {}
    for i, k in enumerate(keys):
        groups.setdefault(k, []).append(i)
    obs = np.zeros(draws + 1)
    W = 0.0
    used = na = nb = 0
    for idx in groups.values():
        v, lab = values[idx], labels[idx]
        m, k = len(v), int(lab.sum())
        if k == 0 or k == m:
            continue
        w = k * (m - k) / m
        tot = v.sum()
        picks = rng.random((draws, m)).argsort(axis=1)[:, :k]
        sb = np.concatenate([[v[lab].sum()], v[picks].sum(axis=1)])
        obs += w * (sb / k - (tot - sb) / (m - k))
        W += w
        used, na, nb = used + 1, na + m - k, nb + k
    if used == 0:
        raise ValueError("no stratum holds both groups")
    obs /= W
    null = obs[1:]
    p = (1 + np.count_nonzero(np.abs(null) >= abs(obs[0]))) / (draws + 1)
    return Comparison(float(obs[0]), float(null.std()), float(p), used, na, nb)


def stratum(d: int, per_octave: int = 2) -> tuple[int, int]:
    return int(np.sign(d)), math.floor(per_octave * math.log2(abs(d)))


def strata(tw: Sequence[Twist], per_octave: int = 2,
           by_value: bool = True) -> list[tuple]:
    out = []
    for t in tw:
        key = stratum(t.d, per_octave)
        out.append(key + (t.bsd.n,) if by_value else key)
    return out


STATS: dict[str, Callable[[np.ndarray], float]] = {
    "x1": lambda x: x[0],
    "x2 - x1": lambda x: x[1] - x[0],
    "x3 - x2": lambda x: x[2] - x[1],
}


def sha_test(tw: Sequence[Twist], stat: str = "x1", big: int = 4, by_value: bool = True,
             **kw) -> Comparison:
    tw = [t for t in tw if len(t.x) >= 3]
    f = STATS[stat]
    v = np.array([f(t.x) for t in tw])
    lab = np.array([t.sha >= big for t in tw])
    return compare(v, lab, strata(tw, by_value=by_value), **kw)


@dataclass(frozen=True)
class Profile:
    value: np.ndarray
    mean: np.ndarray
    se: np.ndarray
    count: np.ndarray


def profile(tw: Sequence[Twist], stat: str = "x1", big: int = 4,
            min_count: int = 20) -> dict[bool, Profile]:
    tw = [t for t in tw if len(t.x) >= 3]
    f = STATS[stat]
    v = np.array([f(t.x) for t in tw])
    keys = strata(tw, by_value=False)
    for k in set(keys):
        idx = [i for i, kk in enumerate(keys) if kk == k]
        v[idx] -= v[idx].mean()
    out = {}
    for flag in (False, True):
        cells: dict = {}
        for i, t in enumerate(tw):
            if (t.sha >= big) == flag:
                cells.setdefault((np.sign(t.d), t.bsd.n), []).append(i)
        rows = []
        for idx in cells.values():
            if len(idx) >= min_count:
                w = np.mean([tw[i].bsd.value * math.sqrt(abs(tw[i].d)) for i in idx])
                se = v[idx].std(ddof=1) / math.sqrt(len(idx))
                rows.append((w, v[idx].mean(), se, len(idx)))
        rows.sort()
        out[flag] = Profile(*(np.array(col) for col in zip(*rows, strict=True)))
    return out
