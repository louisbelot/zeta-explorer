# Proving the zero count

## Turing's method

Sign changes of Z give a lower bound on N(T), the number of zeros with
0 < Im s ≤ T. A zero off the critical line, or a double zero, wouldn't show up as
a sign change. The upper bound comes from S(t) = N(t) − θ(t)/π − 1: Lehman proved
|∫ S(t) dt| ≤ 1.7 + 0.114·log(t₂/2π) over any [t₁, t₂] above 168π, so S can't stay
positive for long. Brent turned that into a block count. If K consecutive Gram
blocks [g_n, g_p) obey Rosser's rule and

```
K ≥ (0.114/6π)·log² g_p + ((1.7 − 0.114·log 2π)/6π)·log g_p   (≈ 0.0061 log² + 0.08 log)
```

then N(g_n) ≤ n + 1. `verify_zeros(T)` finds a good Gram point g_n ≥ T, counts
n + 1 sign changes of Z below it, and finds the K blocks past it. The two bounds
meet, so every zero up to g_n is a sign change, which means it is on the line and
simple. For T = 100,000 it runs in 9 seconds, needs K = 2 blocks, and stops at
g_138068 ≈ 100000.29 with N = 138,069 (mpmath's `nzeros` agrees). The tests
cross-check smaller heights the same way.

## Certified counts in ball arithmetic

`verify_zeros` decides the sign of Z with floating point. If Z(t) were 3e-12 and
the Riemann-Siegel remainder larger than that, a sign could be wrong and the count
would quietly stop being a proof. `certified.py` redoes the whole argument in ball
arithmetic with python-flint (Arb), where every number is a midpoint plus a radius
that provably contains the true value. A sign only counts once the entire ball is
on one side of 0.

θ(t) = Im log Γ(1/4 + it/2) − (t/2)·log π and Z(t) = Re(e^(iθ) ζ(1/2 + it)) are
evaluated as balls, and `z_sign` starts at 64 bits and doubles the precision until
the ball excludes 0. Gram points get a one-dimensional Krawczyk test: Newton gives
a midpoint m, a box B goes around it, and K = m − (θ(m) − nπ)/θ'(B). If K lies
inside B, the exact g_n is in K. Z is then evaluated on that whole ball, so its
sign holds at the true Gram point and not just near it. The block count uses
Trudgian's 2011 bound |∫ S(t) dt| ≤ 2.067 + 0.059·log t₂ for t₂ > t₁ > 168π, which
asks for K ≥ log g·(2.067 + 0.059·log g)/6π good blocks.

```python
from zeta_explorer.certified import certify, z_ball

z_ball(1000.0)        # [0.997794637521587 +/- 7.01e-16]
c = certify(30_000)   # 42 s
c.zeros, c.n          # (35673, 35672)
c.log()               # every Gram block with its sample points and certified signs
```

That proves all 35,673 zeros with 0 < t ≤ g_35672 ≈ 30000.27 are simple and on
the line, with no floating-point step in the argument. Arb's own certified
`zeta_nzeros` gives the same count at 1,000, 3,000, 10,000 and 30,000. The JSON log
for T = 30,000 is 4 MB: 32,109 Gram blocks, 3,365 of them longer than one interval.

The balls also grade the float code. Over 13 points near each height, `z_rs`
is off by at most 1.8e-9 at t = 250 (where the truncated Riemann-Siegel series is
the limit), 3e-11 at 10³ and 10⁴, and 1.6e-10 at 10⁵ (rounding in the main sum).

## Platt's zeros, checked in ball arithmetic

Platt computed the first 10¹¹ zeros of ζ rigorously and LMFDB serves them to
about 31 significant digits. `platt.py` takes a block of them (fetched once from
`lmfdb.org/zeros/zeta/list`, saved under `tests/data`) and checks three things
with Arb, none of which trusts the listed numbers:

1. Each listed γ is a zero: Z(γ − 10⁻²⁵) and Z(γ + 10⁻²⁵) have opposite signs as
   256-bit balls, and the secant through those two values gives the root to far
   more digits than LMFDB prints.
2. The block is complete: good Gram points g_a below the block and g_b above it,
   with enough Rosser blocks below g_a and above g_b for Brent's form of Turing's
   method, prove N(g_a) ≥ a + 1 and N(g_b) ≤ b + 1. Finding b − a sign changes in
   between then pins both counts, so every zero in the window is simple and on the
   line.
3. The numbering is right: the k-th sign change after g_a is zero number a + 1 + k,
   and each listed zero sits in the interval its LMFDB index says.

| block | height | sign changes in window | largest root − listed | time |
|---|---|---|---|---|
| zeros 10⁹ to 10⁹ + 49 | 3.7·10⁸ | 51 = b − a | 2.3e−31 | 1.0 s |
| zeros 10¹⁰ to 10¹⁰ + 49 | 3.3·10⁹ | 51 = b − a | 2.2e−31 | 2.1 s |
| zeros 10¹¹ to 10¹¹ + 49 | 2.95·10¹⁰ | 51 = b − a | 1.9e−31 | 6.2 s |

The differences of 2e−31 are the rounding of the listed values (Platt's
accuracy is 2⁻¹⁰² ≈ 2e−31). The tests also change one digit near the 20th decimal
place, which makes the zero fail to isolate at δ = 10⁻²⁸, and drop a zero from the
middle of a block while keeping the numbering consecutive, which the index check
catches.

```python
from zeta_explorer import platt

c = platt.check(platt.fetch(10**11, 50))
c.all_isolated, c.window.complete, c.indices_match   # (True, True, True)
c.max_diff                                           # 1.87e-31
```

---

[All write-ups](README.md) · Next: [Many values at once](fast-zeta.md)
