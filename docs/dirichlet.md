# Dirichlet L-functions

![Hardy Z functions for three characters](img/l_z.png)

A Dirichlet character mod q is a homomorphism (Z/qZ)* → C*, extended by 0 to the
integers that share a factor with q. `conrey(q, n)` builds χ_q(n, ·) with the
Conrey labels LMFDB uses: for an odd prime p the generator g_p is the least
primitive root mod p², and with n ≡ g^a, m ≡ g^b mod p^e,
χ(m) = exp(2πi·ab/φ(p^e)). Powers of 2 use ±5^a instead, and a general q
multiplies the prime-power pieces via CRT. Values are stored as exact numerators
over the order, so χ² = 1 is an integer statement and real characters come out
exactly real. The conductor is the smallest d | q for which χ is trivial on
m ≡ 1 mod d, and `primitive()` builds the character mod d that induces χ.

For σ ≥ 0 the series is split by residue class, L(s, χ) = q^(−s) Σ_a χ(a)·ζ(s, a/q),
and each Hurwitz zeta gets the same Euler-Maclaurin tail as ζ itself, starting at
the term N = 10 + |t|/π so that about q·N terms are summed directly. The tail has
an integral term (N + a/q)^(1−s)/(s − 1), and since Σχ(a) = 0 the 1/(s − 1) parts
cancel. Writing that term as ((N + a/q)^(1−s) − 1)/(s − 1) with `expm1` removes
the cancellation before it happens, so L(1, χ) and its neighborhood come out to full
precision with no special case.

For σ < 0 the code uses the functional equation of the primitive character,

```
L(s, χ) = ε(χ)·2^s·π^(s−1)·q^(1/2−s)·Γ(1 − s)·sin(π(s + κ)/2)·L(1 − s, χ̄)
ε(χ) = τ(χ) / (i^κ·√q),   τ(χ) = Σ_a χ(a)·e^(2πia/q)
```

where κ = 0 for even and 1 for odd characters. Trivial zeros at s = −κ − 2m come out
as exact zeros. An imprimitive χ is its primitive character times the Euler factors
(1 − χ*(p)p^(−s)) for the primes that divide q but not the conductor.

On the critical line, θ(t, χ) = (t/2)·log(q/π) + arg Γ((1/2 + κ + it)/2) − arg(ε)/2
makes Z(t, χ) = e^(iθ)·L(1/2 + it, χ) real, the analogue of Riemann-Siegel Z. For a
complex χ the zeros are not symmetric about t = 0; the zeros of χ below the axis are
the zeros of χ̄ above it:

![Zeros of all primitive L-functions mod 31](img/l_zeros.png)

Sign changes of Z only find zeros on the line. `count_zeros_box` counts every zero
in −1/2 ≤ σ ≤ 2, |t| ≤ T with the argument principle: it follows arg L around the
rectangle, bisecting any step where the argument jumps by more than 0.5 rad, and
subtracts the trivial zeros inside the box. `verify_zeros` finds zeros on the line
and checks that both counts agree, which shows (up to floating-point error, not with
interval arithmetic) that every zero in the box is on the critical line and simple.
When the counts disagree it doubles the sampling density and tries again. That
happened for real: χ₅₉(9, ·) has two zeros at t = 14.636869 and 14.662140, 0.025
apart, with |Z| no bigger than 0.0011 between them, and the default grid stepped
over both. mpmath's `dirichlet` confirms the sign pattern.

Checks:

- L(s, χ) against mpmath's `dirichlet` at random points with −15 < σ < 15 and
  |t| < 80, for ten characters up to q = 40: relative error below 1e-12, worst
  5e-14.
- The first three zeros of χ₃(2, ·), χ₄(3, ·) and χ₅(2, ·) against LMFDB: within
  2e-15. The root number of χ₅(2, ·) matches LMFDB's root angle 0.0881040955873917.
- L(1 − k, χ) = −B_(k,χ)/k with generalized Bernoulli numbers computed from exact
  Bernoulli polynomials, k = 1 to 7 for seven characters.
- The class number formula L(1, χ_d) = 2πh/(w√|d|) for every fundamental d with
  −2000 < d < 0, with h counted from reduced binary quadratic forms: max error in h
  2e-14. For real fields L(1, χ_d)·√d/(2 log ε_d) with the fundamental unit from
  the continued fraction of (1 + √d)/2 or √(d/4) lands within 4e-15 of an integer
  for every fundamental d < 2000, and on the known class numbers 2, 2, 3, 3, 4 for
  d = 40, 60, 229, 316, 328.
- Orthogonality of the character table, the count of primitive characters
  Σ μ(q/d)φ(d), χ_q(m, ·)χ_q(n, ·) = χ_q(mn, ·), the symmetry χ_q(m, n) = χ_q(n, m),
  |τ(χ)| = √q, and ε = 1 for the quadratic characters tested (Gauss's sign of the
  quadratic Gauss sum).
- `verify_zeros` with T = 30 on every primitive character of conductor 3 to 100:
  1,815 L-functions, 80,838 zeros, all on the critical line (342 s).

## Large conductors

![Cost of one value of L(1/2 + it, χ) for both methods](img/afe_cost.png)

Euler-Maclaurin sums about q·(10 + |t|/π) terms, which is fine for q in the
thousands and hopeless at q = 10⁵. `afe.py` uses a smoothed approximate functional
equation in the style of Rubinstein instead. For a primitive χ with parity κ, the
completed L-function is

```
Λ(s, χ) = (q/π)^z·Γ(z)·L(s, χ) = ε(χ)·Λ(1 − s, χ̄),   z = (s + κ)/2
```

and Λ is the Mellin transform of the theta series Σ χ(n)·n^κ·exp(−πn²x/q). Split
the integral at |x| = 1 along the ray x = r·e^(iφ) instead of the positive axis, and
apply the theta transformation to the inner half. Both pieces become incomplete
gamma functions:

```
Λ(s, χ) = Σ χ(n)·(q/π)^z·n^(−s)·Γ(z, w_n) + ε·Σ χ̄(n)·(q/π)^z'·n^(s−1)·Γ(z', w̄_n)
w_n = πn²·e^(iφ)/q,   z' = (1 − s + κ)/2
```

With φ = 0 this is the classical formula, and it breaks high up. On the critical
line Γ(z) is about e^(−π|t|/4), the two sums cancel down to that size, and dividing
by Γ(z) loses every digit by t ≈ 50. Rotating fixes the scale. Along the ray,
|u^(z−1)| carries a factor e^(−φ·Im z), so with φ = sign(t)·(π/2 − θ) no term is
more than about e^(|t|θ/2) times Γ(z). The code takes |t|θ/2 = 3, which gives up
three e-folds (1.3 digits) and sets θ = 6/|t|. The terms decay like
exp(−πn²·sin θ/q), and each sum stops once that drops below e^(−43):

```
N ≈ √(43q / (π·sin θ)) ≈ √(43q|t| / 6π)
```

That is O(√(q|t|)) terms where Euler-Maclaurin needs O(q|t|). Below |t| = 3.8 the
angle stays at π/2 (no rotation) and N ≈ 3.7√q.

`gammaincc` computes Γ(z, w)/Γ(z) for z with real part 1/4 or 3/4 and imaginary part
up to t/2, and w nearly imaginary. It uses the power series of γ(z, w) when
|w| < |z| + 1 and Legendre's continued fraction (modified Lentz, with converged
entries dropped from the working set) otherwise. The fraction takes from a few to
about a hundred steps over the range the sums need. Both forms are relative to
Γ(z), the scale of the answer, so 1 − γ/Γ never cancels anything that matters. One
more rewrite keeps phases small: n^(−s)·w_n^z = n^κ·(π/q)^z·e^(izφ), so the t·log n
phase of each term cancels exactly instead of being computed and subtracted.

`dirichlet_l` picks a method per point with a cost model fit to the timings above:
the AFE when 0 < σ < 1 and q·(10 + |t|/π) > 25000 + 100·N. At t = 10 the crossover
is near q = 2000. At q = 100003 one value costs 2.0 ms against 57 ms, and at
q = 10007, t = 1000 it is 11.5 ms against 98 ms. `method="em"` forces the old path.

Checks:

- `gammaincc` against mpmath's `gammainc` at 80 random points with |Im z| ≤ 300 and
  10⁻⁴ ≤ |w| ≤ 10³: within 1e-11 (relative to max(1, |Q|)). Also Q(1, w) = e^(−w)
  and the recurrence Q(z + 1, w) = Q(z, w) + w^z·e^(−w)/Γ(z + 1).
- L against mpmath's `dirichlet` at random points of the strip with |t| < 200, for
  nine characters up to q = 97: relative error below 1e-12.
- The value cannot depend on the rotation, and a wrong formula would. At q = 1009,
  allowing 1.5, 3 or 6 e-folds of loss (which changes θ and the number of terms)
  moves L by less than 2e-12 relative at t = 0, 2, 40 and 400.
- AFE against Euler-Maclaurin for χ_(−2003) at σ = 0.2, 0.5 and 0.9: within 1e-11.
  The zeros of χ₁₀₀₀₇(2, ·) below t = 6 found both ways agree to 1e-10, and at
  q = 100003, t = 10 the two methods differ by 7e-14.

## Certified zeros of Dirichlet L-functions

![Deviation of every certified zero count from the main term against the bound of Bennett, Martin, O'Bryant and Rechnitzer and their conjectured bound, and the count for the real character mod 7](img/lzeros.png)

`lcertified.py` proves, character by character, that every zero of L(s, χ) with
|γ| ≤ T is on the critical line and simple, in the style of Platt's verification of
GRH. It runs for all 2,115 primitive characters with 3 ≤ q ≤ 150 (one from each
conjugate pair) up to T(q) = min(2πe⁶/q − 2, 60), which is the range ℓ ≤ 6 of
Bennett, Martin, O'Bryant and Rechnitzer (arXiv:2005.02989) with T capped at 60 for
q ≤ 40. In total that is 89,264 zeros, in 446 s on 15 processes.

There are two halves. The lower bound: Hardy's function
Z_χ(t) = e^(iθ(t)) L(1/2 + it, χ) is real, Arb evaluates it in ball arithmetic, and a
sign change between two grid points whose balls exclude 0 proves a zero between
them. Running t over [−T, T] picks up the zeros of χ̄ as well, since
|Z_χ(−t)| = |Z_χ̄(t)|. The upper bound is Turing's method with Booker's explicit
bound on the integral of S(t) (the same bound `selfdual.py` uses, now exposed as
`turing_bound(q, mu, t1, t2)`), applied to χ and χ̄ on a window [T, T + 10]. With
N(T) = (T/π) log(q/π) + (2/π) Im log Γ(1/4 + a/2 + iT/2) + S(T, χ) + S(T, χ̄), if
m zeros were missed below T then the area between the found count and the smooth
term drops by m(t₂ − t₁), and it cannot drop below minus the bound. Every character
passes with fewer than 0.982 zeros possibly missing, so none are. The grid starts at
8 points per mean gap and doubles whenever Turing's check fails.

Their Theorem 1.1 says |N(T, χ) − (T/π) log(qT/2πe) + χ(−1)/4| ≤ 0.22737ℓ +
2 log(1 + ℓ) − 0.5 with ℓ = log(q(T + 2)/2π), and N(T, χ) = 0 when ℓ ≤ 1.567. On a
grid of T in steps of 0.1 (462,179 pairs of χ and T away from any isolating
interval) the largest ratio to that bound is 0.605, for χ₋₃ at T = 11.4. Their
Conjecture 1.4 replaces the bound with ℓ/log(2 + ℓ); the closest any count comes is
0.929 of it, for the real character mod 7 at T = 11.1. Both extremes are real
characters of tiny modulus, where zeros come in ± pairs and N jumps by 2. The
N = 0 clause is sharp at q = 3: ℓ ≤ 1.567 means T ≤ 8.036, and the first zero of
L(s, χ₋₃) is at 8.0397.

The checks: the first zeros of L(s, χ₋₄) and L(s, χ₋₃) bisect to 6.020948904697597
and 8.039737155681 within 1e−11; counts up to T = 20 match the floating-point
argument principle of `lfunction.count_zeros_box` for five characters; Conrey labels
agree with `characters.conrey` value by value; the main term stays within
(2 − a)/(50T) of the smooth term, which is their Proposition 3.2; and deleting two
zeros from a certificate raises its missing count by exactly 2.

```python
from flint import dirichlet_char

from zeta_explorer import lcertified

cert = lcertified.certify(dirichlet_char(4, 3), 30.0)
cert.complete, cert.count(30.0)        # True, 20
```

## Davenport-Heilbronn: when the functional equation isn't enough

![Davenport-Heilbronn zeros on and off the critical line](img/davenport.png)

Take the two characters mod 5 with χ(2) = ±i and mix them:

```
f(s) = (1 − iκ)/2 · L(s, χ) + (1 + iκ)/2 · L(s, χ̄),   κ = (√(10 − 2√5) − 2)/(√5 − 1) ≈ 0.284079
```

The Dirichlet coefficients are real and periodic, 1, κ, −κ, −1, 0, and κ is the
one value that makes (1 + iκ)/(1 − iκ) equal the root number of χ. Then
Λ(s) = (5/π)^((s+1)/2) Γ((s+1)/2) f(s) satisfies Λ(s) = Λ(1 − s), the same shape as
Riemann's. What f lacks is an Euler product, and RH fails for it.

`davenport.py` builds f out of the existing L(s, χ) code, so it works anywhere in
the plane and switches to the approximate functional equation at large height.
The tests compare it with Arb's Hurwitz zeta to 1e−11 (including σ < 0) and check
Λ(s) = Λ(1 − s) with mpmath's Γ.

Where can the zeros be? For σ > 1, |f(s)| ≥ 1 − Σ_{n≥2} |a_n| n^(−σ), and that
stays positive for σ > σ₀ = 1.395136 (`zero_free_sigma`, a root of a Hurwitz zeta
equation). By the functional equation the only zeros with σ < 1 − σ₀ are the
trivial ones at −1, −3, −5, .... So the nontrivial zeros live in a strip of width
1.79 instead of 1. Since f(s̄) is the conjugate of f(s), a zero ρ off the line
always comes with its mirror 1 − ρ̄.

`zeros_in_window(t₁, t₂)` counts every zero in the box
[1 − σ₀ − 0.25, σ₀ + 0.25] × [t₁, t₂] with the argument principle. It finds the
zeros on the line as sign changes of Z_f(t) = e^(iθ(t)) f(1/2 + it), seeds complex
Newton from the local minima of |f| on a grid right of the line, and mirrors
each hit. It only returns when the zeros it found add up to the box count; on a
mismatch it refines the Z_f grid first (the usual cause is a close pair of zeros on
the line) and then the |f| grid.

```python
from zeta_explorer.davenport import zeros_in_window

w = zeros_in_window(80, 90)
w.total, len(w.line)   # (7, 5)
w.off                  # [0.19148282+85.69934849j, 0.80851718+85.69934849j]
```

In windows of 10 from t = 1 to 6001 there are 7,136 zeros: 6,522 on the line and
614 off it. The first four pairs match the six digits Spira printed in 1994
(heights 85.699, 114.163, 166.479, 176.702). Real parts right of the line run from
0.5061 (t ≈ 5861.53) to 0.8978 (t ≈ 2442.53). None has σ > 1 below 6001, although
Davenport and Heilbronn proved there are at least cT of them up to height T. The
share of zeros off the line rises from 5% at T = 500 to 8.3% at 2000 and stays
around 8.6% out to 6000.

A few arXiv preprints argue that these off-line zeros are numerical artifacts.
`certified.krawczyk` checks that claim for the first four. It evaluates f and f′
in Arb as balls, over a box B of radius 1e−10 around each Newton root, and forms
the Krawczyk operator K = m − f(m)/f′(m) + (1 − f′(B)/f′(m))(B − m). If K lies
inside B, then B contains exactly one zero. All four pass, the boxes come back with
radius under 1e−15, and every real part is above 0.57. These zeros really are
off the line.

---

[All write-ups](README.md) · Next: [Quadratic fields](quadratic-fields.md)
