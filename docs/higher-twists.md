# Cubic, quartic and sextic twists

## Cubic twists over F_q(t)

![Exact family means of Tr Θⁿ for cubic twists of y² = x³ + t² + 1 and for the Legendre curve twisted by cubic characters over F_7, against the orthogonal value; every eigenangle of the 1,430 cubic twists with deg rad D = 4 against SO(10); and the off-diagonal part of the exact mean dying off as deg rad D grows](img/cubic.png)

For q ≡ 1 mod 6 there are cubic residue symbols (D/P)₃ on F_q[t], and two families
of twists come with them. The first twists a curve with j = 0, Ẽ: y² = x³ + B, into
Ẽ_D: y² = x³ + BD², for D monic, cube-free, prime to B, with deg rad D = N and
3 | deg D (Meisner and Södergren, [arXiv:2110.00102](https://arxiv.org/abs/2110.00102),
section 1.3). The second twists any E by the character χ_D = (D/·)₃ over the same D,
which is Comeau-Lapointe's unitary family. `cubic.py` has the symbols, an exact
Eisenstein-integer type for values in Z[ω], and L(u, (·/P)₃) from character sums.
`cubictwist.py` builds both families from point counts and computes their exact
means without listing D.

The key local fact is a Jacobi sum. For P ∤ B of degree d, with α a root of P,
Λ_P = Σ_{f ∈ F_{q^d}} χ₃(f² − B(α)) satisfies a_P(Ẽ) = −(Λ_P + Λ̄_P), and twisting
by D multiplies Λ_P by (D/P)₃². Writing f² = y turns Λ_P into
χ₃(−B(α))·η(−B(α))·J(χ₃, η), so |Λ_P|² = q^d exactly: the normalized λ_P always has
absolute value 1. The test suite checks this for every P of degree up to 3 and three
choices of B, along with −(Λ_P + Λ̄_P) = a_P from point counts. Over F_7 with
B = t² + 1 the average (m/q^m)·Σ_{deg P = m} |λ_P|² is 1.000, 0.816, 0.980, 0.980,
0.9996 for m = 1 to 5, which is the prime count, not the 1/2 of Corollary 1.9 there.

That changes what the family looks like. Ẽ has CM by Z[ω], and
L(Ẽ_D, u) = H(πu)·H̄(π̄u), where H is the L-function of the sextic character
χ₃η(BD²) and π = −Σ_f χ₃(f² − 1) is a Jacobi sum of norm q (−3 − 2ω over F_7).
`hecke_split` computes H from character sums, and the tests check the product
against L(Ẽ_D, u) coefficient by coefficient for every twist with N = 2. So the
eigenangles come as {θⱼ + φ} ∪ {−θⱼ − φ}, with the θⱼ from a family of
characters, which is unitary. The orthogonal value η₂(n)
comes from the diagonal term a_P(E_D)² − 2 averaged over D, which needs E without
CM: here a*_{P²} = λ_D² + λ̄_D² carries (D/P)₃⁴ = (D/P)₃ and averages to almost
nothing. So the means go to 0 at n = 2, 4 and the only diagonal left is at 3 | n,
the (λ_P³ + λ̄_P³) term of Theorem 1.7. Theorem 1.6 and Conjecture 1.10 put η₂(n)
on top of it, and the exact means say otherwise (left panel):

| n | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Ẽ_D, N = 3 | 0.00000 | −0.05305 | 0.06912 | 0.03077 | 0.15613 | −0.18941 |
| Ẽ_D, N = 9 | −0.00000 | 0.00002 | 0.04867 | 0.00022 | 0.00006 | −0.00458 |
| Ẽ_D, N = 12 | 0.00000 | −0.00000 | 0.04811 | −0.00000 | 0.00000 | −0.00480 |
| Legendre ⊗ χ_D, N = 12 | 0.00000 | −0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.03567 |
| O(2N) | 0 | 1 | 0 | 1 | 0 | 1 |

At n = 3 the term (n/3)·Σ_{deg P = 1} (λ_P³ + λ̄_P³)/q^(n/2) of Theorem 1.7 is 0.0583,
and the exact diagonal is 0.0481: the difference is the share of D prime to each P,
which is the D̃₂ correction. The first term of Theorem 1.7 needs |λ_P| ≠ 1 and so
only sees the places dividing B. The zeros agree (middle panel): over the 1,430
twists with deg rad D = 4 (L of degree 10), the 14,300 eigenangles are flat on
[0, π] with no bump at either end, unlike SO(10). 159 of the twists vanish at the
centre, always to even order (152 to order 2, 7 to order 4), because the two
conjugate factors vanish together, and every root number is +1.

Both families have the same mean formula. A place P of degree d dividing n with
k = n/d contributes d·(α_P^k + β_P^k) times the average of (D/P)₃^k (or ^(2k)) over
the family. When 3 | k that is the share of D prime to P; otherwise it is
W(P) = Σ_D (D/P)₃, and W(P) is an integer because D₁D₂² ↦ D₂D₁² sends χ_D to its
conjugate and keeps the family. So the Eisenstein parts cancel and the twisted
family and the CM family of a j = 0 curve have identical means, which the tests
check by brute force. W(P) is a coefficient of a product over primes R:

Σ_{D₁, D₂} ξ(D₁) ξ̄(D₂) x^(deg D₁) z^(deg D₁D₂) = ∏_R (1 + (x^(deg R) ξ(R) + ξ̄(R)) z^(deg R)),

with ξ = (·/P)₃, filtered to deg D₁ ≡ 2N mod 3 by summing x over the cube roots of
unity. Its logarithm only needs prime sums of ξ, ξ² and the principal character
mod P, and those come from L(u, (·/P)₃) by Möbius inversion over degrees. That
L-polynomial has degree d − 1 and its coefficients are character sums
Σ_{x ∈ F_{q^m}} χ₃(P(x)) by cubic reciprocity, which holds without a sign here
since (q − 1)/3 is even. The tests check reciprocity on pairs of primes, the
coefficients against direct sums over monic A, the Riemann hypothesis for them
(roots on |u| = q^(−1/2), plus the trivial zero u = 1 when 3 | d), each weight
against Σ_D (D/P)₃ for every D, and the exact means against both families as exact
fractions for N = 2, 3 and two choices of B.

The right panel is the off-diagonal part, exact mean minus diagonal. At n = 6 it
falls from 0.63 at N = 2 to 7.5e−5 at N = 9, faster than q^(−N/2). For B = t the
means vanish exactly unless 6 | n (at N = 5 they are 0 for n ≤ 5 and −30970/1294139
at n = 6): t ↦ ct maps the family to itself and multiplies the degree-n terms by
ψ(c)ⁿ for a sextic character ψ, which is why the figure uses B = t² + 1. Over F_7
the computation stops at n = 6, where the L-polynomials of the 19,594 primes of
degree 6 are the cost; N = 12 takes 49 s.

## Sextic and quartic twists

![Exact family means of Tr Θⁿ for sextic twists of y² = x³ + t² + 1 over F_7 at deg D = 9 and 10, with their N → ∞ limits; the angles of the zeros of the Hecke factor H over a sextic and a quartic family; and the distance from the limit shrinking like 7^(−N)](img/cm.png)

A curve y² = x³ + c has CM by Z[ω], and for q ≡ 1 mod 6 its twists over F_q(t) are
the sextic twists y² = x³ + BD, with D monic, sixth-power-free and prime to B. For
q ≡ 1 mod 4 the curve y² = x³ + cx has CM by Z[i] and the quartic twists
y² = x³ + ADx play the same role. `cmtwist.py` builds both families, splits every
L-function into two Hecke L-functions, and computes exact family means of Tr Θⁿ for
any deg D without listing D. Values in Z[i] use a small exact `Gauss` type next to
the existing `Eis`; sextic values live in Z[ω] already, since ζ₆ = 1 + ω.

Counting points over F_Q splits into Jacobi sums. For y² = x³ + c,
a = −(Λ + Λ̄) with Λ = χ̄₆(c)·J(χ₃, η), where χ₃ = χ₆². For y² = x³ + cx the same
count gives Λ = χ₄(−1)·χ̄₄(c)·J(χ₄, η). The Hasse-Davenport relation says
−J over F_{q^d} equals (−J over F_q)^d, so at a place P of degree d the Frobenius is
α_P = χ̄_P(c)·π^d with a single π for the whole family: π = −J(χ₃, η) = −3 − 2ω
over F_7, and π = −χ₄(−1)J(χ₄, η) = 1 + 2i over F_5. Hence

L(E_c, u) = H(πu)·H̄(π̄u),   H(u) = ∏_P (1 − χ̄_P(c) u^(deg P))^(−1),

with the place at infinity included, at the value χ̄(lead c), exactly when 6 | deg c
(or 4 | deg c). The tests check Hasse-Davenport for m ≤ 3 in four (q, order) pairs,
π + π̄ against point counts, and the product against L(E_c, u) from point counts
coefficient by coefficient for ten curves over F_5, F_7, F_13 and F_17, including
repeated factors and good reduction at infinity.

For the means, a place P of degree d with k = n/d contributes d·2 Re(π^n
χ̄_P(B)^k W) to the family sum of the traces, with W = Σ_D χ̄_P(D)^k. For a character
ψ mod P of order dividing 6, the Euler product over sixth-power-free D is

Σ_D ψ(D) u^(deg D) = L(u, ψ)·∏_{R | B} (1 − ψ(R) u^(deg R))·(1 − q u⁶) / ∏_{R | BP} (1 − u^(6 deg R)),

and the principal case swaps L(u, ψ) for (1 − u^d)/(1 − qu). L(u, ψ) has degree
d − 1 and comes from character sums Σ_{x ∈ F_{q^m}} χ₆(P(x)) by sixth-power
reciprocity. Unlike the cubic case this carries a sign, (−1)^(((q − 1)/6)·deg A·deg P),
and over F_7 the exponent (q − 1)/6 = 1 is odd. The tests check L(u, ψ) against
direct sums over monic A, the family against a brute-force scan of monic D, and the
exact means against brute-force means from point counts (no Hecke characters
involved) as exact fractions for eight choices of q, order, B and deg D.

As deg D → ∞ only two kinds of term survive: the principal ones, where 6 | k, and
the place at infinity. The first gives the share of D prime to P,
(1 − q^(−d))/(1 − q^(−6d)); the second appears only when 6 | deg BD, and then it is
the same for every twist, because every member has good reduction at infinity with
Frobenius χ̄(lead B)·π. `limit_traces` writes the limit in closed form. For
B = t² + 1 over F_7 (left panel):

| n | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| deg D = 9, exact | 0.00000 | 0.00000 | 0.00000 | −0.00001 | 0.00000 | 0.01459 |
| deg D = 9, limit | 0 | 0 | 0 | 0 | 0 | 143/9804 = 0.01459 |
| deg D = 10, exact | 0.57143 | −0.04082 | −0.05831 | 0.03915 | −0.01404 | 0.01702 |
| deg D = 10, limit | 4/7 | −0.04082 | −0.05831 | 0.03915 | −0.01404 | 0.01702 |
| U(N) | 0 | 0 | 0 | 0 | 0 | 0 |

At deg D = 10 the family has 276,693,984 twists and the mean of Tr Θ is 4/7 = −tr(π)/q.
The unitary value 0 is the q → ∞ limit of Katz and Sarnak; at fixed q the means
converge in deg D to these arithmetic numbers instead, of size q^(−n/2) from the
shared factor at infinity and q^(1 − n/2) from the principal terms. The distance
to the limit (right panel, the max over n ≤ 6) falls from 0.94 at deg D = 2 to
6.8e−11 at deg D = 14, close to q^(−N). The quartic family over F_5 behaves the same
way: with B = t² + 1 the means at deg D = 12 are 0 except 0.05385 at n = 4 and
0.05829 at n = 8, and at deg D = 10, where 4 | deg BD, the mean of Tr Θ is
−tr(π)/5 = −0.4.

The zeros of H (middle panel) spread over the whole circle with no point of
repulsion, as a unitary family should. With deg H = 6 the bins still wobble, between
0.66 and 1.31 times 1/(2π) over F_7 (48 bins) and 0.50 and 1.40 over F_5. The central order
is always even: L(E, 1/q) = |H(π/q)|² ≥ 0, so the two factors vanish together and
every root number is +1. Over F_7 with deg D = 5 the 16,464 sextic twists vanish to
order 0, 2 and 4 in 15,036, 1,399 and 29 cases; over F_5 with deg D = 6 the 9,952
quartic twists split 8,283, 1,604 and 65.

The cost is the L-polynomials of the primes of degree up to n. Over F_7 the sextic
means to n = 6 take 6 s for those and then about 3 s per deg D; the quartic means
over F_5 to n = 8 take a minute, mostly for the 48,750 primes of degree 8.

---

[All write-ups](README.md) · Next: [Usage](usage.md)
