# Quadratic fields

## Dedekind zeta of quadratic fields

![Zeros of zeta and L(s, χ₋₄), and the spacing distribution of their union](img/dedekind.png)

For a quadratic field K of discriminant D, ζ_K(s) = ζ(s) L(s, χ_D), and the
coefficient of n^(−s) counts ideals of norm n: a_n = Σ_{d | n} χ_D(d). For D < 0
`form_counts` counts representations by each reduced form of discriminant D by
brute force, and their total is w·a_n (Dirichlet's formula; for Q(i) it is
Jacobi's r₂(n) = 4 Σ χ₋₄(d)). ζ_K(0) = −h/w for imaginary fields and
ζ_K′(0) = −h·log ε/2 for real ones, both to 1e−8 or better.

Real class numbers come from Gauss's reduction of indefinite forms. A form
(a, b, c) with b² − 4ac = D is reduced when 0 < b < √D and
√D − b < 2|a| < √D + b, all checked in integers. The reduction operator ρ
permutes the finitely many reduced forms in cycles, one cycle per narrow class,
and h = h⁺ when the fundamental unit has norm −1, h⁺/2 otherwise. For every
fundamental D < 3000 this agrees with √D·L(1, χ_D)/(2 log ε) to 1e−8, including
Q(√229), Q(√401), Q(√577) with h = 3, 5, 7 and Q(√1957) with h = 3, h⁺ = 6.
ζ_K(−1) is a rational number. Siegel's formula
ζ_K(−1) = (1/60) Σ_{b² < D, b ≡ D (2)} σ₁((D − b²)/4) and the generalized
Bernoulli number B₂,χ/24 agree exactly as fractions for every D < 1500, and the
complex-analytic ζ_K(−1) matches both to 1e−12 (1/30 for Q(√5), 1/12 for Q(√2)).

The zeros of ζ_K are the zeros of ζ together with those of L(s, χ_D), and the two
sets know nothing about each other. Rudnick and Sarnak proved, for test functions
of restricted support, that the zeros of a product of distinct primitive
L-functions correlate like independent GUE spectra laid on top of each other. If each half is a GUE
spectrum at half the density, the gap probability of the union is E(s/2)², with E
the sine-kernel Fredholm determinant, so the spacing density is
(E′(s/2)² + E(s/2)E″(s/2))/2. It starts at 1/2 instead of 0: there is no
repulsion between a zero of ζ and a zero of L. For Q(i) up to t = 10,000 (10,142
zeros of ζ and 12,349 of L(s, χ₋₄)), the 22,490 spacings have Kolmogorov distance
0.018 to that law and 0.139 to a single GUE. The 0.018 is the usual finite height
effect: each family alone sits 0.029 and 0.035 from GUE at these heights. Among
the first 2,000 zeros of each, the closest ζ zero and L zero are 0.00052 apart.

Counting the L zeros caught a real bug. With 8 grid points per mean spacing the
zero finder missed 4 close pairs between t = 3000 and 9000, visible as N(T) − θ(T)/π
drifting to −3.6. With 16 and 32 points the counts agree and match the smooth
count to within 0.5, so `dedekind.zeros` uses 32.

```python
from zeta_explorer import dedekind

dedekind.real_class_number(229)        # 3
dedekind.zeta_minus_one_siegel(5)      # Fraction(1, 30)
dedekind.form_counts(-4, 10)[1:]       # [4 4 0 4 8 0 0 4 4 8]
```

## No Siegel zeros below 10^6

![Primes needed to clear each fundamental discriminant up to 10^6, and the partial sums of three discriminants against their bounds](img/siegel.png)

A Siegel zero would be a real zero β of L(s, χ_d) very close to 1. Nobody can rule
them out in general, but for any finite range of d it is a computation. Lu, Zaman
and Zhao (arXiv:2602.03626) check that L(σ, χ) ≠ 0 for σ ≥ 1 − 1/(5 log q) for every
quadratic character of modulus q ≤ 10^10, and `siegel.py` runs their method for every
fundamental discriminant with 3 ≤ |d| ≤ 10^6: 607,925 of them, 303,957 positive.

The method is a positivity argument. ζ(s)L(s, χ) is the Dedekind zeta function of
Q(√d), so at σ = 1 + r the sum Σ Λ(n)(1 + χ(n))/n^σ = −ζ′/ζ(σ) − L′/L(σ, χ) has
nonnegative terms. Their Theorem 2.1 bounds it from above, and a real zero β adds a
negative term −1/(σ − β) that gets large when β is close to 1:

    Σ Λ(n)(1 + χ(n))/n^σ ≤ 1/r − 1/(σ − β) + (σ − β)/(r + 7/8)² + φ log q + E.

If β ≥ 1 − c/log q, the right side is at most an explicit B(q). So once a partial
sum over primes exceeds B(q), there is no such β. The sum over prime powers has a
closed form, log p/(p^σ − 1) + χ(p) log p/(p^σ − χ(p)) per prime, and every term is
nonnegative, so partial sums only grow and stopping early is valid. φ and E come
from Jensen's formula on circles around 1 + r together with convexity bounds for
|L| at σ = 1/2, 3/4 and 7/8. `constants(r)` recomputes both from the paper's
section 6 and reproduces its Table 1: φ = 0.226748 and E = 1.161302 at λ = 1.6,
which the paper prints rounded up as 0.22675 and 1.1614, and the same at
λ = 1.3, 1.2 and 1.1 (r = λ/(10 log 10)).

Three passes clear everything:

| pass | r | primes | discriminants cleared | median primes needed | most needed |
|---|---|---|---|---|---|
| 1 | 0.0695 (λ = 1.6) | 60,000 | 604,807 | 1,743 | 59,991 |
| 2 | 0.0565 (λ = 1.3) | 5,000,000 | 3,090 | 275,149 | 4,861,102 (d = 41) |
| 3 | 0.152 (λ = 3.5) | 5,000,000 | 28 | 396 | 1,080,519 (d = −3) |

The whole run takes 207 s. Pass 1 is vectorized over discriminants: one Legendre
table per prime, or Euler's criterion once few d are left. Passes 2 and 3 go the
other way, one discriminant at a time, with χ_d tabulated on residues mod |d| as a
product of local characters and looked up for five million primes at once.

The third pass is the interesting one. The 28 survivors of pass 2 are all tiny,
|d| ≤ 232, and the paper never meets them because it hands q ≤ 4·10^5 to Platt's
GRH computations. For d = −163 the full sum at λ = 1.3 is 15.2 against a bound of
9.73, so the criterion holds, but the partial sums converge like N^(−r)/r and five
million primes only reach 8.90. A larger r makes B(q) smaller and the tail shorter
at the same time, and at r = 0.152 all 28 clear, −163 after 72,327 primes. The
trade goes the other way for large |d|: the φ log q term grows, and d = −991027
clears at r = 0.0565 after 3.6 million primes but not at all at r = 0.152.

Each clearing needs the partial sum to beat B(q) by 1e−7 in double precision, well
above the worst-case rounding of five million positive terms (n·u·S < 1e−8). The
five tightest clearings of pass 1 and the three tightest of pass 3 (d = −3 after
1.08 million primes among them) were re-summed in Arb at 128 bits: every ball lies
above B(q), and the float sums agree with the balls to 1e−13. φ and E themselves
are computed with mpmath at 30 digits. Separately,
the 28 small discriminants are checked by direct evaluation: L(σ, χ_d) at points of
[1 − 1/(5 log q), 1] in Arb, with the gaps covered by |L′(σ)| ≤ φ(q)/(eσ) from
partial summation. (Arb's ball evaluation is useless here, since it goes through
Hurwitz zeta and blows up near the pole at s = 1.) Both methods agree that none of
them has a zero in that range.

```python
import math

from zeta_explorer import siegel

k = siegel.constants(1.6 / (10 * math.log(10)))   # phi 0.226748, E 1.161302
v = siegel.verify(10**6)                           # 207 s
v.ok, v.counts()                                   # True, [604807, 3090, 28]
```

---

[All write-ups](README.md) · Next: [Low-lying zeros](low-lying.md)
