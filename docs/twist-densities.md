# Zero densities of the twists

## The ratios conjecture for twists, and an effective N

![One-level density of the even and odd twists of 11a3 against the ratios conjecture](img/twist_density.png)

Huynh, Keating and Snaith ([arXiv:0811.2304](https://arxiv.org/abs/0811.2304))
ran the ratios recipe on the even quadratic twists of an elliptic curve with prime
conductor M. I redid it for both parities, because the root number only changes
one sign. Replace L(1/2 + α, d) by both halves of its approximate functional
equation, 1/L(1/2 + γ, d) by its Dirichlet series, and average χ_d over the family.
With x = p^(−1/2−α), y = p^(−1/2−γ) and λ(p) = a_p/√p, the Euler factor for p ∤ M
is

```
G_p(α, γ) = 1 + p/(p + 1) · ( [F(x)H(y) + F(−x)H(−y)]/2 − 1 )
F(x) = 1/(1 − λx + x²),   H(y) = 1 − λy + y²
```

(the even part, since χ_d(p^(m+h)) averages to p/(p + 1) when m + h is even and to
0 otherwise), and at p = M it is (1 − ηλy)/(1 − ηλx) with η = χ_d(M), which is
fixed across the family. The conjecture is R(α, γ) ≈ G(α, γ) + w·X(1/2 + α)·G(−α, γ),
and the log derivative at α = γ = it gives the density per unit x = θ_d(t)/π as

```
ρ_d(x) = 1 + Re B(t) / θ_d'(t)
B(t) = −ζ'/ζ(1 + 2it) + L'/L(sym² E, 1 + 2it) + A₁(it)
       − w·e^(−2iθ_d(t)) ζ(1 + 2it) L(sym² E, 1 − 2it)/L(sym² E, 1) A(−it, it)
```

with w the root number of the twist. A₁ and A are what is left of the Euler
product after ζ and the symmetric square take out the parts that only converge
conditionally on Re s = 1. Both converge like Σ 1/p². For the odd family the
two terms of B carry poles 1/(2it) with the same sign, so B has a pole with
residue 1: the forced central zero falls out of the recipe on its own, as a purely
imaginary term that drops out of Re B. For the even family the poles cancel.

All of that needs L(sym² E, s) on the 1-line, where its Euler product does not
converge. `symsquare.py` builds it from scratch: coefficients from the local
factors 1/(1 − (λ² − 1)X + (λ² − 1)X² − X³) and 1/(1 − X/M) at the bad prime,
conductor M², gamma factor Γ_R(s + 1)Γ_C(s + 1), and a smoothed approximate
functional equation

```
L(s) = Σ a_n n^(−s) V₁(n) + q^(1/2−s) Σ a_n n^(s−1) V₂(n)
V₁(n) = (1/2πi) ∫ (n/√q)^(−u) G(u) γ(s + u)/γ(s) du/u,   G(u) = e^(u²/b − iβu)
```

with V₂ the same using G(−u) and γ(1 − s + u). Nothing requires G to be even. The
rotation β cancels the e^(3π|v|/4) that the degree 3 gamma ratio would otherwise
pick up along the contour, and shrinks to 0 near the real axis, where the full
rotation would kill the decay of V in n. The integrals are trapezoid sums on
Re u = max(Re s, 1 − Re s) + 1/2, and L'(s) comes from the same sums with one more
factor. Checks:

- Changing the weight (b = 14, 30, 60) moves L by 1e-15 at the real axis and at
  most 1e-11 at height 40. A wrong gamma factor or conductor breaks that by 6e-3
  to 0.4, so this pins the functional equation.
- The Euler product at s = 2 agrees to 2e-9 (truncation at 2^16).
- Rankin-Selberg: Σ λ(n)² e^(−n/X) with X = 500 is 295.38109. The main term
  X·L(sym², 1)·(6/π²)·(11/12) + L(sym², 0)/2 gives 294.97700, and the 0.40371 left
  over comes from poles I did not expect at first: the factor 1/(1 + 11^(−w)) from
  the bad prime has poles at w = iπ(2k + 1)/log 11 on Re w = 0. With those residues
  the two sides agree to 1.3e-6, the size of the terms from the zeros of ζ(2w).
- L'(s) against a 32-point Cauchy integral to 1e-11.

L(sym² 11a, 1) = 1.0575992446 and L'/L(sym², 1) = 0.19741.

As the conductor grows at fixed x,

```
ρ_d(x) = 1 ± sin(2πx)/(2πx) − r₁(1 ± cos 2πx) / (log A_d − γ) + O(1/log² A_d)
r₁ = γ − L'/L(sym² E, 1) − A₁(0)
```

with + for the even twists and − for the odd ones, using A₁(0) = −½ d/dr A(−r, r) at
0. The tests check that identity between the two Euler products to 1e-7, and the
expansion at log A = 60 and 400, where the remainder stays under 76/log² A. For
11a, r₁ = 1.28360 when χ_d(11) = +1 (the even twists with d > 0) and 0.84398 when
χ_d(11) = −1 (the odd ones). DHKMS scale every zero by the top of the family,
L = log(√11·X/2π), instead of by each twist's own log A_d − γ. That adds γ plus the
average of log(X/d), which is 1, so their constant is 1.28360 + 1.57722 = 2.8608,
against their printed 2.8600. Their N_eff = 2.14 at X = 400,000 follows.

The zeros are the 1,674 twists from before, recomputed up to x = 3.5 (330 s on 14
processes); the predictions average ρ_d over the actual discriminants (47 s and
29 s). On 30 bins of [0, 3]:

| family | zeros | χ² ratios | χ² N → ∞ limit | χ² ratios, x ≥ 0.2 | χ² limit, x ≥ 0.2 |
|---|---|---|---|---|---|
| even, 832 twists | 2346 | 126.1 | 387.1 | 30.8 | 250.2 |
| odd, 842 twists | 2063 | 25.0 | 270.1 | 22.2 | 256.8 |

The odd family is fit everywhere, including the wide empty zone near the center
and the peaks near x = 0.85 and 1.9. On the even side the ratios density gets the
oscillations right but predicts 1.59 at the origin where the data have 0.26 in the
first bin. That is the gap HKS and DHKMS describe: the discreteness of
L(E_d, 1/2) is invisible to the ratios conjecture, and it is what the excised
ensemble is for.

![Lowest zero of the odd twists against SO(2N + 1) at the effective size, and χ² against the excised fraction](img/odd_effective.png)

For the matrices, SO(2N + 1) has to be unfolded by N + 1/2, not N. Its
characteristic polynomial has 2N + 1 zeros on the circle, the one at 1 included,
and θ_d(t)/π counts the central zero of L(E_d, s) the same way. Scaling by N would
also leave the one-level density 1 − sin(2πN y/N)/(2N sin(πy/N)) with no 1/N term at
all, so there would be nothing to match. With y = (N + 1/2)θ/π,

```
SO(2N + 1):  1 − sin(2πy)/(2πy) − (1 − cos 2πy)/(2N) + O(1/N²)
```

and matching the 1/log term gives N_eff = (log A_d − γ)/(2r₁), the same formula as
DHKMS's SO(2N) case. `rmt.odd_orthogonal_half` is that kernel, checked against
Haar SO(7) and against ∫ρ = N. For the 840 rank 1 odd twists N_eff runs from 2.65
to 4.40 (5% to 95%, median 4.02, mean 3.84; the twists d = 8, 13 and 17 fall under
1 and are clipped). Fitting N to the whole ratios density instead of only its 1/log
term gives 4.00, so the two agree.

Then the first zero, on 18 bins of (0, 1.8) (5% KS critical value 0.047):

| model for the 840 rank 1 odd twists | χ² | KS | mean |
|---|---|---|---|
| SO(2N_eff + 1), N_eff per twist, Fredholm | 145.4 | 0.121 | 0.881 |
| SO(9), N + 1/2 | 144.5 | 0.113 | 0.875 |
| SO(9), best cut, drops 6% | 111.5 | 0.129 | 0.911 |
| SO(11), best cut | 100.2 | | |
| data | | | 0.840 |

Matching probabilities, the Gross-Zagier floor removes the same 0.13% of the
matrices at any N, so the arithmetic cut still does nothing. The fitted cuts help a
little and push the mean further off. The effective size does what it should for
the mean on the even side (SO(2N_eff) gives 0.3949 against 0.3941 for the 713 rank 0
even twists), but for the odd twists the first zero is much narrower than any
SO(2N + 1) law: the data put 3.0% of their mass above 1.3, the models 11.6 to 13.4%.
The one-level density is a sum over all zeros; the first zero depends on all the
correlation functions, and here the arithmetic that the ratios conjecture puts into
ρ(x) does not reach them through a single N.

## The two-level density, and where the first zero gets its width

![Two-level density of the odd twists of 11a3 from the ratios conjecture against the pairs of zeros, and the first zero from the Bonferroni bounds](img/pairs.png)

The first zero depends on every correlation function, so the next thing to try is
the second one. `pairs.py` runs the ratios recipe with two numerators and two
denominators, after Mason and Snaith ([arXiv:1509.05250](https://arxiv.org/abs/1509.05250)),
on the same family. For α = (α₁, α₂) and γ = (γ₁, γ₂) the recipe is a sum over the
subsets S of {1, 2} whose α_k get swapped by the functional equation:

```
R(α; γ) ≈ Σ_S w^|S| Π_{k∈S} X(α_k) · Y(α_S; γ) A(α_S; γ)
Y = Π_k Q(1 + 2α_k) · ZQ(1 + α₁ + α₂) · Π_q ζ(1 + 2γ_q) · ZQ(1 + γ₁ + γ₂) / Π_{k,q} ZQ(1 + α_k + γ_q)
```

with Q = L(sym² E, s), ZQ = ζQ, α_S the vector with α_k → −α_k for k in S, and A the
Euler product of the family average divided by the Euler factors of Y. The mean of
L'/L(1/2 + α₁)·L'/L(1/2 + α₂) is ∂α₁∂α₂R at γ = α. Each swapped index brings a
factor 1/ζ(1 + γ_k − α_k) that vanishes there, so its derivative is −1 and the
four terms become

```
J = ℓ'(1 + α₁ + α₂) + ∂₁∂₂ log A + B₁B₂
  − w X(α₁) K(α₁) [C₂ + S₁ + ℓ(1 − α₁ + α₂) − ℓ(1 + α₁ + α₂)]   (and 1 ↔ 2)
  + X(α₁)X(α₂) K̃(α₁)K̃(α₂) A(−α; α) ZQ(1 + α₁ + α₂)ZQ(1 − α₁ − α₂) / (ZQ(1 + α₁ − α₂)ZQ(1 − α₁ + α₂))
```

where ℓ = (ZQ)'/ZQ, B and K are the one-level pieces from above, C is B without its
A part, K̃ is K without A, and S₁ = ∂α₂ log A(−α₁, α₂; γ) at γ = α. Moving both
contours to the line, the pair density in x for t₁ ≠ ±t₂ is

```
W₂(t₁, t₂) = [θ₁'θ₂' + θ₂' Re b(t₁) + θ₁' Re b(t₂) + ½ Re(J(it₁, it₂) + J(it₁, −it₂))] / (θ₁'θ₂')
```

with b the one-level boundary value. J(it₁, −it₂) has double poles at t₁ = t₂ in
two of its terms that cancel, which is the repulsion. Checks:

- With ζ(1 + u) replaced by 1/(1 − e^(−u)), Q = A = 1 and X(α) = e^(−(2N + 1)α),
  the same code gives the two-level density of Haar SO(2N + 1),
  K(θ,θ)K(φ,φ) − K(θ,φ)² with K = S_2N(θ − φ) − S_2N(θ + φ), to 2e-13 at N = 2, 4
  and 7. Nothing in the swapped terms is fitted, so this pins the bookkeeping of all
  four subsets.
- ∂₁∂₂ log A, S₁ and S₂ from closed forms per prime against central differences of
  the Euler product itself, to 1e-6. log A(α; α) = 0 to 1e-13. The one-level pieces
  equal `ratios.twist_arithmetic` to 1e-12.
- The Bonferroni bounds below bracket the Fredholm gap probability of SO(7), and are
  exact for SO(3), where W₂ = 0.

The Euler products are the slow part: 1,229 primes for every pair (t₁, t₂). Small
primes make A oscillate with many slowly decaying harmonics, so primes up to 50 are
summed exactly for each twist and the rest go into a 128 × 256 Chebyshev fit in
(t₁, t₂) per value of χ_d(11), to 1e-7 absolute (310 s for both). Precision matters
more than it looks, because the double poles cancel: an error of 1e-3 in A turned
into errors of 50 in W₂ next to the diagonal before I tightened it. The model now
matches a direct sum over all primes to 2e-9, and the grids keep every evaluation
half a step away from the diagonal. Averaging W₂ over the 842 odd twists on a 0.04
grid takes 417 s on 14 processes.

On cells of 0.25 × 0.25 over [0, 3]² (the 61 off-diagonal cells where SO(odd) expects
at least 5 of the 1,602 unordered pairs):

| model | χ² |
|---|---|
| ratios conjecture, two-level | 53.2 |
| SO(odd), N → ∞ | 549.2 |

For the first zero, the counting function C(s) of zeros in (0, s] gives
E C − E C(C − 1)/2 ≤ P(first ≤ s) ≤ E C, and both moments are integrals of W₁ and W₂.
The band from the ratios conjecture is narrow up to s ≈ 1.3, because pairs are rare
that close to the center:

| | P(first ≤ s), largest gap to the data on s ≤ 1.3 | P(first > 1.28) |
|---|---|---|
| data, 842 odd twists | | 4.4% |
| ratios conjecture, Bonferroni band | 0.017 to 0.019 | 3.6% to 3.8% |
| SO(odd), N → ∞, band | 0.15 | at most 7.6% |
| SO(2N_eff + 1), N_eff per twist | 0.118 | 14.4% |

So the ratios conjecture, with its arithmetic in the second correlation function as
well as the first, does carry the narrowness of the first zero that no single N
reproduces. The largest gap, 0.019, is under the 5% KS critical value 0.047 for 842
twists. Near the center the predicted W₂ is slightly negative (the smallest conductors,
d = 8, 29 or 61 for instance, get negative values in both W₁ and W₂ near x = 0.35,
as the one-level formula already gave them), so for s < 1 the band is inverted by up to 0.003.

## Certified zeros of the twists

![Z(t) of the twist of 11a3 by d = -1007 with its certified sign changes and the Turing window, and the bound on missed zeros for every twist with |d| up to 6000](img/ecertified.png)

Everything above about the twists uses zeros found in floating point. `ecertified.py`
proves them. For all 3,345 twists of 11a3 with 5 ≤ |d| ≤ 6000 (1,681 odd, 1,664 even,
conductors 11d² up to 3.96 · 10⁸) it proves that every zero with 0 < γ ≤ 6.5 is on
the critical line and simple, gives each one an isolating interval, and certifies
the order of the zero at the center. The range covers x ≤ 3.5 for every twist, so
all 10,422 zeros behind the one- and two-level densities are proven, including the
2,458 of the 842 odd twists `pairs.py` uses. The run takes 595 s on 14 processes.

The evaluator is a Mellin integral in ball arithmetic. With A = √N/2π and
f(v) = Σ aₙ e^(−nv/A), the usual incomplete gamma formula becomes, after the
substitution u = n v/A inside each Γ(1 + it, n/A),

```
Λ(1/2 + it) = G(t) + w · conj G(t),    G(t) = ∫₀^∞ e^(itu) g(u) du,    g(u) = e^u f(e^u)
```

so f is evaluated once per twist, at Gauss-Legendre nodes, and t only enters
through e^(itu). The integral is cut at V = e^U with V ≈ 87A, split into panels of
length at most 1, and every piece of the error is bounded in Arb:

- Gauss-Legendre on a panel: |I − Qₙ| ≤ h · 64M/(15(ρ² − 1)ρ²ⁿ) (Trefethen, ATAP
  Theorem 19.3), with M a bound on |e^(itu) g(u)| on the Bernstein ellipse whose
  semi-minor axis is 1. There Re e^u ≥ e^(Re u) cos 1 > 0, so f still converges, and
  |aₙ| ≤ d(n)√n ≤ √3 n turns M into the closed form √3 e^X y/(1 − y)² at the
  leftmost point X. The factor e^(|t|) from e^(itu) is why each panel gets 30 to 38
  nodes.
- Nodes and weights come from Arb's Legendre roots as balls, so the rule itself is
  exact inside the radii.
- The q-series for f stops at M terms with tail √3 Σ_{n>M} n qⁿ, summed in closed
  form, and ∫_V^∞ |f| ≤ √3 A e^(−V/A)/(1 − e^(−V/A)).

At 192 bits the balls for Λ come out near 10⁻³⁵ wide. The sign changes are found on a
float grid from the same nodes and then proven point by point. The upper bound is
Turing's method with Booker's bound on ∫S(t), exactly as for the Dirichlet
characters below, with gamma shifts (1/2, 3/2) and the window [6.5, 16.5]. The
largest bound on missed zeros over all 3,345 twists is 0.932, so none are missed.

The center needs its own argument. The moments μₖ = ∫ uᵏ g(u) du are the Taylor
coefficients of Λ at 1/2, and μ_k = A L⁽ᵏ⁾(1/2)/2 for the first k of the right
parity. When that ball excludes 0 the central zero has order 0 or 1. When it does
not, the next moment of the same parity is computed, and Rouché's theorem on the
circle |t| = 10⁻⁸ proves that exactly k zeros lie inside, with the lower moments and
the rest of the Taylor series bounded by their balls and by ∫ u^(k+1) |g|. That
gives central order 2 for 194 even twists and 3 for 6 odd ones (d = −4399, −1799,
−1007, −824, 1393, 5777). Turing's count then runs with that k at the center.
Within the 842 odd twists the two of order 3 are d = 1393 and 5777, and among the
832 even twists with d > 0 there are 119 of order 2. Both match the counts the
float code gave earlier.

The checks: the first six zeros of 11a and the first three of 37a from the LMFDB lie
in their intervals, which are under 10⁻¹⁰ wide; Λ against the independent incomplete
gamma code in `elliptic.py` to 10⁻⁹ (that code turned out to be the less accurate of
the two, off by 4 · 10⁻¹⁰ at t = 11.3 for d = 89); μ_k against `elliptic.central`
to 10⁻¹⁰; deleting one zero raises the missing count by exactly 1; and for every
twist, the floating-point zeros below x = 3.5 match the certified ones one to one,
each inside its interval.

```python
from zeta_explorer.ecertified import certify_low
from zeta_explorer.elliptic import Curve, EllipticL

cert = certify_low(EllipticL(Curve(0, -1, 1, 0, 0), -1007))
cert.central, cert.complete, cert.x()[:3]   # 3, True, [1.70587432 2.66166917 3.53386005]
```

## Restricted support: the explicit formula against the ratios conjecture

![Family means of the one- and two-level sums of the twists of 11a3 minus the SO limits, from the explicit formula and from the ratios conjecture](img/restricted.png)

Everything above compares the ratios conjecture with zeros I found numerically, up
to x = 3.5. A test function whose Fourier transform has compact support gives a
sharper comparison, because the Weil explicit formula then turns the sum over all
zeros into a finite sum over prime powers:

```
Σ_γ h(γ) = (1/π) ∫ h(t) (log A + Re ψ(1 + it)) dt − (1/π) Σ_n c(n) n^(−1/2) H(log n)
```

with −L'/L(s, E_d) = Σ c(n) n^(−s), c(p^m) = (α_p^m + β_p^m) χ_d(p)^m log p, and
H(u) = ∫ h(t) e^(iut) dt. With h(t) = f(t log A / π) and supp f̂ ⊂ [−σ, σ], only
n ≤ A^(2σ) enter. That makes the family mean an exact number for this family, with
no truncation in the zeros, and it is the number the restricted-support theorems
(Katz-Sarnak for one level, Hughes-Miller for higher moments, Mason-Snaith for
n-level densities, [arXiv:1603.05539](https://arxiv.org/abs/1603.05539)) are about.

`restricted.py` does this for every twist of 11a3 with 400 ≤ |d| ≤ 6000 (1,558 even,
1,568 odd):

- f(x) = sinc(2σx/k)^k, so f̂ is a centered cardinal B-spline of order k on
  [−σ, σ], evaluated with the stable two-term recursion. f^m is the same family
  with (mk, mσ), which is what the n-level sums need.
- The n-level sums over distinct zeros come from power sums through Newton's
  identities: S₂ = P₁² − P₂ and S₃ = P₁³ − 3P₁P₂ + 2P₃, with P_m = Σ_{γ>0} h(γ)^m.
  The same identities applied to tr(A^m), A = √h K √h on a Gauss-Legendre grid,
  give the SO(even) and SO(odd) limits for the kernels sinc(x − y) ± sinc(x + y).
- The forced central zero of the odd twists is removed. Extra central zeros (the
  184 rank 2 even twists and the six rank 3 odd ones) count half on each side,
  P_m = (Σ_γ h(γ)^m − forced)/2. That is the convention under which the ratios
  densities integrate; dropping them instead moves the even S₂ by up to 0.7.
- The ratios side integrates W₁ and W₂ from `pairs.py` against h on Gauss-Legendre
  panels (12 and 13 nodes per unit, so no node lands on the diagonal) out to
  x = 10 in the linear scale, plus a tail where W = 1.
- The aₙ of 11a for n ≤ 2²⁴ come from η(z)²η(11z)², two pentagonal series
  multiplied by FFT, in 3.8 s. Counting points to 2¹⁹ took 18 minutes per process.

Family means at three supports, each against the ratios conjecture and the SO
limit:

| family | σ | S₁ exact | S₁ ratios | S₁ SO | S₂ exact | S₂ ratios | S₂ SO |
|---|---|---|---|---|---|---|---|
| even | 1/4 | 3.8784 | 3.8829 | 4.0849 | 12.365 | 12.400 | 13.779 |
| even | 1/2 | 1.9122 | 1.9154 | 2.1675 | 2.2732 | 2.2866 | 3.1596 |
| even | 1 | 1.0424 | 1.0438 | 1.2087 | | 0.3085 | 0.6073 |
| odd | 1/4 | 3.3799 | 3.3754 | 3.5849 | 9.2470 | 9.2171 | 10.444 |
| odd | 1/2 | 1.4116 | 1.4086 | 1.6675 | 1.1117 | 1.1018 | 1.7421 |
| odd | 1 | 0.5365 | 0.5351 | 0.7087 | | 0.0310 | 0.1483 |

The SO limit is off by 0.17 to 0.27 in S₁ and by 0.6 to 1.4 in S₂. The ratios
conjecture is within 0.005 in S₁ and 0.035 in S₂, at every support where the exact
number exists. S₂ stops at σ = 1/2 because P₂ needs primes up to A^(4σ) and the table
ends at 2²⁴; the ratios curve continues past it, where nothing is proven and only
the conjecture speaks.

The leftover is not noise in the usual sense, since the family mean is exact. It
has opposite signs for even and odd twists and shrinks with the conductor: in S₁
at σ = 1/2 it is −0.0062 for 400 ≤ |d| < 2000 and −0.0020 for 2000 ≤ |d| ≤ 6000
(even), +0.0065 and +0.0016 (odd). That is the size the ratios recipe is expected to
miss by, a power of the conductor below the main terms. Doubling the quadrature and
moving the tail cut changes the ratios numbers by under 10⁻³.

Three-level sums, where only the explicit formula and the SO limit exist:

| family | σ | S₃ exact | S₃ SO |
|---|---|---|---|
| even | 1/4 | 31.54 | 37.29 |
| even | 1/3 | 9.451 | 13.34 |
| odd | 1/4 | 19.88 | 23.94 |
| odd | 1/3 | 4.774 | 7.176 |

The lower-order terms grow with n. At σ = 1/4 the family sits 5% below the limit at
n = 1, 10 to 11% at n = 2 and 15 to 17% at n = 3; at σ = 1/3 the three-level sums
are 29% (even) and 33% (odd) short. A three-level ratios formula is what it would take
to account for them.

Checks (20 tests in `test_restricted`, two more in `test_elliptic`):

- The explicit formula against the zeros from `elliptic.zeros_below` for d = 89, −47
  (rank 2) and −824 (rank 3), with σ = 1 and 1.25: to 10⁻¹⁰.
- S₂ and S₃ from the explicit formula against the same sums over zeros, including
  the half-counted central pair of d = −47.
- f̂ against a direct Fourier integral of f to 10⁻¹⁰ for (k, σ) = (8, 1/2), (16, 2),
  (24, 3/2); the B-spline against the closed forms of orders 2 and 3; Newton's
  identities against brute-force sums over ordered tuples.
- The Nyström SO sums against closed forms for σ ≤ 1/2: S₁ = (f̂(0) ± f(0)/2)/2 and
  tr A² = ∫₀^σ f̂(u)²(1 − u) du ± f(0)²/4, both to 10⁻⁹. The ± term comes from
  ∫∫ h(x)h(y) sinc(x − y) sinc(x + y) = ½ ∫∫_{|p|+|q|≤1} f̂(p) f̂(q), which is
  f(0)²/2 once 2σ ≤ 1.
- With W₁ = W₂ = 1 the ratios quadrature returns half the gamma term of the explicit
  formula and S₂ = S₁², to 10⁻⁹.
- The η product against point counts for all three curves of conductor 11, to 2¹³.

The explicit formula for the whole family took 68 minutes on 13 processes, sharing
the machine with the `PairModel` fit on t ≤ 6.5 (322 s on its own); the ratios side
took 29 minutes.

```python
from zeta_explorer.elliptic import Curve, EllipticL
from zeta_explorer.restricted import PrimeTable, Spline, exact, so_sums

L = EllipticL(Curve(0, -1, 1, 0, 0), -1007)
h = Spline(8, 0.5)
exact(PrimeTable.build(L, 1 << 22), L, h, 2)   # [1.77615, 1.85326]
so_sums(h, -1, 2)                              # [1.66746, 1.74209]
```

---

[All write-ups](README.md) · Next: [Sha and the first zero](sha.md)
