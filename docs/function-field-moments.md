# Moments over F_q(t)

## Moments of the twists

![Gap between the diagonal recipe and the exact first moment as deg D grows, and moments of the central values against Keating-Snaith SO(4) as q grows](img/twist_moments.png)

The first moment of L(E_D, 1/q) over a family can be computed exactly from
`funcfield.family`, and it can also be predicted the way the moment recipe of
Conrey, Farmer, Keating, Rubinstein and Snaith predicts it, by keeping only the
diagonal. Over F_q(t) every step of that prediction is a finite computation.

The approximate functional equation is exact here. L(E_D, u) = Σ c_j(D) u^j has
degree N = 2 deg D and c_{N−j} = ε q^(N−2j) c_j, so

L(E_D, 1/q) = (1 + ε) Σ_{j<N/2} c_j q^(−j) + c_{N/2} q^(−N/2),

and the odd twists drop out by themselves. The root number of every even degree
twist is ε_D = χ(D(0))·χ(D(1)), the product of the symbols of D at t and t − 1
(checked on every twist over F_5 and F_7 at deg D = 4), so
(1 + ε_D)χ_D(f) = χ_D(f) + χ_D(t(t − 1)f). The coefficients are
c_j(D) = Σ_{deg f = j} a(f) χ_D(f), with a(f) from the Euler factors of the Legendre
curve itself: 1 − a_P u^d + q^d u^(2d) at good places and a₀ = χ(−1), a₁ = 1 at
the two multiplicative fibers. The recipe keeps the f for which the character is
trivial (f or t(t − 1)f a square) and replaces χ_D(f) by the exact probability that a
squarefree D of that degree is coprime to f. `twistmoments.diagonal` does this as one
generating function in two variables, an Euler product over places of degree up to
deg D / 2 in which the coprimality condition divides out a factor 1 + u^d at each.
It matches a brute-force sum over every monic f and every D for q = 3 and 5, and for
q = 3, deg D = 2 it gives 8/9, which is also what the sum gives by hand (the true
mean is 4/9).

The only thing the recipe throws away is the off-diagonal. χ_D(f) for f not a
square sums to zero over all monic D of a given degree, so whatever survives comes
from the squarefree condition. Bui, Florea, Keating and Roditty-Gershon prove the
first moment of a twist family with an error of q^(−g+εg) for deg D = 2g + 1
([arXiv:1902.00568](https://arxiv.org/abs/1902.00568)), and the exact gap here
falls the same way:

| q | deg D | twists | mean of L(E_D, 1/q) | recipe | gap |
|---|---|---|---|---|---|
| 3 | 2 | 3 | 0.4444 | 0.8889 | 0.444 |
| 3 | 4 | 29 | 0.6897 | 0.8165 | 0.127 |
| 3 | 6 | 271 | 0.7227 | 0.7730 | 0.0503 |
| 3 | 8 | 2,457 | 0.7403 | 0.7586 | 0.0183 |
| 3 | 10 | 22,139 | 0.7382 | 0.7423 | 0.0041 |
| 5 | 4 | 345 | 0.9030 | 0.9690 | 0.066 |
| 5 | 6 | 8,677 | 0.9046 | 0.9132 | 0.0086 |
| 11 | 4 | 11,181 | 0.9182 | 0.9514 | 0.033 |

Over F_3 the gap shrinks by a factor of 2.5 to 4.5 every two degrees, close to the
q^(−deg D/2) line in the chart, and over F_5 by 5 and then 7.7. The true mean sits
below the diagonal in every case.

In the other limit, fixed degree and q → ∞, equidistribution (Katz and Sarnak; for
these twist families Hall, Keating and Roditty-Gershon) makes Frobenius Haar in
SO(N), so the moments of the even twists should approach the Keating-Snaith values
E det(I − A)^k, which are 2, 10, 70 and 588 for SO(4). They do, from below, and
slowly for high k. Ratios to SO(4):

| q | even twists | k = 1 | k = 2 | k = 3 | k = 4 |
|---|---|---|---|---|---|
| 13 | 61 | 0.971 | 0.870 | 0.775 | 0.710 |
| 29 | 365 | 0.994 | 0.945 | 0.918 | 0.907 |
| 47 | 1,013 | 0.999 | 0.971 | 0.938 | 0.898 |
| 61 | 1,741 | 0.999 | 0.983 | 0.957 | 0.925 |

The high moments are carried by rare twists with det(I − A) near its maximum of 16,
so they converge last and are noisy at these family sizes.

## The second moment, against Bui, Florea, Keating and Roditty-Gershon

![Exact second moments of the odd-degree twists over F_5 against the recipe and the stated main term, and the gap to the recipe for the first moment, the second moment and L′](img/bfkrg.png)

Bui, Florea, Keating and Roditty-Gershon
([arXiv:1902.00568](https://arxiv.org/abs/1902.00568)) average over monic squarefree
D of degree 2g + 1 coprime to Δ, with q ≡ 1 mod 4. Their Theorem 1.1 gets the first
moment of L(E ⊗ χ_D, 1/2) with an error of q^(−g+εg), and Theorem 1.2 states the
second moment as c₂(M) L(Sym²E, 1)³ g + O(g^(1/2+ε)), with c₂(M) built from an Euler
product in their (3.8), (3.9) and (6.2).

The Legendre twists don't fit that setup directly. With deg D odd the place at ∞
ramifies in χ_D, the I₂* fiber of the Legendre curve at ∞ turns into I₂, and the sum
over monic f in the paper is then missing an Euler factor at ∞. So the curve here is
the Legendre curve twisted once more by t, y² = x(x − t)(x − t²)
(`funcfield.twisted_legendre`). It has I₂* at 0, I₂ at 1 and I₂ at ∞, every twist by
an odd-degree D is additive at ∞, and L(E ⊗ χ_D, u) is the paper's polynomial
exactly, of degree N = 4g + 3. Its traces are χ(t) times the Legendre traces, so
`funcfield.family` stays fast. Over F_5 every twist has root number
ε_D = −χ(D(1)), which is the paper's ε_{2g+1} ε(E) χ_D(M) with M = t − 1, and the
twists with ε_D = −1 vanish at the center because N is odd.

`bfkrg.py` evaluates the CFKRS recipe for this family. With x = q^(−α) and
y = q^(−β), the diagonal of the shifted second moment is

A(N₀; x, y) = Σ_{N₀fh = □} λ(f) λ(h) x^(deg f) y^(deg h) |fh|^(−1/2) Π_{P | fh, P ∤ Δ} (1 + 1/|P|)^(−1),

with N₀ = 1 or M, and the functional equation L(1/2 + α) = ε q^(−Nα) L(1/2 − α)
gives four terms:

R(α, β) = A(1; x, y) + ε₀ x^N A(M; 1/x, y) + ε₀ y^N A(M; x, 1/y) + (xy)^N A(1; 1/x, 1/y).

Each A has a simple pole at xy = 1, so write A = H / (1 − xy). The pairs cancel
the poles and at α = β = 0

R = (N + 1) H₁ − 2 ∂ₓH₁ + ε₀ ((N + 1) H_M − 2 ∂ₓH_M),

everything at x = y = 1. H is an Euler product whose factor at a good place comes
from the even (or odd) part of 1 / ((1 − λX + X²)(1 − λY + Y²)). It converges only
conditionally at (1, 1), so `h2` divides each local factor by the Sym² factors at
x², y² and xy, multiplies the exact polynomial L(Sym²E) back in (it is 1 here, as
for the Legendre curve), and the rest converges like q^(−d). Places of degree up to
9 fix the recipe to about 10^(−6) over F_5. The x-derivative is a complex step, x = 1 + 10^(−30) i,
which is exact to rounding because every factor is rational in x.

The leading coefficient of R in N is H₁ + ε₀H_M = 0.16281 over F_5, so the recipe
grows by 4 × 0.16281 = 0.651 per unit of g. In the paper's notation that is
2 c₂(M) L(Sym²E, 1)³ g, twice the main term in the statement of Theorem 1.2: the
last display of their Section 6 is c₂(M) L(Sym²E, 1)³ X with X = 2g − 100 log g, so
the factor of 2 goes missing between that display and the theorem. The exact data settle it. The
stated term gives 0.98 at g = 3 against an exact mean of 3.446.

Everything is checked three ways before it meets the data. The Euler product's
coefficients up to degree 3 in each variable equal a brute-force sum over pairs
of monic f, h over F_5 to 10^(−9). The Sym² bookkeeping gives the raw product
back to 10^(−9) at (0.3, 0.2). The closed-form limit agrees with R(α, β) at
α, β = ±10^(−6) to 10^(−4). The same machinery gives the first moment, H₁ + ε₀H_M at
y = 0, and the mean of L′(1/2) over the twists with ε_D = −1, which is
log q (N B/2 − B′) with B = H₁ − ε₀H_M at y = 0.

Exact means over F_5, every twist enumerated:

| g | twists | L(1/2) | recipe | L(1/2)² | recipe | L′(1/2), odd | recipe |
|---|---|---|---|---|---|---|---|
| 0 | 3 | 0.53333 | 0.66280 | 0.8533 | 1.4768 | 1.7167 | 3.3101 |
| 1 | 71 | 0.71211 | 0.66280 | 1.9759 | 2.1281 | 6.6010 | 6.5103 |
| 2 | 1,739 | 0.65951 | 0.66280 | 2.8782 | 2.7793 | 9.7099 | 9.7105 |
| 3 | 43,407 | 0.66291 | 0.66280 | 3.4462 | 3.4305 | 12.9077 | 12.9108 |

The first-moment gap falls by 2.6, 15 and 30 from one g to the next, the q^(−g)
of Theorem 1.1. The second-moment gap falls more slowly, 0.62, 0.15, 0.099 and
0.016, and at g = 3 it is 0.46% of the mean. The exact step from g = 2 to 3 is
0.568 against the recipe's 0.651. The L′ gap is 7×10^(−4) at g = 2 and 3×10^(−3)
at g = 3, still 0.024% of the mean, so it doesn't shrink monotonically. g = 3 took
534 s, and g = 4 would be about 600 times that.

At g = 1 and larger q:

| q | twists | L(1/2) | recipe | L(1/2)² | recipe | L′(1/2), odd | recipe |
|---|---|---|---|---|---|---|---|
| 13 | 1,751 | 0.8379 | 0.8568 | 4.382 | 4.689 | 9.567 | 9.535 |
| 17 | 4,127 | 0.8925 | 0.8887 | 5.174 | 5.343 | 10.435 | 10.393 |
| 29 | 22,007 | 0.9271 | 0.9333 | 6.108 | 6.290 | 12.130 | 12.123 |

The recipe sits above the exact second moment by 3 to 7% at g = 1. As q → ∞ at a
fixed N every H tends to 1 and H_M to 0, so the recipe tends to 1 and N + 1 = 8.
Those are half of E det(I − A) and E det(I − A)² over O⁻(7), the half of the
orthogonal group with the forced eigenvalue −1 (a Monte Carlo over 10⁵ Haar
matrices gives 2.02 and 16.4). Half because only the ε_D = +1 twists contribute.

## The hyperelliptic ensemble

![Exact first moment of L(1/2, χ_D) against Andrade-Keating by genus, moments against USp(2g) as q grows, and the lowest eigenangle over F_13 at genus 2](img/hyperelliptic.png)

The simplest family over F_q[t] is the quadratic characters themselves: χ_D for
monic squarefree D of degree 2g + 1, whose L-function is the numerator of the zeta
function of the curve y² = D(x), a polynomial of degree 2g with
c_j = Σ_{deg f = j} χ_D(f). `hyperelliptic.lpolys` gets c_1 to c_g from the point
counts over F_q to F_{q^g} (one vectorized character sum per field,
`gf.character_sums`, shared with the elliptic twists) and the rest from the
functional equation c_{2g−j} = q^(g−j) c_j. The tests rebuild c_1 and c_2 from the
Dirichlet series with residue symbols computed independently, and check that every
root has absolute value q^(−1/2).

Andrade and Keating ([arXiv:1208.1131](https://arxiv.org/abs/1208.1131)) proved

(1/|H|) Σ_D L(1/2, χ_D) = (P(1)/2) · (2g + 2 + (4/log q)·(P′/P)(1)) + error,
P(s) = ∏_P (1 − 1/((|P| + 1)|P|^s)),

with a relative error of size |D|^(−1/4 + log_q(2)/2), and Florea
([arXiv:1505.03094](https://arxiv.org/abs/1505.03094)) found a secondary term of
relative size about g·q^(−(4g+2)/3) behind it. Both assume q ≡ 1 (mod 4); the
formula fits q = 3 and 7 just as well. The exact averages over every curve:

| q | g | curves | mean of L(1/2, χ_D) | Andrade-Keating | difference | diagonal only |
|---|---|---|---|---|---|---|
| 3 | 2 | 162 | 2.765432 | 2.773533 | −8.1e−3 | 2.753086 |
| 3 | 3 | 1,458 | 3.511660 | 3.507734 | +3.9e−3 | 3.500686 |
| 3 | 4 | 13,122 | 4.241223 | 4.241935 | −7.1e−4 | 4.237718 |
| 3 | 5 | 118,098 | 4.976251 | 4.976135 | +1.2e−4 | 4.975032 |
| 3 | 6 | 1,062,882 | 5.710384 | 5.710336 | +4.8e−5 | 5.709681 |
| 5 | 2 | 2,500 | 2.838400 | 2.838746 | −3.5e−4 | 2.833600 |
| 5 | 3 | 62,500 | 3.667712 | 3.667440 | +2.7e−4 | 3.666688 |
| 5 | 4 | 1,562,500 | 4.496110 | 4.496134 | −2.5e−5 | 4.495729 |
| 7 | 3 | 705,894 | 3.750206 | 3.750163 | +4.3e−5 | 3.750002 |

At genus 6 over F_3 the formula is right to 5·10⁻⁵ on a mean of 5.71. The proven
error bound is no help there: for q = 3 the exponent −1/4 + log_3(2)/2 is positive.
The sign of the difference follows g mod 3, which the next section traces to
genus 10 against Florea's constant. "Diagonal only" is the
same finite recipe as for the elliptic twists: the AFE truncated at degree g with
exact coprimality counts and nothing off the diagonal. It is below the true mean in
every case and further from it than the asymptotic formula. At genus 1 the mean is
exactly 2 for every q: c_1 = Σ_a χ(D(a)) averages to zero by translating and
rescaling D.

For fixed g and q → ∞ the curves equidistribute in USp(2g), and the Keating-Snaith
moments are E det(I − A)^k = 2^(2gk) ∏_{j=1}^g Γ(1+g+j)Γ(1/2+k+j) / (Γ(1/2+j)Γ(1+k+g+j))
(2 and 5 for USp(2), tested against a Monte Carlo of USp(4)). At genus 2 the ratios
of the first three moments climb to 0.976, 0.944 and 0.905 at q = 13, and at genus 1
they are 1, 1, 1 to three digits by q = 31. At fixed q the ratios fall as g grows
(0.82, 0.56 and 0.31 at q = 3, g = 6). That is the arithmetic factor random matrices
do not see: for k = 1 the USp(2g) moment is g + 1 and the Andrade-Keating mean is
about P(1)(g + 1), so the ratio should settle at P(1) = 0.734 for q = 3. The lowest eigenangle over F_13 at genus 2 has mean 0.953 against 0.969 for
USp(4). Its histogram is jagged because the L-polynomials take few values (a
lattice of (c_1, c_2) pairs), which also makes a KS distance against the continuous
law meaningless here. At genus 1 over F_47 the most common value of c_1 is shared by
10.6% of the curves, so the KS distance cannot go below half of that, and it sits at
0.054.

## Florea's moments and the term behind Andrade-Keating

![Normalized first-moment residual by genus against Florea's R(2g + 1), the second and third moments against the recipe, and the recipe against Keating-Snaith](img/florea.png)

Brute force over every curve stops at genus 6 over F_3 and genus 4 over F_5.
`hypermoments.dual_coefficients` gets the same first moment much further by
swapping the order of summation. The coefficient sums T_j = Σ_D c_j(D) are
Σ_{deg f = j} Σ_{D ∈ H} χ_D(f), and for fixed f the inner sum is a coefficient of
the rational function

Σ_{D squarefree} ψ_f(D) u^deg D = L(u, ψ_f) / L(u², ψ_f²),  ψ_f(D) = (D/f).

Writing f = f₀h² with f₀ squarefree, this is L(u, ψ_{f₀})·(1 − qu²) divided by
∏_{P | f₀}(1 − u^(2 deg P)) and by ∏_{P | h, P ∤ f₀}(1 + ψ_{f₀}(P) u^(deg P)).
By reciprocity L(u, ψ_{f₀}) is the L-polynomial of y² = f₀(x) with u replaced by
±u, so the whole first moment at genus g needs L-polynomials of squarefree f₀ of
degree at most g instead of 2g + 1. The squarefree f₀ come with their
factorizations from a depth-first product over irreducibles, which are built as
minimal polynomials of field elements. Genus 9 over F_5 (1.5·10¹³ curves) takes
46 seconds and genus 10 about five minutes. The tests check T_j against the brute
force column sums and the means against every curve, to 13 digits.

Florea ([arXiv:1505.03094](https://arxiv.org/abs/1505.03094), Theorem 1.1) proves
that behind the Andrade-Keating main term sits q^((2g+1)/3)·R(2g + 1) with R linear,
given in her (6.13). `hypermoments.florea_R` evaluates it. The table and the left
panel show N = (mean − Andrade-Keating)·|H|/q^((2g+1)/3):

| g | q = 5: mean | difference | N | R(2g + 1) | q = 13: N | R(2g + 1) |
|---|---|---|---|---|---|---|
| 2 | 2.838400 | −3.5e−4 | −0.059 | 0.007 | +0.069 | 0.011 |
| 3 | 3.667712 | +2.7e−4 | +0.398 | 0.013 | +0.187 | 0.017 |
| 4 | 4.496110 | −2.5e−5 | −0.307 | 0.019 | −0.232 | 0.023 |
| 5 | 5.324829 | +1.1e−6 | +0.117 | 0.026 | +0.143 | 0.028 |
| 6 | 6.153523 | +4.6e−7 | +0.421 | 0.032 | +0.257 | 0.034 |
| 7 | 6.982217 | −6.6e−8 | −0.517 | 0.038 | | |
| 8 | 7.810911 | +2.5e−9 | +0.167 | 0.045 | | |
| 9 | 8.639605 | +1.1e−9 | +0.606 | 0.051 | | |
| 10 | 9.468299 | −1.2e−10 | −0.593 | 0.057 | | |

The size is right. Over eight genera the difference falls by six orders of
magnitude and N stays between −0.6 and 0.6, so the term really is of order
q^((2g+1)/3), and the error O(q^(g/2)) has not swamped it. The shape is not. N
follows g mod 3: negative and growing for g ≡ 1, positive for g ≡ 0, small for
g ≡ 2, and R is ten times smaller than N in most rows. Over F_17 (g = 2 to 5) and
over F_3 (g = 2 to 13, outside Florea's q ≡ 1 mod 4) the same three-step pattern
appears. Averaged over three consecutive genera, N is 0.011, 0.007 and 0.060 for
g = 2..4, 5..7 and 8..10 over F_5, against R = 0.013, 0.032 and 0.051 at the
middle genus.

The paper shows where a period of 3 could come from. In (6.11) the residue is taken
at the double pole z = q^(−4/3) of an integrand with the factor (1 − q⁴z³)² in the
denominator, which also vanishes at the two complex cube roots ωq^(−4/3) and ω̄q^(−4/3).
Their residues carry ω^g. I evaluated the printed integrand for S_{g−1}(V = □)
numerically: over F_5 the two complex residues are 4.6 to 5.2 times larger than the real
one at every genus from 4 to 9. The matching integrand for S_g is not printed, so I
cannot add up the full correction, but missing residues at ωq^(−4/3) fit both the
sizes and the period.

A second, smaller point: in (6.13) the closed form given for
q^(−4/3)·(d/dz) log ∏_P D_P(z, qz) at z = q^(−4/3) does not match the derivative of
the D_P printed in Lemma 6.3 (by a factor of 2.6 at degree 1 primes), while the
closed form for ∏_P D_P(q^(−4/3), q^(−1/3)) matches it exactly. Using the derivative
of D_P changes R by about 5% (`euler_dlog`), which does not affect the comparison.

For the higher moments, `hypermoments.recipe` evaluates the CFKRS recipe of
Andrade and Keating ([arXiv:1302.3249](https://arxiv.org/abs/1302.3249)) for
Σ_D L(1/2, χ_D)^k. The shifted moment is a sum over 2^k sign patterns of
q^(−2g·Σ flipped α) times an Euler product with factors
1 + (|P|/(|P| + 1))·((∏(1 − x_i)⁻¹ + ∏(1 + x_i)⁻¹)/2 − 1), x_i = |P|^(−1/2−α_i),
from which ∏_{i≤j} ζ_A(1 + α_i + α_j) is pulled out so the rest converges. The sum
is analytic at α = 0 while each term has a pole there, so the value at 0 is the mean
over a small circle α = t·(1, 2, ..., k), computed at 60 digits. The tests check that
k = 1 gives the Andrade-Keating formula to 12 digits, that the k = 2 and 3 values
are polynomials in g of degree 3 and 6, and that the leading order is the arithmetic
factor times the Keating-Snaith USp(2g) moment (right panel; the ratio is
1 + O(1/g)).

Florea ([arXiv:1507.02640](https://arxiv.org/abs/1507.02640)) proves the second
moment with error O(q^(g(1+ε))) and the third with O(q^(3g/2(1+ε))), and her
second moment agrees with this recipe. Exact averages over every curve:

| q | g | curves | mean L² | recipe | ratio − 1 | mean L³ | recipe | ratio − 1 |
|---|---|---|---|---|---|---|---|---|
| 3 | 4 | 13,122 | 35.4993 | 35.5143 | −4.2e−4 | 427.966 | 428.291 | −7.6e−4 |
| 3 | 5 | 118,098 | 54.5012 | 54.4994 | +3.3e−5 | 914.284 | 914.206 | +8.6e−5 |
| 3 | 6 | 1,062,882 | 79.0198 | 79.0190 | +1.0e−5 | 1770.145 | 1770.109 | +2.0e−5 |
| 5 | 3 | 62,500 | 23.9304 | 23.9295 | +3.8e−5 | 215.487 | 215.499 | −5.4e−5 |
| 5 | 4 | 1,562,500 | 41.1481 | 41.1488 | −1.8e−5 | 564.268 | 564.282 | −2.5e−5 |
| 7 | 3 | 705,894 | 25.3314 | 25.3314 | −7.6e−7 | 239.651 | 239.655 | −1.6e−5 |
| 13 | 2 | 342,732 | 13.2148 | 13.2147 | +8.2e−6 | 76.0384 | 76.0384 | −2.8e−7 |

The third moment agrees with the full recipe polynomial, lower-order terms
included, to 2·10⁻⁵ at genus 6 over F_3. Diaconu
([arXiv:1801.00486](https://arxiv.org/abs/1801.00486)) proves a secondary term of
size q^(3(2g+1)/4) in the cubic moment, relative size q^(−(2g+1)/4), which is
0.03 at genus 6 over F_3 before its constant; these genera are too small to
separate it from the rest of the error.

## Low-lying zeros of the twists, with the lower-order terms

![Family means of Tr Θⁿ for the Legendre twists of degree 6 over F_3 against SO(12), O⁻(12) and the Meisner-Södergren limit, the distance to that limit as deg D grows, and the scaled one-level density against the deviation term](img/onelevel.png)

The one-level density of a family is a linear combination of the family means of
Tr Θⁿ, where Θ is the unitarized Frobenius of L(E_D, u) = det(1 − quΘ). Katz-Sarnak
says those means tend to the orthogonal value η₂(n) (1 for even n, 0 for odd).
Meisner and Södergren ([arXiv:2110.00102](https://arxiv.org/abs/2110.00102),
Theorem 1.3) give the next terms for the quadratic twists of a fixed E over F_q(t):

⟨Tr Θⁿ⟩ = η₂(n)·(1 + Tr Θ^(n/2)_{sym² E} / q^(n/4) + 𝒟(n) / q^(n/2)) + error,

where 𝒟(n) collects 1/(|P| + 1) corrections from squarefree D avoiding P and the
places of bad reduction. This refines Comeau-Lapointe
([arXiv:2012.09947](https://arxiv.org/abs/2012.09947)). `onelevel.py` computes the
family mean exactly, with no enumeration of D, and checks the theorem against it.

The exact mean comes from writing the trace of each twist point by point:
a_x(E_D) = χ(D(x))·a_x(E) over F_{q^n}. For a place P of degree d, k = n/d, the
average of χ_D(P)^k over squarefree monic D of degree N coprime to Δ is a
coefficient of a rational function. If k is even it is the share of D prime to P,
from (1 − qu²)/(1 − qu) divided by (1 + u^d) and the bad places. If k is odd it is
Σ_D (D/P), from L(u, (·/P))·(1 − qu²)/(1 − u^(2d)) with the same divisions twisted
by (Q/P), and the L-polynomial comes from `hypermoments.lpoly`. Splitting by the
root number multiplies in (D/M), M the multiplicative places. So the mean at
degree N costs one pass over the places of degree up to n, and N = 20 takes 0.1 s.
The tests check it against `family` (every twist, L-polynomials from point counts)
as exact fractions over F_3 and F_5 and for a second curve, both for the full family
and for each root number. Over F_3 the character (D/M) equals the root number for
every N from 1 to 7. Over F_5 they differ by (−1)^N.

The sym² term needs L(u, sym² E) over F_q(t). Its local factors at good places are
(1 − α²u)(1 − qu)(1 − β²u), so a_x(sym²) = a_x² − q^m, and at a place of
potentially multiplicative reduction (I_n or I_n*) sym² is unipotent with a
one-dimensional invariant line on which Frobenius acts by 1. Grothendieck-Ogg-Shafarevich
then gives degree 2·(number of bad places) − 6. For the Legendre curve (I_2, I_2,
I_2*) that is 0, and indeed the point counts give L(u, sym² E) = 1: Σ_x a_x(sym²)
vanishes over F_{3^m}, F_{5^m}, F_{7^m} for m = 1 to 5. For y² = x(x − 1)(x − t²)
over F_3 it is 1 + 4u + 27u², and for y² = x(x − 1)(x − t³) over F_5 it is
1 − 74u² + 15625u⁴, both with roots on |u| = q^(−3/2) and power sums from Newton's
identities matching the point counts past the degree.

Letting N → ∞ in the exact formula leaves the diagonal with weights |P|/(|P| + 1),
and `ms_traces` writes the same number in Meisner and Södergren's form with the sym²
L-polynomial. They agree as exact fractions once one term is added for the place at
infinity, which the theorem does not have: (a_∞(sym²) − a_∞(E_D, q^n))/q^n. Over
F_3 the limit for the Legendre family is far from the orthogonal value at small n:

| n | 2 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|
| limit | 0.2778 | 0.7420 | 0.8782 | 0.9722 | 0.9857 | 0.9968 |
| degree 6, root number +1 | 0.2774 | 0.8885 | 0.9488 | 1.3204 | 1.7252 | −3.0746 |
| degree 6, root number −1 | 0.2705 | 0.6541 | 0.7384 | 0.6272 | 1.2656 | 3.3260 |

At n = 2 the limit is exactly 5/18. The middle panel shows the exact mean reaching
it: at n = 2 the gap falls from 0.46 at deg D = 2 to 1.7e−12 at deg D = 30, a factor
of about 7.6 for every two degrees, or q^(−0.90N) from deg D = 14 on. Meisner and Södergren's error
term is q^(n/2)/q^((1−ε)N), and the curves for larger n do sit higher. At deg D = 6
(L of degree 12) that error is already 1/3 at n = 10, and the table shows it.
At n = 12 = deg L the family leaves the ensembles altogether: −3.07 and 3.33 against
0 for SO(12) and 2 for O⁻(12).

Over F_3 the odd-n means are exactly zero whenever deg D is even, and over F_5 they
are not. The reason is a symmetry of the Legendre curve: t ↦ 1 − t turns it into its
twist by −1, so D(t) ↦ D(1 − t) maps the family to itself and multiplies Tr Θⁿ by
χ(−1)ⁿ, which is −1 for odd n when q ≡ 3 mod 4.

The one-level density for an even f with f̂ supported in (−σ, σ) is
f̂(0) + (2/deg L)·Σ_n f̂(n/deg L)·Tr Θⁿ, and Meisner and Södergren's Corollary 1.5
says it differs from the orthogonal integral by dev_E(f)/N + O(N^(−2+ε)). With the
exact means, dev_E(f) = f̂(0)·Σ_n (limit_n − η₂(n)), which is −1.150 over F_3 and
−0.626 over F_5. The right panel uses the Fejér f̂(u) = (1 − 2|u|)₊ (σ = 1/2) over
F_3:

| deg D | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|
| deg D · (density − O integral), exact | −0.362 | −0.561 | −0.701 | −0.784 | −0.847 |
| same with the limit traces | −0.361 | −0.567 | −0.701 | −0.787 | −0.846 |

The exact values sit on the curve given by the limit traces to within 0.007. Both
approach −1.150 slowly, because the next term is −(1/N)·Σ_n n·(limit_n − η₂(n)) = 3.65/N
from the slope of f̂, which is not small at q = 3. The orthogonal integral uses
∫_{O(m)} Tr Uⁿ = η₂(n). `rmt_trace` gives the four components separately:
for SO(2m) the mean is η₂(n) up to n = 2m − 2 and 0 after, for O⁻(2m) it is 1, 2 or 0
by the same split, and the odd sizes follow the same way from their one-point densities. A Haar Monte
Carlo of O(6) and O(7) checks all of them.

---

[All write-ups](README.md) · Next: [Cubic, quartic and sextic twists](higher-twists.md)
