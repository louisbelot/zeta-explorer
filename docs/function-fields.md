# Curves over F_q(t)

## Twists over F_q(t), where the matrix is literal

![Lowest eigenangle of the rank 0 even twists of the Legendre curve over F_7(t), the central values, and the KS distance as q grows](img/funcfield.png)

Over Q the orthogonal matrices of Katz and Sarnak are a model. Over F_q(t) they are
real: the L-function of an elliptic curve is a polynomial in T = q^(−s), it equals
det(1 − T·Frob) on a cohomology group, and its zeros are the eigenvalues of an actual
orthogonal matrix. There is no height to unfold by and no conductor to estimate.
`gf.py` and `funcfield.py` compute those polynomials exactly from point counts.

A curve is y² = x³ + a₂(t)x² + a₄(t)x + a₆(t) with a_i in F_p[t], p an odd prime.
Taking the log of the Euler product, the coefficient of T^m/m is
S_m = Σ a_t(m) over the points t of P¹(F_(p^m)), where a_t(m) = −Σ_x χ(f_t(x)) is the
Frobenius trace of the fiber over t. The same sum gives ±1 at a node and 0 at a cusp,
so bad fibers need no special case as long as the model is minimal there. The
degree comes from Grothendieck-Ogg-Shafarevich, deg L = deg(conductor) − 4, with
each multiplicative place counting once and each additive place twice. Those are
read off rad(Δ) and rad(gcd(Δ, c₄)), whose degrees come from distinct-degree
factorization, and off the model in s = 1/t at infinity. Newton's identities
k c_k = Σ S_m c_(k−m) give c₀ to c_(N/2+1), and the functional equation
c_(N−k) = ε q^(N−2k) c_k gives the rest and the root number (a nonzero c_(N/2) already
forces ε = +1). So the work stops at F_(q^(N/2+1)).

F_(p^m) is a pair of tables: powers of a primitive element (the polynomial is found
by testing the order of t modulo it, then the table is built by repeated squaring of
the companion matrix) and their logarithms. Elements are integers whose base-p
digits are polynomial coefficients, so addition is digitwise. Traces are constant
on Frobenius orbits, so only one point per orbit is counted. For the Legendre curve
y² = x(x − 1)(x − t) there is a better trick: a_t = −Σ_x χ(x(x − 1)) χ(x − t) is a
correlation over the additive group (Z/p)^m, so all p^m fibers cost one
m-dimensional FFT. A quadratic twist D y² = f(x) has a_t^D = χ(D(t)) a_t at every
finite t, so one table of a_t serves a whole family, and D(t) at every t for a block
of twists is one matrix product between their coefficients and the digits of t^j.
The 1,573 twists of degree 4 over F_7 take about 4 s, and the 2,071 twists of degree
2 over F_47 about 3 s.

The checks against things I did not compute:

- The Legendre curve is a rational elliptic surface, so L = 1. S₁ = S₂ = S₃ = 0 for
  p = 5, 7, 11 and 13.
- Ulmer ([arXiv:math/0109163](https://arxiv.org/abs/math/0109163), Theorem 9.2)
  proves BSD for y² + xy = x³ − t^d when d divides p + 1 and gives the rank as a sum
  of φ(e)/o_e(q) over divisors e of d plus corrections at 2 and 3. Section 10 gives
  deg L = d − 1, or d − 3 when 6 divides d. The computed degree and the order of
  vanishing at T = 1/q agree with both for all nine curves below. Every one of
  these L-functions turns out to be a product of factors 1 − qT and 1 + qT.

| p | d | deg L | rank (Ulmer) | order at T = 1/q |
|---|---|---|---|---|
| 5 | 2, 3, 6 | 1, 2, 3 | 1, 1, 2 | 1, 1, 2 |
| 7 | 2, 4, 8 | 1, 3, 7 | 0, 1, 3 | 0, 1, 3 |
| 11 | 3, 4, 6 | 2, 3, 3 | 1, 1, 1 | 1, 1, 1 |

- Computing S_m out to N + 2 instead of stopping at N/2 + 1 gives c_(N+1) = c_(N+2) = 0
  and the same c₀ to c_N, so the conductor is right.
- Across 17 families of Legendre twists (q = 3 to 47, 11,741 twists) every reciprocal
  root has |γ| = q to 2e-8, and to 4e-15 except where a root is repeated and
  np.roots loses half the digits. The root number is (−1)^rank in every one of them.
- Underneath: field axioms, the quadratic character, a₂ = a₁² − 2p and
  a₃ = a₁³ − 3p·a₁ on single curves, and the FFT correlation against the direct sum.

The family is the Legendre curve twisted by every monic squarefree D of even degree
n prime to t(t − 1). The fibers are I₂ at 0 and 1, I₂* at infinity and I₀* at the
roots of D, so N = 2n. Over F_7 with n = 4 there are 1,573 twists: 781 have ε = +1 and
792 have ε = −1, and the ranks are 0 (660), 1 (789), 2 (121) and 3 (3).

The central value L(E_D, 1/q) is det(I − A) for the Frobenius matrix A, and the
functional equation makes q^(N/2) L(1/q) an integer. It is more than that: in every
even twist of all 17 families (q = 3 to 47, N = 4, 8 and 12) it equals
4·q^(N/4)·k² for an integer k, the function field version of Waldspurger's formula.
A square is what Birch and Swinnerton-Dyer suggests (Sha has square order), and the
next section derives the 4 from the Tamagawa numbers. It means the smallest nonzero
central value is 4·q^(−N/4), far above the q^(−N/2) that integrality alone allows,
and the excised ensemble gets its cut with nothing fitted: SO(N) with
det(I − A) ≥ 4·q^(−N/4).

| q | N | rank 0 even twists | KS against SO(N) | KS, excised | 5% critical | cut removes | central zeros |
|---|---|---|---|---|---|---|---|
| 7 | 8 | 660 | 0.179 | 0.040 | 0.053 | 21.0% | 15.5% |
| 5 | 8 | 135 | 0.205 | 0.117 | 0.117 | 28.5% | 20.1% |
| 3 | 12 | 114 | 0.278 | 0.113 | 0.127 | 31.6% | 14.3% |
| 23 | 4 | 188 | 0.238 | 0.129 | 0.099 | 22.1% | 14.9% |
| 47 | 4 | 887 | 0.183 | 0.115 | 0.046 | 15.6% | 12.4% |

"Central zeros" is the share of even twists with L(1/q) = 0, which the cut should
roughly match. The lowest eigenangle is in radians, with no unfolding of any kind.

Over F_7 at N = 8 the excised model passes, and Haar SO(8) lands at 3.4 times the
critical value.
At N = 4 neither passes. As q grows the distance to Haar SO(4) falls slowly (0.285
at q = 11, 0.183 at q = 47), as Katz's equidistribution theorem says it must in the
limit, but the excised distance stalls near 0.09 to
0.12 after q = 29 while the critical value keeps falling. The histogram of k shows
one reason the single cut is too crude: odd k are rarer than even (60 twists at
k = 1, 162 at k = 2, 37 at k = 3, 188 at k = 4 over F_7), so most twists carry an
extra factor of 4 and their own floor is four times higher. The cut also removes
more matrices than there are central zeros at every q. The next section gives each
twist its own floor from its Tamagawa numbers and 2-Selmer group. The odd twists' free angles live in O⁻(N), whose nontrivial eigenangles follow
USp(N − 2) (`rmt.o_minus_angles`, checked against the symplectic Fredholm
determinant); the rank 1 odd twists pass against it at N = 4 for q = 43 and 47 (KS
0.036 and 0.038) and fail over F_7 at N = 8 (0.084 against 0.048).

## Birch and Swinnerton-Dyer for the twists, and a floor for each one

![Central zeros and lowest eigenangles of the Legendre twists grouped by their Tamagawa factor over F_5(t), and KS distances for each excision model](img/bsd.png)

Over F_q(t) the leading term of the L-function at the center is

L*(E, 1) = |Sha| · Reg · τ · q / (H · |E(K)_tors|²),

where τ is the product of the Tamagawa numbers c_v and H = q^(deg Δ_min / 12) is the
differential height (the form in Griffon, [arXiv:1706.07728](https://arxiv.org/abs/1706.07728),
equation 2.6). For a twist of analytic rank 0 this is a theorem: the rank is at most
the order of vanishing, equality is equivalent to Sha being finite (Tate, Milne), and
Kato and Trihan get the whole formula from there. `funcfield.py` already has
L(E_D, 1/q) as an exact rational, so once the local data are known, BSD hands back
|Sha|. `bsd.py` computes the local data and, independently, the 2-Selmer group.

**Fibers.** Every twist has full 2-torsion, y² = (x − e₁)(x − e₂)(x − e₃) with
e = (0, D, tD). With the residue characteristic odd, the Kodaira type at a place
depends only on the valuations of the three differences e_i − e_j. Two of them are
equal and minimal (call it m) and the third is M. Replacing x by π²x lowers all
three by 2, so the reduced model has m = 0 or 1. If m is even the fiber is good
(M = m) or I_(2(M−m)), split when e_i − e_k is a square in the residue field (e_i
and e_j being the pair that collide). If m is odd it is I*_(2(M−m)), and then
c_v = 4 with no case analysis: the identity component of the Néron model has no
2-torsion in odd residue characteristic, so E(K_v)[2] = (Z/2)² injects into the
component group, which has order 4 for every I_n*. A multiplicative fiber has
c_v = n when split and 2 when not (n is always even here). For the Legendre twists
this gives I₂ at t = 0 and 1, I₀* at every irreducible factor of D, and I₂* at
infinity (I₂ when deg D is odd). A place of degree d counts d times in the conductor
and in the discriminant, and the conductor degree matches the independent count in
`funcfield.Curve` for every twist tested.

**Torsion.** A point of order 4 over (0, 0), (D, 0) or (tD, 0) would need t, 1 − t or
t(t − 1) to be a square in F_q(t), so the 2-part of E_D(K) is exactly (Z/2)². Odd
torsion injects into E(k_v) at every good place, and the gcd of the point counts over
places of degree 1 and 2 (more degrees over F_3) leaves nothing odd in any twist I ran.

**2-descent.** The map P ↦ (x − e₁, x − e₂) sends E(K)/2E(K) into (K*/K*²)². The
2-Selmer group is the set of pairs, unramified outside the bad places and infinity,
whose image at each bad place v lands in the local image W_v. Unramified outside S
means spanned by one nonsquare constant and the monic irreducibles in S. A class at
v is the valuation mod 2 and the quadratic character of the leading residue,
u^((q^deg v − 1)/2) mod P. In odd residue characteristic |W_v| = |E(K_v)[2]| = 4,
so `local_image` starts from the images of the 2-torsion points and, when those span
less than four classes, samples x = a/P^j until they do. f(x) is a square in K_v
exactly when its valuation is even and its leading residue is a square (Hensel), so
every sample is checked exactly. Sel₂ is then the kernel of a small matrix over F₂,
and dim Sel₂ = rank + 2 + dim Sha[2].

The checks, none of which can be passed by construction:

- Over 22 families (q = 3 to 47, deg D = 2 to 8, 19,324 twists, 14,336 of analytic
  rank 0), |Sha| from BSD is a positive integer and a perfect square in every rank 0
  twist, from 1 up to 784 = 28². A wrong Tamagawa number shows up as a stray factor
  of 2: with c = 1 at nonsplit I₂, every twist where exactly one of the fibers at 0
  and 1 is nonsplit would come out with |Sha| twice a square.
- The descent never looks at the L-function, and it agrees with it everywhere:
  dim Sel₂ − rank − 2 is even (Sha[2] has square order), |Sha| is odd exactly when
  that difference is 0, and 2^(dim Sel₂ − rank − 2) divides |Sha|. Among rank 0 twists dim Sel₂
  is 2, 4 or 6 for 8,498, 5,802 and 36 of them; every higher rank twist has
  dim Sel₂ = rank + 2 or rank + 4.
- The conductor degree from the fibers equals the count in `funcfield.Curve` and
  deg L + 4, and deg Δ_min is a multiple of 12.
- The residue character equals the character of the norm, χ((−1)^d P(0)), for every
  monic irreducible of degree 2 to 4 tried, and `gf.factor` (distinct-degree, then
  Cantor-Zassenhaus) finds the number of irreducibles the necklace formula gives.

**What it says about k.** For the degree 4 twists the Tamagawa product is
2 · 2 · 4 · 4^ω (I₂, I₂, I₂* and ω fibers I₀*, one per irreducible factor of D),
H = q³ and the torsion is 4, so q⁴ L(1/q) = 4q²k² becomes

k² = 4^(ω−1) · |Sha|.

That is the constant 4 from the previous section: 2 · 2 · 4 · 4 / 4² with a single I₀*
fiber. In general v₂(k) = a + v₂|Sha| / 2 with a = v₂(τ / (4 · |tors|²)) / 2, and
since |Sha| is divisible by |Sha[2]| = 2^(dim Sel₂ − rank − 2), local data alone give
the floor k ≥ 2^(a + dim Sha[2]/2). It is exact unless Sha[2^∞] has an element of
order 4: for 88.2% of the rank 0 twists over F_7 at N = 8, 84.3% over F_5 at N = 12.
Odd k, which looked rare in the histogram above, are the twists with D irreducible
and |Sha| odd.

**A floor per twist.** The first attempt conditioned SO(N) on
det(I − A) ≥ 4^(1+a)·q^(−N/4), the literal floor k ≥ 2^a. It was worse than one
global cut (KS 0.123 against 0.040 over F_7). Splitting the twists by a shows why
the idea is right and the cut is not. Over F_5 at N = 12:

| a | even twists | central zeros | predicted | mean θ₁, data | mean θ₁, model |
|---|---|---|---|---|---|
| 0 | 1,280 | 5.5% | 8.0% | 0.200 | 0.198 |
| 1 | 2,072 | 13.6% | 15.7% | 0.219 | 0.213 |
| 2 | 892 | 18.4% | 29.7% | 0.248 | 0.240 |
| 3 | 89 | 39.3% | 51.3% | 0.278 | 0.288 |

The columns "predicted" and "model" are already the second version. Vanishing gets
more common and the first zero moves up as a grows, which no single cut can produce.
The truncated floors pushed both too far (predicted vanishing 15.7%, 29.7%, 51.3%,
76.5%). The second version treats the matrix value as the continuous quantity and
rounds √(det(I − A) / floor) to the nearest integer k, so a twist vanishes when
det(I − A) < floor/4 and the conditioning is on det(I − A) ≥ 4^a·q^(−N/4). That is
the discretization of Conrey, Keating, Rubinstein and Snaith
([arXiv:math/0012043](https://arxiv.org/abs/math/0012043)) with the arithmetic
factor read off the fibers instead of fitted. Nothing in it is tuned to the data.

| q | N | rank 0 even twists | Haar SO(N) | one floor, k ≥ 1 | Tamagawa floors | Tamagawa and Sel₂ | 5% critical | central zeros | predicted, one floor | predicted, own floors |
|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 8 | 660 | 0.179 | 0.040 | 0.047 | 0.054 | 0.053 | 15.5% | 21.0% | 19.8% |
| 5 | 8 | 135 | 0.205 | 0.117 | 0.074 | 0.125 | 0.117 | 20.1% | 28.5% | 24.9% |
| 3 | 12 | 114 | 0.278 | 0.113 | 0.077 | 0.129 | 0.127 | 14.3% | 31.6% | 27.6% |
| 5 | 12 | 3,783 | 0.157 | 0.044 | 0.035 | 0.028 | 0.022 | 12.7% | 15.7% | 17.1% |
| 3 | 16 | 1,063 | 0.196 | 0.052 | 0.053 | 0.044 | 0.042 | 13.2% | 21.6% | 21.7% |
| 29 | 4 | 313 | 0.227 | 0.096 | 0.118 | 0.110 | 0.077 | 14.2% | 19.7% | 14.5% |
| 47 | 4 | 887 | 0.183 | 0.115 | 0.106 | 0.127 | 0.046 | 12.4% | 15.6% | 11.6% |

"One floor" is the cut from the previous section. The per-twist floors win in four of
the five families at N ≥ 8, and the Selmer information helps exactly where there are
enough twists for it to show (3,783 over F_5, 1,063 over F_3). Over F_5 at N = 12 the
distance falls from 0.044 to 0.028; the critical value there is 0.022, so it still
does not pass. The predicted
share of central zeros is too high in most families with either kind of floor. At
N = 4 nothing changes much: none of the models pass, and the stall noted above is not
about the 2-adic factor.

## Rank 1: generators, Néron-Tate heights and Sha

For a twist of analytic rank 1 the regulator is the height of a generator, so BSD
only hands back |Sha| · Reg. `heights.py` finds the generator and computes its
height, and then |Sha| comes out on its own:

|Sha| = L*(E_D) · q^(χ−1) · |tors|² / (τ · ⟨P, P⟩),

with L*(E_D) = g(1/q) where L(E_D, T) = (1 − qT) g(T), and χ = deg Δ_min / 12. This
is the normalization of Ulmer ([arXiv:1806.01961](https://arxiv.org/abs/1806.01961),
section 2.1): the height pairing is the canonical height divided by log q, and the
log q from the derivative cancels against it.

**Heights.** Shioda's formula gives

⟨P, P⟩ = 2χ + 2(P·O) − Σ_v deg(v) · contr_v(P),

where (P·O) counts the poles of x (each double pole at a place of degree d adds d,
and at ∞ the pole is measured against t^(2χ)), and contr_v is ½ at the non-identity
component of an I₂ fiber, 1 at any non-identity component of I₀*, and 1 or 3/2 at
the near or far components of I₂*. The code doesn't look up components. It computes
the local Néron height through the duplication formula,

λ_v(P) = (λ_v(2P) − v(2y(P)) + v(Δ)/4) / 4,

which is exact here because every component group in the family is killed by 2, so
2P always lands on the identity component where λ_v(2P) = ½ max(0, −v(x(2P))) +
v(Δ)/12. Only x is needed: v(2y) = v(f(x))/2. Then contr_v = max(0, −v(x)) + v(Δ)/6
− 2λ_v. That the result always lands in Shioda's table is a test, not an assumption.

**Search.** Every point has its 2-descent image δ(P) = (x − e₁, x − e₂) mod squares
in the 2-Selmer group, which `bsd.py` already computes; `heights.selmer_classes`
turns the dimension into the actual classes (a GF(2) kernel). In a class (d₁, d₂),
x = λ² d₁ u² / w² with u, w monic, and a point with (P·O) ≤ B has deg w ≤ B and
deg(λ² d₁ u²) ≤ 2χ + 2B. The search runs over (λ, u, w), throws out almost every
candidate by checking that d₂(x − e₂) and d₁d₂(x − e₃) are not non-squares at 24
points of F_(q^m) (vectorized over all u at once), and confirms the survivors with an
exact square root in F_q[t].

**Proof that it is a generator.** The rank is at most the analytic rank (Tate), so
E_D(K) = Z·G ⊕ E[2], and a point P found in a class outside δ(E[2]) is mG + T with
m odd. If m ≥ 3 then some G + T′ in the same class has height ⟨P, P⟩/9 or less. Any
point with (Q·O) > B has height at least 2χ + 2(B + 1) − Σ deg(v) max contr_v, so
once ⟨P, P⟩/9 is below that, G + T′ would have shown up in the exhaustive search of
that class with a smaller height. The search stops at the first P of minimal height
in its class for which this holds.

Results:

| q | deg D | rank 1 twists | generator proven | ⟨P, P⟩ | \|Sha\| |
|---|---|---|---|---|---|
| 5, 7, 11, 13 | 1 | all | all | 1/2 | 1 |
| 5 | 2 | 8 | 8 | 3/2 to 8 | 1 |
| 3 | 3 | 5 | 5 | 5/2 to 17/2 | 1 |
| 3 | 4 | 16 | 13 with (P·O) ≤ 8 | 2 to 20 | 1 |
| 5 | 3 | 37 | 27 with (P·O) ≤ 7 | 1 to 33/2 | 1 |
| 7, 5 | 3, 4 | the 11 with dim Sel₂ = 5 | 11 | 2 to 9/2 | 4 |

- At deg D = 1 the surface is rational with fibers I₀* + 3 I₂. Its trivial lattice is
  D₄ ⊕ A₁³ of rank 7 and determinant 32, so the Mordell-Weil lattice has rank 1 and
  determinant |tors|²/32 = 1/2 (Oguiso and Shioda's table). Every rank 1 twist over
  F_5, F_7, F_11 and F_13 has a generator of height exactly 1/2, and L = 1 − qT gives
  |Sha| = 1, as it must for a rational surface. A factor of 2 in the height
  normalization would have made |Sha| = 2 here.
- |Sha| is a perfect square every time, and its 2-part matches the descent: 1 when
  dim Sel₂ = 3, and exactly 4 for all 11 rank 1 twists with dim Sel₂ = 5, which
  is the first nontrivial Sha this repo has seen from both sides.
- Per generator: the local contributions from duplication are in Shioda's table and
  are positive exactly when P reduces to the singular point; ⟨2P, 2P⟩ = 4⟨P, P⟩,
  ⟨4P, 4P⟩ = 16⟨P, P⟩, and translating by each 2-torsion point keeps the height;
  δ(P + T) = δ(P)δ(T) and δ(2P) = 1.
- On three twists over F_3 the filtered search returns exactly the points a brute
  force over every A of degree ≤ 2χ + 2 and every w of degree ≤ 1 finds.

The search gets expensive fast. Its cost is about q^(χ + 2B), and the generators get
big: BSD predicts |Sha| · ⟨P, P⟩ up to 57/2 over F_5 at deg D = 3, which would need
(P·O) around 14. Over F_7 at deg D = 2 the fourth twist ran for more than half an
hour at (P·O) ≤ 4 without a proof. That growth is the next section. (The table already
includes the generators found later with the conic search, up to (P·O) = 8.)

## Brauer-Siegel for the twists

![Brauer-Siegel ratios of the Legendre twists by degree over F_3, F_5 and F_7, their distribution at the largest degree, and the heights of the rank 1 generators found by search](img/brauer.png)

Hindry and Pacheco measure how big |Sha| · Reg is against the height H = q^χ:

BS(E) = log(|Sha| · Reg) / log H.

They show 0 ≤ liminf BS ≤ limsup BS = 1 as H grows, over all non-constant curves
(assuming Sha finite), and conjecture that the liminf is 0 along the quadratic twists
of one curve; Griffon ([arXiv:1706.07728](https://arxiv.org/abs/1706.07728)) proved
lim BS = 1 for the Legendre family E_d: y² = x(x + 1)(x + t^d). BSD gives |Sha| · Reg
from the L-function for every twist, whatever the rank:

|Sha| · Reg = L*(E_D) · q^(χ−1) · |tors|² / τ,

which is `brauer.ratio`. In rank 0 it is |Sha| from `bsd.arith`, and in rank 1 it is
|Sha| · ⟨P, P⟩ from the search above; the tests check both.

| q | deg D | χ | twists | mean BS | max BS | share of rank 0 with \|Sha\| = 1 |
|---|---|---|---|---|---|---|
| 3 | 5 | 3 | 93 | 0.549 | 1.300 | 0.600 |
| 3 | 7 | 4 | 823 | 0.599 | 1.381 | 0.401 |
| 3 | 9 | 5 | 7,385 | 0.626 | 1.424 | 0.298 |
| 5 | 4 | 3 | 345 | 0.447 | 1.017 | 0.452 |
| 5 | 6 | 4 | 8,677 | 0.514 | 1.223 | 0.271 |
| 7 | 4 | 3 | 1,573 | 0.435 | 0.992 | 0.352 |

- The minimum is 0 at every degree past the first: there are always rank 0 twists
  with |Sha| = 1, and then BS is exactly 0. Their share falls slowly (1.0, 0.60, 0.40,
  0.30 over F_3 at deg D = 3, 5, 7, 9), which is the direction the Hindry-Pacheco conjecture
  needs and says nothing yet about the limit.
- At deg D = 1, χ = 1 and the rank 1 twists have Reg = 1/2, so BS = −log 2 / log q is
  negative; the bound liminf ≥ 0 is asymptotic. Over F_7 at deg D = 3 one rank 1 twist
  has |Sha| · Reg = 3/4.
- The mean climbs slowly toward 1. Writing
  BS = 1 − 1/χ + (log L* + log 16 − log τ) / log H shows why: τ = 4^ω · 8 or 4^ω · 16
  grows with the number ω of prime factors of D, and the mean of log τ / log H is still
  0.87 over F_3 at deg D = 9 and 0.85 over F_5 at deg D = 6 (it was 1.75 and 1.27 at
  deg D = 3).
- The ratio is quantized at small heights (|Sha| is a square, the Tamagawa product a
  power of 2), which is the staircase in the middle panel.

## Rank 2 and 3: Mordell-Weil bases, regulators and Sha

![Shapes of the rank 2 Mordell-Weil lattices in the fundamental domain, and the regulators of every proven basis against log H](img/lattices.png)

In rank 2 and up, |Sha| · Reg from the L-function no longer splits by itself:
Reg = det⟨P_i, P_j⟩ needs a basis of E_D(K)/tors and the pairing between different
points. `mordellweil.py` adds both.

**Group law.** `heights.py` only kept x = A/w². The y-coordinate comes back as
y = C/w³ with C the exact square root of (A − e₁w²)(A − e₂w²)(A − e₃w²) in F_q[t],
and the chord rule x₃ = λ² − a₂ − x₁ − x₂ runs on polynomials. Each C is fixed up to
sign, so `add` returns P + Q or P − Q; nothing downstream cares, since the
determinant does not see the sign of ⟨P, Q⟩. The pairing is
⟨P, Q⟩ = (⟨P + Q⟩ − ⟨P⟩ − ⟨Q⟩)/2 with Shioda's height from before, so every entry of
the Gram matrix is an exact fraction.

**Search.** Heights don't change under translation by E[2], so it is enough to search
one Selmer class per coset of δ(E[2]): 3 classes in rank 2 instead of 12. All points
with (P·O) ≤ B are collected, sorted by height, and taken greedily whenever the Gram
determinant stays positive.

**Proof that they are a basis.** Let λ be a lower bound for the height of every
non-torsion point: the smallest height found, or the bound 2χ + 2(B + 1) − Σ max
contr_v for points outside the box, whichever is smaller. A point in a class of
δ(E[2]) is 2R + T with height 4⟨R⟩, so it is covered too. Two arguments close it.

- Successive minima. If the r-th chosen height is below the outside bound, every point
  up to that height was found, and the chosen points realize the successive minima.
  Minkowski's second theorem and Hadamard's inequality bound the index of the lattice
  they span by γ_r^(r/2): 2/√3 in rank 2 and √2 in rank 3, both below 2. So they are a
  basis. In rank 4 the bound is 2 and the D₄ lattice breaks it, which is why `basis`
  refuses rank 4.
- Index bound (Siksek's argument). If the chosen points span a sublattice of index n,
  the true regulator is Reg/n², and Hermite's constant gives λ^r ≤ γ_r^r Reg/n², so
  n² ≤ γ_r^r Reg / λ^r. If the classes δ(P_i) are independent modulo δ(E[2]), n is
  odd, and n² < 9 already forces n = 1. In rank 1 this is exactly the ⟨P⟩/9 rule of
  the previous section.

The index bound does almost all the work. With the minima rule alone, the four slowest
twists over F_13 needed (P·O) ≤ 2 and 54 s each; the index bound proves them at
(P·O) ≤ 1, and all 12 twists of that family take 1.7 s.

Once r independent points exist, the rank is at least r, and it is at most the
analytic rank by Tate. Equality means Sha is finite and BSD holds (Tate, Milne), so

|Sha| = L*(E_D) · q^(χ−1) · |tors|² / (τ · Reg)

is a theorem here, and it has to come out as a perfect square.

Every rank 2 and rank 3 Legendre twist in eight families, with the search capped at
(P·O) ≤ 3 by the box and pushed to (P·O) ≤ 7 by the conic search of the next section
for the twists that needed it:

| q | deg D | χ | rank 2 twists | proven | rank 3 twists | proven | Reg | \|Sha\| |
|---|---|---|---|---|---|---|---|---|
| 7 | 2 | 2 | 2 | 2 | 0 | | 3/2 to 7 | 1 |
| 7 | 3 | 2 | 16 | 16 | 1 | 1 | 3/4 to 6 | 1 |
| 11 | 2 | 2 | 6 | 6 | 0 | | 7/4 to 7 | 1 |
| 13 | 2 | 2 | 10 | 10 | 2 | 2 | 13/8 to 12 | 1 |
| 3 | 4 | 3 | 2 | 2 | 0 | | 17/2 to 28 | 1 |
| 3 | 5 | 3 | 8 | 8 | 0 | | 4 to 20 | 1 |
| 5 | 4 | 3 | 34 | 32 | 0 | | 3 to 96 | 1 |
| 3 | 6 | 4 | 19 | 17 | 1 | 1 | 47/4 to 239 | 1 |

- |Sha| = 1 for all 97 proven bases, an exact integer every time. In each of these
  twists dim Sel₂ = rank + 2, so the descent already said Sha[2] = 0, and the odd part
  is trivial too. A height normalization off by any factor, or a basis of index 3,
  would have shown up here as a non-square.
- 95 proofs come from the index bound and 2 from the successive minima. 70 bases sit
  at (P·O) ≤ 1, and the largest needed (P·O) = 7 (Reg 239 over F_3 at deg D = 6).
- After reduction every rank 2 lattice found by the box search lands in the fundamental domain |x| ≤ 1/2,
  |τ| ≥ 1, as the left panel shows. Six are hexagonal (τ = e^(iπ/3), a scaled A₂) and
  two are square.
- The rank 3 lattice over F_7 at D = t³ + 2t² + 2t + 1 has Gram matrix
  [[1, 0, 1/2], [0, 1, 0], [1/2, 0, 1]], a scaled A₂ next to a line, with Reg = 3/4.
  The two over F_13 have Reg = 13/8, and the one over F_3 at deg D = 6 has Reg = 66.
- Regulators grow with H = q^χ, from about 1 on the K3 surfaces (χ = 2) to 71 at
  χ = 4, which is the Brauer-Siegel growth of the previous section, now with Sha and
  Reg separated.
- Not proven: 2 twists over F_5 at deg D = 4 and 2 over F_3 at deg D = 6, still
  open at (P·O) ≤ 7. One of them has |Sha| · Reg = 191 and a first point of height 6,
  and no independent second point turns up by (P·O) = 7.

The tests check the group law against the chord rule on the reduction to good fibers
E_(t₀)(F_q), the parallelogram law ⟨P + Q⟩ + ⟨P − Q⟩ = 2⟨P⟩ + 2⟨Q⟩, that adding a
2-torsion point matches `Model.translate`, that the pairing ignores torsion, that
Reg · |Sha| equals `brauer.ratio`, and that `solve` gives back the rank 1 generators
of `heights.py`.

## Searching on a conic instead of a box

![Candidates and measured time per twist for the box search and the conic search, against the bound on (P·O), for D = t⁴ + 2t³ + t² + t + 2 over F_3](img/search.png)

A point in the Selmer class (d₁, d₂) has x − e₁ = d₁U₁²/w², x − e₂ = d₂U₂²/w² and
x − e₃ = d₁d₂U₃²/w² with U₁, U₂, U₃, w in F_q[t]. Subtracting the first two gives a
conic,

d₁U₁² − d₂U₂² − (e₂ − e₁)w² = 0,

and the first and third give a second one. The box search of the last two sections
enumerates U₁ and w separately, about q^(χ+B) · q^B candidates, and uses both
equations as filters. `conic.py` uses the first equation to generate candidates
instead: a conic with a rational point is a P¹, so its points come from pairs (s, r)
through three binary quadratic forms, and only the second equation is left to test.
A class in the 2-Selmer group gives a conic that is soluble at every place, so by
Hasse-Minkowski over F_q(t) it has a point.

**Finding the point.** Lagrange's descent, the method van Hoeij and Cremona use over
F(t) ([Solving conics over function fields](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.560.pdf),
JTNB 18, 2006). For ax² + by² = z² with deg a ≥ deg b ≥ 0, take r with r² ≡ b mod a
(Tonelli-Shanks in F_q[t]/P for each prime P of a, then CRT) and a′ = (r² − b)/a,
which has smaller degree. A solution (X, Y, Z) of a′X² + bY² = Z² gives
(a′X, Z + rY, rZ + bY) for the original, because a·a′ = r² − b is a norm from
F_q(t)(√b). Degrees fall at every step, and the bottom is a conic over F_q. The point
found this way can be large, so `reduce_point` walks to smaller points on its own
parametrization while 2 deg U_i + deg c_i drops, a crude form of the reduction in
Cremona and Rusin ([Efficient solution of rational conics](https://www.ams.org/journals/mcom/2003-72-243/S0025-5718-02-01480-1),
Math. Comp. 72, 2003).

**Parametrizing.** The line through P₀ in direction d meets the conic again at
Q(d)P₀ − 2B(P₀, d)d. With d = (s, r) in a coordinate plane that misses P₀ this is
Φ(s, r), three quadratic forms with coefficients in F_q[t]. Every primitive solution
is Φ(s, r)/κ for a primitive pair (s, r), where κ is the gcd of the three values.

**Making it exhaustive.** The generator proofs need every point with (P·O) ≤ B, so the
enumeration of (s, r) needs a degree bound that is a theorem, and κ is what makes that
delicate: it can be large, but only on special residue classes. Two local
computations handle it.

- κ can only pick up a prime P that divides the resultants of the forms. For each such
  P, a tree over residues of (s : r) mod P, P², ... finds the discs of P¹(O_P) on
  which v_P(κ) is constant. It branches only at common zeros of the reduced forms,
  and the forms have none in P¹, so it stops. A disc is a linear congruence on
  (s, r); one disc per bad prime (or none) is a rank 2 lattice, built by CRT and put
  in weak Popov form, so deg(a·b₁ + b·b₂) = max(deg a + deg b₁, deg b + deg b₂) and
  the enumeration knows the degree of every vector it writes down.
- At ∞ the same tree, in u = 1/t, on the forms weighted by the degree caps β_i of
  (U₁, U₂, w), gives ρ = max over P¹(O_∞) of min_i (v_∞(Φ_i) + β_i). Then
  max_i (deg Φ_i(s, r) − β_i) ≥ 2 max(deg s, deg r) − ρ for every pair.

A point of the box whose κ has degree k satisfies deg Φ_i(s, r) ≤ β_i + k, so
max(deg s, deg r) ≤ (k + ρ)/2 in the lattice of its own disc class. Enumerating every
class to its own bound misses nothing. As before, the remaining quadric is tested
first at 24 points of F_(q^m) (κ only multiplies the test value by a square),
vectorized over blocks of pairs, and the survivors get an exact square root.

Conic points of degree n come from pairs of degree about n/2, so the number of
candidates grows by q per step of B where the box grows by q². On
D = t⁴ + 2t³ + t² + t + 2 over F_3 (χ = 3, four non-torsion classes):

| B | box candidates | conic candidates | box time | conic time |
|---|---|---|---|---|
| 2 | 6,994 | 3,115 | 0.016 s | 0.047 s |
| 4 | 587,818 | 28,102 | 1.3 s | 0.30 s |
| 5 | 5,306,392 | 88,694 | 11.8 s | 0.97 s |
| 8 | 3.9 · 10⁹ | 2,276,736 | | 24 s |
| 9 | 3.5 · 10¹⁰ | 7,184,499 | | 77 s |

The generator of this twist has height 20 and (P·O) = 8, so the box would have needed
about 8,600 s at the measured factor of 9 per step. Each conic candidate costs a few
times more than a box candidate, so `heights.points` keeps the box whenever it has at
most four times as many candidates. Below (P·O) = 3 nothing changes.

What it bought, with the bound pushed from (P·O) ≤ 3 or 4 to 7 or 8 (one core per
twist):

| family | proven before | proven now | largest (P·O) used |
|---|---|---|---|
| rank 1, F_3, deg D = 4 | 11 of 16 | 13 of 16 | 8 |
| rank 1, F_5, deg D = 3 | 23 of 37 | 27 of 37 | 7 |
| rank 2, F_5, deg D = 4 | 28 of 34 | 32 of 34 | 4 |
| rank 2 and 3, F_3, deg D = 6 | 13 of 20 | 18 of 20 | 7 |

Every new generator and basis gives |Sha| = 1. The three rank 1 twists left over F_3
at deg D = 4 have |Sha| · Reg = 28, 28 and 32 with dim Sel₂ = 3, so |Sha| is an odd
square, and heights lie in ½Z, which leaves |Sha| = 1 and generators of height 28 or
32, at (P·O) ≥ 11. At a factor of 3 per step from 77 s at B = 9 that is close to two
hours per twist at B = 13. The natural next step is a second descent on the quartic
y² = g(s, r) that the conic leaves behind.

The tests check that the conic search returns exactly the points of the box search in
every Selmer class of 12 twists, and exactly the brute-force point set on two twists
over F_3; that the discs give the exact valuation of κ for every pair of degree ≤ 2
on random conics; that the bound at ∞ holds for every such pair and is attained; and
that the descent's solutions satisfy their equations.

## 2-Selmer groups and the odd part of Sha

![2-Selmer ranks of the Legendre twists against random residue symbols and the Heath-Brown, Swinnerton-Dyer and Kane equilibrium, and the share of twists with 3 or 5 dividing |Sha| against BKLPR](img/selmer.png)

The descent gives dim Sel₂ for every twist, so the distribution of
s = dim Sel₂ − 2 over a family can be compared with models. For curves with full
2-torsion the classical answer is Heath-Brown's, first for the congruent number
curves. Swinnerton-Dyer explained it as a Markov chain and Kane extended it to every
curve with full 2-torsion: each new prime factor of D moves s up by one with
probability 2^(−s) and down otherwise, and on each parity class the chain settles at

P(s = n) = 2 · ∏_{j≥0} (1 + 2^(−j))^(−1) · 2^n / ∏_{j=1}^n (2^j − 1),

which gives P(s = 0 | s even) = 0.4194 and E[2^s] = 3. Poonen-Rains is the same law
without the parity split (`selmer.poonen_rains`, with mean |Sel_p| = p + 1).

Over F_q(t) every input to the descent other than q itself is a quadratic residue
symbol: the symbols (P_i/P_j) between the prime factors of D, and the classes of
P_i at t and at t − 1. `selmer.symbolic_rank` rebuilds the Selmer matrix from those
bits alone and agrees with the full descent on every twist of five families (q = 3
to 13). That gives a model with no arithmetic left in it: keep the degrees of the
factors of D, draw the symbols at random subject to reciprocity,
(P/Q)(Q/P) = (−1)^((q−1)/2 · deg P · deg Q), and recompute the rank. For a fixed
deg D the symbols of the actual twists equidistribute as q grows, the regime of
Park and Wang's large q results on Selmer averages
([arXiv:2102.00549](https://arxiv.org/abs/2102.00549)). The left panel is
deg D = 2, and the total variation distance between the twists and the symbol model
falls with q:

| q | twists | TV to the symbol model | TV between two model samples of that size |
|---|---|---|---|
| 7 | 31 | 0.161 | |
| 13 | 133 | 0.063 | 0.053 |
| 23 | 463 | 0.044 | |
| 31 | 871 | 0.029 | |
| 47 | 2,071 | 0.022 | 0.015 |

At deg D = 3 the distance goes from 0.087 (q = 5) to 0.021 (q = 23, 10,691 twists),
still above the noise there: the twists average E[2^s] = 2.12 against 2.21 for the
model. The model itself flows to the Kane equilibrium as the number of prime factors
grows (middle panel: P(s = 1 | s odd) climbs from 0.74 at ω = 2 to 0.82 at ω = 14,
against 0.838, and E[2^s] reaches 3.07). Real families with deg D ≤ 4 have at most
four factors, so they sit far from the equilibrium: P(s = 0 | s even) is about 0.47
at deg D = 2 for every q above 29.

For odd p, |Sha| has the same p-part as q^N L(1/q). The Tamagawa numbers here are 2
and 4, the torsion is (Z/2)² and H is a power of q, so BSD leaves nothing else, and
`test_odd_part_of_sha_is_the_odd_part_of_q_n_l` checks it against `bsd.arith` for
every rank 0 twist over F_5 at deg D = 4. The BKLPR model (Bhargava, Kane, Lenstra,
Poonen and Rains, [arXiv:1304.3971](https://arxiv.org/abs/1304.3971)) takes
Sha[p^∞] to be the cokernel of a random alternating matrix over Z_p, which for rank 0
gives P(p ∤ |Sha|) = ∏_{j≥1} (1 − p^(1−2j)), so 0.6390 for p = 3 and 0.7933 for
p = 5, and P(|Sha[p^∞]| = p²) = p/(p² − 1) times that, Delaunay's |G|/|Sp(G)|
weight. `bklpr.py` checks both against 24 × 24 alternating matrices over Z/3⁶
(determinant valuations by Gaussian elimination with minimal valuation pivots), and
checks the limit against MacWilliams' count of alternating matrices of each rank.
For a function field the matching random matrix is Frobenius itself, acting
orthogonally on a Z_p-lattice in H², so the large q model is Haar measure on
SO(N, Z_p) with v_p det(I − g) in place of v_p |Sha|. The sampler multiplies random
reflections over Z/p^K and is tested against exact enumeration of SO(2, Z/9) and
SO(3, Z/3). At N = 4 it already gives 0.644 for p = 3, next to BKLPR's 0.639.

The twists are far from both at the sizes reachable here. Share of rank 0 even
twists with p ∤ |Sha| at N = 4:

| q | twists | p = 3 | p = 5 | p = 7 |
|---|---|---|---|---|
| 11 | 35 | 0.857 | 0.971 | 1 |
| 17 | 96 | 0.802 | 0.958 | 0.990 |
| 23 | 188 | 0.798 | 0.926 | 0.979 |
| 31 | 368 | 0.774 | 0.938 | 0.967 |
| 47 | 887 | 0.744 | 0.900 | 0.959 |
| BKLPR | | 0.639 | 0.793 | 0.855 |

Over F_7 at N = 8 (660 twists) the shares are 0.811 and 0.939 for p = 3 and 5. The
direction is right and the movement is slow. |Sha| is bounded in terms of the height
of the twist, so at small q there is little room for a factor of 9 or 25.

---

[All write-ups](README.md) · Next: [Moments over F_q(t)](function-field-moments.md)
