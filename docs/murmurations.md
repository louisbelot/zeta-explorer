# Murmurations

## Murmurations of level 1 eigenforms

Average λ_f(p) = a_f(p)/p^((k−1)/2) over every Hecke eigenform of level 1 and
weight k in a window around K, and look at it as a function of y = p/N, where
N = (e^ψ(K/2)/2π)² ≈ ((K − 1)/4π)² is the analytic conductor. The average is of
size 1/√N and its sign is the root number (−1)^(k/2), so ε·√N times it has a limit
shape. Bober, Booker, Lee and Lowry-Duda (arXiv:2310.07746) proved under GRH that
the shape is a measure,

ν = (1/ζ(2)) Σ_(a, q coprime) μ(q)² / (φ(q)² σ(q)) · (q/a)³ · δ at y = (q/a)²,

or, after Poisson summation, ½ Σ_t c(t) cos(2πt/√y) dy with c(0) = 1 and
c(t) = A·Π_(p | t) p(p − 1)/(p² − p − 1), A the Artin constant. It has an atom at
every y = (q/a)² with q squarefree, the biggest being 6/π² at y = 1, and it is never
negative: unlike Zubrilina's weight 2 murmurations, these don't oscillate in sign.

The data side never computes an eigenform. The Eichler-Selberg trace formula gives
the sum of λ_f(p) over a whole weight at once,

Σ_f λ_f(p) = −Σ_(t² < 4p) H(4p − t²) sin((k − 1)φ_t)/√(4p − t²) − p^(−(k−1)/2),
cos φ_t = t/(2√p),

with Hurwitz class numbers H(n) from `hurwitz.table` (theta series and the
Kronecker-Hurwitz relation, described under the level aspect below). The sum over weights k = k₀, k₀ + 4, ... in one class collapses
too: Σ_j sin((k₀ − 1 + 4j)φ) = sin((k₀ − 1 + 2(J − 1))φ)·sin(2Jφ)/sin(2φ), a
Dirichlet kernel, so the whole window costs one pass over the (p, t) pairs. One
class of weights from 3700 to 4300 over the 18,187 primes up to 2N (21 million
(p, t) pairs) takes 1.9 s.
The window sum matches `hecke.trace` divided out in exact arithmetic to 1e−12, and
the eigenvalues of weight 36 to 1e−12; p = 2 has t = ±2 on the flat angle φ = π/4,
which is handled by l'Hôpital and tested.

The measure is checked two ways. Its Dirichlet side converges in the squarefree
cutoff Q like 1/Q once the missing q are put back as their mean density
μ(q)²/(2ζ(2)φ(q)σ(q)); ν([0.5, 1.5]) is 0.69211418 at Q = 1000 and 3000. Its Fourier
side, with Fejér weights and the y-integrals done in closed form with Ci, agrees to
2.3e−5 at T = 6000 and the gap falls like 1/T. Near y = 0 the measure has density ½
(0.4991 on [0.0005, 0.001]); above y = 1 it thins out because a small q has no atom
past y = q², and on [2.5, 3.5] the density is 0.06.

At finite K the atoms are smeared: each weight in the window has its own conductor,
so p/N for one k is p/N_k·(N_k/N). Averaging ν over the window's conductors, each
weight counted dim S_k times and scaled by √(N/N_k), gives a finite-window prediction
with no free parameter. Against it, with bins of width 0.1 on [0.2, 2], the largest
error is 0.09 for weights 900 to 1100 and 0.03 (k ≡ 0 mod 4) and 0.05 (k ≡ 2 mod 4)
for weights 3700 to 4300, on a curve that ranges from 0.02 to 3.05.

![Murmurations of level 1 eigenforms](img/murmur.png)

Left: both weight classes, signs corrected by the root number, on top of the
finite-window prediction. Right: the cumulative measure from y₀ = 0.1. Narrowing the
window relative to K (H/K from 6% to 3.75%) sharpens the step at y = 1 toward the
limit's jump of 6/π².

```python
import numpy as np
from zeta_explorer.murmur import murmuration, nu, nu_fourier, predicted

e = np.array([0.8, 1.2])
murmuration(4000, 300, 0, e)   # 1.5485, weights 3700 to 4300 with k ≡ 0 mod 4
murmuration(4000, 300, 1, e)   # 1.5480, k ≡ 2 mod 4, same sign after ε
predicted(4000, 300, 0, e)     # 1.5545
nu(0.8, 1.2) / 0.4             # 1.5447, the limit
nu(0.5, 1.5), nu_fourier(0.5, 1.5, 6000)   # 0.692114, 0.692091
```

## Harmonic weights and the Petersson formula

The same murmuration with each eigenform weighted by ω_f = Γ(k − 1)/((4π)^(k−1)‖f‖²)
looks different. Petersson's formula gives the weighted sum over a whole weight,

Σ_f ω_f λ_f(m) λ_f(n) = δ_(m,n) + 2π i^(−k) Σ_(c ≥ 1) S(m, n; c)/c · J_(k−1)(4π√(mn)/c),

and with m = 1 and the root number ε_f = i^k the sign cancels: Σ_f ω_f ε_f λ_f(p) is
2π Σ_c S(1, p; c)/c · J_(k−1)(4π√p/c), with no eigenform and no class number in sight.
Only a handful of c matter. J_ν(x) is exponentially small for x < ν, and the Debye
bound J_ν(ν sech α) ≤ e^(ν(tanh α − α)) says exactly which c can be dropped; for
y = p/N ≤ 40 and weights 3900 to 4100 that leaves c ≤ 6. The whole window of orders comes out of one Miller
backward recurrence per prime, started above max(x, ν) + 12·x^(1/3) + 40, rescaled
when it passes 10²⁵⁰ and normalized by J₀ + 2ΣJ₂ₙ = 1, so there is no scipy. It
matches mpmath to 1e−15. As checks on the whole pipeline, the n = 1 sum for weight 12
is ω_Δ = 2.84028737516750, which is Γ(11)/((4π)¹¹‖Δ‖²) from the Petersson norm of Δ to
1e−13, and for weights 24, 30, 36 and 46 the sums at the first 30 primes match the
eigenforms of `hecke.py` weighted by 2π²/((k − 1)L(1, sym² f)) to 1e−12.

The limit is easy to see from the formula. Averaged over primes, the Kloosterman sum
S(1, p; c) becomes μ(c)²/φ(c), and as a function of x the Bessel function J_ℓ(x) has
total mass 1 centered at x = ℓ (its Laplace transform gives ∫ J_ℓ = 1 and Abel mean ℓ).
So each pair (c, k) leaves an atom at p = (c(k − 1)/4π)² of mass c(k − 1)μ(c)²/(4πφ(c)),
and in y = p/N the limit is

ν_h = Σ_(c squarefree) (c/φ(c)) · δ at y = c².

Below y = 1 there is nothing: for p < N the average is exponentially small (exactly 0
after the Debye cut on [0.3, 0.7] at K = 4000, and 1.5e−10 on [0.6, 0.7] at K = 1000).
The atoms sit at 1, 4, 9, 25, 36, ... with masses 1, 2, 3/2, 5/4, 3, and there is no
atom at 16 because 4 is not squarefree. Compared with the natural weights, this is the
a = 1 part of Bober, Booker, Lee and Lowry-Duda's measure, whose atoms sit at (q/a)².
The other atoms come from the normalization: 1/ω_f is proportional to L(1, sym² f) =
ζ(2) Σ λ_f(n²)/n, and the n-th term, run through Petersson again, moves an atom from q²
to (q/n)². This can be done exactly. Averaged over p, S(n², p; c) is
μ(c)c_c(n²)/φ(c) with c_c the Ramanujan sum, so the pair (c, n) = (qd, ad) leaves mass
c·μ(c)·c_c(n²)/(φ(c)n³) at y = (q/a)², and for squarefree c that is c·μ(g)/(φ(c/g)n³)
with g = gcd(c, n). Summed over d, `natural_atom` reproduces the masses of the previous
section to 1e−6 (d ≤ 20,000): Σ μ(d)/d² = 6/π² at y = 1, 0.1282346 at 9/4, 0.0218854
at 36/25. The atom at y = 1 has mass 1 with harmonic weights and 6/π² with natural ones.

The mean density of ν_h is 1/(2√y), because Σ_(c ≤ X) μ(c)² c/φ(c) ~ X (the Euler
factor (1 + p^(−s)·p/(p − 1))(1 − p^(−s)) is 1 at s = 1); the ratio is 1.0033 at
X = 1000 and 1.0008 at X = 10⁴. In Kuan and Lesesvre's normalization (p/K² ∈ [A, B],
Gaussian weight e^(−(k−K)²/M²), arXiv:2507.11418v1) that mean is the constant
1/(√A + √B) of their Theorem 1. On a fixed interval the data follows the atoms instead.
With K = 4000 and M = 100, K times the ratio of their Theorem 1:

| [A, B] | y = p/N | data | atoms ν_h | 1/(√A + √B) |
|---|---|---|---|---|
| [0.002, 0.005] | [0.32, 0.79] | 0.00000 | 0.00000 | 8.663 |
| [0.003, 0.009] | [0.47, 1.42] | 13.187 | 13.260 | 6.683 |
| [0.005, 0.01] | [0.79, 1.58] | 15.823 | 15.912 | 5.858 |
| [0.01, 0.03] | [1.58, 4.74] | 7.938 | 7.956 | 3.660 |
| [0.02, 0.2] | [3.16, 31.6] | 2.069 | 2.100 | 1.699 |
| [0.05, 0.25] | [7.90, 39.5] | 2.269 | 2.282 | 1.382 |

At finite K each weight puts its atom at its own (c(k − 1)/4π)², so the window smears
every atom over (1 ± H/K)²·c². That finite-window prediction has no free parameter.
Against it, with bins of 0.1 on [0.2, 2] and weights 3700 to 4300, the largest error is
0.050 for k ≡ 0 mod 4, 0.029 for k ≡ 2 mod 4 and 0.029 for all even k together, on a
curve that peaks at 3.35. The cumulative data for weights 3900 to 4100 is 3.006 at
y = 5, 4.507 at 11, 5.672 at 30 and 8.691 at 40, against the staircase 3, 4.5, 5.75 and
8.75.

![Murmurations with harmonic weights](img/harmonic.png)

Left: harmonic weights against the atoms, with the natural-weight curve from the
previous section for contrast. Right: the cumulative measure from y = 0 for two
windows, the staircase ν_h and its mean √y.

```python
import numpy as np
from zeta_explorer.harmonic import gaussian, murmuration, nu, predicted, sharp

w = sharp(4000, 300)                       # even weights 3700 to 4300
murmuration(4000, w, np.array([0.8, 1.2]))  # 2.4942, from Petersson in 0.04 s
predicted(4000, w, np.array([0.8, 1.2]))    # 2.5000
murmuration(4000, w, [0.3, 0.7])            # 0.0
nu(0.5, 1.5), nu(0, 40)                     # 1.0, 8.75
```

## Murmurations in the level aspect

The two previous sections fix the level at 1 and let the weight grow. The original
murmurations (He, Lee, Oliver and Pozdnyakov) were the other way around: elliptic curves,
so weight 2, with the conductor growing. Zubrilina proved that case for newforms of
squarefree level (arXiv:2310.07681, Inventiones 2025): averaged over squarefree N in
[X, X + Y], the sum of ε_f √p λ_f(p) over newforms divided by their number tends to

M_k(y) = α(−1)^(k/2−1)/(k − 1) · Σ_(1 ≤ r ≤ 2√y) ν(r) √(4y − r²) U_(k−2)(r/2√y) + β√y/(k − 1) − γ·[k = 2]·y

with y = p/N, U the Chebyshev polynomial of the second kind and α, β, γ, ν(r) Euler
products (α = 3.965410792525, β = 7.862553897997, γ = 17.034754466241 from primes below
10⁷). The density has a kink wherever y = r²/4, so at 1/4, 1 and 9/4 in the figure.

Testing this needs Σ_f ε_f a_f(p) at many levels without computing a single newform.
`newforms.py` gets it from the trace of T_p W_N. For N squarefree and (n, N) = 1,
Popa's formula (arXiv:1706.02691, Theorem 4 with ℓ = N) is

Tr(T_n W_N) = −N^(−(k−2)/2)/2 · Σ_(t ≡ 0 mod N, t² < 4Nn) p_(k−2)(t, Nn) h(4Nn − t²) + [k = 2]·σ(n)

where p_w is the Gegenbauer polynomial (Σ p_w(t, n)x^w = 1/(1 − tx + nx²)), h(D) = H(D)
for odd N and H(D) − H(D/4) for even N, and H is the Hurwitz class number. The
hyperbolic terms vanish because each prime of N divides exactly one of a, d in ad = nN.
On old forms W_N swaps f(z) and f(qz) for some q | N, so its trace there is 0 and the
formula is already a sum over newforms. With ε_f = i^k η_f (η_f the W_N eigenvalue),
Σ_f ε_f a_f(p) = (−1)^(k/2) Tr(T_p W_N). Writing t = rN, the r = 0 term is H(4pN)/2
and the r ≥ 1 terms only switch on once p > r²N/4, which is where the kinks come from.

At prime level `newforms.trace` also gives the plain Hecke traces, with the Γ₀(N) class
number H_N(D) = (1 + (−D/N))(H(D) − H(D/N²)) + (N + 1)H(D/N²) in Eichler-Selberg. That
is the number of projective roots mod N of each binary quadratic form, summed with
weights 1/2 and 1/3 at the extra automorphisms, and a brute-force count over reduced
forms agrees for N = 3, 5, 7. The checks against things computed some other way:

- level 11 is 11a: Tr T_p equals p + 1 − #E(F_p) for every p < 60 and Tr W₁₁ = −1;
- level 37 splits into 37a and 37b, with a_p from point counts and W signs +1 and −1
  (37a has rank 1, so ε = −η = −1);
- Tr(T_p W_N) at levels 14, 15 and 26 is minus the sum of a_p over 14a, 15a and 26a + 26b
  (all rank 0);
- Tr T₁ equals the closed-form dimension for every prime N ≤ 43 and N = 101 at weights 2
  to 24, and the new dimensions at 6, 10, 21, 30, 35, 39 and 42 are 0, 0, 1, 1, 3, 3, 1.

`eigensystems` then splits the space into eigenforms using traces only. With m₁ .. m_d
coprime to N, G = (Tr T_(m_i) T_(m_j)) is A Aᵀ for A = (a_f(m_i)), and G⁻¹ times the
same matrix with a T_q inserted is A⁻ᵀ diag(a_f(q)) Aᵀ. Its eigenvectors give A up to
scaling, a_f(1) = 1 fixes the scaling, and after that every a_f(n) and every η_f comes
from a d × d solve. The results satisfy a(6) = a(2)a(3) and a(4) = a(2)² − 2^(k−1) to
1e−8 at five levels.

With harmonic weights the sum has a closed form, like at level 1. Petersson's formula for
the pair of cusps ∞ and 0 has no diagonal term and Kloosterman sums of modulus c√N with
(c, N) = 1:

Σ_f ω_f ε_f λ_f(n) = 2π N^(−1/2) Σ_((c, N) = 1) S(1, nN̄; c)/c · J_(k−1)(4π√(n/N)/c).

The sign is the one thing a derivation could get wrong, so `tests/test_atkin.py` checks
it on eigenforms. The weights ω_f are solved from the plain Petersson formula (c ≡ 0 mod
N) at the first d integers, and the twisted sum at nine primes then matches
Σ ω_f (−1)^(k/2) η_f λ_f(p) to 1e−9 at weight 6 (limited by the cutoff) and 1e−14 at
weights 8 and 10, including the 8-dimensional space at level 11, weight 10. Over prime
N the residue N̄ is uniform on the units mod c, the average of S(1, a; c) over units is
μ(c)²/φ(c), and the limit is smooth:

M_k^h(y) = 2π√y · Σ_(c squarefree) J_(k−1)(4π√y/c)/(cφ(c)).

At level 1 the weight runs through the Bessel order and every (c, k) leaves an atom; here
the order is fixed and the argument moves, so there are no atoms at all. Only weights
with no level 1 cusp forms (4 to 10 and 14) are used, so that at prime level every form
is new. The c sum is cut where the Weil bound |S| ≤ d(c)√c with d(c) ≤ 4c^(1/3) (true
below 10⁶) and J_ν(x) ≤ (x/2)^ν/ν! put the tail under 1e−6: c ≤ 281 at weight 6, 53 at
weight 8. At weight 4 the same bound asks for c in the tens of thousands, so weight 4
is left out of the harmonic runs.

Results with bins of 0.05 on [0, 2.5] (natural weights: 246 squarefree levels in
[1000, 1400] and 245 in [2000, 2400], and the primes in [1000, 1400] and [2000, 2600];
harmonic weights: the 135 primes in [1000, 2000]). "Fit" is the least-squares multiple
of the density that best matches the data.

| weights | levels | max error | rms error | fit |
|---|---|---|---|---|
| natural, k = 2 | squarefree | 0.195 | 0.052 | 0.994 |
| natural, k = 2 | squarefree in [2000, 2400] | 0.079 | 0.027 | 0.998 |
| natural, k = 2 | primes, against M₂ | 1.031 | 0.364 | 0.819 |
| natural, k = 2 | primes, against M₂ᵖ | 0.420 | 0.128 | 0.974 |
| natural, k = 2 | primes in [2000, 2600], against M₂ᵖ | 0.165 | 0.056 | 0.986 |
| natural, k = 4 | primes in [2000, 2600], against M₄ᵖ | 0.069 | 0.030 | 1.004 |
| natural, k = 6 | primes in [2000, 2600], against M₆ᵖ | 0.044 | 0.015 | 0.998 |
| natural, k = 6 | squarefree | 0.028 | 0.011 | 1.001 |
| harmonic, k = 6 | primes | 0.061 | 0.017 | 1.002 |
| harmonic, k = 8 | primes | 0.022 | 0.005 | 1.000 |
| harmonic, k = 10 | primes | 0.004 | 0.001 | 1.000 |

The rows against M₂ at prime levels are not noise. α, β and γ come from averaging class
numbers over squarefree N, and at a small prime q a squarefree level is divisible by q a
fixed fraction of the time while a prime level never is. Restricted to primes the data
keeps the shape of M₂ but sits 18% low, so prime levels need their own Euler products.
The harmonic density has no such issue because it was derived for primes in the first
place.

### The density over prime levels

Every term of Popa's formula is a class number H(D) with D = N(4p − r²N), and H(D) is
√D/π times a product of local factors. If −D = d₀f² with d₀ fundamental, χ = (d₀/·) and
q^e the power of q in f, then H(D) = h_w(d₀)·Σ_(g | f) g·Π_(ℓ | g)(1 − χ(ℓ)/ℓ), and the
local factor is

λ_q(D) = (1 + (q − χ(q))(q^e − 1)/(q − 1)) / (q^e (1 − χ(q)/q)),

which depends only on the class of D in Q_q. For N and p prime, D = N²(4u − r²) with
u = p/N, and by Dirichlet u is uniformly distributed on the units of Z_q for every q.
So the average of λ_q is a finite computation:

- q | r: 4u − r² is a unit and −(4u − r²) is a square half the time, so the average is
  (1/(1 − 1/q) + 1/(1 + 1/q))/2 = q²/(q² − 1);
- q ∤ r: 4u − r² = r²(u' − 1) with u' uniform, u' − 1 has valuation j ≥ 1 with
  probability q^(−j), and at valuation 0 it misses exactly one class, −1 mod q, which is
  a class where −(u' − 1) is a square. Summing the geometric series gives
  q²/(q² − 1)·(1 − 1/(q(q − 1))).

q = 2 needs the classes mod 8 and comes out the same way (2/3 for odd r, 4/3 for even
r). The product over q is ζ(2) times Artin's constant A = Π(1 − 1/(q(q − 1))) times the
correction at primes dividing r. With dim S_k^new(N) ~ (k − 1)N/12, the prime-level
density has the same form as M_k with

α = 2πA = 2.349634, β = 2π, γ = 12, ν(r) = Π_(q | r) q(q − 1)/(q² − q − 1).

Artin's constant shows up because 4p − r²N can never be ≡ −r²N mod q: that one missing
residue is where the quadratic character would have been +1, so L(1, χ) is pulled down a
little at every prime that does not divide r. Running the same bookkeeping over
squarefree N (q | N with probability 1/(q + 1), dimension φ(N)/N instead of 1) gives
back Zubrilina's α, β and ν(r) exactly, which is a good sign the method is right. The
tests check the local averages against brute force over the units mod q^a (q = 2 to 7)
and the global averages of πH(D)/√D over 12,000 to 27,000 prime pairs against
ζ(2)·A·ν(r) (within 0.4% for r = 0 to 3).

![Prime levels against both densities](img/prime_level.png)

The dashed curve is Zubrilina's M_k, the solid one the prime-level density. The fit
goes from 0.83 to 0.986 at weight 2 and from 0.78 to 1.004 at weight 4.

### Class numbers in O(M log M)

Levels near 2500 need H(D) for D up to 10N² ≈ 6·10⁷. Counting reduced forms costs
M^(3/2) (one strided slice per (a, b), which is ~πM^(3/2)/18 additions in total), and
`hurwitz.table` replaces it with theta series. With θ = Σ q^(n²) and ∇ = Σ q^(n(n+1)/2),
Gauss's three squares theorem in generating function form gives

- Σ H(8k + 3)q^k = ∇³/3 (all three squares odd),
- Σ H(16k + 4)q^k = ∇(q²)θ²/2 and Σ H(16k + 8)q^k = ∇(q²)²θ (one or two odd squares),

each one FFT product. Every D ≡ 0 mod 4 reduces to these by D = 4^e D₀ and the local
factor above: H(4^e D₀) = H(D₀)(1 + (2 − χ(2))(2^e − 1)). That leaves D ≡ 7 mod 8, which
no sum of three squares can see (r₃ vanishes there). For those the table uses Eichler's
relation for odd n,

Σ_s H(n − s²) = σ(n)/3 − λ(n)/2,  λ(n) = Σ_(d | n) min(d, n/d)

(Mertens, "Eichler-Selberg type identities for mixed mock modular forms", states it with
λ₁ = λ/2). At n = 8k + 7 an odd s gives n − s² ≡ 6 mod 8, where H vanishes. With s = 2u,
even u land on 8(k − 2v²) + 7 and odd u on 8(k − 4T_v) + 3, so the unknowns
U_k = H(8k + 7) satisfy

θ(q²)·U = σ/3 − λ/2 − 2∇(q⁴)·H₃,  H₃ = Σ H(8k + 3)q^k,

one power series division by θ(q²) (python-flint, mod 998244353; the true values are far
below the modulus). θ(q²) only has even powers, so even and odd k are two independent
divisions of half the length. σ and λ are only needed at n ≡ 7 mod 8, and a sieve over
odd d ≤ √n fills them directly: such an n is never a square, so every divisor d < √n
pairs with a distinct cofactor e ≡ 7d mod 8 and adds 4e − 8d to the right side (in units
of 1/12).

The table never stores H densely. It keeps the four base series 12H(8k + 3),
12H(16k + 4), 12H(16k + 8) and 12H(8k + 7) as int32, 3M/8 entries in all, so 1.5 bytes
per D instead of 8. A lookup writes D = 2^v·u with u odd: for even v, u ≡ 3 mod 4 is a
base class itself and u ≡ 1 mod 4 means 4u, for odd v it is 8u, each with the 4^e factor
above, so H(D) costs a few vectorized integer operations with no loop over e.

Checks: exact against the reduced-form count for every D ≤ 3000, at random D near 10⁶
and at D = d·4^e up to 5·10⁴; the Kronecker-Hurwitz relation Σ_t H(4n − t²) =
2σ(n) − λ(n), which the construction never uses, holds exactly at every n ≤ 4000, and
Eichler's relation holds at every odd n < 20,000 although only n ≡ 7 mod 8 went in.

Build time and peak memory (the peak includes 10⁷ random lookups after the build) against
reduced forms and the previous dense table, which solved the Kronecker-Hurwitz relation
in stages and stored H at every D. All three agree on every D tested; the dense and
compact tables have the same checksum over 10⁷ random lookups at each M.

| M | reduced forms | dense table | compact table | dense peak | compact peak | compact storage |
|---|---|---|---|---|---|---|
| 4·10⁶ | 3.1 s | 1.1 s | 0.8 s | 0.67 GB | 1.25 GB | 0.01 GB |
| 1.6·10⁷ | 52.8 s | 5.0 s | 3.4 s | 1.15 GB | 1.27 GB | 0.02 GB |
| 4·10⁷ | 363 s | 18.1 s | 11.3 s | 2.53 GB | 1.30 GB | 0.06 GB |
| 10⁸ | | 41.5 s | 28.2 s | 4.94 GB | 1.84 GB | 0.14 GB |
| 10⁹ | | | 582 s | | 11.3 GB | 1.40 GB |

At 10⁹ the peak is the transient FFT for ∇³ (length 2²⁸); what stays in memory is the
1.4 GB of base series. The division by θ(q²) runs in blocks of 2²³: one flint inverse of
that length, and for each block the carry from the earlier ones, Σ θ_j U_(k−j) with
k − j below the block, as an ordinary float FFT, which is exact here because θ is 0, 1
or 2 and U is a small integer. flint's own series inverse overflows the Windows stack
somewhere between 2·10⁷ and 3·10⁷ coefficients, so the blocks are also what makes 10⁹
possible. At 10⁹ the Kronecker-Hurwitz relation holds exactly at 50 random n with
4n near 10⁹.

![Murmurations in the level aspect](img/level.png)

Left: weight 2 against Zubrilina's density, for all squarefree levels and for prime
levels only. Right: weight 6 with natural weights (squarefree levels) and harmonic
weights (prime levels), each against its own limit.

```python
from zeta_explorer import atkin, hurwitz, zubrilina
from zeta_explorer.newforms import dimension, eigensystems, trace, trace_w

trace(2, 13, 11), trace_w(2, 1, 37), dimension(2, 35)   # 4, 0, 3
a, eta = eigensystems(6, 7, [2, 3])                    # a_f(2) = 8.2749, 0.7251, -10
atkin.murmuration(8, atkin.prime_levels(1000, 1000), [1.2, 1.3])
                                                        # data -0.1239, limit -0.1232, 0.1 s
zubrilina.murmuration(2, zubrilina.squarefree_levels(500, 200), [0.85, 0.95])
                                                        # data -1.514, density -1.481
zubrilina.murmuration(4, atkin.prime_levels(500, 300), [0.45, 0.55], prime=True)
                                                        # data 0.670, prime density 0.696
hurwitz.table(10**6)[[23, 999983]]                     # 3, 1171 in 0.17 s
```

### Levels near 10⁴

With the compact table, D up to 10⁹ covers y = p/N up to 2.5 at every level below 10⁴.
One table serves all bands below; building it took 582 s, and each band after that takes
about a second (Popa's formula needs a handful of lookups per (N, p) pair, and there are
about 660,000 pairs in the band of 244 levels near 10⁴).

![Murmurations at levels near 10⁴](img/deep_levels.png)

Bins of 0.05 on [0, 2.5], squarefree levels in bands of width 400 against Zubrilina's
M_k, prime levels in bands of width 1000 against the prime-level density:

| weight | levels | count | max error | rms error | fit |
|---|---|---|---|---|---|
| 2 | squarefree in [1000, 1400] | 246 | 0.195 | 0.052 | 0.994 |
| 2 | squarefree in [2000, 2400] | 245 | 0.079 | 0.027 | 0.998 |
| 2 | squarefree in [4000, 4400] | 244 | 0.050 | 0.015 | 0.998 |
| 2 | squarefree in [6000, 6400] | 245 | 0.060 | 0.019 | 0.997 |
| 2 | squarefree in [8000, 8400] | 245 | 0.042 | 0.012 | 0.997 |
| 2 | squarefree in [9600, 10000] | 244 | 0.031 | 0.011 | 0.998 |
| 2 | primes in [1000, 2000] | 135 | 0.287 | 0.090 | 0.990 |
| 2 | primes in [9000, 10000] | 112 | 0.081 | 0.029 | 0.998 |
| 4 | primes in [9000, 10000] | 112 | 0.040 | 0.015 | 1.001 |
| 6 | squarefree in [9600, 10000] | 244 | 0.023 | 0.006 | 0.998 |

The first two rows are the same numbers as with the dense table above, as they should be.
From 10³ to 10⁴ the weight 2 rms error drops by a factor of 4.7 for squarefree levels and
3.1 for primes, close to N^(−0.65) in both cases but not monotone: the band at 6000 is
worse than the one at 4000. The cusps at y = r²/4 are not where it goes wrong: the
prediction is averaged over the same pairs as the data, so it crosses each cusp the same
way. In 12 of the 15 bands the three worst bins all sit above y = 1.4.

---

[All write-ups](README.md) · Next: [Curves and their twists](elliptic-curves.md)
