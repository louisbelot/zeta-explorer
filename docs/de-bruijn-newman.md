# The de Bruijn-Newman constant

## The de Bruijn-Newman heat flow

![Zeros of H_t near a close pair as t runs from 0.2 to −0.2](img/heat_flow.png)

Following Pólya and de Bruijn, put

```
Φ(u) = Σ_{n≥1} (2π²n⁴e^(9u) − 3πn²e^(5u)) exp(−πn²e^(4u))
H_t(z) = ∫_0^∞ e^(tu²) Φ(u) cos(zu) du
```

Then H_0(z) = ξ(1/2 + iz/2)/8 and ∂H/∂t = −∂²H/∂z². The de Bruijn-Newman constant
Λ is the smallest t for which H_t has only real zeros, so RH is Λ ≤ 0. Rodgers and
Tao proved Λ ≥ 0 in 2018 and Polymath 15 brought the upper bound to 0.22.

The integral is easy to write and hard to evaluate: H_0(x) decays like e^(−πx/8)
while the integrand is of size 1, so at x = 100 the cosine integral cancels 17
digits. `heat.ht` moves the contour. Φ is analytic and super-exponentially small in
the strip |Im u| < π/8, so the integral over the real line can be taken along
Im u = θ = π/8 − δ, which pulls out a factor e^(−θz) and leaves cancellation of only
e^(δx). With δ = (π/8)·min(1, 4/x) that factor is at most e^(π/2). Φ is even and
real, so the half of the line with u < 0 is the conjugate of the other half, and
what is left is a trapezoid sum over u > 0. On a line inside an analytic strip the
trapezoid rule is exact up to an aliasing error of order e^(−2πδ/h), so a step of
δ/8 is plenty, and the Φ sum stops once πn²e^(4u)·sin 4δ passes 40. At x = 1130
that is 11,700 nodes and 50 terms.

Checks:

- H_0(z) = ξ(1/2 + iz/2)/8 to 2e-12 relative for real and complex z up to x = 400.
  At x = 1128, where H is 5.4e-191, the agreement is 2.6e-11.
- Against mpmath's quadrature of the defining integral itself at 30 digits, for
  t = −1, −0.3, 0 and 0.25: 1e-10 relative.
- The backward heat equation by finite differences, Φ(u) = Φ(−u) (which is
  Jacobi's theta identity), H_t(z̄) = conj H_t(z), and the zeros of H_0 at exactly
  2γ for the first five zeros of ζ.

The zeros move. Write H_t = c∏(1 − z²/x_j²) over its zeros ±x_j. Differentiating
H(x_k(t), t) = 0 and using the heat equation gives ẋ_k = H''/H' at the zero, and
the product turns that into

```
dx_k/dt = 2 Σ_{j≠k} 1/(x_k − x_j) + 2 Σ_j 1/(x_k + x_j)
```

so as t grows the zeros repel like charges, and running t backwards pulls close
pairs together. `heat.velocities` evaluates the sum from a list of zeros plus the
smooth density log(x/4π)/4π beyond the last one. For the seven zeros of H_0 with
1119 < x < 1139 it matches `heat.zero_velocity` (H''/H' from the integral, no
differencing) to 6.8e-7 using the first 4,000 zeros of ζ:

| x_k = 2γ_k | 1120.48 | 1125.12 | 1128.32 | 1129.01 | 1133.40 | 1135.46 | 1137.85 |
|---|---|---|---|---|---|---|---|
| dx_k/dt at t = 0 | 0.23730 | −1.31979 | −3.44762 | 2.00431 | −1.49289 | −0.68430 | −0.55859 |

The third and fourth columns are the closest pair below γ = 600, γ = 564.1609 and
564.5061. Backwards in t they collide. `heat.collision` follows the critical point
of H_t between them and solves for the t where its value crosses zero, which lands
at t_c = −0.0614041 and x_c = 1128.71107, where H and H' both vanish to 1e-13
relative. Near a double zero H_t ≈ (z − x_c)² − 2(t − t_c), which solves the heat
equation exactly, so the squared gap of the pair should be 8(t − t_c) on both
sides: real for t > t_c and −4(Im z)² after. At t_c ± 10⁻⁴ the ratios are 0.99995
and 1.00005, and the right panel shows how the other zeros bend the line further
out. The other zeros hold the pair apart a little: an isolated pair with the same
gap would collide sooner, at −Δx²/8 = −0.0596.

This is the mechanism behind the old lower bounds on Λ. For a Lehmer pair,
Csordas, Smith and Varga show the collision time cannot be below
λ = [(1 − 5Δ²g/4)^(4/5) − 1]/(8g), and `lehmer.newman_bound` gives λ = −0.0616036
for this pair (Δ²g = 0.238). The real collision is only 2.0·10⁻⁴ above it.

![H_t near x = 1129 and its zeros in the complex plane as t decreases](img/heat_flow.gif)

`heat.zero_paths` tracks every zero in a window as t decreases: real zeros by
sign changes and Illinois steps, and when two real zeros disappear between steps
it starts Newton from their midpoint with an imaginary part of half their old gap,
then follows the complex zero by Newton. Over t ∈ [−0.2, 0.2] the other five zeros
in the window stay real and the pair reaches Im z = 0.545 at t = −0.2. Each of the
81 frames takes about 1.6 s.

## Polymath 15's effective approximation

![Error of the A + B and A + B − C approximations against their bounds, the rms displacement of the zeros of H_t from 10³ to 10¹², and the displacement histograms near 10¹⁰](img/effective.png)

The contour integral in `heat.ht` costs O(x) nodes and underflows past x ≈ 5600,
where H_t is below 10⁻³⁰⁸. Polymath 15 (Res. Math. Sci. 2019) replaced it with a
Riemann-Siegel formula for H_t. Write s = (1 + y − ix)/2 and

```
M_0(s) = (1/8) (s(s−1)/2) π^(−s/2) √(2π) exp((s/2 − 1/2) log(s/2) − s/2)
α(s)   = 1/(2s) + 1/(s−1) + (1/2) log(s/2π)
B_t(x + iy) = exp((t/4) α(s)²) M_0(s)
s*     = s + (t/2) α(s),   b_n = exp((t/4) log² n),   N = ⌊√(x/4π + t/16)⌋
f_t    = Σ_{n≤N} b_n n^(−s*) + γ Σ_{n≤N} n^y b_n n^(−conj(s*) − κ)
```

with γ the ratio of M_t at the reflected point and κ a small correction. Their
Theorem 1.3 says H_t/B_t = f_t + O(e_A + e_B + e_C,0) for 0 < t ≤ 1/2, 0 ≤ y ≤ 1,
x ≥ 200, with every constant explicit. B_t carries the whole e^(−πx/8) decay, so
`effective.ratio` returns H_t/B_t, which is of size 1 at any height. Subtracting
their C term (the C_0(p) correction of Riemann-Siegel, moved through the heat
flow) gives A + B − C with a smaller bound e_C.

The approximation needs a check that does not share its derivation, and the heat
equation gives one. ∂H/∂t = −∂²H/∂z² is solved by a Gaussian average in the
imaginary direction:

```
H_t(z) = E[H_0(z + iv)],   v ~ N(0, 2t)
```

since averaging cos((z + iv)u) over v gives e^(tu²) cos(zu). `kernel_ratio`
evaluates ξ off the critical line with mpmath at 48 Gauss-Hermite nodes. At
x = 300 it agrees with the contour integral to 3e−14 for five (t, y) pairs, and
at x = 10⁴ it changes by less than 1e−14 between 32 and 64 nodes. Against it, with
t = y = 0.2:

| x | A + B error | its bound | A + B − C error | its bound |
|---|---|---|---|---|
| 250 | 0.144 | 0.778 | 1.85e−3 | 0.236 |
| 10⁴ | 4.21e−2 | 8.54e−2 | 7.47e−5 | 7.63e−3 |
| 10⁵ | 1.35e−2 | 2.54e−2 | 1.31e−5 | 7.78e−4 |
| 10⁶ | 4.97e−3 | 6.96e−3 | 1.29e−6 | 7.01e−5 |
| 10⁷ | 1.33e−3 | 1.69e−3 | 1.99e−7 | 5.58e−6 |

Every bound holds at every point tested, for t from 0.05 to 0.5 and y from 0 to 1.
The C,0 bound is tight to within a factor of 2 at large x. The C term buys a factor
of 80 at x = 250 and 6,700 at 10⁷, and its bound is 30 to 130 times loose. At t = 0 the same code is
the Riemann-Siegel formula with its first correction: H_0(x)/|B_0(x)| = −Z(x/2) to
1.5e−4 at x = 2·10⁴.

Two numerical details. The C term's phase is the difference of two numbers of
size x log x, so in floats it carries an error of 10⁻³ at x = 10¹². Written out,
everything cancels except 3π/2 − arctan T′ + arg C_0(p), and the amplitude
simplifies the same way, so `c_amplitude` never forms a large number. C_0 has
removable singularities at p = ±1/2 where it equals (1 − i)/4.

On the real axis γ = e^(2iϑ_t) and κ = 0, so H_t(x)/|B_t(x)| = 2 Re(e^(−iϑ_t)A) − C,
with A = Σ b_n n^(−s*) and ϑ_t = −arg B_t. That is a Hardy Z function for H_t.
`effective.zt` evaluates it directly; `HtWindow` evaluates it the way
`multieval.ZWindow` evaluates Z. The coefficients of A depend on x only through
s*, and inside a window s*(x) = s*(x_0) − i(x − x_0)/2 + ε(x) with
ε = (t/2)(α(s) − α(s_0)) of order t(x − x_0)/x. Expanding n^(−ε) to the order where
(ε ln N)^K/K! drops below 10⁻¹⁶ turns A into K band-limited sums (two at 10¹², five
for a window of width 400 at 3·10⁴), each one nonuniform FFT. The phases t_0 log n
come from mpmath and ϑ_t is assembled from Riemann-Siegel θ, the Stirling tail and
(t/4) α², never from a float of size 10¹³. `multieval.BandSum` is the interpolator
that ZWindow used inline, now shared. Against `zt` the window agrees to 7e−9 at
10⁶ (where the direct sum is still accurate), and at t = 0 near the 10¹²th zero it
finds Odlyzko's ten zeros to 2.2e−9, inside his stated 3e−9. A window of 2,000
zeros at x = 2·10¹² takes 0.9 s to build and 0.2 s to search.

## Crystallization

For t > 0 the sum A tends to 1 as x grows: Re s* ≈ 1/2 + (t/4) log(x/4π), so every
term past n = 1 decays like a power of x. Then H_t ≈ 2|B_t| cos ϑ_t and the zeros
sit at the ideal points ϑ_t = (n − 1/2)π, an arithmetic progression in ϑ. Ki, Kim
and Lee proved that for t > 0 all but finitely many zeros are real and simple;
numerically they also line up. The phase ϑ_t − ϑ_0 tends to (t/16)π log(x/4π),
which is the t/16 log x term in the zero count of H_t.

`displacement` measures how far each zero sits from its ideal point, in units of
the local gap, and up to the C term the result is arg(A)/π at the zero. That suggests a
model: by Kronecker's theorem the phases x/2 · log p are equidistributed for
distinct primes, so A behaves like Σ b_n n^(−Re s*) e^(iθ_n) with independent
uniform θ_p and θ_n additive over the factorization of n. `phase_model` samples
that sum. Weighting by zeros instead of by x adds only a boundary term, so the
model's arg/π should match the displacement law. The window searches give, for
2,000 zeros at each height (183 at 10³):

| x | t = 0 | t = 0.05 (model) | t = 0.1 (model) | t = 0.2 (model) | t = 0.4 (model) |
|---|---|---|---|---|---|
| 10³ | 0.251 | 0.241 (0.246) | 0.230 (0.241) | 0.211 (0.228) | 0.176 (0.196) |
| 10⁴ | 0.261 | 0.248 (0.252) | 0.233 (0.241) | 0.201 (0.213) | 0.147 (0.153) |
| 10⁵ | 0.268 | 0.247 (0.253) | 0.226 (0.235) | 0.181 (0.189) | 0.118 (0.119) |
| 10⁶ | 0.273 | 0.245 (0.252) | 0.215 (0.224) | 0.159 (0.163) | 0.094 (0.095) |
| 10⁷ | 0.272 | 0.241 (0.247) | 0.202 (0.206) | 0.139 (0.140) | 0.076 (0.076) |
| 10⁸ | 0.278 | 0.236 (0.241) | 0.188 (0.191) | 0.123 (0.123) | 0.063 (0.063) |
| 10⁹ | 0.278 | 0.227 (0.230) | 0.174 (0.174) | 0.109 (0.109) | 0.052 (0.052) |
| 10¹⁰ | 0.278 | 0.221 (0.221) | 0.161 (0.161) | 0.098 (0.097) | 0.044 (0.043) |
| 10¹¹ | 0.281 | 0.210 (0.212) | 0.150 (0.150) | 0.088 (0.088) | 0.037 (0.037) |
| 10¹² | 0.280 | 0.202 (0.204) | 0.140 (0.141) | 0.080 (0.080) | 0.031 (0.031) |

At t = 0 the displacement stays near the uniform value 1/√12 = 0.289, and about 30%
of consecutive zeros do not get consecutive indices: that is Gram's law failing,
seen from the midpoints of the Gram intervals. For t > 0 the model and the
measurement agree to 0.003 or better in every column from 10⁹ up. Below that the
zeros sit up to 0.02 closer than the model says, at heights where the C term,
which the model leaves out, is still of size 10⁻². At t = 0.4 every Gram interval of
H_t holds exactly one zero in all ten windows, and no zero is more than 0.43 gaps
from its ideal point. At t = 0.05 there are still 22 exceptions among 2,000 zeros
at 10¹². The convergence is slow: the n = 2 term shrinks like (x/4π)^(−(t/4) ln 2),
so from 10⁶ to 10¹² the rms halves at t = 0.2 and falls by three at t = 0.4.

The right panel has a feature the rms hides. Near 10¹⁰ at t = 0.4 the n = 2 term
has r = 0.18 and the next one 0.07, and arg(1 + r e^(iθ)) with θ uniform piles up
at its extremes ±arcsin r, which is ±0.057 after dividing by π. The smaller terms
blur that into two peaks near ±0.035 with a dip at zero, in the data and in the
model alike.

## Λ ≤ 0.22, recomputed

Polymath's upper bound (Theorem 1.2 of arXiv:1904.12438) needs three facts for
t₀ = y₀ = 0.2 and X = 6·10¹⁰ + 83952 − 0.5. First, RH holds up to height X/2,
which is Platt's verification to 3.06·10¹⁰. Second, H_t₀ has no zeros with
x ≥ X and 0.2 ≤ y ≤ 1. Third, no zero of H_t crosses the barrier
X ≤ x ≤ X + 1, 0.2 ≤ y ≤ 1 at any time 0 ≤ t ≤ 0.2. Then Λ ≤ t₀ + y₀²/2 = 0.22.
`barrier.py` redoes the second and third numerically. Everything is in doubles
with phases from mpmath, not in interval arithmetic, so it is a careful
replication and not a certificate.

The barrier. On the rectangle N = 69,098 is fixed, so f_t is holomorphic there,
and |H_t/B_t − f_t| ≤ e_A + e_B + e_C,0, which is 1.2496·10⁻³ at the worst corner
(the paper: 1.249·10⁻³). If |f_t| stays above that bound plus the slack between
mesh points, Rouché's theorem gives H_t and f_t the same winding number. Writing
f_t = Σ b_n n^(−s*) + γ Σ b_n n^(−(1−s)*), each sum is stored once per time block
of width 0.01 as moments Σ w_n (log n)^m at a center, and every point in the block
is a double Taylor series in (t − t_c) log² n and (ω − ω_c) log n, with the orders
picked so the truncation error stays under 10⁻¹³. The huge phases (X/2) log n are
reduced mod 2π in mpmath, and log γ is the mpmath value at the center plus an
8-point Gauss-Legendre integral of its derivative (i/2)(α(1 − s) + α(s)). The
result matches a 40-digit direct sum to 10⁻¹³ at x = 10⁶. The mesh spacing and
the time step come from bounds on |∂f/∂z| and |∂f/∂t| over each box, maximized
over its corners. Those bounds sit 4 to 30 times above finite-difference slopes.

| | here | Polymath |
|---|---|---|
| min of \|f_0(x + i)\| at x = X, X + 0.5, X + 1 | 4.319 | 4.32 |
| mesh points at t = 0 | 2,686 | 11,076 |
| mesh points at the last step | 40 | 56 |
| time steps | 269 | not stated |
| smallest \|f_t\| on any mesh | 1.55 | |
| winding number | 0 at every step | 0 |

The whole sweep evaluates f 368,008 times and takes 14 seconds.

The zero-free region. Past the barrier the paper multiplies by the Euler factor
E = Π_(p ≤ 5) (1 − b_p p^(−s*)), which cancels the worst oscillation of f_t, and
shows that E·H_t/B_t stays off the negative real axis around the rectangle
x ≥ X, 0.2 ≤ y ≤ 1, N ≤ 1.5·10⁶; beyond that N the triangle inequality alone gives
|f_t − 1| < 1. Each piece, here against the paper:

| quantity | here | Polymath |
|---|---|---|
| Re s* on the region, lower bound | 1.71433 | 1.7143 |
| \|E\| between | 0.5351 and 1.6340 | 0.534 and 1.635 |
| \|arg E\| at most | 0.5519 | 0.553 |
| A at N = 1.5·10⁶ | 1.906 | 1.88 |
| B, largest over N ≥ 1.5·10⁶ | 0.0740 | 0.075 |
| \|f − 1\| on the top edge | 0.671 | 0.8 |
| \|f\| and \|arg f\| on the left edge, t = 0.2 | ≥ 1.575, ≤ 0.127 | ≥ 1, ≤ π/2 |

A is two sums, 1.774 for Σ b_n n^(−α) and 0.132 for the γ term, and I could not
find a reading of the paper's definition that gives 1.88. It does not matter for
the proof: A + B = 1.980 still keeps |f − 1| below 1, and the right edge then has
|E f| ≥ 0.0107 at an angle of at most 1.923, a distance of 0.0100 from the
negative axis.

The lower edge y = 0.2 is the hard one. Lemma 8.5 bounds the distance by
1 − r − Σ max(|β_n − r λ_n|, k |β_n + r λ_n|) n^(−σ) over n ≤ 30N, where β and λ
are the coefficients of E times the two sums, r = c N₋^(−0.2) and
k = (1 − r)/(1 + r). Those coefficients depend on N through the cutoff n/d ≤ N, and
N runs over a whole interval [N₋, N₊]. Taking them at N₊, as the paper's numbers
seem to, reproduces its values within 0.0015. Taking for each n the worst of the
cutoffs that occur inside the interval, with the sharper constant c = 1.004 from
the paper's own bound on |γ| (it uses 1.03), gives the first column:

| [N₋, N₊] | N tracked | at N₊, c = 1.03 | Polymath | triangle inequality |
|---|---|---|---|---|
| [69098, 8·10⁴] | 0.0308 | 0.0268 | 0.0263 | −0.175 |
| [8·10⁴, 1.1·10⁵] | 0.0495 | 0.0475 | 0.0470 | −0.146 |
| [1.1·10⁵, 2.2·10⁵] | 0.0937 | 0.0935 | 0.093 | −0.081 |
| [2.2·10⁵, 1.5·10⁶] | 0.0639 | 0.0614 | 0.060 | −0.094 |

All of them beat the 2.15·10⁻³ the argument needs, and the plain triangle
inequality (the paper's (98)) is negative on every interval, which is why the
lemma exists. With the edges at 0.0100 (right), 0.176 (top), 0.843 (left) and
0.0308 (bottom), E·H_t/B_t cannot wind around 0, so H_0.2 has no zeros there and
Λ ≤ 0.22 follows.

![f_t on the barrier rectangle at t = 0, 0.1 and 0.2, mesh size per time step, and the lower-edge bounds against the triangle inequality](img/barrier.png)

---

[All write-ups](README.md) · Next: [Primes from zeros](explicit-formula.md)
