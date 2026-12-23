# Modular forms

## Ramanujan's Δ and the Sato-Tate law

![Z for L(s, Δ), the Sato-Tate histogram for τ(p), and Chebyshev functions of Sym^m L](img/delta.png)

Δ(q) = q ∏(1 − qⁿ)²⁴ = Σ τ(n) qⁿ is the weight 12 cusp form of level 1, and its
L-function L(s, Δ) = Σ τ(n) n^(−11/2) n^(−s) is the simplest degree 2 L-function
that has nothing to do with elliptic curves. `delta.py` computes it from scratch.

The coefficients are exact. Jacobi's identity η³ = Σ (−1)^k (2k + 1) q^(k(k+1)/2)
has only √(2N) nonzero terms below q^N, so Δ/q = (η³)⁸ is one sparse square and six
sparse products, each a few hundred shifted array additions. That runs modulo four
primes just below 2³¹ (enough because |τ(n)| ≤ d(n) n^(11/2) < 2n⁶) and Garner's
algorithm turns the residues back into integers. τ(n) for n ≤ 2²⁰ takes under a
minute. The tests compare against FLINT's own power series for ∏(1 − qⁿ)²⁴, check
Ramanujan's congruence τ(n) ≡ σ₁₁(n) (mod 691) up to 3,000, the Hecke relations
τ(mn) = τ(m)τ(n) and τ(p²) = τ(p)² − p¹¹, and Deligne's bound τ(p)² < 4p¹¹ in
exact integers for p < 2¹⁵. None of the first million τ(n) is zero (Lehmer's
question).

L(s, Δ) uses the same smoothed functional equation as the elliptic curves, with
Λ(s) = (2π)^(−s) Γ(s + 11/2) L(s) = Λ(1 − s) and the split point rotated toward the
imaginary axis at large t so the Γ(6 + it) decay doesn't eat the precision. Z(t)
matches a 110 digit mpmath evaluation to 3e−14 at t = 100, the first ten zeros
match LMFDB to 13 digits (9.2223793999211, 13.9075498613921, ...), and
L(1/2, Δ) = 0.79212283864603 against LMFDB's 0.7921228386. The sharpest check is
Manin's period theorem: the critical values C(10, n)·Λ(n − 9/2) for even n come out
proportional to 36/691 : 1 : 3 : 3 : 1 : 36/691 and for odd n to 4 : 25 : 42 : 25 : 4,
the coefficients of Δ's period polynomial, to 12 digits.

Deligne's bound lets us write τ(p) = 2p^(11/2) cos θ_p. Sato-Tate (proved for Δ by
Barnet-Lamb, Geraghty, Harris and Taylor) says θ_p is distributed like
(2/π) sin²θ. For the 78,498 primes below 10⁶ the even moments of 2 cos θ_p are
0.9987, 1.9939, 4.9772, 13.9204 and 41.725, against the Catalan numbers 1, 2, 5,
14, 42, and the Kolmogorov distance to the Sato-Tate law is 0.0023
(√n·D = 0.65, an unremarkable value for a true null).

The right panel is the part I found most interesting. Sato-Tate is a statement
about the symmetric power L-functions: Σ_p U_m(cos θ_p) log p is the prime part
of the Chebyshev function of L(s, Sym^m Δ), and its explicit formula has a term
−2r√x for a zero of order r at the center. Level 1 means the root number is the
archimedean one, i^(Σ (w_j + 1)) over the gamma factors Γ_C(s + w_j/2) with
w_j = (m − 2j)·11 (plus i^δ from a Γ_R factor when m is even), and that is −1 for
m = 3 and m = 5. So L(s, Sym³ Δ) must vanish at the center. Summing over prime
powers as well, Ψ_m(x)/√x between 10³ and 10⁶ averages −0.005, −0.013, −1.957,
−0.068 and −1.841 for m = 1 to 5, against the predicted 0, 0, −2, 0, −2. The sum
over primes alone is biased by the prime squares, with the sign of the
Frobenius-Schur indicator: it averages +1.02 for m = 1 and −1.30 for m = 2.

```python
from zeta_explorer import delta

delta.tau(6)                    # [0 1 -24 252 -1472 4830 -6048]
delta.zeros(15.0)               # [ 9.2223794  13.90754986]
st = delta.sato_tate(10**6)     # 78,498 primes
st.moment(4)                    # 1.9939
delta.root_number(3)            # -1
```

## Symmetric powers, Turing's method, and a whole line from one transform

![Z(t) for sym², sym³ and sym⁴ of Δ with zeros marked, and S(t) for sym² of 11a with the Turing window](img/sympower.png)

`selfdual.py` is the smoothed functional equation from the symmetric square section
with the curve taken out: any L-function with real coefficients, conductor q, gamma
factor ∏ Γ_R(s + μ_j) and sign ε. `sympower.py` feeds it the symmetric powers of Δ.
At a prime with τ(p) = 2p^(11/2) cos θ_p the local factor of sym^m is
∏ (1 − e^(i(m − 2j)θ_p) p^(−s))^(−1) over j = 0..m, and the gamma shifts come from
pairing the Hodge types: (1, 11, 12) for sym², (5.5, 6.5, 16.5, 17.5) for sym³,
(0, 11, 12, 22, 23) for sym⁴. Level 1 means q = 1, and the sign is +1, −1, +1.
Automorphy is known up to m = 4 (Gelbart-Jacquet, Kim-Shahidi, Kim), so those are
the ones the module offers.

The check that the data is right is that the functional equation holds: two
different smoothing weights agree to 1e−11 for every m, and flipping ε or moving one
shift by 1 breaks that at the 1e−4 level. Then the zeros against Yoshida's 1994
tables (arXiv:math/9411213), who summed the Dirichlet series with an experimental
acceleration: his ten zeros of sym³ below 19 (4.1558656464, 5.5491219562, ...) agree
to his ten digits, his fourteen of sym⁴ (2.3864500, 4.3752457, ..., 18.874) to the
three to seven digits he gives. L(sym³ Δ, 1/2) = 0 to machine precision, as the sign
forces.

For sym² there are exact values. Rankin's method gives
L(sym² Δ, 1) = 2²³ π¹³ (Δ, Δ)/11!, and Zagier showed
L(sym² Δ, s)/(π^(2s + 11) (Δ, Δ)) is rational at s = 1, 3, ..., 11. The Petersson
norm is computed here from the q-expansion over the fundamental domain
(1.03536205680432e−6, 30 digits against the published value). The values at 1 and 3
agree to 12 digits through the functional equation, and those at 5 to 11 are
recognized blind by continued fractions from 30 digit Euler products. The rationals
run from 2¹⁵/(3⁴·5²·7·11) at s = 1 to 2²⁴/(3⁹·5⁴·7²·11·13·17·19·23·691) at s = 11,
with Ramanujan's 691 in the last denominator.

A sign-change scan can miss a close pair of zeros, and nothing in the scan says so.
Turing's method does. With N(t) = Φ(t) + S(t), where Φ comes from the gamma factor
and the conductor, the integral of S over a window [t₁, t₂] is bounded (Booker 2006,
arXiv:math/0507502, for a general L-function). A list that misses k zeros below t₁
overestimates that integral by k(t₂ − t₁), so a window longer than the bound rules
out k ≥ 1. On [30, 40] the bound allows at most 0.53, 0.79 and 0.97 missing zeros for
sym², sym³ and sym⁴ of Δ, so the 13, 19 and 27 zeros below 30 are all of them, and
deleting any one of those pushes the figure past 1. For sym² of 11a (conductor 121) the
window [18, 30] gives 0.56 with 15 zeros below 18. The right panel shows why it
works: S(t) hovers around 0 for the full list and sits a whole unit low once a zero
is left out. This runs in floating point, so it is a check and not a proof.

The pointwise code is slow: one value of sym⁴ Δ near t = 40 is a 579 node contour
integral over about 2,100 coefficients, and the 41 zeros below 40 take 30 seconds. `mellin.py`
gets the whole line at once. Λ(1/2 + it) is the Fourier transform of
g(u) = e^(u/2) Σ a_n K(n e^u/√q), where K is the inverse Mellin transform of the
gamma factor, and g itself is one FFT of the Dirichlet polynomial times the gamma
factor along Re s = 1. Sample g once and every Z(t) is a dot product. The catch is
that Λ decays like e^(−πdt/4), so in double precision the values drown. Booker's
fix is to move the u contour to u + iθ, which multiplies the transform by e^(θt).
Here θ is chosen per window as the slope of log|γ(1/2 + it)| at the window's peak,
so that e^(θt)|γ| stays within e⁸ of its maximum across the window; two windows
cover [0, 40] for sym⁴. The functional equation g(−u) = ε g(u) supplies the negative
half, so the truncated Dirichlet sum only has to be right for u ≥ 0.

| L-function | T | zeros | pointwise | one transform | terms |
| --- | --- | --- | --- | --- | --- |
| sym² Δ | 40 | 22 | 4.5 s | 0.04 s | 81 |
| sym³ Δ | 40 | 31 | 11.4 s | 0.07 s | 621 |
| sym⁴ Δ | 40 | 41 | 32.1 s | 0.14 s | 2,239 |
| sym² 11a | 30 | 31 | 26.0 s | 0.09 s | 1,228 |
| sym² Δ | 200 | 240 | | 0.33 s | 804 |
| sym² 11a | 150 | 271 | | 2.5 s | 13,302 |

The two methods agree on every zero in the first four rows to 8e−12 or better, and
each list in the table passes the Turing check on its last 12 units.

```python
from zeta_explorer.mellin import MellinLine
from zeta_explorer.selfdual import turing
from zeta_explorer.sympower import critical_ratio, delta_power

L = delta_power(3)
L(0.5)                               # 0j
z = MellinLine(L, 100.0).zeros()     # 122 zeros, 4.15586565, 5.54912196, ...
turing(L, z, 88.0, 100.0).missing    # 0.627
critical_ratio(1)                    # 0.210152316818984 = 2^15/(3^4 5^2 7 11)
```

## The symmetric squares of level 1 eigenforms

![One-level density of L(s, sym² f) over 5,084 level 1 eigenforms, the lowest zero against USp(2N), the smoothed density against the explicit formula, and the error as the Fourier support grows](img/symfamily.png)

Iwaniec, Luo and Sarnak (arXiv:math/9901141) proved that the low zeros of
L(s, sym² f), with f running over the Hecke eigenforms of level 1 and weight k,
follow the symplectic law 1 − sin 2πx/2πx, as long as the test function has Fourier
support inside (−3/2, 3/2). This section builds that family from scratch up to
weight 500 and looks at what happens at finite k.

`hecke.py` makes the eigenforms. S_k has the basis Δ^j E₄^a E₆^b (4a + 6b = k − 12j),
which is unitriangular in q, so the matrix of T₂ comes out over Z from the first 2d
coefficients. Its characteristic polynomial is factored in FLINT (irreducible for
every weight up to 500, as Maeda conjectured), the roots are taken as Arb balls, and
each eigenvector is solved in ball arithmetic, so λ_f(p) = a_f(p)/p^((k−1)/2) comes
with a certified radius. Precision starts at 128 bits and doubles until every λ_f(p),
p < 2048, is known to 1e−20. Weight 500 (41 forms) takes 2.3 s. The checks are
independent of that pipeline: Δ's coefficients against the η-product τ(n), LMFDB's
1.24.a.a (Hecke field Q(√144169), trace of a₂ = 1080, of a₃ = 339480), T₂ and T₃
commuting, and the Eichler-Selberg trace formula (Hurwitz class numbers from reduced
forms, checked against the Kronecker-Hurwitz relation): Σ_f λ_f(p) and Σ_f λ_f(p²)
match Tr T_p and Tr T_(p²) to 1e−12 at weights 48 and 100.

The harmonic weight of f is ω_f = Γ(k − 1)/((4π)^(k−1) ⟨f, f⟩) = 2π²/((k − 1) L(1, sym² f)),
so every ω_f is one value of the sym² L-function from `selfdual.py`. For Δ it agrees
with the Petersson norm computed earlier to 12 digits. Petersson's formula says
Σ_f ω_f λ_f(m) λ_f(n) = δ(m, n) + 2π i^(−k) Σ_c S(m, n; c)/c · J_(k−1)(4π√(mn)/c), and
the two sides agree to 1e−11 for weights 24 to 44 and m, n up to 5. The Bessel term
is tiny while 4π√(mn) < k − 1 and switches on past it: at weight 60 the harmonic mean
of λ_f(p²) is 2e−16, 1.5e−7, 1.05 and −0.53 for p = 2, 3, 5, 7.

The zeros come from the Mellin-transform line of the previous section with 32 sample
points per mean gap. Eight per gap was not enough once: Turing's check flagged a
weight 400 form with 800 zeros below t = 427 where its siblings had 803, and the
missing pair sits at t = 96.4558 and 96.4749. Below x = 5 the lists are also checked
by the argument principle, N(T) = θ(T)/π + arg L(1/2 + iT)/π with the argument
followed in from σ = 3: every fourth form, 1,271 in all, agrees with the scan.

With x = θ(γ)/π (mean spacing 1), the 5,084 forms give 25,577 zeros below x = 5. On
30 bins up to x = 3, weights 302 to 500, χ² is 486 against USp, 1,534 against U and
2,834 against SO(even). USp wins by a wide margin, but 486 on 30 bins is far from a
fit: the density is zero below x = 0.22 and has bumps near 0.6, 1.4 and 2.3. The
lowest zero is more concentrated than USp allows: P(x₁ > 0.5) is 0.890 against 0.795,
P(x₁ > 1.2) is 0.093 against 0.110. Finite N moves USp(2N) the other way on both
counts, and a likelihood fit over N runs to the edge of its grid.

The explicit formula says why. For an even g with ĝ of compact support,
Σ_(γ>0) g(γ) = ∫₀^∞ g(t) θ′(t)/π dt − (1/2π) Σ_n c(n) n^(−1/2) ĝ(log n), where
c(p^m) = log p · (1 + 2cos 2mθ_p) and 2cos 2mθ_p = λ_f(p^(2m)) − λ_f(p^(2m−2)). With
g a Jackson kernel (sinc⁴, so ĝ is a cubic spline with support s in units of the mean
spacing) the sum is finite. Averaging over a family only needs the family means of
λ_f(p^(2j)). The diagonal of Petersson's formula gives δ(n, 1), with nothing fitted.
For the natural average Serre's Plancherel measure gives p^(−j), and the trace
formula shows the natural mean of λ_f(p²) approaching 1/p like 1/k (−0.020 over
weights 100 to 200, −0.005 over 400 to 800, p = 2).

Two tests close the loop exactly. One form's zeros reproduce its own explicit formula
to 1e−5. All the zeros of weights 32 and 36 reproduce the formula fed with Petersson's
exact means (harmonic weights) and with Eichler-Selberg traces (natural weights) to
1e−5. Then the measured family against the predictions, weights 302 to 500, as the
largest error over x₀ in [0, 3]:

| support s | harmonic vs δ(n, 1) | natural vs Plancherel | harmonic vs USp |
| --- | --- | --- | --- |
| 0.5 | 0.0002 | 0.006 | 0.137 |
| 1.0 | 0.0002 | 0.020 | 0.177 |
| 1.5 | 0.006 | 0.071 | 0.211 |
| 2.0 | 0.056 | 0.196 | 0.271 |
| 2.5 | 0.187 | 0.384 | 0.352 |

Up to support 1 the diagonal term explains the family to the noise of the tail
correction, and it is still within 0.006 at 3/2, where the ILS theorem stops. Past
that the off-diagonal Kloosterman terms carry real weight and the diagonal stops
working, the same Bessel transition as at weight 60 above. The USp limit is off by
0.14 to 0.35 throughout: at these weights 1/log of the conductor is about 0.16, and
the lower-order terms are that size.

```python
from zeta_explorer.hecke import eigenforms, trace
from zeta_explorer.symfamily import family, harmonic_weight, predicted, sato_tate, smoothed

F = eigenforms(24)                   # two forms, a2 = 540 ± 12√144169
sum(f.lam[0] for f in F) * 2**11.5   # 1080.0 = trace(24, 2)
fam = family(range(300, 320, 2))     # 252 forms with their zeros below x = 3
smoothed(fam, [0.5], 1.0, harmonic=True)              # 0.8289
predicted(fam, [0.5], 1.0, sato_tate, harmonic=True)  # 0.8280
```

---

[All write-ups](README.md) · Next: [Murmurations](murmurations.md)
