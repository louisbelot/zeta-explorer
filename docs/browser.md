# In the browser

`web/` is a static page with no build step and no dependencies. `web/js/zeta.js`
is a port of the Python numerics: Euler-Maclaurin with Backlund's stopping rule,
the reflection formula through log χ, Stirling's log Γ, θ, Gram points, and the
Riemann-Siegel formula with C0 to C4. The Bernoulli numbers are exact BigInt
fractions. The C_k polynomials come precomputed in `web/data/rs.json`, trimmed to
the terms that still matter at |z| ≤ 1/2 (39 to 45 coefficients instead of 90; the
dropped tail changes nothing above 1e-16). Z uses Euler-Maclaurin below t = 200
and Riemann-Siegel above, same as the Python side.

The phase portrait is drawn by up to eight module workers, each rendering a band
of rows, first in 8×8 blocks and then at full resolution. A 948×474 frame of the
default view takes about 1 s on one core (2.2 μs per pixel), so it arrives in
roughly 150 ms. While the new frame renders, the old one is stretched to the new
view so panning stays smooth. The Z explorer samples Z once per pixel, takes zeros
from a table of the first 10,000 and finds the rest by sign changes and Illinois
refinement, and colors a Gram point orange when (−1)ⁿZ(g_n) < 0. At t = 10⁹ each Z
costs about 0.37 ms (12,615 terms), so the sample count is capped by a budget of
4·10⁶ terms per frame. Above 10⁸ or so the phases t·log n lose about 1e-6 radians
in doubles; the windowed evaluator would fix that, but the curve is fine for
looking at. The explicit formula keeps a running sum per x, so moving the slider
up only adds the new zeros.

Dirichlet L-functions have their own port. `web/js/characters.js` builds Conrey
characters the same way as `characters.py` (a generator per odd prime that is
primitive mod p², the ±5^k split for powers of 2) and reads off order, parity,
conductor, the Gauss sum and the root number. `web/js/lfunction.js` evaluates
L(s, χ) as q^(−s) Σ χ(a) ζ(s, a/q) with the head summed directly up to N·q,
N = 10 + ⌊|t|/π⌋, and an Euler-Maclaurin tail per residue class. The tail's
w^(1−s)/(s − 1) term is written as −log w · expm1(u)/u with u = (1 − s) log w; since
Σ χ(a) = 0 the dropped 1/(s − 1) cancels, and the first version, which skipped that
step, lost 9e-8 to cancellation at s = 1 + 1e-9. The terms χ(n) n^(−σ) are cached per
character, so one Z(t, χ) on the critical line costs 12 μs for q = 13 at t = 20,
96 μs for q = 163 and 265 μs for q = 199 at t = 100. For q ≤ 200 and |t| ≤ 1000 that
is well inside the range where the Python dispatcher also picks Euler-Maclaurin
over the smoothed approximate functional equation.

The section plots Z(t, χ) for the chosen character and, below it, the zeros with
|t| < 20 of every primitive character mod q, one row each. Z(−t, χ) = Z(t, χ̄), so a
complex pair is computed once and the second row is the mirror image. The rows go to
a pool of up to four workers: mod 163 there are 161 primitive characters and 81
distinct rows, which take 6.3 s on one thread and arrive in about 2.3 s.

Elliptic curves are the third port. `web/js/elliptic.js` follows `elliptic.py`:
the discriminant in BigInt, the conductor of a semistable curve as the product of
its bad primes, a_p from the Legendre-symbol sum over x, a_n by multiplicativity
and the Hecke recursion, the root number −Π(−a_p) over bad p, twists by the
Kronecker symbol of a fundamental discriminant d with ε(E_d) = ε(E)·χ_d(−N), the
central value or derivative from the exponential and E₁ sums, and Z(t) from the
rotated smoothed functional equation with the incomplete gamma Γ(1 + it, w) by
series or Legendre's continued fraction. The section draws Z for 11a, 37a, 389a,
5077a or any semistable curve typed in, marks the central zero with its order, and
plots L(1/2, E ⊗ χ_d) for every even twist in range, computed in two workers.

Point counting was the first bottleneck: the cubic 4x³ + b₂x² + 2b₄x + b₆ mod p
evaluated with `%` took 1.7 s for every prime below 3·10⁴. Stepping through x with
the three forward differences of the cubic (the third is the constant 24) needs
only additions and one conditional subtraction each, and takes 0.22 s. Z costs
57 ms for 400 samples of 11a on [0, 40] and 1.1 s for 624 samples of 5077a, where
the terms run to 4,000 per point and the continued fraction is slow near |w| ≈ |z|.
The twist scan takes 0.3 s for the 274 even twists of 11a with |d| ≤ 1000, of which
33 have L(1/2) = 0, the same counts as `elliptic.twists` in Python. The range in d
is cut so no twist needs more than 3·10⁴ coefficients: |d| ≤ 860 for 37a, 265 for
389a and 73 for 5077a.

Comparing with Python found a weakness on the Python side. `zeros_below` takes the
roots of a Chebyshev fit to ξ(√u) on [0, T²], and ξ falls like e^(−πt/2), so the
fit's relative error swamps the small end: at T = 20 the roots near the top are off
by up to 2e-6 for 11a and 4.7e-3 for 5077a. The low-lying statistics only use
zeros with x ≤ 3, where the fit is fine, so the library is unchanged and the
browser's reference zeros are polished with Illinois on Z instead. The JavaScript
finds zeros from sign changes, eight samples per mean spacing, and agrees with
the polished values to 1e-9.

Elliptic curves over 𝔽_q(t) are the fourth. `web/js/funcfield.js` builds 𝔽_(q^m) from
a primitive polynomial with log and Zech tables, so addition and multiplication are
two lookups each, and follows `funcfield.py` and `bsd.py` from there: the trace of
the Legendre fiber over every t ∈ 𝔽_(q^m) as a character sum, twisted by χ(D(t)), plus
the fiber at ∞; L(E, T) from the power sums by Newton's identities in BigInt and the
functional equation for the top half; the Kodaira types and Tamagawa numbers from the
valuations of e_i − e_j at each prime of D, at t, t − 1 and ∞; the odd torsion ruled
out by gcds of fiber point counts; and |Sha| · Reg from L* = L(T)/(1 − qT)^r at
T = 1/q. The traces of the Legendre fibers are shared by every twist, so a whole
family costs little more than one curve: all 345 twists of degree 4 over 𝔽₅ take
0.72 s in node, the 271 of degree 6 over 𝔽₃ take 0.60 s, and the 133 of degree 2
over 𝔽₁₃ take 0.21 s. The degree menu stops where q^(deg D + 1) passes 3200, so no
family takes more than about a second. The section shows the L-polynomial, the
eigenangles on [0, π] with the forced zeros at T = ±1/q marked separately, the fiber
table, the BSD quantities (|Sha| itself in rank 0, which is always a square), and
the rank counts of the family with the distribution of |Sha| in rank 0. The tests
compare L-polynomials, root numbers, ranks, fibers, χ and |Sha| · Reg with the Python
values on 25 twists, the eigenangles with numpy's roots to 1e-9, and the rank counts
of four whole families.

Prime races are the fifth. `web/js/race.js` takes every nonprincipal character mod q
with χ(a) ≠ χ(b), finds the zeros of its primitive inducing character below |γ| = 200
with the same Z(t, χ) sign changes as the Dirichlet section (both signs for a complex
character, since its conjugate's zeros are the mirror images), and gives each one the
amplitude 2|χ̄(a) − χ̄(b)|/|ρ|. The zeros above 200 go into a Gaussian whose variance
comes from the density of zeros, (log(qT/2π) + 1)/(2πT) per side, instead of the exact
sum through L'/L(1, χ) that `bias.py` uses. The density δ is Gil-Pelaez on
Π J₀(r t)·e^(−V t²/4), with J₀ from the midpoint rule on its integral. For the five
races in the tests δ lands within 7e-6 of Fiorilli and Martin's table, and each race
takes about 90 ms in node, zeros included. The plot is φ(q)(θ(x; a) − θ(x; b))/√x from a
sieve up to 10⁷ against the explicit formula with the first K zeros and the exact
prime-power term, which is where the bias comes from: for mod 4 it climbs from 1.50 at
x = 300 to 1.95 at 10⁵ on its way to 2. Adding the zeros one at a time with the play
button shows the curve locking onto the race. With the 122 zeros of χ₄ below 200 the
explicit formula is off by 0.16 on average over 300 ≤ x ≤ 10⁵ (0.09 with the 667 zeros
below 800), almost all of it ringing at the jumps. The share of log x where π(x; a)
leads agrees with `bias.observed_density` to all digits, 0.93028 for mod 4 up to 10⁶:
the early ties weigh a lot in log measure.

The heat flow is the sixth. `web/js/heat.js` is `heat.py`'s shifted contour: the
trapezoid sum on Im u = π/8 − δ with δ = (π/8)·min(1, 4/x), so that at x = 1129, where
H₀ is about 10⁻¹⁹⁰, the sum only has to cancel e^(δx) ≤ e^(π/2). On the real line the
two halves of the sum are conjugates, and with e^(ixu) advanced by one rotation per
node a frame of 500 points over 12,694 nodes costs 13 ms in node, plus 16 ms to tabulate
e^(tu²)Φ(u) for the new t. The section sweeps t from 0.1 to −0.1 over the seven zeros
in [1119, 1139], reports the squared gap of the close pair against 8(t − t_c), and after
t_c = −0.0614 follows the complex pair with Newton's method from the double-zero model
H ≈ (z − x_c)² − 2(t − t_c). The tests compare H_t and H_t' with `heat.py` at six points
from x = 28 to 1130 and one off the line to 1e-9 relative, the zeros of H₀ in the window
with 2γ to 1e-7, and the complex pair at t = −0.07 (1128.71721 ± 0.13140i) to 1e-8.

`python -m zeta_explorer.site` writes the three data files: the trimmed
Riemann-Siegel coefficients, the first 10,000 zeros, and the spacing histogram and
pair correlation of 40,000 zeros from n = 10¹² (computed with `zeros_fast`), plus
the pair correlation of 2,000,000 zeros from the same place minus Montgomery's curve,
next to the Bogomolny-Keating correction, and their spacings minus the GUE law next to
the CUE correction and the rescaled kernel (66 s for all three on 16 cores). Over the
page's 50 bins the pair residual has χ² 324 against zero and 46 against the prediction;
the spacing residual has 981 against zero, 589 against the CUE correction and 83
against the rescaled kernel.
A test checks that the committed coefficients and the first 200
zeros still match what the code produces.

The JavaScript has its own tests under `web/test`, run with `node --test`. They
compare ζ at 18 points across the plane, Z at 13 heights, θ, Gram points and the
first 29 zeros with mpmath values stored in `reference.json` (written by
`reference.py`), check that the live zero finder agrees with the table, and check
the explicit formula against the Python version and against ψ(x) itself.

Those tests caught a real bug in the Python zero table. `zeros_between` stopped
the Illinois iteration once a step fell below 1e-12 relative, which is 1e-8 in
absolute terms at t = 10⁴. The stopping step is usually much larger than the
remaining error, but not always: 635 of the first 10,000 zeros were off by more
than 5e-10, the worst by 4.5e-9. `first_zeros` now refines to 1e-15 relative and
28 zeros sampled across the table agree with mpmath's `zetazero` to 3e-11. Just above t = 200 the
Riemann-Siegel truncation error (3e-9 in Z) still limits zeros to about 1.5e-9.

---

[All write-ups](README.md)
