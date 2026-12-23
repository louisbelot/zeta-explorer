# zeta-explorer devlog

## 2026-10-18: Kickoff, Riemann-Siegel numerics

- Scaffold: hatchling `src/` layout, ruff, GitHub Actions on Python 3.10 and 3.12.
  Dependencies: numpy, mpmath (reference values), matplotlib optional.
- `riemann_siegel.py`: theta from Stirling's series (plus its derivative), the
  C0 correction with its removable singularities handled, Z(t) from the
  Riemann-Siegel main sum + C0, and mpmath wrappers for reference values.
- `zeros.py`: sign-change scan + Illinois refinement, and Gram points via Newton.
- `plot.py`: Z(t) with zeros marked; rendered to `docs/img/z_function.png`.

Checks:

- theta matches mpmath's `siegeltheta` to 4e-13 from t = 10 to 1e5.
- All 29 zeros below t = 100 match `mpmath.zetazero` to 1e-9.
- Riemann-Siegel error / (2π/t)^(3/4) is flat at about 0.030 over [20, 5000],
  confirming the theoretical decay; the test uses 0.035 as the bound.
- Gram points g_0..g_2 match published values, and theta(g_n) = nπ up to n = 1e5.

Design notes:

- Web zeta visualizers are rare (mostly Wolfram or desktop apps), and implementing
  Riemann-Siegel from scratch is very doable, so that's the showpiece.
- First plot draft labeled the first three zeros, but the labels collided with
  the curve at every crossing; dropped them and listed the values in the README.

Next: higher Riemann-Siegel corrections C1 to C4, then mark
Gram points on the Z plot.

## 2026-10-18 (later): cleanup pass

Cut the module docstrings in `riemann_siegel.py` and `zeros.py` down to a line or
two, since the README already walks through the math, and dropped comments that
only restated the next line. The comments left in the Illinois loop and the Gram
point Newton step explain why those tricks work. Shortened two test names.

Also fixed a README mistake: Z at t = 10⁶ needs 398 terms, not 399
(floor(sqrt(10⁶/2π)) = floor(398.94)). No behavior changes, same 32 tests.

## 2026-10-20: Riemann-Siegel C1 to C4, own zeta, Gram's law, Turing's method

Built:

- `riemann_siegel.py`: theta and Z now take arrays. The main sum builds a
  chunked (t, n) phase matrix and masks n > N(t) per row. Z gets the corrections
  C0 to C4 (`z_rs(t, corrections=4)` is the default). Each C_k is a Taylor
  polynomial in p - 1/2, computed at import from a 110-digit series division of
  Psi(1/2 + z) = -cos(2pi z^2 - 5pi/8) / cos(2pi z). This replaced the old C0
  with its L'Hopital special case.
- `zeta.py`: exact Bernoulli numbers, complex log-gamma (shift past |z| = 15,
  then Stirling), Euler-Maclaurin with Backlund's error bound, and the
  functional equation for Re s < 0 with chi assembled in log space.
- `gram.py`: sign-safe Z at many points, Gram's law, Gram blocks, a Rosser's
  rule checker that refines sampling until it finds enough sign changes, and
  summary stats.
- `turing.py`: Brent's form of Turing's method with Lehman's constants.
  `verify_zeros(T)` proves N(g_n) = n + 1 for a good Gram point g_n >= T.
- Plots: Gram points on Z (bad ones flagged) and the Riemann-Siegel error per
  correction order. Both rendered and checked by eye.

Checks:

- C1 to C4 match mpmath's numerical derivatives of Psi to 1e-15.
- max |error| t^((2k+3)/4) over [200, 2000]: 0.119, 0.052, 0.0090, 0.029, 0.015
  for k = 0..4, about the same over [20, 200]. Past t ~ 3000, C3 and C4 hit a
  ~3e-11 floor from double-precision phases (θ - t log n is ~1e5 rad).
- zeta vs mpmath: relative error < 1e-12 on 300 random points in
  |Re s| <= 30, |Im s| <= 200. zeta(1 - 2k) matches -B_2k/2k to 1e-13. The
  Backlund bound holds and is within 50x of the true error in every test case.
- Gram's law first fails at n = 126 (matches Hutchinson). Up to n = 100,000,
  88.9% of Gram points are good, and the block lengths are 78,694 / 9,445 / 778 /
  19 / 1 for lengths 1 to 5. No Rosser violations.
- verify_zeros(100000): N(g_138068) = 138,069, with K = 2 blocks, in 9 s. That
  matches mpmath's nzeros. Smaller heights are cross-checked in the tests.

Design notes:

- Ran the corrections through a Taylor series instead of closed-form
  derivatives because Psi^(12) by hand is hopeless and Psi is entire. The
  series division is ill-conditioned (poles of 1/cos at |z| = 1/4), so it
  needs extended precision once, at import; evaluating the polynomials is
  plain doubles.
- I couldn't find Gabcke's constants online to cite, so the README reports the
  measured constants only.
- Lehman's integral bound is stated for t > 168 (Trudgian notes the 168 is
  probably a misprint and smaller would do), so verify_zeros never starts below
  168.
- A sign of Z is only trusted from z_rs when |Z| > 1e-6, roughly 100x the
  C4 error at t = 200. Smaller values get recomputed with mpmath.
- Slip: the `plots` commit went in with a failing test (my shell chain checked
  the exit code of `tail`, not pytest). Fixed in the next commit, `fix`.

Next: functional equation demos (they now just need a plot since
chi exists), then domain coloring of the strip with a vectorized zeta, then
spacing statistics vs GUE.

## 2026-10-22: zeta on arrays, phase portrait, continuation, zero spacings vs GUE

Built:

- `zeta.py`: `zeta`, `chi` and `loggamma` take arrays of any shape. Each point
  keeps its own N, the Dirichlet head is a chunked masked matrix, and the
  Euler-Maclaurin loop shrinks its index set as points meet their Backlund
  bound. Scalar calls go through the same code. Added `xi(s)`.
- `continuation.py`: partial sums of the Dirichlet series, the alternating eta
  series and the Euler-Maclaurin corrected sum.
- `zeros.py`: `illinois_many`, a vectorized Illinois method that retires each
  bracket once it converges (relative tolerance, since an absolute 1e-10 is
  below one ulp of t past 10⁶).
- `spacing.py`: `zeros_between(n_lo, n_hi)` brackets every zero between two good
  Gram points (refining Gram blocks until Rosser's count is met) and refines all
  brackets together; unfolding with θ/π; the GUE gap probability as a Fredholm
  determinant with Gauss-Legendre (Bornemann's method); the spacing density and
  CDF from a Chebyshev interpolant of E(s); Wigner surmise; Montgomery's pair
  correlation; an empirical pair correlation with no edge bias; KS distance.
- Plots: phase portrait of the strip, the spiral of ζ(1/2 + it), the three
  partial sums, and the spacing histogram with pair correlation. All four
  rendered and checked by eye; moved two legends and a label off the data.

Checks:

- Array zeta vs mpmath on 2,000 random points (|σ| ≤ 30, |t| ≤ 200): max
  relative error 2.9e-13. Array vs scalar calls agree to 1e-15 relative.
- ξ against mpmath to 1e-12, ξ(0) = ξ(1) = 1/2, ξ(2) = π/6, symmetry, real on
  the line.
- E(s) matches 1 − s + π²s⁴/36 − π⁴s⁶/675 for small s; 20 and 60 nodes agree to
  1e-12. p(s) agrees with 30-digit mpmath derivatives to about 3e-10, integrates
  to 1 with mean 1, variance 0.17999.
- 300 random 120×120 GUE matrices: KS distance to the sine-kernel CDF 0.0044,
  to Poisson 0.28.
- zeros_between(1000, 1060) gives zeros 1002 to 1061, matching `zetazero` to
  1e-8. Near n = 10⁷ it finds exactly 100,000 zeros between g_n and g_(n+100000)
  in 18 s.
- Spacings of 100,000 zeros at n = 10⁵, 10⁶, 10⁷: variance 0.1636, 0.1668,
  0.1693; KS distance to GUE 0.0174, 0.0138, 0.0110.
- Phase portrait grid (594,000 points): 1.05 s vectorized, 6.5 s for a loop over
  the old scalar zeta.

Design notes:

- The price of one code path: a single scalar zeta call went from about 11 µs to
  about 200 µs, mostly numpy overhead in the Euler-Maclaurin loop. Nothing hot
  calls zeta one point at a time, so I kept one implementation.
- E''(s) by Chebyshev differentiation loses about 6 digits near s = 0 (the
  derivative of a degree-80 series amplifies errors by deg² per order), which
  still leaves p(s) good to 1e-9. The CDF is clamped to 1 and the density to 0
  past s = 6, where E(6) ≈ 2e-20.
- The first draft used an absolute tolerance in the vectorized root finder and
  none of the brackets converged at t = 6·10⁵. Switched to relative.
- The zeros are more regular than GUE at these heights. The variance and KS
  numbers move toward GUE with height, matching the finite-height picture of
  Bogomolny and Keating (effective matrix size log(t/2π)/√(12Λ), about 3 at
  t = 5·10⁶). The dip in the pair correlation at 0.3 < u < 0.9 is about −0.013 at
  all three heights, so this range is too short to see it move.

Next: an animation sweeping σ across the strip, then the explicit formula
rebuilding π(x) from the zeros, then Lehmer pairs (the closest zeros found by
zeros_between are a natural place to start).

## 2026-10-23: explicit formula, Lehmer pairs, value distribution

Built:

- `spacing.first_zeros(n)`: the first n zeros, mpmath sign scan below the good
  Gram point g_79 and `zeros_between` above it, with a count check at the seam.
- `explicit.py`: complex Ei from scratch (series, E1 continued fraction with a
  depth that depends on |w|, asymptotic series past |w| = 40), li, Riemann's R
  from the Gram series, a sieve for π and ψ, Möbius, the tail integral by
  Gauss-Laguerre, and the explicit formulas for ψ(x), J(x) and π(x) from a list
  of zeros.
- `lehmer.py`: the Csordas-Smith-Varga sum g for every consecutive pair (exact
  over a window of neighbors and mirrored negative zeros, closed-form smooth
  density outside it), the Lehmer test Δ²g < 4/5, and the resulting lower bound
  on the de Bruijn-Newman constant.
- `values.py`: extrema of Z between zeros by vectorized golden section, running
  records, random samples of log|Z|, exact CUE cumulants from polygamma sums and
  the CUE density by Fourier inversion of the Keating-Snaith product.
- Plots: π(x) and ψ(x) − x rebuilt from 10, 100 and 1000 zeros, Lehmer's pair
  with a zoom, and the log|ζ| histogram against CUE and Selberg. All three
  rendered and checked by eye; the first drafts had a missing 1000-zero curve
  and colliding tick labels on the zoom, both fixed.

Checks:

- Ei vs mpmath on 2,851 random points: max relative error 1.5e-15. R(x) and li(x)
  to 1e-13, the tail integral to 1e-10 against mpmath quadrature.
- With 1000 zeros: π(x) within 0.033 on the half-integers up to 100.5 and rounds
  correctly on 1000.5 to 1099.5; ψ within 0.148. 100 zeros are 4 to 6 times worse.
  At a prime both formulas land on the midpoint of the jump.
- g against an independent formula from the Hadamard product of Ξ (Z', Z'', Z'''
  from mpmath at the zeros): relative error about 3e-6.
- 29 Lehmer pairs below t = 1000, matching Stopple (2017). Near t = 10⁶, 7,384 of
  114,660 pairs, against Stopple's 7,398 of 114,661. Lehmer's pair at 7005 gives
  λ = −7.112e-4, and the maximum of Z between its zeros sits at 7005.0818554, next
  to Stopple's ζ' zero at 7005.08185555. The van de Lune pair's published Δ gives
  −5.894e-9 against the published −5.895e-9.
- Z extrema have |Z'| < 1e-6 by mpmath; the record |Z| below 10⁵ is 28.216 at
  t = 77,403.722.
- CUE: cumulants vs mpmath polygamma to 1e-13; the density integrates to 1 and
  reproduces κ₂, κ₃; 20,000 Haar unitaries of size 12 fit the density within 0.015.
- log|Z| at T = 2π·e^N for N = 8 to 16 (200,000 samples each): variance 1.73 to
  2.09, CUE 1.83 to 2.18, Selberg 1.14 to 1.44.

Design notes:

- li(x^ρ) has to be Ei(ρ log x). The principal branch of li at the complex
  point x^ρ is wrong once γ log x > π, which is almost always.
- The continued fraction for E1 needs over 200 terms near the negative real
  axis at |z| = 10, and the series loses e^(0.3|w|) digits within π/4 of the
  positive real axis. Rather than paper over that wedge, `ei` raises there. The
  explicit formula only evaluates near the imaginary axis.
- The Lehmer bound is stated for zeros of H₀, which are 2γ. Plugging γ straight
  into the formula gives −1.78e-4 for Lehmer's pair instead of −7.11e-4. The
  1993 paper's van de Lune numbers (λ ≈ −Δ²/8 in x units) settled the
  convention. Stopple's paper writes the definition in γ, which is fine for Δ²g
  but not for λ.
- Negative zeros matter at the bottom: for the first pair they are 14% of g
  (0.0229 of 0.1644). They are summed exactly over the first 500 zeros.
- The zeta variance sits 0.07 to 0.10 below CUE at every height. That's
  presumably the arithmetic factor from small primes, which I haven't derived, so
  the README just reports it.
- An mpmath `zetazero(6709)` call ran for minutes, so the reference g uses
  `findroot` on `siegelz` started from our own zeros instead.

Next: an animation sweeping σ across the strip, then the 3D |ζ| landscape, then
a first static web page with precomputed zeros and the explicit-formula curves.

## 2026-10-23 (afternoon): fast multi-evaluation of Z, the 3D landscape, the σ sweep

Built:

- `multieval.py`: `nufft`, a type-1 nonuniform FFT by Gaussian gridding (2x
  oversampled grid, spreading width from the tolerance, deconvolution by
  e^(τk²)); `fft_size`, the next 5-smooth length; and `ZWindow`, a simplified
  Odlyzko-Schönhage evaluator. The window computes the Riemann-Siegel main sum on
  an evenly spaced grid with one NUFFT, interpolates between grid points with a
  Gaussian-windowed sinc, and adds the C0 to C4 remainder. `zeros_fast(n_lo, n_hi)`
  runs the Gram-block zero finder on top of it.
- `riemann_siegel.py`: split out `theta_tail` and `rs_remainder` so the window
  can reuse them.
- `spacing.py`: the Gram-block logic became `gram_block_zeros(g, n0, sample,
  refine)` so it works with any Z. It now handles Rosser violations by merging a
  short block with the previous block and then the following ones.
  `illinois_many` takes an absolute tolerance.
- Plots: `plot_landscape` (log|ζ| as a 3D surface), `sweep_sigma` (an animation
  of ζ(σ + it) as σ crosses the strip, saved as a GIF), and `plot_multieval`
  (accuracy and cost against the direct sum). All three rendered and checked by
  eye.

Checks:

- NUFFT against the direct sum: error below tol·Σ|c| for m = 64, 250, 1000 and
  tol = 1e-6, 1e-10, 1e-13.
- Window against mpmath `siegelz`: 2e-13, 8e-14, 3e-13, 2e-13, 1e-13 at
  t = 10⁴, 10⁶, 10⁸, 10¹⁰, 10¹². The direct sum at the same points: 1e-11, 3e-9,
  5e-7, 6e-5, 3.5e-3. Also exact on both sides of a jump in N at t = 2π·200².
- All 10⁴ zeros in Odlyzko's table for n = 10¹² + 1 to 10¹² + 10⁴: max difference
  2.8e-9, RMS 7e-10, in 2.5 s. The numbering matches the Gram-point count.
- Spacing statistics recomputed at n = 10⁷ with the window match the old row
  exactly (0.1693, 0.0110, −0.013), in 11 s instead of 18 s.
- Rosser violations: none in 100,000 Gram intervals from n = 10⁹, four from
  n = 10¹². A synthetic Z with a borrowed pair of zeros tests the merge, and one
  with a missing pair tests the error.

Benchmarks (this machine, 20,000 points per height, after the window is built):

| t | N | direct sum | window | window build |
|---|---|---|---|---|
| 10⁶ | 399 | 7.4 μs | 2.6 μs | 0.01 s |
| 10⁸ | 3,989 | 58 μs | 2.5 μs | 0.03 s |
| 10¹⁰ | 39,894 | 795 μs | 2.6 μs | 0.25 s |
| 10¹² | 206,393 | 7.7 ms | 2.6 μs | about 1.3 s |

Design notes:

- Precision was the bigger win. t·log n is ~10¹³ rad at t = 10¹², so a double
  phase is off by ~10⁻³. The window computes t₀ log n mod 2π and θ(t₀) once in
  mpmath and works in the offset u = t − t₀ from then on. θ(t₀ + u) − θ(t₀) is
  written with log1p so no term is large. Zeros and Gram points come back as
  offsets, since a double near 2.7·10¹¹ only resolves 6e-5.
- Interpolation error: with sampling at α = 2β, a sinc of bandwidth α and a
  Gaussian window with ε² = (α − β)/(Kδ), both the spectral leakage and the
  truncation are e^(−πK/4). K = 36 for 1e-12, and the bound
  e^(−9π) = 5e-13 sits just above the measured 1e-13 to 3e-13.
- Gaussian gridding needed w = 15 grid points on each side for 1e-13. The
  exponential-of-semicircle kernel FINUFFT uses would need fewer, but its
  Fourier transform has no closed form, and spreading is not the bottleneck
  here. The mpmath phases are: about 1 s of the 1.3 s build at 10¹².
- When N changes inside a window the grid uses the larger N and subtracts the
  last term directly where t is below 2πN². That beats splitting the window.
- zeros_fast's profile at 10¹² is now dominated by `np.polyval` in the
  degree-90 remainder polynomials, which get called on small arrays many times
  during root refinement.
- The first landscape drafts plotted |ζ| capped at 4 or 5. The pits at the zeros
  were hidden behind the front of the surface, and the cap made a flat yellow
  plateau. log₁₀|ζ| clipped to [−1.5, 1], with the zeros added to the t grid,
  fixed both. Viewing from higher up floated the zero markers off the surface,
  so the camera stays at 42°.
- The sweep uses σ = 0.5 + 0.4·sin³ so the animation pauses near the critical
  line; with a plain sine it rushed through σ = 1/2 in one frame.

Next: a static web page with precomputed data, then ζ in the browser with a
canvas domain coloring. Shrinking the remainder polynomials (degree 90 is far
more than doubles need) would speed up zeros_fast.

## 2026-10-26: the browser version

Built:

- `site.py`: writes `web/data/` (the C0 to C4 polynomials trimmed for |z| ≤ 1/2,
  the first 10,000 zeros, and spacing and pair-correlation histograms for 40,000
  zeros from n = 10¹²) with `python -m zeta_explorer.site`. 13 s.
- `web/js/zeta.js`: ζ(s) by Euler-Maclaurin plus reflection, log Γ, θ, Z by
  Euler-Maclaurin below t = 200 and Riemann-Siegel above, Gram points, Illinois,
  and a sign-change zero finder. `explicit.js`: sieve, ψ(x), and the explicit
  formula as a running sum over zeros.
- The page: a phase portrait rendered in bands by module workers (coarse pass,
  then full resolution), a Z(t) explorer with table and live zeros and Gram points
  colored by Gram's law, the explicit formula with a slider and a play button,
  and the spacing and pair-correlation charts at height 10¹². Light and dark
  themes, pan and pinch on touch.
- CI: a node job runs `npm test` in `web/`, and a Pages workflow deploys
  `index.html`, `style.css`, `js/` and `data/`.

Checks:

- 24 node tests. ζ against mpmath at 18 points from σ = −10 to 4 and |t| ≤ 100
  (1e-12 relative), Z at 13 heights up to 10⁶ (1e-12 below 200, 1e-8 above), θ and
  Gram points to 1e-12 relative, the first 29 zeros and zeros 1990 to 2000 to
  1e-10 and 1e-9, the table against the live finder near t = 9800, and ψ from 100
  zeros against the Python function to 1e-9.
- Python: the trimmed coefficients differ from the full degree-90 polynomials by
  less than 1e-16 on [−1/2, 1/2]; the committed data match the generator.
- Looked at the page in light and dark mode at desktop width and at 375 px.

Bug found on the way: the JS zero finder disagreed with the Python table by 2e-9
near t = 9800, and mpmath sided with the JS. `zeros_between` stops when the
Illinois step drops under rtol·t, which is 1e-8 at that height, and sometimes the
error at that point is still a few 1e-9. 635 of the first 10,000 table zeros were
off by more than 5e-10 (worst 4.5e-9). `first_zeros` now asks for 1e-15 relative,
and a sample of 28 zeros matches `zetazero` to 3e-11. The JS Illinois uses an
absolute tolerance plus a few ulps for the same reason. A regression test uses
three of the zeros that used to be wrong.

Design notes:

- Workers instead of WebGL. A float32 shader would get ζ at t = 50 to about four
  digits (t·log n is already 160 radians there), and doubles in workers are fast
  enough: 2.2 μs per pixel, about 150 ms for a 948×474 frame on 8 workers. Each
  worker gets one band at a time from a queue, and a new view replaces the queue,
  so dragging never piles up stale work.
- Scroll zoom only kicks in after the plot has been clicked (or with a pinch,
  which browsers send as ctrl+wheel). Otherwise scrolling down the page got stuck
  on the first canvas.
- The log n and n^(−1/2) tables in the Riemann-Siegel sum are cached and grown on
  demand. At t = 10⁹ Z is still 0.37 ms, so the explorer budgets 4·10⁶ terms per
  frame and samples less often up there.
- The JS keeps Riemann-Siegel from t = 200 like the Python side. Its error there is
  3e-9, which shows up as a 1.5e-9 shift in zero 81; moving the switch up to 1000
  would cut that to about 1e-10 for a few hundred extra terms per point.

Next: math notes for the page (how each piece is computed, with the formulas), a
GIF of the explicit-formula animation for the README, then a PyPI release.

## 2026-10-27: Dirichlet L-functions and low-lying zeros

Built:

- `characters.py`: Dirichlet characters with LMFDB's Conrey labels. Odd primes use
  the least primitive root mod p² (10 for p = 40487, where 5 fails mod p²), powers
  of 2 use ±5^a. Values are stored as integer numerators over the order, so real
  characters are exactly real and products are exact. Conductor, inducing primitive
  character, parity, Gauss sum, root number. Also the Kronecker symbol, fundamental
  discriminants, quadratic characters, class numbers of imaginary quadratic fields
  from reduced forms, and fundamental units of real quadratic fields from the
  continued fraction of (1 + √d)/2 or √(d/4).
- `lfunction.py`: L(s, χ) anywhere, by Euler-Maclaurin per residue class for σ ≥ 0
  and the asymmetric functional equation for σ < 0; imprimitive characters as the
  primitive one times Euler factors. θ(t, χ) and the Hardy Z function, zeros by sign
  changes plus Illinois, and `count_zeros_box`, an argument-principle count over
  −1/2 ≤ σ ≤ 2, |t| ≤ T. `verify_zeros` compares the two counts and refines the grid
  when they disagree.
- `lowlying.py`: zeros unfolded by θ(t, χ), one-level densities for quadratic
  characters and for all characters mod a prime, and W_USp.
- Plots: Z(t, χ) for three characters, the zeros of all primitive L-functions mod
  31 with conjugate pairs side by side, and the one-level density and first-zero
  histograms. All three rendered and checked by eye; the density chart needed its
  legend moved off the peaks.

Checks:

- Against mpmath's `dirichlet`: ten characters up to q = 40, random points with
  −15 < σ < 15 and |t| < 80, worst relative error 5e-14. At t = 2000 within 1e-10.
- Against LMFDB (queried live once, values hardcoded in the tests): first three
  zeros of 3.2, 4.3 and 5.2 within 2e-15, and the root angle of 5.2.
- Generalized Bernoulli numbers L(1 − k, χ) = −B_(k,χ)/k, exact trivial zeros, the
  functional equation with mpmath's log Γ, χ_q(m, ·)χ_q(n, ·) = χ_q(mn, ·) and the
  symmetry χ_q(m, n) = χ_q(n, m), character orthogonality, the primitive count
  Σ μ(q/d)φ(d), and Euler's criterion for the Kronecker symbol.
- Class number formula: imaginary fields for every fundamental −2000 < d < 0 (max
  error in h 2e-14), real fields land within 4e-15 of an integer for every
  fundamental d < 2000.
- `verify_zeros(χ, 30)` for all 1,815 primitive characters of conductor 3 to 100:
  80,838 zeros, every box count matched, 342 s.

Bug found on the way: the first run of that sweep reported four mismatches, two
conjugate pairs mod 59 and mod 67, with two more zeros in the box than on the line.
χ₅₉(9, ·) has zeros at 14.636869 and 14.662140, 0.025 apart, and |Z| reaches only
0.0011 between them; the grid at 1/8 of the mean spacing (0.11) stepped over both.
mpmath agrees on the signs. `verify_zeros` now doubles the density until the counts
match, and a test pins that pair.

Design notes:

- The integral term of each Hurwitz tail is (N + a/q)^(1−s)/(s − 1). The 1/(s − 1)
  parts cancel over a because Σχ(a) = 0, so the code writes the term as
  −log(w)·expm1(z)/z with z = (1 − s)·log w and never forms them. L(1, χ) needs no
  limit, and the finite difference of L at 1 ± 1e-9 matches mpmath's derivative to
  1e-6.
- I first assumed the inducing character of χ_q(n, ·) has label n mod f. That holds
  for conductors p but not for higher prime powers or powers of 2: with n = g^a and
  a = p^(e−f)·a', the inducing label is g^(a') mod p^f. χ₂₇(8, ·), (10), (17), (19)
  are counterexamples. The test now checks the defining property instead.
- Unfolding by θ only works when θ increases from 0. θ'(0) has the sign of
  log(q/π) + ψ((1/2 + κ)/2), and ψ(1/4) = −γ − π/2 − 3 log 2 ≈ −4.23, so even
  characters need q ≥ 216. `low_zeros` checks this up front.
- The cost is about q·(10 + |t|/π) terms per value, fine for q in the thousands at
  small t (0.07 s per character mod 2003, 0.13 s per quadratic character) but the wrong shape for
  large conductors.

Low-lying zeros (2,433 quadratic characters with 2000 ≤ |d| ≤ 6000, 2,001 characters
mod 2003, 8 minutes): the mod-2003 family is flat to within 0.14 in every bin, and
the quadratic family has 0.029 zeros per unit x in [0, 0.1] against 0.022 for W_USp.
4.0% of quadratic L-functions have a zero below x = 0.2, 19.7% mod 2003. The
quadratic density also oscillates with period 1, peaking near half-integers. That is
Gram's law for real characters: ε = 1 puts the zeros of the n = 1 term, cos θ, at
half-integer x, and complex characters average it out through their root numbers.

Next: an approximate functional equation so L costs O(√(q·t)), which would let the
family runs reach conductors near 10⁵, and the ratios-conjecture lower-order terms
drawn on the quadratic chart.

## 2026-10-29: Smoothed approximate functional equation

Built:

- `afe.py`: L(s, χ) for primitive χ inside the critical strip from the rotated
  theta integral, two sums of incomplete gamma terms with N ≈ √(43q|t|/6π) terms
  each. `gammaincc(z, w)` is the regularized upper incomplete gamma for complex z
  and w: power series below |w| = |z| + 1, Legendre's continued fraction (modified
  Lentz) above, with converged entries dropped from the working set.
- `dirichlet_l` now chooses per point between Euler-Maclaurin and the AFE with a
  cost model, and `method="em"` forces the old path. The Gauss sum is cached on the
  character, since θ(t, χ), Z and the AFE all need ε and it costs O(q).
- Plots: cost per value against q and t for both methods, and the quadratic
  one-level density at |d| ≈ 4·10³, 2·10⁴ and 10⁵ with the excess near the origin
  against 1/log|d|. Both rendered and checked by eye. The first version of the scale
  chart silently drew two of the three families (a two-color palette zipped with
  `strict=False`); the zip is strict now.

Checks:

- `gammaincc` against mpmath at 80 random points, |Im z| ≤ 300, |w| from 1e-4 to
  1e3: within 1e-11. Q(1, w) = e^(−w) and the recurrence in z.
- L against mpmath's `dirichlet` at random strip points, |t| < 200, nine characters
  up to q = 97: below 1e-12 relative. A wider run with 110 points had a worst error
  of 2e-13.
- Rotation independence: allowing 1.5, 3 or 6 e-folds of loss at q = 1009 changes L
  by less than 2e-12 at t up to 400. This is the check I trust most, because a
  sign or normalization mistake in the formula would make the answer depend on φ.
- AFE against Euler-Maclaurin at q = 2003 (1e-11), zeros of χ₁₀₀₀₇(2, ·) both ways
  (1e-10), and 7e-14 at q = 100003, t = 10.
- Rerunning the old 2000 ≤ |d| ≤ 6000 family through the new dispatch reproduces
  the previous numbers exactly: 0.029 and 0.37 zeros per unit x in the first two
  bins, 4.0% with a zero below x = 0.2.

Benchmarks (one value of L(1/2 + it, χ), 8 points averaged, this machine):

| | Euler-Maclaurin | AFE |
|---|---|---|
| q = 101, t = 10 | 0.11 ms | 1.08 ms |
| q = 1009, t = 10 | 0.61 ms | 1.21 ms |
| q = 10007, t = 10 | 5.45 ms | 1.45 ms |
| q = 100003, t = 10 | 57.3 ms | 1.99 ms |
| q = 10007, t = 1000 | 98.3 ms | 11.5 ms |

The AFE has a floor of about 1 ms from Python overhead per point (two kernels, two
log Γ), which is why small q stays on Euler-Maclaurin.

Design notes:

- The rotation angle comes from how much growth is allowed: |t|θ/2 = 3, so terms
  are at most e³ times the answer. Doubling the allowance would cut N by √2 and
  cost another 1.3 digits; 3 kept every check below 1e-12.
- n^(−s)·w_n^z = n^κ·(π/q)^z·e^(izφ). Writing the smooth part this way means no
  term ever computes the t·log n phase, which is the largest rounding error in the
  Euler-Maclaurin path.
- The two normalizations e^(−log Γ(z)) and the e^(−φ Im z) inside each sum are huge
  and tiny at large t (e^(±7800) at t = 10⁴), so they are combined in one exponent
  before calling exp.
- The AFE is only used for 0 < σ < 1. Near s = 0 and s = 1 log Γ of z or z' goes
  to a pole and the series part cancels; the strip edges were checked against mpmath
  (3e-15 near s = 0, 3e-13 near s = 1) but Euler-Maclaurin is better there anyway.
- LMFDB's API answered with a reCAPTCHA page today, so the large-conductor checks
  lean on mpmath, rotation independence and the cross-check between methods.

Low-lying zeros at larger conductors: 2,133 quadratic characters with
100000 ≤ |d| ≤ 103500 in 60 s and 2,000 characters mod 100003 in 42 s, both on 16
processes. The density on (0, 0.3] minus W_USp goes 0.199, 0.177, 0.143 (±0.023)
at |d| ≈ 4·10³, 2·10⁴, 10⁵, which a single 1.68/log|d| fits. The mod-p family is
flat to 0.17 in every bin.

Next: the ratios-conjecture lower-order terms for the quadratic family, drawn on
top of the scale chart, to see whether they account for the 1.68/log|d| excess.

## 2026-11-04: Ratios-conjecture lower-order terms and the lowest zero

Built:

- `ratios.py`: the Conrey-Snaith one-level density for quadratic characters,
  ρ_d(x) = 1 + Re B(t)/θ'(t) with B = ζ'/ζ(1 + 2it) + A'(it; it) − e^(−2iθ)ζ(1 − 2it)A(−it; it),
  evaluated per discriminant and averaged over the family. ζ'/ζ comes from the
  trapezoidal rule for the derivative of (s − 1)ζ(s) on a circle of radius 1/4,
  so it is accurate right next to the pole. A(−it; it) simplifies to
  Π (p² − p^(2it))/(p² − 1), summed as logs.
- `rmt.py`: Fredholm determinants with Bornemann's Gauss-Legendre Nyström method,
  limit kernels for the sine process, USp and SO(even), and the finite USp(2N) and
  SO(2N) kernels in unfolded units. The lowest-eigenvalue density comes from the
  resolvent at the endpoint, −E' = E·R(s, s), and `fit_symplectic_n` does a
  maximum-likelihood fit of N with a likelihood-ratio interval.
- `digamma` next to `loggamma` (same Stirling shift), and a public `primes`.
- Plots: the scale chart now carries the ratios prediction for the same characters
  and the predicted excess out to D = 10⁶⁰, and a new lowest-zero chart compares
  the histograms and the log-scale gap probability with USp, SO(even) and fitted
  USp(2N). Both rendered and checked by eye.

Checks:

- ζ'/ζ against mpmath at six points including 1 + 0.01i: within 1e-13 relative.
  The Laurent constant γ at u = 10⁻⁶.
- A'(0; 0) = −ζ'(2)/ζ(2) = 0.5699610 to 2e-5 with primes up to 10⁶ (the tail is
  about 1/P). A(−r; r) and A'(r; r) against the unsimplified product A_D(α; γ)
  from the paper and its numerical α-derivative.
- The family assumption behind the products: among fundamental discriminants
  with |d| ≤ 30000, the share divisible by p = 2, 3, 5, 7 is 1/(p + 1) to 0.01
  and χ_d(p) is balanced.
- I derived the first-order expansion, ρ_d = W_USp + 2(γ − ζ'(2)/ζ(2))(1 − cos 2πx)/(log(|d|/π) + ψ(1/4 + κ/2)),
  and the code matches it to 0.05 (times the log) at |d| = 10²⁰⁰ for both parities.
- Fredholm: USp(2) and SO(2) closed forms to 1e-14, USp(4) and SO(4) against a
  direct 2-D Weyl integral to 1e-13, the parity split E_USp·E_SO = E_GUE(2s) to
  1e-14, Mehta's series for the GUE gap through s⁸, 2π²s²/3 near the origin, and a
  synthetic USp(6) sample from which the fit recovers N = 3.

Results on the three families from the last entry (zeros recomputed today, same
counts as before: 7,350, 6,394, 6,415):

| \|d\| | χ² ratios | χ² W_USp | excess measured | excess predicted | N_eff (95%) |
|---|---|---|---|---|---|
| 2000 to 6000 | 20.7 | 718.9 | 0.199 ± 0.023 | 0.194 | 1.75 (1.70 to 1.85) |
| 20000 to 23500 | 15.6 | 410.8 | 0.177 ± 0.024 | 0.160 | 2.05 (1.95 to 2.15) |
| 100000 to 103500 | 17.7 | 298.3 | 0.143 ± 0.022 | 0.136 | 2.30 (2.15 to 2.45) |

χ² is over 30 bins with Poisson errors. The ratios prediction accounts for the
whole 1.68/log|d| excess, the half-integer bumps and the shoulder. The mean lowest
zero is 0.594, 0.618, 0.635, against 0.783 for the USp limit and 0.598, 0.621,
0.636 for the fitted USp(2N).

Design notes:

- My first t-grid search started at t = 1 and grew by 1.5×, which is already past
  x = 3 for |d| = 10¹⁰⁰, so almost every grid point was wasted and the large-|d|
  check looked like it diverged. θ is convex for t > 0 (Re ψ grows with |Im|), so
  Newton started from the bound πx/θ'(0) comes down monotonically onto the root.
- Everything arithmetic depends only on t and the gamma factor only on parity, so
  the per-character loop is a θ evaluation and an interpolation. Dropping the
  prime cutoff from 10⁵ to 10⁴ moved the density by 6e-5 and the cost from 5 s to
  0.5 s for 2,433 characters.
- The resolvent formula for −E' avoids a finite difference, and caching the
  Gauss-Legendre nodes made the N fit four times faster (leggauss solves an
  eigenproblem on every call).
- Fitting real N uses the kernel formula outside the integers. It is smooth there,
  and N must exceed the largest data point, since USp(2N) angles fill only x ≤ N.

Next: the even orthogonal side, either quadratic twists of an elliptic curve or
real quadratic characters with the central zero statistics, so the SO(even) curve
on the lowest-zero chart has data of its own.

## 2026-11-06: Elliptic curves and the even/odd twist families

Built:

- `elliptic.py`: `Curve` from Weierstrass coefficients (b and c invariants,
  discriminant, conductor and root number for semistable curves), a_p by counting
  points with a Legendre symbol table, a_n by multiplicativity and the Hecke
  recursion, cached in power-of-two blocks. `EllipticL(E, d)` is the L-function of
  the quadratic twist, with χ_d(n)·a_n, conductor N·d² and root number
  w(E)·χ_d(−N).
- `completed(s, L, y0)`: Λ(s) in the strip from the split Mellin integral with
  incomplete gamma functions, split point y0 free. `hardy_z` uses the fact that the
  two halves are conjugate on the critical line, so it needs one incomplete gamma
  sum per point, and rotates y0 for |t| > 6/π. `central` gives L(1/2) or L'(1/2)
  from the classical e^(−n/A) and E₁(n/A) series, with `exp1` written from scratch.
- `low_zeros` and `zeros_below`: Chebyshev interpolation of P(u), where
  Λ(1/2 + it)/√w = P(t²) or t·P(t²), roots of the Chebyshev series, central order
  from the central value.
- `rmt.py`: `odd_orthogonal_n` (the SO(2N + 1) kernel), `so_angles` (Haar SO(2N)
  by QR with the sign fix and a column flip), `char_poly_at_one` and
  `excised_first`, the DHKMS excised orthogonal ensemble. `fit_symplectic_n`
  became `fit_n` with the kernel family as a parameter.
- Plots: Z(t) for 11a3, 37a1, 389a1 and 5077a1 (central orders 0 to 3), the
  central values of the even twists on the curves κc²/√d, and the lowest-zero
  histograms of the even and odd twists against SO(even), fitted SO(2N), excised
  SO(16), SO(odd) and SO(17).

Checks:

- a_n of 11a3 equal the eta product q∏(1 − qⁿ)²(1 − q¹¹ⁿ)² to n = 300; 11a1
  (isogenous) gives the same series; 37a1 matches LMFDB; Hasse bound to 3000.
- L(11a, 1) and L'(37a, 1) to 1e-14 against Cremona's values. 389a1 and 5077a1
  give central values below 1e-13 with w = +1 and −1, as their ranks 2 and 3 need.
- Λ independent of the split point to 1e-12 for two curves and two twists, and a
  wrong root number breaks that by more than 1e-3.
- First three zeros of 11a and 37a against LMFDB to 1e-11. Chebyshev zeros of five
  twists against an Illinois sign scan of Z to 1e-12.
- Waldspurger: for the 52 even twists with d ≤ 400, √(√d·L(E_d, 1/2)/κ) is an
  integer to 1e-7, and the five zeros are d = 232, 265, 273, 344, 364.
- Haar SO(8): one-level density against (2N − 1)/2π + sin((2N − 1)θ)/(2π sin θ)
  within 4.5σ per bin, lowest eigenvalue of SO(6) against the Fredholm law by KS.
  SO(3) closed form 1 − s + sin(πs)/π to 1e-14.

Results for 11a3 twists with 5 ≤ d ≤ 6000 (1,674 curves, 832 even, 842 odd):
119 even twists vanish at the center, two odd ones (d = 1393, 5777) have a triple
zero. All 832 even central values sit on κc²/√d with κ = 6.346046521, c up to 16,
worst distance from an integer 1.6e-7. For the 713 rank 0 even twists, the lowest
zero has χ² 181.6 against SO(even), 164.6 against SO(16), 158.7 against the ML
SO(2N) (N = 3.85), and 34.6 against SO(16) with the DHKMS cutoff
det(I − A) ≥ 2.188·e^(−N/2), with no fitted parameter. KS distance 0.043 against
0.181 without the cut. The odd twists' first non-central zero has mean 0.840,
above the SO(odd) limit (0.783), and an SO(2N + 1) fit hits the boundary N > max x.

Design notes:

- Λ(1/2 + it) is entire of order one, so Chebyshev interpolation in u = t²
  converges geometrically and degree 24 was enough for every twist I tried, up to
  conductor 4·10⁸. Z itself carries 1/|Γ(1 + it)|, which has branch points at
  t = ±i and would slow the interpolation, so the interpolant is for Λ.
- Working in t² factors out the parity: the central zero of an odd twist is
  divided out exactly instead of being a root the solver has to find next to the
  ones I want.
- Point counting is O(p) per prime, which is the slow part: 3.6 s for all a_n up
  to 65,536 and 15 s to 131,072. It runs once per curve and the twists reuse it.
- The family run is 1,674 independent twists, so it went through a process pool:
  343 s on 12 processes, about 2.5 s of process time per twist.
- The quadratic Dirichlet experiment wanted USp(2N) with small N. Here plain
  SO(2N) at any N fails near the origin, and the fix is a cut on the central value
  instead of a smaller matrix.

Next: a model for the odd twists. Either an excised SO(2N + 1) with a cut on the
derivative of the characteristic polynomial at 1, or the Heegner point heights
behind L'(E_d, 1/2). After that, Dirichlet L-functions in the browser.

## 2026-11-07: Chebyshev's bias

Built `bias.py`: prime races mod q from the zeros of Dirichlet L-functions, after
Rubinstein and Sarnak.

- `race(q, a, b, T)` gathers the zeros below T of one character per conjugate
  pair with χ(a) ≠ χ(b) (both sides of the axis for complex χ), the amplitudes
  2|χ(a) − χ(b)|/|ρ|, the bias c(q, b) − c(q, a) from counting square roots, and
  the exact variance of the zeros above T.
- `zero_sum(χ)` = Σ_γ 1/(1/4 + γ²) = log(q/π) + ψ((1 + κ)/2) + 2 Re L'/L(1, χ),
  from the Hadamard product of Λ. L'(1, χ) by a Cauchy integral on |s − 1| = 0.4.
- `bessel_j0` written from the midpoint rule on the integral representation.
- `Race.density()` is Gil-Pelaez on the characteristic function
  e^(iCt) ∏ J₀(r t) · e^(−V t²/4); `pdf`, `sample` and `variance` alongside.
- `Race.explicit(x)` rebuilds φ(q)(π(x; q, a) − π(x; q, b)) log x/√x from the
  zeros with Riemann's Li(x^ρ), the constant log L(0, χ) or
  log L'(0, χ) − γ − log log x, the Euler factors at p | q for imprimitive
  characters, and the k ≥ 2 Möbius terms counted directly from primes up to √x.
- `prime_race` and `observed_density` for the actual counts.
- Plots: the mod 4 race against 3,130 zeros with a zoom on the first lead change,
  and the limiting densities of five races.

Checks:

- J₀ against mpmath to 1e-14 for 0 ≤ z ≤ 80.
- L'/L(1, χ₋₄) against γ + log 2π + 2 log(Γ(3/4)/Γ(1/4)) to 1e-13.
- Σ_{γ>0} 1/(1/4 + γ²) for χ₋₃, χ₋₄, χ₋₈, χ₁₂ against Feuerverger-Martin Table
  3.2 to all six digits, and the part above T = 300 against the zero density
  (log(qT/2π) + 1)/(2πT) to 2%.
- δ for twelve races mod 3, 4, 5, 8, 12, 24 against Fiorilli-Martin Table 8 to
  six digits at T = 1000, eight of them in the tests at T = 200.
- 400,000 Monte Carlo draws of X against the Fourier density (within 4σ), the
  pdf integrating to 1 with mean C, δ(b, a) = 1 − δ(a, b), and the four N vs S
  races mod 5 equal to 1e-10.
- First lead of 1 mod 4 at 26861 (Leech), no lead for 1 mod 3 below 10⁶.
- Explicit formula against the real race for 200 ≤ x ≤ 10⁵ at T = 200: mean
  error under 0.03 for mod 4, 5 and 12.

Results: δ(4; 3, 1) = 0.9959279, δ(3; 2, 1) = 0.9990632, δ(5; 2, 1) = 0.9521746
and the most lopsided two-way race in the table, δ(24; 5, 1) = 0.9999875. One
race mod 4 at T = 1000 takes about 0.8 s, mod 24 (3,820 zeros) about 4 s. Up to
10⁸, 1 mod 4 leads after 1,940 primes and the share of log x in [10³, 10⁸] where
3 leads is 0.99894.

Design notes:

- Feuerverger and Martin (2000) print 0.952140 for the mod 5 race; this code gives
  0.952175, which is Fiorilli and Martin's 2013 value. The older paper says it
  interpolated F_T between grid points for complex characters.
- The tail is exact in variance and Gaussian in shape. The next cumulant of the
  tail is of order Σ r⁴ ~ 1/T³, which is why T = 200 already gives six digits.
- The trapezoid rule on the even analytic integrand only errs by aliasing, so the
  step is set from the spread of X (period 40σ + |C|) and the sum stops once the
  characteristic function falls below 1e-17.
- The first version of `explicit` used Ei(ρ log x) and was off by ±0.96 in E for
  the mod 5 race, with the sign flipping with T. Ei carries iπ·sign(Im z), which
  cancels between γ and −γ for real characters but not for complex ones, whose
  zeros above and below the axis differ. Riemann's Li(x^ρ) is the integral from
  −∞ and drops that constant.

Next: Dirichlet L-functions in the browser, then races with three or more
residue classes (where δ depends on the order, not just the set).

## 2026-11-07: Dirichlet L-functions in the browser

New section on the web page: pick a modulus q ≤ 200 and a primitive character by
its Conrey label, see Z(t, χ) with its zeros, and below it the zeros with |t| < 20
of every primitive character mod q, one row per character. Clicking a row plots it.

- `web/js/characters.js`: Conrey characters as exponent tables over a common
  denominator, built prime power by prime power (the least generator that is also
  primitive mod p², and the ±5^k split mod 2^e). Order, parity, conductor, conjugate
  label n⁻¹ mod q, Gauss sum, root number ε = τ(χ)/(i^a √q).
- `web/js/lfunction.js`: L(s, χ) = q^(−s) Σ χ(a) ζ(s, a/q), head summed to N·q with
  N = 10 + ⌊|t|/π⌋ and an Euler-Maclaurin tail per residue. θ(t, χ), Z(t, χ), the
  zero finder (8 samples per mean gap, Illinois refinement) and the smooth count
  (θ(T) − θ(−T))/π.
- `web/js/lzeros-worker.js` and `dirichlet.js`: the rows go to up to four workers,
  one job per conjugate pair since Z(−t, χ) = Z(t, χ̄).

Checks:

- Character values against `characters.py` for 14 moduli up to 99, order, parity
  and conductor for ten labels against the LMFDB, multiplicativity over all pairs
  mod 63, 64, 99 and 120, the count of primitive characters for eleven moduli
  (including 0 for 30), |τ| = √q, ε = 1 for every real primitive character.
- L(s, χ) at 12 points with mpmath's `dirichlet` to 1e-12 relative, L(1, χ₋₄) = π/4
  to 1e-14, Z against the Python `l_z` to 1e-11.
- Im(e^(iθ) L(1/2 + it, χ)) = 0 to 1e-11 for every primitive character mod 5, 7, 16,
  21 and 37 at five heights, and Z(−t, χ) = Z(t, χ̄).
- First three zeros of χ₃(2, ·), χ₄(3, ·), χ₅(2, ·) against the LMFDB to 1e-10, and
  the exact zero counts from the Python argument-principle check (31, 24, 24, 25
  and 15 zeros for 5.2, 7.3, 13.2, 40.3 and 99.2).
- In the browser: q = 30 says there are no primitive characters, 13.5 shows 18
  zeros below 20 with the lowest at 2.195553, the same as the Python code.

Timings (Node 24, one thread): one Z(t, χ) costs 12 μs for q = 13 at t = 20, 96 μs
for q = 163, 265 μs for q = 199 at t = 100. All 81 distinct rows mod 163 take 6.3 s
on one thread and about 2.3 s in the page with four workers.

Design notes:

- The tail term w^(1−s)/(s − 1) is computed as −log w · expm1(u)/u with
  u = (1 − s) log w, the same trick as the Python version. The dropped 1/(s − 1)
  cancels because Σ χ(a) = 0. Without it L(1 + 1e-9, χ₋₄) was off by 9e-8.
- Caching χ(n) n^(−σ) per character took the critical-line evaluation from four
  transcendental calls per term to two, but the Euler-Maclaurin tail (10 to 20
  terms per residue) costs about as much as the head, so the real speedup for the
  rows came from the conjugate symmetry and the worker pool.
- `conreyGenerator(40487)` first returned 5: the check 5^(p−1) mod p² overflowed
  doubles at p² ≈ 1.6e9. 40487 is the classic prime where 5 is a primitive root
  mod p but not mod p², so the right answer is 10; powmod now runs in BigInt.

Next: odd quadratic twists against excised SO(2N+1), then elliptic curves in the
browser.

## 2026-11-07: Odd twists against excised SO(2N + 1), and the heat flow

Built:

- `rmt.so_angles(..., odd=True)`: Haar SO(2N + 1) by the same QR recipe, dropping
  the forced eigenvalue at 1. `excised_first` takes the same flag; for SO(2N + 1)
  the product ∏(2 − 2 cos θ_j) over the free angles is |Λ_A'(1)|.
- `rmt.so_moment` and `rmt.small_value_law`: E|Λ|^s in closed form for both
  parities from Selberg's integral, and the residue at the first pole, which gives
  P(Λ ≤ ρ) ≈ (R/α)ρ^α with α = 1/2 (SO(2N)) or 3/2 (SO(2N + 1)). `binned_chi2` for
  comparing samples on fixed bins.
- `elliptic.arithmetic_factor`: the CFKRS factor a_s(E) for prime conductor, as in
  section 5 of DHKMS.
- `heat.py`: Φ(u), H_t(z) and its first two z-derivatives on a shifted contour,
  real zeros, complex Newton, `collision` (the double zero where a pair leaves the
  line), `zero_paths` (every zero in a window as t decreases, complex ones
  included), `zero_velocity` (H''/H') and `velocities` (the particle sum over a
  list of zeros plus a smooth tail).
- Plots: the odd twists against excised SO(17) with χ² against the cut, the zeros
  of H_t near the pair γ = 564.161, 564.506 with the squared gap against
  8(t − t_c), and a GIF of H_t and its zeros in the complex plane.

Checks:

- a_(−1/2)(11a) = 0.73269 with the primes below 2^14, DHKMS print 0.732728078;
  a_0 = 1; the conductor factor between the two signs is exactly (12/10)^(3/2).
- SO(3) moments in closed form to 1e-13, E Λ_A(1) = 2 for every SO(2N), Monte
  Carlo moments for both parities within 4σ, the residue against 1/(4π) for SO(3)
  and against DHKMS's Barnes-G asymptotic at N = 100, the small-value count of
  60,000 SO(9) matrices within 4σ. One-level density and first-eigenvalue law of
  the SO(2N + 1) sampler against the kernel and the Fredholm determinant.
- CFKRS dictionary on the family (N rounded per twist): the first moment of the
  even central values is 1.4812 against 1.4828 predicted, and the ±1/2 moments of
  L'(E_d, 1/2) on the odd side come out 2% from a_s(E) times the SO(2N + 1) moment.
  The s = 1 and s = −1 moments are off by 20% and 16%.
- H_0 = ξ(1/2 + iz/2)/8 to 2e-12 for real and complex z (2.6e-11 at x = 1128,
  where H = 5.4e-191), the defining integral by mpmath quadrature at 30 digits to
  1e-10 for t from −1 to 0.25, the backward heat equation, Φ(u) = Φ(−u),
  conjugate symmetry, zeros of H_0 at 2γ.
- Collision of the pair: H and H' vanish at (t_c, x_c) to 1e-13 relative, squared
  gap over 8(t − t_c) equal to 1 within 5e-4 at distance 1e-3 and 5e-5 at 1e-4,
  the same for −4(Im z)² after the collision.
- Velocities from 4,000 zeros plus the smooth tail against H''/H' at the seven
  zeros in 1119 < x < 1139: 6.8e-7. H''/H' against finite differences of the zero
  positions in t: 1e-7.

Results: the 3,345 twists with 5 ≤ |d| ≤ 6000 took 591 s on 14 processes, and
the analysis uses the 1,674 with d > 0, as before. Smallest √d·L'(E_d, 1/2) is
6.437 at d = 8, a_(−3/2) = 0.2030, and the arithmetic cut is c = 0.265 (densities)
or 2.22 (probabilities) in |Λ_A'(1)| ≥ c·e^(−N/2). At N = 8 that removes 0.13% of
SO(17) and χ² goes from 148.4 to 147.1. The minimum of χ² over c is 61.5 at
c = 112, keeping 83% of the matrices, with KS 0.056, still above the critical
0.047. SO(5), SO(9) and SO(13) with their best cuts do worse. The heat flow
collision is at t_c = −0.0614041, x_c = 1128.71107; `lehmer.newman_bound` for the
same pair gives −0.0616036.

Design notes:

- The direct cosine integral loses e^(πx/8) to cancellation. Moving the contour to
  Im u = π/8 − δ costs only e^(δx), and the trapezoid rule on the shifted line has
  aliasing error e^(−2πδ/h), so h = δ/8 is safe. δ ∝ 1/x keeps the cancellation
  bounded, the price is node count ∝ x. At x = 1130 a point costs about 1 ms in a
  batch.
- Φ is real and even, so the integral over u < 0 is the conjugate of the one over
  u > 0. That halves the nodes and makes H exactly real on the real axis.
- The first zero scan found nothing near x = 1130: the sign test multiplied two
  values near 1e-191 and underflowed to zero. It compares signs now.
- Measuring a zero's velocity by differencing positions in t works, but the heat
  equation gives it exactly: ẋ = −H_t/H_x = H_xx/H_x. Same integral, one more
  power of iw.
- Matching the cut to the observed fraction of rank 3 twists (2 of 842) gives the
  same picture as the probability recipe: almost nothing is excised. Whatever
  repels the first odd zero, it is not the size of the central derivative.

Next: lower-order terms of the one-level density for the odd family, so that an
effective N can be computed instead of fitted. Then the Polymath 15 approximation
of H_t to reach Lehmer's pair at x ≈ 14010, and elliptic curves in the browser.

## 2026-11-08: Moments, the arithmetic factor, and Li's coefficients

Built:

- `moments.py`: the CFKRS moment polynomials (P_1 = x + 2γ in closed form, P_2 and
  P_3 as printed in the paper), their leading coefficient a_k·G(k + 1)²/G(2k + 1)
  from the Euler product, exact integrals of P_k(log(t/2π)) over blocks and against
  e^(−t/T), and `z_power_integrals`, which integrates Z^(2k) on long ranges through
  the Odlyzko-Schönhage windows with Gregory end corrections.
- `values.arithmetic_cumulants` and `hybrid_density`: the arithmetic factor of the
  moment conjecture read as a correction to the first four cumulants of log|ζ|, and
  the CUE density with that correction. The value distribution chart got a second
  panel with histogram minus CUE against the predicted correction.
- `li.py`: Li's coefficients λ_n two ways, as a sum over zeros with a smooth tail
  and a boundary term, and as Taylor coefficients of log ξ(1/(1 − z)) from a
  discrete Fourier transform on |z| = 1/2 at 40 digits.
- Charts: moments over windows of 10⁵ up to T = 10¹⁰ against the full polynomials
  and the leading term, λ_n up to 20,000 with the residual after Voros's trend.

Checks:

- Leading coefficients: 1/(2π²) for k = 2 and CFKRS's 5.708527034652e−6 for k = 3,
  both to 3e−11. a_2 = 6/π² to 1e−10.
- Polynomial integrals reproduce the conjecture columns of CFKRS's tables 5.1.2 and
  5.1.3 to every printed digit, and the smoothed one matches mpmath quadrature to
  1e−12.
- Gregory weights: (3/8, 7/6, 23/24) for three points, and exact on x^d, d < 8,
  for eight.
- Z^(2k) integrals against Gauss-Legendre on mpmath's siegelz: 1e−11 or better on
  3-unit blocks at 60000, at the record values near 50626 and 77403 (Z⁶ above
  10⁸), and across the seam at t = 1000 where the code switches from ζ to the
  windows. Window length and step don't move a long integral beyond 5e−12.
- Arithmetic κ₂ against ½Σ_p (Li₂(1/p) + log(1 − 1/p)) with mpmath's polylog, κ₃
  and κ₄ against cumulants of −log|1 − e^(iθ)/√p| by trapezoid in θ, all to
  1e−10. The hybrid density integrates to 1 within 1e−8 with the predicted variance
  and skew.
- λ_1 = 1 + γ/2 − ½ log 4π to 1e−15. The two routes to λ_n agree to 1.3e−12 for
  n ≤ 40 with a million zeros, and to 1e−6 with 1,000 zeros. Dropping half of the
  million zeros moves λ_n by 1.6e−7 at most for n up to 10⁵.

Results:

- The arithmetic factor contributes κ₂ = −0.0881, κ₃ = +0.2337, κ₄ = −0.0989. On the
  same 200,000-point samples as before (N = 8 to 16), CUE plus this correction gets
  the variance within 0.015 of the data at every height (the sampling error is
  0.008) and moves the predicted skew from −2.4 to −2.14..−2.19, measured
  −2.10..−2.20. That closes the gap the last value-distribution entry left open,
  with nothing fitted.
- Smoothed moments at T = 10⁴: 79499.9312639, 5088336.51209, 708967539.4 for k = 1,
  2, 3. CFKRS print 79499.9312635 for k = 1. Their k = 2 row has the two numbers
  the other way round: my conjecture integral is 5088332.55512, which they list as
  the measured value. Their sixth-moment blocks are 2e−7 to 1.1e−6 below mine,
  growing with k while k = 1 agrees to 12 digits.
- Over windows [T, T + 10⁵] up to 10¹⁰ the second moment stays within 8e−4 of P_1,
  the fourth within 0.5% up to 10⁹, and the sixth within 0.7% up to 3·10⁶ and then
  within 11%. The leading term alone is off by a factor 105 for k = 3 at 10³ and
  still 11 at 10¹⁰.
- The first 1,000,001 zeros (to g_(10⁶) ≈ 600270) in 148 s. λ_n is positive and
  increasing for every n ≤ 20,000 and at 120 log-spaced n up to 10⁵. The residual
  after (n/2)(log n − 1 + γ − log 2π) has standard deviation 0.43, 2.8, 4.4 and 7.5
  on [1, 100], [100, 1000], [1000, 5000], [5000, 20000].

Design notes:

- The trapezoid rule on Z^(2k) looked like it converged at second order, which
  made no sense for a band-limited integrand. It was all endpoint error: f' at the
  ends is in the hundreds. Gregory corrections derived from Euler-Maclaurin (solve
  Σ c_j j^d = B_(d+1)/(d+1) for odd d, 0 for even d, in exact rationals) fix it
  without touching the interior weights.
- The full arithmetic factor can't be inverted into a density on its own: its
  variance is negative, so the characteristic function grows like e^(0.044u²).
  Keeping its first four cumulants gives a transform that decays because κ₄ < 0.
  The first attempt multiplied the full quadrature-based factor into the CUE
  transform and the density integrated to 1.022.
- λ_n via mpmath.taylor fails (no ξ in mpmath, and finite differences at z = 0 hit
  the pole of ζ). The DFT on a circle avoids the point and gives all coefficients
  from one set of 160 samples. The phase of log ξ is unwrapped along the circle;
  the winding number is 0 because nothing vanishes inside.
- The tail of λ_n is the integral in φ = arctan(1/2t) with φ = φ_T y⁴, which turns
  the log singularity of θ' at φ = 0 into y³ log y for Gauss-Legendre.

Next: the Fyodorov-Hiary-Keating maximum of |ζ| in short intervals using the same
window machinery, then Jensen polynomials of ξ, and interval arithmetic for
certified zero counts.

## 2026-11-08: Maxima in short intervals, and Jensen polynomials of ξ

Built:

- `jensen.py`: the Taylor coefficients γ(n) of (4z² − 1)Λ(1/2 + z) from Riemann's
  theta integral, with every F(m) = ∫ (log t)^m t^(−3/4) θ₀(t) dt read off one set
  of Gauss-Legendre panels in u = log t; Jensen polynomials in exact `Fraction`
  arithmetic; Hermite's criterion (positive definite Hankel matrix of Newton power
  sums) as an exact hyperbolicity test; GORZ's closed-form A(n), δ(n), the same
  shift read off the data, and the renormalization toward Hermite polynomials.
- `maxima.py`: K₀ and K₁ from the cosh integral, the Fyodorov-Hiary-Keating limit
  density and CDF, maxima of log|ζ| over consecutive windows of length 2π through
  the multi-evaluation windows, Haar unitaries and the exact maximum of their
  characteristic polynomials (Newton on each gap between eigenangles), and the
  window average of the small-prime sum with its variance and a sampler.
- Two charts: `docs/img/jensen.png` and `docs/img/maxima.png`.

Checks:

- γ(10), γ(100), γ(1000) equal the GORZ table to all 11 printed digits; γ(0..3)
  match mpmath's Taylor series of the left side to 1e−20; F(m) matches a 50-digit
  mpmath quadrature with jtheta to 1e−35.
- Hermite's test is right on known cases: (X−1)(X−2)(X−3), X² + 1, a double root,
  a pair of roots 1e−30 apart, and random real-rooted polynomials against the same
  ones with a complex pair added. For d = 2 it agrees with Turán's inequality.
- GORZ's A(n), δ(n) approach the data values: δ is 9% off at n = 20, 0.5% at 170,
  0.14% at 492.
- K₀, K₁ against mpmath to 1e−12 for x from 0.005 to 60. The limit density has
  mass 1, mean γ and variance π²/12 to 1e−7, and its CDF matches 200,000 simulated
  (G₁ + G₂)/2 within KS noise.
- Window maxima of ζ against 100,001-point scans to 1e−8; chunked and unchunked
  runs agree to 1e−9. CUE maxima against 400,001-point scans at N = 9 and a
  2,000,001-point scan at N = 120; the Haar sampler gives E|Tr U^j|² = min(j, N).
- The window-averaged prime sum against direct trapezoid integration to 1e−9, its
  variance over random heights against the closed form within 3%.

Results:

- All 12,012 Jensen polynomials with d ≤ 12 and n ≤ 1000 are hyperbolic (335 s
  at 130 digits), and so are d = 20, 30, 40 at n = 0, 10, 100, 1000. With 15-digit
  γ(n), J^(20,100) shows a spurious complex pair; 60, 160 and 300 digits agree.
- The zeros of the renormalized J^(d,n) approach those of H_d at rate exactly
  δ(n): the largest error over δ(n) levels off near 5.7, 14.6, 24.3 for d = 3, 6, 9.
- ζ maxima over 50,000 windows at each height 10⁴..10¹²: mean 0.419 to 0.412,
  variance 0.213 to 0.309, against the limit's 0.577 and 0.822. CUE of the same size
  lags the same way, and still does at N = 400 (mean 0.418, variance 0.474).
- The variance gap to CUE is the small-prime shift: Σ_p sinc²(π log p)/(2p) =
  0.0430, which closes it to within 0.0041 from 10⁶ to 10¹² with nothing fitted.
  The leftover mean gap falls from 0.058 to 0.017.

Design notes:

- The first `exact()` wrapped its argument in `mpmath.mpf`, which rounds to the
  global 15 digits. Every J^(d,n) with d ≥ 10 then failed the test. Rounding inside
  a precision-sensitive pipeline has to be impossible, so the γ(n) go to Fractions
  once and nothing after that rounds.
- The FFT route to CUE maxima died at N = 100 because the characteristic
  polynomial's coefficients sum to 2^N. Concavity of log|2 sin| between eigenangles
  gives a better method: one Newton solve per gap, exact at any N. The first Newton
  version also stalled: once converged, x equalled a bracket end, the strict
  in-bracket test rejected the step and bisection threw it away again.
- Refining every grid cell within 0.02 of its window's best grid value covers
  maxima on window edges and in either neighbouring cell with no special cases.

Next: Davenport-Heilbronn's function and its zeros off the line, then interval
arithmetic for certified zero counts.

## 2026-11-08: Davenport-Heilbronn, and certified zero counts in Arb

Built:

- `davenport.py`: the Davenport-Heilbronn function f = c·L(s, χ) + c̄·L(s, χ̄) mod 5
  on top of `dirichlet_l`, its theta and Hardy function Z_f, the zero-free
  half-plane σ > σ₀ = 1.395136 from a Hurwitz zeta equation, argument-principle
  counts over boxes, complex Newton seeded from minima of |f|, and
  `zeros_in_window`, which refuses to return until the zeros it found on and off
  the line add up to the box count.
- `certified.py` on python-flint: θ, Z and ζ as Arb balls, `z_sign` with
  precision doubling, Gram points isolated by a Krawczyk test, a Turing count with
  Trudgian's 2011 constants (2.067 + 0.059·log t₂ above 168π) that only uses
  certified signs, a JSON proof log, and a complex Krawczyk test for zeros of f
  using Arb's Hurwitz zeta power series for f and f′.
- `lfunction.arg_change` now takes any function, so the box count is shared.
- Chart: `docs/img/davenport.png`.

Checks:

- f against Arb's Hurwitz zeta to 1e−11 at nine points, three of them left of the
  strip or high up; against the raw Dirichlet series at σ = 4; Λ(s) = Λ(1 − s) to
  1e−11 with mpmath's Γ; real on the real axis with zeros at −1, −3, −5; the first
  line zeros against mpmath's own Dirichlet series with findroot.
- κ makes c̄/c equal the root number of χ to 1e−14, and σ₀ solves its equation to
  1e−12 when the sum is redone in Arb.
- Spira's four zeros reproduce to his six digits, and so do their mirrors.
- Z, θ and ζ balls contain mpmath's values; Gram balls overlap Arb's own
  `gram_point`; `certify` agrees with Arb's `zeta_nzeros` at 100, 1,000 and 3,000
  in the tests and at 10,000 and 30,000 by hand.

Results:

- From t = 1 to 6001, 7,136 zeros of f: 6,522 on the line, 614 off it in 307
  mirrored pairs, real parts 0.5061 to 0.8978, none with σ > 1. The scan takes
  15 minutes. The share off the line goes 5.0%, 6.2%, 8.3%, 8.6% at T = 500, 1000,
  2000, 6000.
- Krawczyk boxes of radius 1e−10 certify the first four off-line zeros: exactly one
  zero in each, real parts above 0.57. RH provably fails for f.
- `certify(30000)` proves 35,673 zeros simple and on the line in 42 s with a 4 MB
  log. Against the balls, `z_rs` is off by 1.8e−9 at t = 250, 3e−11 at 10³ and 10⁴,
  1.6e−10 at 10⁵.

Design notes:

- The first off-line search missed a zero at σ ≈ 0.52 because the grid's first
  column was also its edge, and edge cells can't be local minima. Padding the grid
  by one cell on each side fixed it. The box count caught the miss, which is the
  reason the count is there.
- Near t = 1001 the box held 11 zeros and only 9 were found: a pair on the line
  0.107 apart, under the Z_f grid step. Refining the cheap Z_f grid before the
  expensive |f| grid, and a coarser first |f| grid, took the scan to 2,000 from
  over 20 minutes (stopped unfinished) to 2.
- The float Turing code used 168 as the lower limit for Lehman's bound. The bound
  holds for t₁ ≥ 168π, so `turing.T_MIN` is now 168π.
- Krawczyk instead of a ball Newton step: it needs f′ over the whole box, which
  Arb's power series gives directly, and it proves uniqueness along with
  existence.

Next: Platt's zeros from the LMFDB cross-checked at high precision, then the
L-function of Ramanujan's Δ and the Sato-Tate law for τ(p).

## 2026-11-08: Ramanujan's Δ, Dedekind zeta of quadratic fields, and Platt's zeros

Built:

- `delta.py`: exact τ(n) from (η³)⁸ with Jacobi's sparse series, done modulo
  31-bit primes and put back together with Garner's algorithm; L(s, Δ) through the
  smoothed functional equation with a rotated split point; Hardy Z, zeros, the
  completed Λ on −11/2 < Re s < 13/2; Sato-Tate angles, moments, a Kolmogorov
  distance, the Chebyshev function Ψ_m of Sym^m L(s, Δ) including prime powers,
  and the root number of Sym^m from its gamma factors.
- `dedekind.py`: ideal counts, ζ_K = ζ·L(s, χ_D), representation counts of
  reduced definite forms, reduced indefinite forms with Gauss's ρ and their
  cycles (narrow and wide class numbers), regulators, ζ_K(−1) from Siegel's
  formula and from B₂,χ, zeros of ζ_K as the union of two families, and the
  spacing law of two independent GUE spectra.
- `platt.py`: LMFDB fetch and parse, isolation of each listed zero at ±10⁻²⁵ in
  256-bit balls, and a Turing window around a block with Rosser blocks on both
  sides, so the block is proved complete and correctly numbered.
- `characters.reduced_forms` (class_number now counts it) and
  `certified.gram_block` with a Gram offset, both shared with the new modules.
- Charts: `docs/img/delta.png`, `docs/img/dedekind.png`.

Checks:

- τ against FLINT's power series for ∏(1 − qⁿ)²⁴ to n = 1500, the 691 congruence
  to 3,000, Hecke relations, Deligne's bound in exact integers below 2¹⁵, and the
  CRT moduli product against the 4N⁶ bound.
- Zeros of L(s, Δ) against LMFDB to 1e−13, L(1/2) = 0.79212283864603 against
  0.7921228386, Z against a 110 digit mpmath evaluation (3e−14 at t = 100), the
  split point and the functional equation to 1e−12, and the period ratios
  36/691 : 1 : 3 : 3 : 1 and 4 : 25 : 42 to 1e−12.
- Real class numbers from cycles against √D·L(1)/(2 log ε) for all fundamental
  D < 3000 (D < 1000 in the tests), Siegel against Bernoulli exactly below 1500,
  form counts against w·a_n, r₂(n) by brute force for Q(i), ζ_K(0) and ζ_K′(0).
- Platt blocks at 10⁹, 10¹⁰, 10¹¹: all 150 zeros isolated, roots within 2.3e−31 of
  the listed values, 51 sign changes = b − a in each window, indices match. A
  changed digit fails to isolate and a silently dropped zero breaks the indices.

Results:

- Sato-Tate for p < 10⁶: moments 0.9987, 1.9939, 4.9772, 13.9204, 41.725 against
  1, 2, 5, 14, 42; KS 0.0023 (√n·D = 0.65). No τ(n) = 0 for n ≤ 10⁶.
- Ψ_m(x)/√x on [10³, 10⁶] averages −0.005, −0.013, −1.957, −0.068, −1.841 for
  m = 1..5. Root numbers are +1, +1, −1, +1, −1, so the −2 for m = 3 and 5 is the
  forced central zero. The prime-only sums average +1.02 (m = 1) and −1.30 (m = 2).
- Q(i) to t = 10,000: 10,142 + 12,349 zeros, KS 0.018 to the superposition law
  against 0.139 to GUE; ζ and L(s, χ₋₄) alone are 0.029 and 0.035 from GUE.

Design notes:

- The sparse product beats an FFT here: η³ has 1,448 terms below 2²⁰, the
  residues stay below 2⁶³ without intermediate reductions, and nothing has to be
  rounded. 2¹⁸ takes 6 s, 2²⁰ about 55 s.
- The first Ψ_m chart used primes only and the m = 3 curve sat at −1 where I had
  predicted +1. Writing out the prime-square term (Frobenius-Schur indicator −1
  for odd m) and the root number of Sym³ explained it; summing prime powers into
  Ψ_m leaves only the central zero term, which is the cleaner picture.
- l_zeros with 8 points per mean spacing missed 4 zeros of L(s, χ₋₄) between
  3000 and 9000. The drift of N(T) − θ(T)/π to −3.6 gave it away.
- Brent's Turing theorem gives both directions from one run of Rosser blocks:
  for the union [g_n, g_p), N(g_n) ≤ n + 1 and N(g_p) ≥ p + 1. The window check
  uses the run ending at g_a for the lower bound and the run starting at g_b for
  the upper bound.

Next: the Mertens function from the zeros (ρζ′(ρ) for a few thousand zeros, M(x)
rebuilt against a sieve, and the Odlyzko-te Riele lattice search with FLINT's
LLL), then the first sign change of π(x) − li(x).

## 2026-11-09: The Mertens conjecture fails, and π(x) beats li(x) near 1.398·10³¹⁶

Built:

- `mertens.py`: a Möbius sieve and M(n) table; M(x) for one large x from
  Σ_{d ≤ x} M(x/d) = 1 with a sieve below u ≈ x^(2/3)/4 and the x/u large values
  filled in from the top, split at √v and vectorized over quotient blocks.
  `certified_zeros(T, bits)`: every zero below T from the Turing-certified Gram
  blocks, Newton on ζ(s) with doubling precision, a certified sign change of Z at
  γ ± 2^(−bits)γ, and ζ′(ρ) evaluated on that ball, so a_γ = 1/|ρζ′(ρ)| and
  ψ_γ = arg ρζ′(ρ) are balls too. Ingham's kernel and h(y) in Arb, the explicit
  formula for M(x)/√x with the trivial-zero series, the Odlyzko-te Riele / Hurst
  lattice, `search` with FLINT's LLL, and `phases` / `profile`, which reduce
  γy − ψ mod 2π once in high precision so h near y can be evaluated in floats.
- `skewes.py`: `bulk_zeros(n)` from padded `zeros_fast` windows, Lehman's sum
  vectorized over a grid of ω in blocks, the six error terms of Lehman's theorem in mpmath with Chao and Plymen's sharper s₁, a
  mean-value bound for how far H moves when every γ is off by δ, `polish` (one
  bracketed secant step on Z per zero, refusing any zero without a sign change
  within 10⁻⁷), and `crossing`, which puts it together and prints the x interval
  rounded outward.
- Charts: `docs/img/mertens.png`, `docs/img/skewes.png`.

Checks:

- μ against trial division to 3000, M(10^k) against OEIS A084237 for k ≤ 13
  (k ≤ 10 in the tests), and the hyperbola method with the smallest possible table
  against the sieve.
- Certified zeros against Arb's own `acb_dirichlet_zeta_zeros` (all 79 below 200
  overlap; all 2,081 below 2600 agree to 6e−238 at 800 bits), ζ′(ρ₁) against
  mpmath to 1e−15.
- Odlyzko and te Riele's sanity numbers: 2 Σ a_γ over the 25 and 70 largest
  weights among the first 400 zeros is 0.780108 and 1.0787, and passes 1 at the
  54th weight.
- The explicit formula with 4,521 zeros against the sieve to 10⁷: rms 0.006,
  worst 0.024 for x > 1000.
- h(y) as a float profile agrees with the Arb ball to 1e−10. The lattice refuses
  zeros that are not precise enough for its ν instead of rounding silently.
- Lehman's sum over the first 1000 zeros at Chao and Plymen's two ω near 10¹⁹⁰:
  0.88258736 and 0.88873670 against 0.88258736 and 0.88873669. The error terms
  against their printed s₂, s₅, s₆; their parameter conditions hold for
  A = 7.79·10⁶ and fail for 7.8·10⁶.
- γ₂₀₀₀₀₀₀ = 1131944.4718248623 against their 1131944.4718, and indices against
  Arb at 10⁶ and 2·10⁶. Polished zeros against 256-bit Arb zeros at 840 random
  indices: worst 1.2e−9 (2.9e−9 before polishing), so δ = 2e−9.

Results:

- Mertens: |h| > 1 from 70 zeros in the lattice (1.0598, −1.0858), up to
  1.2989 and −1.3072 with 300 zeros and y near 10²⁶³. Every h is a ball of radius
  below 1e−35.
- Lehman's scan over ω ∈ [400, 2800] finds exactly his three candidates 727.951,
  853.853, 2682.977 (sums 0.980, 0.984, 0.973); the next is 0.919 at 1772.26.
- Chao-Plymen with two million zeros: H = 1.0031960526 against their
  1.0031960183 (3.4e−8 apart), |H − H*| < 2.69e−5, |R| < 0.0031133, so
  I(ω, η) > 5.58e−5 and π(x) − li(x) > 9.07·10¹⁵⁰ somewhere in
  [1.39792136·10³¹⁶, 1.39847567·10³¹⁶]. With their η and α, H clears the bar for
  ω in [727.952016, 727.952104].

Design notes:

- The first lattice runs gave balls of radius 0.8 around h. y = z/2¹⁰ was being
  formed at the default 53 bits, so γy mod 2π was noise. Everything that touches y
  now runs at a precision sized from y itself, and a, ψ are stored as balls
  computed at the zero's own precision.
- Chao and Plymen's s₁ constant is 3·0.71523279 = 2.1457 in their theorem, but
  the value they plug in is 2.1957/(ω − η). Their s₃ and s₄ are printed one and
  two orders of magnitude too small. None of it matters for the conclusion.
- `zeros_fast` returns zeros relative to the window center t₀, and only between
  the first and last good Gram points of its window. My first chunked run cut
  windows exactly at the chunk edges and lost 20 zeros sitting in Gram blocks that
  straddle an edge (the first pair at 342563.28 and 342563.53, just below
  g₅₄₀₁₀₀). Bisecting the index against Arb found it. `skewes.bulk_zeros` pads
  each window by 50 and 200 Gram intervals and keeps only [g_lo, g_hi); two
  million zeros take 225 s.
- The spot checks set δ but do not prove it, so the crossing is a reproduction,
  not a new proof. The Mertens side is rigorous: complete zero list from Turing's
  method, every zero and ζ′(ρ) as a ball, h(y) as a ball.

Next: the lower-order terms of the one-level density for the odd twists of 11a,
or Polymath 15's effective approximation of H_t to push the heat flow to much
larger x.

## 2026-11-09: Polymath 15's approximation of H_t, and zeros that crystallize

Built:

- `effective.py`: M_0, α, M_t and B_t from Polymath 15 (arXiv:1904.12438),
  f_t from Theorem 1.3 grouped by the number of terms N, the C_0(p) correction
  (Corollary 6.4) and the error bounds e_A + e_B (eq. 23), e_C,0 (eq. 24) and
  e_C. `kernel_ratio` computes H_t/B_t from H_t(z) = E[H_0(z + iv)], v ~ N(0, 2t),
  with Gauss-Hermite nodes and mpmath's ξ. On the real axis: ϑ_t = −arg B_t and
  its derivative, `zt` (the Hardy Z of H_t), the ideal points ϑ_t = (n − 1/2)π,
  `displacement`, and `real_zeros` by sign changes and Illinois steps.
- `phase_model`: the random-phase version of A = Σ b_n n^(−s*), with uniform
  independent phases at the primes, additive over factorizations (filled in
  dyadic blocks so that n/p is always done before n), truncated where the L2 tail
  of the weights falls below 1e−7.
- `HtWindow`: the Odlyzko-Schönhage evaluator for H_t. n^(−s*(x)) is split into
  a pure frequency and n^(−ε(x)), and the second factor is Taylor-expanded to the
  order its remainder drops below 1e−16, one band-limited sum per order.
- `multieval.BandSum`, `log_phases`, `theta_reference` and `theta_shift`, pulled
  out of `ZWindow` so both windows share them. ZWindow's tests are unchanged.
- `plot_effective` and docs/img/effective.png.

Checks:

- The heat-kernel average against the contour integral at x = 300: under 3e−14
  for five (t, y) pairs. Nodes 32 against 64 at x = 10⁴: under 1e−14.
- Both approximations inside their bounds at x = 200 to 10⁴ for (t, y) from
  (0.05, 0.1) to (0.5, 1), and at 10⁶. At t = y = 0.2: A + B is off by 0.144 at
  x = 250 and 1.33e−3 at 10⁷; A + B − C by 1.85e−3 and 1.99e−7.
- ϑ_0 = θ(x/2) + π to 1/(3x), ϑ_t − ϑ_0 = (t/16)π log(x/4π) to 10/x, ϑ_t′ against
  central differences, and zt at t = 0 against −Z(x/2) from `z_rs`.
- `real_zeros` at t = 0 returns 2γ_n for n = 101 to 200 to 0.02.
- HtWindow against `zt` to 2e−8 at 10⁶ for t = 0 and 0.2, with five Taylor orders
  at 3·10⁴, and Odlyzko's ten zeros after the 10¹²th to 3e−9 (worst 2.2e−9).
- At x = 2·10¹² and t = 0.4: consecutive indices, |d| < 0.1, rms within 10% of the
  model.

Results:

- Bounds against truth at t = y = 0.2: A + B within a factor of 1.3 to 2 of its
  bound from 10⁴ up; A + B − C 30 to 130 times inside its bound, and 80 to 6,700
  times more accurate than A + B.
- rms displacement of the zeros from the ideal points, 2,000 zeros per height,
  measured (model): at 10⁶, 0.215 (0.224) for t = 0.1, 0.159 (0.163) for t = 0.2,
  0.094 (0.095) for t = 0.4; at 10¹², 0.140 (0.141), 0.080 (0.080), 0.031 (0.031).
  t = 0 stays at 0.27 to 0.28 throughout, close to uniform.
- At t = 0.4 every Gram interval of H_t holds one zero in all ten windows from
  10³ to 10¹². At t = 0.05 the exceptions fall from 219 per 2,000 at 10⁴ to 22 at
  10¹².
- At t = 0.4 near 10¹⁰ the displacement law is bimodal, peaks near ±0.035: the
  arcsine law of arg(1 + r e^(iθ)) from the n = 2 term (r = 0.18), blurred by
  n = 3. The model has the same two peaks.
- Speed: a 2,000-zero window at 2·10¹² builds in about 4 s and is searched in
  0.2 s. The direct sum needed 27 s for the same count at 10⁹.

Design notes:

- The first version of the C term formed log M_0(iT′) and the phase of U
  separately. Both are of size x log x and their sum is 11π/8 − arctan T′, so in
  floats the phase was already off by 3e−11 at 5·10⁴, heading for 1e−3 at 10¹².
  The closed form costs nothing. The amplitude has the same issue (two copies of −πx/8), fixed by a reduced
  log M_0 with that term taken out analytically.
- The direct `ft` carries a phase error of about 3e−7 rad at 10⁹, which is fine for
  zero statistics there and useless at 10¹². The window gets its phases t_0 log n
  from mpmath and builds ϑ_t from Riemann-Siegel θ, which is why it can match
  Odlyzko to 2.2e−9 at 10¹².
- Indices from rounding ϑ_t/π + 1/2 are exact once the zeros crystallize, and
  off by one near Gram's law failures at t = 0. The tests use them only where
  that is guaranteed.
- First try at `displacement` in the window rounded ϑ/π + n_ref, a float near
  10¹², so displacements came out in steps of 1.2e−4. It now rounds the small part
  and adds n_ref as an integer.
- `phase_model` at 2·10¹² first allocated 1.6 GB per batch; batches are now capped
  at 2²⁴ entries.

Next: the lower-order terms of the one-level density for the odd twists of 11a,
or a zero-free region for H_t at t = y = 0.4 from the triangle inequality on f_t
plus the barrier argument, which is how Polymath turned these bounds into Λ ≤ 0.22.

## 2026-11-09: The symmetric square, the ratios conjecture for twists, and an effective N

Built:

- `symsquare.py`: L(sym² E, s) for semistable E. Coefficients from the local
  factors (λ² − 1 for p ∤ M, λ(M)² = 1/M at the bad prime), conductor M², gamma
  factor Γ_R(s + 1)Γ_C(s + 1), and a smoothed approximate functional equation
  `smoothed` for any self-dual Dirichlet series with Γ_R factors: weight
  e^(u²/b − iβu) on one half and its reflection on the other, trapezoid sums on a
  vertical contour, the derivative from the same sums.
- `ratios.twist_arithmetic`, `twist_profile`, `twist_rho`, `twist_density`: the
  Huynh-Keating-Snaith one-level density for quadratic twists, rederived for both
  root numbers. `twist_r1` is the 1/log coefficient and `twist_effective_n` the
  matrix size it implies.
- `rmt.odd_orthogonal_half` (the SO(2N + 1) kernel unfolded by N + 1/2) and
  `rmt.first_density_mix` (a first-eigenvalue law averaged over a spread of N).
- Plots: the one-level densities of both twist families against the ratios
  prediction, and the odd first zero against SO(2N_eff + 1) with an excision scan
  at N = 3, 4, 5. Both rendered and checked by eye.

Checks:

- sym²: weight changes move L by 1e-15 to 1e-11 up to height 40, wrong gamma
  factors break that by 6e-3 to 0.4; Euler product at s = 2 to 2e-9; Rankin-Selberg
  sum of λ(n)² e^(−n/500) against the residue at w = 1, the w = 0 term and the
  poles of 1/(1 + 11^(−w)) on Re w = 0, to 1.3e-6; L' against a Cauchy integral to
  1e-11.
- The closed forms for ∂ log G_p and A(−r, r) against the raw double sums
  Σ λ(p^m)μ(p^h)x^m y^h at real r, to 1e-8 and 1e-12. A(0, 0) = 1 and
  A₁(0) = −½ d/dr A(−r, r) to 1e-7, which is what makes the odd density vanish at 0.
- The expansion 1 ± S − r₁(1 ± cos 2πx)/(log A − γ) at log A = 60 and 400 for all
  four combinations of root number and χ_d(11), remainder under 76/log² A.
- r₁ + γ + 1 = 2.8608 against DHKMS's 2.8600, and their N_eff = 2.14.

Results (the 1,674 twists of 11a3 with 5 ≤ d ≤ 6000, zeros to x = 3.5, 330 s on
14 processes):

- One-level density on 30 bins of [0, 3]: odd twists χ² 25.0 against the ratios
  prediction, 270.1 against SO(odd). Even twists 126.1 against 387.1, and 30.8
  against 250.2 above x = 0.2; the ratios density says 1.59 at the origin, the data
  0.26.
- r₁ = 1.28360 (χ_d(11) = +1) and 0.84398 (−1). N_eff for the rank 1 odd twists:
  mean 3.84, median 4.02. Matching the whole ratios density instead gives 4.00.
- First zero of the odd twists, 18 bins of (0, 1.8): SO(2N_eff + 1) mixture χ²
  145.4, KS 0.121, mean 0.881 against 0.840. SO(9) with the best cut (6% excised)
  111.5. The data put 3.0% of their mass above 1.3, the models 11.6 to 13.4%.
- Even side, for comparison: the SO(2N_eff) mixture gets the mean lowest zero
  (0.3949 against 0.3941), as DHKMS found, while the shape near 0 still needs the
  excision.

Design notes:

- The first version of the AFE rotated the weight by the full 3π/4 at every
  height. Near the real axis that rotation turns the exp(−c·y^(2/3)) decay of V(n)
  into pure oscillation, and L lost five digits for |Im s| < 1. β is now
  3π/4 − 2/|Im s|, floored at 0. The contour also sat further right than needed, which cost
  (√q)^c in cancellation; it now sits at max(Re s, 1 − Re s) + 1/2.
- My first Rankin-Selberg check was 1.4e-3 off at X = 500 and 4e-6 at X = 2000,
  which looked like an error in L(sym², 1). It was the bad prime: λ(11^k)² = 11^(−k)
  makes the local factor of Σ λ(n)² n^(−w) differ from ζ L(sym²)/ζ(2w) by
  1/(1 + 11^(−w)), whose poles sit on Re w = 0 and contribute an oscillating O(1).
- Unfolding SO(2N + 1) by N leaves its one-level density with no 1/N term, so no
  N can match the ratios correction. By N + 1/2, which counts the eigenvalue at 1
  the way θ_d counts the central zero, the correction is −(1 − cos 2πy)/(2N), the
  mirror of the SO(2N) case.
- DHKMS unfold by the family top log X instead of each twist's log A_d. Converting
  between the two moves r₁ by γ + 1, which is why their 2.86 and my 1.28 describe
  the same curve.
- The sym² profile on the t grid is the slow part (800 points, about 0.05 s each);
  it is computed once per family and both values of χ_d(11) reuse it.

Next: elliptic curves in the browser (pick a curve, Z(t), the central order, the
twist central values), or the two-level density of the odd twists from the ratios
conjecture, which is where the first zero should get its narrowness from.

## 2026-11-09: Symmetric powers of Δ, Turing's method, and the line from one transform

- `selfdual.py`: the smoothed functional equation pulled out of `symsquare.py` into
  a class that takes coefficients, a conductor, gamma shifts and a sign. It has
  Z(t), the zero scan, and Turing's method with Booker's bound on the integral of
  S(t) for a general L-function. `SymSquare` is now a subclass.
- `sympower.py`: sym^m Δ for m ≤ 4 (coefficients from the Satake angles, gamma
  shifts from the Hodge types), the Petersson norm of Δ to 30 digits, and Zagier's
  rational critical values of L(sym² Δ, s).
- `mellin.py`: every Z(t) on [0, T] from one FFT per window, after Booker's FFT
  method. `MellinLine(L, T).zeros()` replaces a scan of pointwise evaluations.
- `plot_sympower`, rendered to `docs/img/sympower.png`.

Checks:

- Two smoothing weights agree to 1e−11 for m = 2, 3, 4; a flipped sign or a shifted
  gamma factor breaks that at 1e−4. The Euler product at 2.5 + i agrees to 2e−9.
- Zeros against Yoshida (arXiv:math/9411213): ten of sym³ to his ten digits, fourteen
  of sym⁴ to the digits he prints. I checked the numbers against the tables in the
  arXiv source before using them.
- L(sym² Δ, 1) = 2²³ π¹³ (Δ, Δ)/11! to 13 digits. Zagier's rationals at s = 5, 7, 9, 11
  come back from continued fractions at relative tolerance 1e−17 to 1e−28.
- Turing on [30, 40]: at most 0.53, 0.79, 0.97 zeros missing for sym², sym³, sym⁴ of
  Δ, and exactly 1 more with a zero below 30 deleted. Sym² of 11a on [18, 30]: 0.56.
- `MellinLine` against the pointwise code: 1e−12 on Z(t) at random points for all
  four L-functions, 8e−12 on zeros. For Δ itself it matches the incomplete gamma
  code in `delta.py`, which shares nothing with it, to 2e−11 up to t = 60.
- Timings on this machine (zeros below T, pointwise against one transform): sym² Δ
  to 40, 4.5 s and 0.04 s; sym³ Δ to 40, 11.4 s and 0.07 s; sym⁴ Δ to 40, 32.1 s and
  0.14 s; sym² 11a to 30, 26.0 s and 0.09 s. Further up: 240 zeros of sym² Δ below
  200 in 0.33 s, 271 zeros of sym² 11a below 150 in 2.5 s (13,302 terms), 404 zeros
  of Δ below 400 in 0.6 s. All of those pass Turing on their last 12 units.

Design notes:

- The rotation in `smoothed` used to be the full πd/4 minus 2/T. With shifts like
  22 and 23 the gamma factor has not started to decay at t = 10, and the full
  rotation overshoots. It is now Σ atan2(T, c − 1/2 + μ_j)/2, the actual argument of
  each gamma factor.
- In `mellin.py` the same idea picks θ per window: θ = Σ Im ψ((1/2 + μ_j + it*)/2)/2
  makes e^(θt)|γ(1/2 + it)| peak at t*. That weight is log-concave in t, so a window
  is everything within e⁸ of the peak. Sym⁴ Δ gains e⁶⁰ between t = 0 and 40 under
  the full rotation, which is why one θ cannot serve the whole line.
- My first version let the top window's peak run as far as the e⁸ rule allowed. For
  sym² of 11a that put the peak far past T with θ within 0.012 of 3π/4, and the
  kernel then needs 215,722 terms (275 s). The top window now uses the smallest θ
  that still reaches T: 1,228 terms, 0.08 s.
- The kernel K(y e^(iθ)) decays like exp(−dπ cos(2θ/d) y^(2/d)) times a power of y
  (Gauss multiplication collapses the gamma product to one Γ(ds/2 + A)). That sets
  the number of terms. The contour sits on Re s = 1: further right the factor
  e^(u(c − 1/2)) amplifies rounding error at small u, further left the aliases of
  the truncated sum at negative u decay too slowly.
- The Dirichlet polynomial is only correct for u ≥ 0, where the dropped terms are
  negligible. For u < 0 the FFT output is garbage by design and g(−u) = ε g(u)
  replaces it.

Next: the 119 rank 2 twists of 11a against SO(2N) conditioned on a double
eigenvalue at 1, or the two-level density of the odd twists. With `MellinLine`
the zeros of sym² of every twist are cheap, which opens the symplectic family of
Iwaniec, Luo and Sarnak.

## 2026-11-09: Rank 2 twists against SO(2N) with a forced pair

- `rmt.jacobi_n`: the finite-N kernel for N − 1 eigenangles with Jacobi weight
  (1 − x)^α (1 + x)^β, from the three-term recurrence of the orthonormal Jacobi
  polynomials, unfolded by any scale. `rmt.bessel` is its hard-edge limit.
  `independent_n`, `interaction_n` and `conditioned_n` are the three ways of putting
  a double eigenvalue at 1 in SO(2N) (α = −1/2, 3/2, 1).
- `rmt.jacobi_angles` samples those laws by resampling Haar SO(2N − 1) with weight
  ∏(2 − 2cos θ_j)^(α − 1/2). `jacobi_moment` generalizes `so_moment`. `gap_chi2` and
  `gap_ks` compare data with a Fredholm gap probability.
- `elliptic.g2` and `elliptic.second_central`: L''(1/2) from the smoothed functional
  equation, for root number +1.
- `ranktwo.py`: collect the rank 2 even twists of a curve, their low zeros and
  leading coefficients, compare them with the three models, and scan an excision
  on Λ''(1)/2 with a two-sample KS test.
- `plot.plot_rank_two` and docs/img/rank_two.png.

Checks:

- `jacobi_n` against the SO(even), SO(odd) and USp kernels for N = 1, 3, 8 to 1e-13.
  `independent_n(5)` is SO(8) rescaled by 4/5. `bessel(1/2)` is the USp limit.
- N = 2 closed forms for the interaction and conditioned gaps to 1e-13, and the
  N = 3 interaction gap against a direct Weyl integral. The first-point density
  goes like x^(2α+1). The gap at s = 1 approaches the Bessel value like 1/N.
- Monte Carlo against Fredholm for all three models at N = 4 (KS on 20,000 draws),
  and the resampled moments against `jacobi_moment`.
- g₂ against mpmath quadrature to 1e-13 at six points across the series/quadrature
  switch. 389a1 leading coefficient 0.759316500288427 to 1e-14. The twist d = 232
  against −2Z(t)/t² with Richardson extrapolation, 1e-5.
- The family code finds d = 232, 265, 273, 344, 364 as the rank 2 twists below 400.
- `compare` picks the sampled model and N back out of synthetic data, and
  `excision_scan` finds a planted 40% cut.

Results (every even twist of 11a3 with 5 ≤ d ≤ 20,000, d > 0: 309 of rank 2, 2,676 s
on 16 processes):

- Lowest zero: mean 1.370, standard deviation 0.291, minimum 0.624. N = 8 from the
  mean log A of 8.15.
- KS distance (5% critical 0.077): independent SO(14) 0.894, conditioned 0.359,
  interaction 0.182, interaction with the smallest 20% of Λ''(1)/2 removed 0.054.
  Model means 0.395, 1.091, 1.268, 1.377.
- Maximum likelihood N for the interaction model: 4.
- L''(1/2)/2 ranges from 5.10 (d = 697) to 240.9 (d = 18,269). Rank correlation of
  its log with the lowest zero: 0.59 in the data, 0.82 in the interaction model.
- Halves by |d|: mean lowest zero 1.395 ± 0.023, then 1.345 ± 0.024. The
  interaction model at N = 7 and 9 moves by 0.021.

Design notes:

- The note I left for myself said to get L''(1/2) as −2P'(0) from the Chebyshev
  interpolant that `zeros_below` already builds. That couples the derivative to the
  interpolation tolerance. The direct series has its own kernel g₂(x), the second
  derivative in s of the gamma-weighted Mellin integral at the center, and it
  converges as fast as `central`.
- g₂ has a log² singularity at 0. Below x = 2 it is
  (log x)²/2 + γ log x + γ²/2 + π²/12 + Σ (−x)ⁿ/(n²·n!), and above 2 the integral
  e^(−x)/x ∫ e^(−v) log(1 + v/x)/(1 + v/x) dv is smooth enough for 60 Laguerre nodes.
- Resampling with replacement from 4 times the target size is biased at order
  1/pool, which the KS tests cannot see at these sample sizes. Rejection sampling
  would be exact, but its acceptance rate falls exponentially in N.
- The full suite failed once on the Bessel check: `test_heat` set mpmath to 30
  digits globally and never reset it, and the Bessel kernel moved by 2e-14. The test
  now uses `workdps`, and the Bessel check asks for 1e-13.

Next: Polymath 15's barrier (the Euler-mollified lower bound on |f_t| along the
bottom edge of the barrier rectangle), or the two-level density of the odd twists.

## 2026-11-10: Polymath 15's barrier and the Euler-mollified bound, Λ ≤ 0.22 recomputed

Built:

- `barrier.py`, the numerical half of Polymath 15's proof (arXiv:1904.12438,
  section 8) at t₀ = y₀ = 0.2 and X = 6·10¹⁰ + 83952 − 0.5.
- The far region: `bsum`, Lemma 8.2's tail (`lemma_tail`) and the exact erfi
  integral of Remark 8.3 (`erfi_tail`), `sigma_floor` from (21), `gamma_constant`
  from (20), and `far_bound` and `far_sup` for |f_t − 1| when N ≥ 1.5·10⁶.
  `top_bound` does the y = 1 edge with the paper's split at N₀.
- The Euler mollifier over 2, 3, 5: `mollifier_terms`, `mollifier_range` for (94)
  and (95), `coefficients` for β_n and λ_n with the cutoff n/d ≤ N, and
  `lower_edge` for Lemma 8.5 (or the plain triangle inequality (98) with
  `improved=False`).
- `Barrier`: f_t on the rectangle from stored Taylor moments per time block, log γ
  from an mpmath center value plus a Gauss-Legendre integral of its derivative,
  bounds on |∂f/∂z| and |∂f/∂t| over a box, the error bound e_A + e_B + e_C,0, the
  mesh, and `verify`, which walks t from 0 to 0.2 checking Rouché's condition and
  the winding number at each step. `left_edge` feeds the zero-free region.
- `plot.plot_barrier` and docs/img/barrier.png.

Checks:

- `Barrier.f` against a 40-digit direct sum at x = 10⁶ + 0.3 (N = 282) and
  3·10⁷ + 0.7 (N = 1545): under 4e−15 at points spread over the whole box. At X it
  matches the 40-digit sum to every printed digit, while `effective.ft` in doubles is
  off by 1.3e−5 there.
- log γ against mpmath at two corners of the barrier box to 1e−12 mod 2π.
- The z and t derivative bounds against central differences at 300 random points
  in four boxes: the bounds are 4 to 30 times larger.
- `erfi_tail` against mpmath quadrature to 1e−12, and the chain
  sum ≤ head + erfi tail ≤ head + Lemma 8.2 tail.
- At t = 0, β_n is Möbius: the indicator of gcd(n, 30) = 1.
- Published values: min |f_0(x + i)| over the three barrier abscissas 4.319 (4.32),
  e_A + e_B + e_C,0 at the corner 1.2496e−3 (1.249e−3), Re s* ≥ 1.71433 (1.7143),
  |E| in [0.5351, 1.6340] (0.534, 1.635), |arg E| ≤ 0.5519 (0.553), B = 0.0740
  (0.075), the first lower-edge interval 0.0268 with the paper's constants (0.0263).

Results:

- The barrier: 269 time steps, 368,008 evaluations, 14 s, winding number 0 at every
  step, smallest |f_t| on any mesh 1.55. Mesh size 2,686 at t = 0 falling to 40 at
  the end; Polymath reports 11,076 and 56.
- Far region: A = 1.906 and B = 0.0740 at N = 1.5·10⁶, A + B = 1.980 the largest
  over N up to 10³⁰. Top edge |f − 1| ≤ 0.671. Left edge at t = 0.2: |f| ≥ 1.575 and
  |arg f| ≤ 0.127.
- Lower edge, tracking N inside each interval: 0.0308, 0.0495, 0.0937, 0.0639 on
  [69098, 8·10⁴], [8·10⁴, 1.1·10⁵], [1.1·10⁵, 2.2·10⁵], [2.2·10⁵, 1.5·10⁶]. The
  plain triangle inequality gives −0.175, −0.146, −0.081, −0.094.
- Distances of E f from the negative axis: 0.0100 right, 0.176 top, 0.843 left,
  0.0308 bottom, against 2.05e−3 needed.

Design notes:

- The first version of `Barrier` was off by 1e−4 at X. The center value of log γ
  has an imaginary part near 6.6·10¹¹, and casting it to a double kept 1e−4 rad.
  Reducing it mod 2π inside mpmath brought the error to 3e−15. The same cast is part of why
  `effective.ft` drifts at this height.
- A = 1.906 against the paper's 1.88. The two sums are 1.774 and 0.132, the tail
  piece B matches the paper to three digits, and A is decreasing in N, so I think
  the printed 1.88 is a slip. It only moves |f − 1| on the right edge from 0.955 to
  0.980, and the lower bound on |E f| there from 0.024 to 0.0107.
- The coefficients of E times f depend on N through the cutoff n/d ≤ N. The paper's
  numbers come out when they are taken at N₊; that is not quite a bound for every N
  in the interval. `lower_edge` takes, for each n, the worst state among the
  cutoffs reached inside [N₋, N₊] (at most nine), which costs 9 times the work and
  still clears every interval. The sharper constant c = e^(0.02y) instead of the
  paper's 1.03 more than pays for it.
- The box maxima of the derivative bounds are taken at the eight corners. That is
  exact in t, because every log-weight is linear in t, and correct to O(1/x) in
  x and y, covered by a 1e−9 slack in the exponent and a factor 1 + 1e−6.
- The first time step used a guessed |f| = 1 and needed 11,610 points, oddly close
  to Polymath's 11,076. Sizing it from a coarse pass at t = 0 (|f| ≥ 4.3) cut it to
  2,686.
- The barrier sweep reuses one block of stored moments per 0.01 of time: 12 orders
  in t and 32 in ω for a typical block, about 50 moments of 69,098 terms each.

Next: Hiary's amortized method for ζ(1/2 + it) in short intervals, or the
two-level density of the odd twists from the ratios conjecture.

## 2026-11-12: Twists of the Legendre curve over F_q(t), exact L-polynomials and a cut with nothing fitted

Built:

- `gf.py`: polynomials over F_p (division, gcd, powmod, distinct-degree root
  counting) and F_(p^m) as exp/log tables. The primitive polynomial is found by
  testing the order of t modulo each candidate (only candidates whose constant term
  is a primitive root mod p can work, which prunes most of them), and the table is
  built by doubling with powers of the companion matrix. `cubic_sums` counts
  points on y² = cubic for many cubics at once, and `correlate` is an m-dimensional
  FFT over (Z/p)^m.
- `funcfield.py`: `Curve` over F_p[t] with discriminant, c₄, the model at
  infinity, the conductor degree and deg L = deg N − 4. `traces` gives the
  Frobenius trace of every fiber over F_(p^m) (Frobenius orbits in general, one FFT
  for the Legendre curve), `power_sums` adds infinity, `from_power_sums` runs
  Newton's identities and completes the polynomial with the functional equation,
  and `LPoly` gives the exact order at T = ±1/q, the deflated polynomial, its roots
  and the SO-style eigenangles. `family` builds every monic squarefree twist of a
  given degree and computes its L-polynomial from one table of base traces.
  `central_k`, `lowest` and `compare` set the families against SO(N), the excised
  SO(N) and O⁻(N).
- `rmt.o_minus_angles`: Haar O⁻(2n) with the forced ±1 removed.
- `plot.plot_funcfield` and docs/img/funcfield.png.

Checks:

- Legendre curve: L = 1 (S₁ = S₂ = S₃ = 0) for p = 5, 7, 11, 13.
- Ulmer's Theorem 9.2 and section 10 (arXiv:math/0109163): degree and rank for
  y² + xy = x³ − t^d at nine (p, d) pairs with d | p + 1, all matching.
- Power sums out to N + 2 give c_(N+1) = c_(N+2) = 0. The fast family path equals
  the generic point count of each twisted curve. RH to 2e-8 over 11,741 twists,
  ε = (−1)^rank throughout, family size against the generating function
  (1 − qu²)/((1 − qu)(1 + u)²).
- Field layer: axioms, χ multiplicative with χ(−1) = (−1)^((q−1)/2), Frobenius fixes
  exactly F_p, orbit counts against the necklace formula, a₂ = a₁² − 2p and
  a₃ = a₁³ − 3p·a₁, the FFT correlation against the direct sum.
- O⁻(8) free angles against the USp(6) Fredholm gap probability: KS under 0.015 on
  20,000 draws.

Results:

- Over F_7, degree 4 twists: 1,573 curves, N = 8, ranks 0/1/2/3 = 660/789/121/3.
- q^(N/2) L(E_D, 1/q) = 4·q^(N/4)·k² in every even twist of 17 families (q = 3 to
  47). So the smallest nonzero central value is 4·q^(−N/4).
- With that cut, the 660 rank 0 even twists over F_7 against SO(8): KS 0.179 for
  Haar, 0.040 excised (critical 0.053). At N = 4 the excised fit stalls at KS 0.09
  to 0.12 for q = 29 to 47 while Haar improves slowly from 0.285 (q = 11) to 0.183
  (q = 47).
- k is even far more often than odd (60, 162, 37, 188 twists at k = 1 to 4 over
  F_7), which is why one cut for every twist overshoots: the cut removes 21.0% of
  SO(8) against 15.5% of twists with a central zero.

Design notes:

- The first family run took 66 s for 345 twists. 4% of them could not fix ε from
  c₀ to c_(N/2+1) and fell back to a generic point count over F_(5^6), O(Q²). Two
  fixes: a nonzero c_(N/2) forces ε = +1 (the functional equation pairs it with
  itself), and the remaining twists extend the fast path one field at a time
  instead of leaving it. Over F_47 that took the ambiguous share from 383 twists
  to none.
- The second slowdown was memory: blocks of 256 twists times 4.9 million points
  at F_(47^4). Blocks are now sized by the field and evaluated on one point per
  Frobenius orbit, weighted by orbit size, since χ(D(t)) a_t is Frobenius
  invariant.
- The primitive polynomial search took 8 s for F_(7^6), mostly on candidates like
  t^6 + c whose t has small order. Requiring the constant term to be (up to sign) a
  primitive root mod p brings it to 9 ms, and 0.12 s for F_(47^4).
- Bad fibers need no special case: −Σ χ(f(x)) is ±1 at a node and 0 at a cusp,
  which are exactly the multiplicative and additive traces, as long as the model
  is minimal. Twisting by D keeps minimality at the roots of D (v(Δ) = 6) and at
  infinity the generic model in s = 1/t handles both parities of deg D.

Next: a cut that depends on the 2-adic part of each twist (Tamagawa numbers at
the I₀* fibers), or the symplectic family sym² f over level 1 eigenforms.

## 2026-11-13: Symmetric squares of level 1 eigenforms, the ILS family at finite weight

Built:

- `hecke.py`: level 1 cusp forms from the unitriangular basis Δ^j E₄^a E₆^b (FLINT
  truncated products), the exact integer matrix of T_p on S_k, and `eigenforms(k)`:
  the characteristic polynomial of T₂, its roots as Arb balls, eigenvectors solved in
  ball arithmetic, normalized λ_f(p) for p < 2048 with a certified radius under 1e−20
  (precision doubles from 128 bits, also when the ball solve is singular). Plus the
  Eichler-Selberg trace formula with Hurwitz class numbers from reduced forms,
  Kloosterman sums and the Kloosterman-Bessel side of Petersson's formula.
- `symfamily.py`: L(s, sym² f) as a `SelfDual` (local roots e^(±2iθ_p), 1, gamma
  shifts (1, k − 1, k)), the harmonic weight 2π²/((k − 1) L(1, sym² f)), low zeros
  from `MellinLine` unfolded by θ/π, an argument-principle zero count, and `Family`
  (density, χ² with Pearson variance inflated by the weights, first zeros, save/load).
- The explicit formula for the family: Jackson kernel (sinc⁴, cubic-spline transform
  of support s), `smoothed` (zero side, with the mean density standing in beyond the
  stored zeros) and `predicted` (gamma side minus the finite prime sum) for any rule
  giving the family means of λ_f(p^(2j)): Sato-Tate/Petersson diagonal, Plancherel,
  exact Eichler-Selberg traces, exact Petersson.
- `plot.plot_symfamily` and docs/img/symfamily.png.

Checks:

- τ(n) from the basis and from the trace formula, n ≤ 40. LMFDB 1.24.a.a (verified
  live): T₂ polynomial x² − 1080x − 20468736, Hecke field Q(√144169), Tr a₃ = 339480.
  T₂T₃ = T₃T₂. Hurwitz values H(3..24) and the Kronecker-Hurwitz relation for n < 60.
  dim S_k = Tr T₁. Σ_f λ_f(p) and Σ_f (λ_f(p)² − 1) against Tr T_p and Tr T_(p²) to
  1e−12 at weights 48 and 100. Deligne's bound for every form up to weight 100.
  T₂ irreducible for every weight up to 500.
- sym² of the weight 12 form equals `delta_power(2)`. ω_Δ against the Petersson norm
  to 1e−12. Σ_f ω_f λ_f(m)λ_f(n) against Petersson's formula to 1e−11 for k = 24 to
  44, m, n ≤ 5.
- Zeros: Mellin line against the pointwise AFE, Turing complete on [42, 60] at weight
  36, argument-principle counts.
- Explicit formula: one form against its own coefficients to 1e−5 with zeros to
  x = 20; the whole of weights 32 and 36 against Petersson's exact means (harmonic) and
  the trace formula (natural) to 1e−5.

Results:

- 5,084 forms, weights 12 to 500, computed in 38 minutes with the checks (276 s for
  the 3,234 forms up to weight 400 without them). 25,577 zeros below x = 5.
- Turing's check caught a close pair (t = 96.4558, 96.4749, weight 400) that 8 sample
  points per gap had missed. Scans now use 32. All 1,271 argument-principle counts
  (every fourth form, below x = 5) agree.
- One-level density, weights 302 to 500, 30 bins on [0, 3]: χ² 486 against USp, 1,534
  against U, 2,834 against SO(even). No zero below x = 0.22 in the whole family.
- Lowest zero, weights 302 to 500: P(x₁ > 0.5) = 0.890 (USp 0.795), P(x₁ > 1.2) =
  0.093 (USp 0.110), KS 0.100 against the USp limit. Finite USp(2N) moves both the
  wrong way, and the likelihood fit over N ≤ 12 sits at the edge.
- Smoothed density, weights 302 to 500, largest error over x₀ ∈ [0, 3]: harmonic
  against the Petersson diagonal 2e−4 up to support 1, 0.006 at 3/2, 0.056 at 2,
  0.187 at 2.5. Natural against Plancherel 0.006 at 1/2 rising to 0.071 at 3/2.
  Harmonic against USp 0.14 to 0.35.
- Natural mean of λ_f(p²) − 1/p over weights ≥ 300: −0.007 (p = 2) to −0.015
  (p = 19). Harmonic mean: below 5e−4 for p ≤ 19. At weight 60 the harmonic mean of
  λ_f(p²) is 2e−16, 1.5e−7, 1.05, −0.53 for p = 2, 3, 5, 7: the Bessel term turns on
  at 4πp ≈ k − 1.

Design notes:

- Using arb balls for the eigenvectors means the cancellation in Σ c_i a_p(g_i) is
  tracked, not guessed. The basis coefficients at p ≈ 2000, weight 500 run to a few
  thousand bits (2,743 at most) while λ_f(p) is order 1.
- The ball solve drops the first row of (T − λ) and fixes c₁ = 1 (an eigenform has
  a₁ ≠ 0). At low precision the reduced matrix can come out singular as a ball,
  which is why ZeroDivisionError doubles the precision instead of failing. Weight
  162 was the first to need it.
- θ for sym² depends only on k (conductor 1), so `shape(k)` is shared by every form
  of that weight, and the zero side of the explicit formula maps stored x back to t
  by interpolation instead of rebuilding L.
- The explicit-formula test functions use a linear scale D_k t (fixed at x = 2), not
  θ/π, so that ĝ stays band-limited and the prime sum stays finite.
- `count_zeros` refuses rather than guesses near a zero: the step count is capped and
  the result must sit within 0.1 of an integer.

Next: the two-level density of this family, or the lowest zero from the explicit
formula's n-level terms (where the ILS diagonal should also say why x₁ is narrower).

## 2026-11-14: Hiary's amortized method, faster phases, and elliptic curves in the browser

Built:

- `multieval.log_phases` from the primes only. n^(−it) is completely
  multiplicative, so a smallest-prime-factor sieve gives φ(n) = φ(p) + φ(n/p) mod 2π,
  filled one Ω(n) level at a time with double-double sums (two-sum) and a
  double-double 2π. Only the 33,776 primes up to 398,942 go through mpmath at
  t₀ = 10¹² + 500.
- `blfi.py`: Hiary's band-limited function interpolation (Math. Comp. 80, 2011,
  arXiv:1002.2443). `subdivide(n₂, M)` cuts [M, n₂] into dyadic levels of M blocks
  of length 2ˡ plus the top-length tail; each block F_v(t) has spectrum in
  [0, 1/M], is centered to [−τ, τ] with τ = 1/2M, tabulated on one shared grid of
  spacing π/3τ, and rebuilt with the sinc times Kaiser-Bessel kernel (β = 3τ,
  λ = 2τ, ε = τ, reach c/ε, c = log(24√n₂/tol)). Evaluation is one matrix product
  per batch of points. `spin` gives e^(i(φ + u log v)) at full precision: log v as
  a head on a 2⁻¹⁶ grid plus a tail, u rounded to the same grid so the head product
  is exact, Cody-Waite reduction with a 34-bit 2π, one cos/sin pair.
- `blfi.compare` and `plot.plot_blfi` with docs/img/blfi.png: ⌊T^(1/4)⌋ points in
  [T, T + T^(1/4)] for T = 10⁶ to 10¹³, direct sum against BLFI against the NUFFT
  window.
- `web/js/elliptic.js`: semistable curves from a-invariants (BigInt discriminant),
  a_p by the Legendre sum stepped with cubic forward differences, a_n with the
  Hecke recursion, root numbers, Kronecker symbols and fundamental discriminants,
  twists, E₁, the complex incomplete gamma (series and Legendre's continued
  fraction, log Γ(z) hoisted out of the per-term loop), central values and order,
  Hardy Z, zeros by sign changes and Illinois.
- `web/js/curves.js` and `ec-worker.js`: the "Elliptic curves" section with presets
  11a, 37a, 389a, 5077a, any typed curve, a twist input, Z(t) with the central zero
  sized by its order, and the even twists' central values against d, clickable.

Checks:

- `log_phases` bit-identical to the per-n mpmath version at t₀ = 10⁴, 1.2·10⁸ and
  10¹² + 500 (n up to 398,942); spot values against mpmath at 40 digits.
- `subdivide` tiles [M, n₂] with (K − 1)M < v for 36 (n₂, M) pairs. The kernel
  rebuilds a random 200-term band-limited sum within 6·Σ|a|·e^(−c) for c = 10, 20,
  30. `spin` against mpmath for u up to 6·10⁴ and n up to 10⁷: below 1e−14.
- BLFI against mpmath `siegelz`: 2.5e−13 at 10⁴, 3.3e−13 at 10⁸, 7.3e−13 at 10¹⁰,
  1.1e−13 at 10¹² (the NUFFT window: 3.5e−13 at 10¹²). Main sum against the NUFFT
  window's at 777 points near 3·10⁹: below 1e−11. ζ(1/2 + it) against mpmath at 10⁶.
  Across the jump in N at 2π·200². Asking tol = 1e−3, 1e−6, 1e−9 at 10⁸ gives errors
  below each, decreasing.
- JavaScript against Python: conductors, root numbers and a_p for p < 60 of the four
  curves; L(11a, 1) = 0.253841860855911 and L′(37a, 1) = 0.305999773834052 (LMFDB)
  to 1e−14; central order 0, 1, 2, 3; Hardy Z at six heights to 1e−11; 44 twists of
  11a and 37a (conductor, sign, central value to 1e−11). Multiplicativity, the Hecke
  relation at p² and Hasse's bound. Kronecker periodicity and multiplicativity.
  Fundamental discriminants in [−20, 20]. The browser's twist scan of 11a gives the
  same 274 even, 283 odd and 33 vanishing twists with |d| ≤ 1000 as Python.

Results:

- Phases at 10¹²: 0.32 s instead of 2.22 s. ZWindow setup at 10¹² went from about
  1.3 s to 0.62 s, the Odlyzko check (10⁴ zeros from n = 10¹²) from 2.5 s to 1.5 s,
  and Polymath 15's 2,000-zero window at x = 2·10¹² from 4 s to 0.9 s.
- After setup, per point: direct sum T^0.49, BLFI T^0.28, NUFFT flat (fit over
  T ≥ 10⁸). At 10¹²: 7.6 ms direct, 0.32 ms BLFI, 3 μs NUFFT. Setup included,
  over 1,000 points: 1.06 ms BLFI, 0.62 ms NUFFT. At 10¹³: 24 ms, 0.69 ms, 3 μs.
  The NUFFT window is never slower, as Hiary expects in general.
- BLFI at 10¹² uses 8,559 blocks instead of 398,942 terms, 65 grid samples 2,094
  apart, c = 32.7.
- Browser: point counts for all primes below 3·10⁴ in 0.22 s (1.7 s with `%`).
  Z on [0, 40]: 57 ms for 11a, 1.1 s for 5077a. Twist scans: 0.3 s for 11a
  (|d| ≤ 1000), 1.3 s for 5077a (|d| ≤ 73).

Design notes:

- The shared grid is what makes BLFI fast in numpy. Every block is band-limited to
  the same band, so the kernel weights depend only on the point and the grid, and
  the block sums for a batch are A · table, a GEMM. The per-point cost is then
  dominated by building A (one complex exponential per block), not the product.
- The first version had a 1.4e−12 floor at 10¹² whatever the tolerance: u·log v is
  near 6,500 radians and a double there is only good to 9e−13. Dekker's two-product
  fixed it but doubled the cost; the grid split does it with plain multiplications
  because both factors are short enough for the product to be exact.
- The tolerance is honest but loose (about 10⁴ times): the bound uses sup|F_v|
  summed over blocks, and the real errors are random-signed.
- Python's `elliptic.zeros_below` fits ξ(√u) on [0, T²] with Chebyshev polynomials.
  ξ decays like e^(−πt/2), so at T = 20 the roots near the top are off by up to
  2e−6 (11a) and 4.7e−3 (5077a). Everything that uses it works at x ≤ 3, where
  the fit is accurate, so it stays; the browser reference zeros are polished with
  Illinois on Z.
- The twist range in the browser is set by a budget of 3·10⁴ coefficients per twist
  (|d| ≤ 2π·3·10⁴/(36√N)), and the Z range by about 9,000 terms per point.

Next: speed up the incomplete gamma for |w| near |z| (Temme's uniform expansion)
so high conductors are cheap in the browser, then the two-level density of the odd
twists from the ratios conjecture.

## 2026-11-15: BSD for the Legendre twists, a 2-descent over F_q(t), and a floor per twist

Built:

- `gf.factor`: distinct-degree factorization followed by Cantor-Zassenhaus splitting.
  `gf.primes_dividing` lists the irreducible factors of any polynomial, taking p-th
  roots when the derivative vanishes.
- `bsd.py`. `local` gives the valuation and the quadratic character of the leading
  residue at a place (a monic irreducible or infinity). `kodaira` reads the fiber
  type, c_v, v(Δ_min) and the conductor exponent off the valuations of e_i − e_j for
  a model y² = (x − e₁)(x − e₂)(x − e₃). `selmer_rank` is a full 2-descent:
  `local_image` finds the order 4 image of E(K_v)/2E(K_v) in (K_v*/K_v*²)², and the
  Selmer group is the kernel of a matrix over F₂. `torsion` bounds the odd torsion by
  the gcd of point counts. `arith` puts it together with BSD and returns |Sha| for the
  rank 0 twists. `excise` and `ks_mix` compare the lowest eigenangles with SO(N)
  conditioned on a different floor for each twist.
- `plot.plot_bsd` and docs/img/bsd.png.

Checks:

- 22 families (q = 3 to 47, deg D = 2 to 8), 19,324 twists, 14,336 of analytic rank
  0: |Sha| = L(1/q)·|tors|²·q^(d−1)/τ is a perfect square in every one, between 1 and
  784. dim Sel₂ − rank − 2 is even everywhere, |Sha| is odd exactly when that is 0, and
  2^(dim Sel₂ − rank − 2) divides |Sha|. The descent never uses the L-function.
- Conductor degree from the fibers against `funcfield.Curve` (rad(Δ) and
  rad(gcd(Δ, c₄))) and against deg L + 4. Residue character against the norm
  character for irreducibles of degree 2 to 4. Factorization against the necklace
  count of irreducibles.
- Hasse bound and divisibility by 4 for the point counts.

Results:

- At degree 4, τ = 2·2·4·4^ω, H = q³ and the torsion is (Z/2)², so k² = 4^(ω−1)|Sha|.
  The 4 in q^(N/2)L(1/q) = 4q^(N/4)k² is c₀c₁c_∞ times one I₀* fiber over |tors|².
- The local floor k ≥ 2^(a + dim Sha[2]/2) is exact for 88.2% of the rank 0 twists over
  F_7 (N = 8), 84.3% over F_5 (N = 12), 87.6% over F_3 (N = 16). The rest have
  elements of order 4 in Sha.
- Truncating at the floor (det(I − A) ≥ 4^(1+a) q^(−N/4)) is worse than one global
  cut: KS 0.123 against 0.040 over F_7. By group the direction is right (over F_5 at
  N = 12, central zeros 5.5%, 13.6%, 18.4%, 39.3% for a = 0 to 3; mean θ₁ 0.200 to
  0.278) but the size is off (predicted 15.7% to 76.5%).
- Rounding √(det(I − A)/floor) to the nearest k instead (the CKRS discretization,
  cut at a quarter of the floor) matches by group: predicted 8.0%, 15.7%, 29.7%,
  51.3%, mean θ₁ 0.198 to 0.288. KS over F_5 at N = 12: 0.028 with Tamagawa and Sel₂
  floors, 0.035 with Tamagawa only, 0.044 for the global cut (critical 0.022). Over
  F_3 at N = 16: 0.044 against 0.052 (critical 0.042). The per-twist floors win in
  four of five families at N ≥ 8; over F_7 the global cut stays best (0.040 against
  0.047). Nothing changes at N = 4.

Design notes:

- c_v = 4 at every additive fiber needs no Tate's algorithm: in odd residue
  characteristic the identity component of an additive Néron model is pro-p, so the
  rational 2-torsion injects into the component group, and I_n* groups have order 4.
  Additive plus full 2-torsion also rules out every type except I_n* with n even.
- The first version missed the I₀* fibers over F_3. Bad places came from rad(∏ e_i −
  e_j) computed as f / gcd(f, f′), and in characteristic 3 the factor D³ has zero
  derivative, so it disappeared. `primes_dividing` handles it.
- `local_image` starts from the 2-torsion images, which often span the whole order 4
  group, and otherwise samples x = a/P^j. Every sample is an exact local point
  (Hensel in odd characteristic), so the only failure mode is not finding enough of
  them, which raises.
- The 4,333 even twists over F_5 at degree 6 take about 35 s, most of it the descent
  in pure Python.

Next: the distribution of dim Sel₂ across the twists against the Swinnerton-Dyer and
Kane Markov chain and Poonen-Rains, then the odd part of Sha against the BKLPR model.

## 2026-11-16: Selmer statistics, the odd part of Sha, twist moments and the hyperelliptic ensemble

Built:

- `selmer.py`. `symbols` reads every residue symbol the descent needs off the
  factorization of D (the symbols between its prime factors and their classes at t
  and t − 1), and `symbolic_rank` recomputes dim Sel₂ from those bits alone, with the
  local images at t, t − 1 and infinity cached per q. `random_symbols` draws them
  subject to reciprocity, `law` compares a family with that model, and
  `poonen_rains`, `equilibrium`, `markov` and `chain` give the Poonen-Rains law and the
  Swinnerton-Dyer/Kane chain. `bsd.selmer_dim` now takes the local blocks directly,
  so the symbolic and full descents share the linear algebra.
- `bklpr.py`. Determinant valuations over Z/p^K by elimination with minimal valuation
  pivots, random alternating matrices, MacWilliams' counts, the BKLPR and Delaunay
  probabilities for rank 0, and Haar samples from SO(N, Z/p^K) as products of
  reflections (with spinor norm control). `odd_sha` compares the p-part of |Sha| in a
  family with BKLPR and with SO(N, Z_p).
- `twistmoments.py`. `diagonal` is the first-moment recipe as one two-variable
  generating function (x for deg f, u for deg D), with local factors at every good
  place of degree up to deg D / 2 and the coprimality condition as a division by
  1 + u^d. `recipe_first` turns it into the predicted mean through the exact AFE.
  `moments` and `so_ratios` compare the even twists with Keating-Snaith SO(N).
- `hyperelliptic.py`. L-polynomials of y² = D(x) for every monic squarefree D of
  degree 2g + 1 from vectorized character sums, central values, eigenangles,
  the finite diagonal recipe, the Andrade-Keating formula and USp(2g) moments.
- `gf.GF.degrees` (exact degree of each field element, shared with
  `bsd.point_counts`) and `gf.character_sums` (shared with `funcfield`).
- `plot.plot_selmer`, `plot.plot_twist_moments`, `plot.plot_hyperelliptic` and the
  three charts.

Checks:

- `symbolic_rank` equals the full descent on every twist of the families (q, deg D)
  = (3, 4), (5, 3), (7, 2), (11, 2), (13, 2). Real and random symbols both satisfy
  reciprocity. The Selmer parity equals the rank parity in every family `law` sees.
- Poonen-Rains sums to 1 with mean p + 1 for p = 2, 3, 5; the equilibrium has
  E[2^s] = 3 and P(s = 0 | even) = 0.419422; 60 steps of the chain reach it.
- `det_valuation` against integer determinants of 400 random 4 × 4 matrices.
  MacWilliams' counts sum to q^(n(n−1)/2) and match brute force for 4 × 4 over F_3.
  The alternating matrix model reproduces BKLPR and the Delaunay first step within
  0.02. The SO(N, Z/p^K) sampler matches exact enumeration (SO(2, Z/9) for both
  discriminants, SO(3, Z/3)) and lands in the requested spinor coset.
- v_p|Sha| = v_p(q^N L(1/q)) for p = 3 and 7 on every rank 0 even twist over F_5.
- `diagonal` against a brute-force sum over every monic f (factored with
  multiplicity) and every D for q = 3, deg D = 4 and q = 5, deg D = 2; 8/9 by hand at
  q = 3, deg D = 2. ε_D = χ(D(0))χ(D(1)) on every twist over F_5 and F_7 at degree 4.
- Hyperelliptic c_1 and c_2 against the Dirichlet series with independently computed
  residue symbols, all roots on |z| = q^(−1/2), central values nonnegative,
  Σ_D c_1 = 0, USp(2) moments by hand and USp(4) by Monte Carlo.

Results:

- Selmer at deg D = 2: TV to the symbol model 0.161 at q = 7, 0.063 at 13, 0.022 at
  47, where two model samples of the same size differ by 0.015 on average. At
  deg D = 3 it falls from 0.087 (q = 5) to 0.021 (q = 23) but stays above noise
  (E[2^s] 2.12 against 2.21). Random symbols with ω linear factors approach the Kane
  equilibrium as ω grows (E[2^s] = 3.07 at ω = 14).
- Odd Sha at N = 4: share with 3 ∤ |Sha| goes 0.857, 0.802, 0.774, 0.744 for q = 11,
  17, 31, 47, against 0.639 for BKLPR and 0.644 for Haar SO(4, Z_3). Slow.
- First moment of the Legendre twists: recipe minus mean over F_3 is 0.444, 0.127,
  0.050, 0.018, 0.0041 for deg D = 2 to 10; over F_5 0.332, 0.066, 0.0086. Moments of
  the even twists over SO(4) at q = 61: 0.999, 0.983, 0.957, 0.925 for k = 1 to 4.
- Hyperelliptic: Andrade-Keating is off by −8.1e−3, 3.9e−3, −7.1e−4, 1.2e−4, 4.8e−5
  for g = 2 to 6 over F_3 (the last over 1,062,882 curves, 68 s), and by 2.5e−5 for
  g = 4 over F_5 (1,562,500 curves). Moments over USp(4) at q = 13: 0.976, 0.944,
  0.905. At fixed q = 3 the k = 1 ratio falls toward P(1) = 0.734.

Design notes:

- The symbol model is what makes the Selmer comparison honest: the equilibrium law
  is a large-ω statement, and these families have ω ≤ 4. Comparing with random
  symbols at the same factor degrees separates "the symbols are not random yet"
  (which goes away with q) from "there are not enough primes" (which does not).
- The recipe needs the root number as a function of D. Reading it off the data first
  (ε_D is the symbol of D at t times the symbol at t − 1) turned (1 + ε_D) into a
  second diagonal, f·t(t − 1) a square, instead of a case split.
- The recipe gap is exact arithmetic (Fractions over all twists), so the decay rate
  in deg D is a measurement, not a fit.
- A KS distance on the lowest hyperelliptic angle is dominated by atoms of the
  discrete L-polynomial distribution (10.6% of the genus 1 curves over F_47 share
  one value of c_1), so the README reports means and histograms instead.

Next: Florea's second and third moments for the hyperelliptic ensemble and the
constant in the secondary term of the first, then the one-level density of the twists
with the lower-order terms checked against exact eigenangles.

## 2026-11-17: Florea's moments, the first moment to genus 10, and a period-3 term

Built:

- `hypermoments.py`. `irreducibles` builds the monic irreducibles of degree d as
  minimal polynomials of the elements of F_{q^d} with orbit size d. `squarefrees`
  walks products of distinct irreducibles, so every squarefree f₀ of degree at most n
  comes with its factor degrees, and `squares` does the same for h with
  multiplicity. `lpoly` gives Σ_D (D/f₀) u^deg D from the character sums of f₀ up to
  half its degree and the functional equation (with the (1 − u) factor split off for
  even degree and the reciprocity sign (−1)^((q−1)/2 · deg D · deg f₀) for q ≡ 3 mod 4).
  `dual_coefficients` sums over f = f₀h² instead of over D and returns the exact
  T_j = Σ_D c_j(D), `dual_mean` the exact first moment.
- `florea_R` is (6.13) of arXiv:1505.03094 as printed, `florea_D` the log of
  ∏_P D_P(z, w) from Lemma 6.3 in mpmath, `printed_dlog` and `euler_dlog` the two
  versions of the log-derivative.
- `recipe` evaluates the Andrade-Keating/CFKRS recipe for the k-th moment: 2^k sign
  patterns, the Euler product with the ζ_A(1 + α_i + α_j) pulled out, and the value at
  α = 0 as the mean over a circle α = t·(1, ..., k) at 60 digits. `arithmetic_factor`
  is the remaining product at 0.
- `plot.plot_florea` and docs/img/florea.png.

Checks:

- `irreducibles` against the Möbius count and `factor`; `squarefrees` against every
  monic squarefree polynomial of degree ≤ 5 over F_3 with factor degrees; every monic
  of degree j ≤ 6 is f₀h² exactly once (q^j pairs).
- `lpoly` against the Dirichlet series Σ_{deg D = k} ∏_{P | f}(D/P) for degrees 1 to 5
  over F_3 and F_5.
- `dual_coefficients` equals the brute-force column sums for (q, g) = (3, 2), (3, 3),
  (5, 2), (7, 2), and `dual_mean` equals the mean over every curve for (3, 4) and
  (5, 3) to 13 digits.
- The closed product ∏_P D_P(q^(−4/3), q^(−1/3)) in the paper matches D_P exactly
  (checked in rationals per prime and as a product). The closed log-derivative does
  not: z·d/dz log D_P(z, qz) at q^(−4/3) is 2.6, 3.2, 4.8 times the printed term for
  primes of degree 1, 2, 3 over F_5. R changes by about 5% between the two.
- `recipe` for k = 1 equals `andrade_keating` to 12 digits; for k = 2, 3 it is a
  polynomial in g of degree 3 and 6 (finite differences); the ratio to
  arithmetic_factor × Keating-Snaith goes to 1 like 1/g (gap 0.0062 at g = 800 for
  k = 2 over F_3, a quarter of the gap at g = 200).

Results:

- First moment over F_5 to genus 10 (1.5·10¹³ curves at genus 9 in 46 s). The
  difference from Andrade-Keating falls from 3.5e−4 to 1.2e−10 while
  N = difference·|H|/q^((2g+1)/3) stays in [−0.6, 0.6]: the secondary term has the
  size Florea proves. Its shape does not match R: N goes −0.31, −0.52, −0.59 for
  g = 4, 7, 10, +0.40, +0.42, +0.61 for g = 3, 6, 9, and −0.06, 0.12, 0.17 for
  g = 2, 5, 8, against R between 0.007 and 0.057. Same pattern over F_13 (to g = 6),
  F_17 (to g = 5) and F_3 (to g = 13). Three-genus averages of N over F_5 are 0.011,
  0.007, 0.060 against R = 0.013, 0.032, 0.051.
- The integrand of (6.11) has (1 − q⁴z³)² in the denominator, so the contour shift
  crosses double poles at all three cube roots of q^(−4/3). Only the real one is
  kept. Numerically, the two complex residues of the printed S_{g−1} integrand are
  4.6 to 5.2 times the real one over F_5 for g = 4 to 9, and they rotate by ω^g. That
  is a period of 3 at the right size. The S_g integrand is not printed, so the full
  correction is not computed.
- Second and third moments against the recipe: ratio − 1 is +1.0e−5 and +2.0e−5 at
  genus 6 over F_3 (1,062,882 curves), −1.8e−5 and −2.5e−5 at genus 4 over F_5, and
  +8.2e−6 and −2.8e−7 at genus 2 over F_13. The full degree 6 polynomial for the cubic
  moment holds, not only its leading term.

Design notes:

- The dual sum is the function field version of Poisson summation in Florea's
  proofs, but done exactly: for fixed f the sum over squarefree D is one coefficient
  of a rational function, so nothing is approximated. The cost moves from q^(2g+1)
  curves to about q^g pairs (f₀, h), plus L-polynomials of degree ≤ g − 1.
- Pulling ζ_A(1 + α_i + α_j) out of the recipe's Euler product is not optional: the
  raw product diverges for k ≥ 2, and the leftover needs the truncation depth tied
  to the working precision (q^d ≤ 10^25 at 60 digits), or π(d)·(rounding) blows up.
- Averaging over a circle instead of differentiating: each of the 2^k terms has a
  pole of order up to k(k + 1)/2 at α = 0, but their sum is analytic, so the
  trapezoid rule on |t| = r is exact up to aliasing far below the precision.

Next: the one-level density of the Legendre twists with lower-order terms checked
against exact eigenangles, then cubic twists over F_q(t) with q ≡ 1 mod 3.

## 2026-11-18: Low-lying zeros of the twists with lower-order terms

Built:

- `onelevel.py`. `exact_traces(E, N, n, sign)` is the exact family mean of Tr Θⁿ over
  squarefree monic D of degree N prime to Δ, optionally restricted to (D/M) = sign
  with M the multiplicative places. Each place P of degree d | n contributes
  d·a_{P^k}(E) times the average of χ_D(P)^k, and that average is a coefficient of a
  rational function: (1 − qu²)/(1 − qu) over (1 + u^d) and the bad places for even k,
  L(u, (·/P))(1 − qu²)/(1 − u^(2d)) over the bad places twisted by (Q/P) for odd k.
  `weights` builds both for every place of degree d at once, with the characters
  (Q/P) read off as χ(Q(α)) at a root α.
- `limit_traces` (the N → ∞ diagonal with weights |P|/(|P| + 1)) and `ms_traces`
  (Meisner-Södergren, arXiv:2110.00102 Theorem 1.3, plus a term for the place at
  infinity).
- `sym2_sums`, `sym2_degree`, `sym2_lpoly`: L(u, sym² E) over F_q(t) from point
  counts, for curves whose bad fibers are all I_n or I_n*.
- `rmt_trace(dim, det, n)`: ∫ Tr Uⁿ over SO and O⁻ in even and odd dimension.
- `density_gap`, `plot.plot_onelevel`, docs/img/onelevel.png.
- `gf.minimal_polys` returns the roots together with their minimal polynomials;
  `hypermoments.irreducibles` is now a sort of it.

Checks:

- `exact_traces` equals the mean over `family` (L-polynomials from point counts) as
  exact fractions for the Legendre twists over F_3 (deg D = 3, 4), over F_5 (2, 3)
  and for y² = x(x − 1)(x − t²) over F_3, and for each root number separately.
- `char_sum` against brute-force sums of Legendre symbols over every squarefree D.
- `rmt_trace` against a Haar Monte Carlo of O(6) and O(7) split by determinant.
  This caught a wrong odd-n value for O⁻(2m) in the first version.
- L(u, sym² E) = 1 for the Legendre curve over F_3, F_5, F_7 (point sums vanish for
  m = 1..5), as the conductor count predicts. For λ = t² over F_3 it is
  1 + 4u + 27u², for λ = t³ over F_5 it is 1 − 74u² + 15625u⁴: functional equation,
  roots on |u| = q^(−3/2), and Newton power sums equal to the point counts past the
  degree.
- `limit_traces == ms_traces` exactly for two curves and both parities of deg D.

Results:

- Over F_3 the limit is 5/18, 0.742, 0.878, 0.972 at n = 2, 4, 6, 8, far from the
  orthogonal 1 at small n. The exact mean approaches it like q^(−0.90N): at n = 2 the
  gap is 0.46 at deg D = 2 and 1.7e−12 at deg D = 30.
- At deg D = 6 the means at n = 8 and 10 are already off (1.32 and 1.73 for root
  number +1), where the error term q^(n/2 − N) is 1/9 and 1/3, and at n = 12 = deg L
  they are −3.07 and 3.33 against 0 for SO(12) and 2 for O⁻(12).
- dev_E(f) for the Fejér f̂ = (1 − 2|u|)₊ is −1.150 over F_3 and −0.626 over F_5.
  deg D·(density − O integral) goes −0.362, −0.561, −0.701, −0.784, −0.847 for
  deg D = 4..12 over F_3, within 0.007 of the value from the limit traces at every
  degree. The convergence to dev is slow because the second-order term is
  3.65/deg D.
- (D/M) is the root number over F_3 for every deg D from 1 to 7, and differs from it
  by (−1)^deg D over F_5.
- Over F_3 the odd-n means vanish exactly for even deg D: t ↦ 1 − t sends the
  Legendre curve to its twist by −1, so D(t) ↦ D(1 − t) flips the sign of Tr Θⁿ for
  odd n when −1 is not a square.

Design notes:

- The exact mean is the twist family's version of yesterday's dual sum: the
  average over D of χ_D(P) is one coefficient of a rational function, so the
  family never gets enumerated. The cost is set by the places of degree up to n
  (n ≤ 12 over F_3 before the field tables get large), not by q^N.
- Working point by point in P¹(F_{qⁿ}) rather than prime by prime keeps the
  diagonal simple: χ(D(x)) = 1 exactly when x lies in F_{q^(n/2)}, and the trace
  over F_{qⁿ} at such x is a_x² − 2q^(n/2) from the trace over F_{q^(n/2)}.
- For sym², a place with potentially multiplicative reduction contributes 1 in
  every degree, since sym² of a quadratic twist of the Tate curve is sym² of the
  Tate curve. That single fact makes Σ_x a_x(sym²) vanish for the Legendre curve.

Next: cubic twists over F_q(t) with q ≡ 1 mod 3 (cubic residue symbols on F_q[t],
L-polynomials of y² = x³ + BD², unitary-flavoured lower-order terms from
Meisner-Södergren's Theorem 1.7), then the BSD formula for the rank 1 odd twists.

## 2026-11-19: Cubic twists over F_q(t)

Built:

- `cubic.py`. `Eis`, an exact Eisenstein integer a + bω, for anything valued in
  Z[ω]. `index(F)` gives the cubic class of every element of F_{p^m}, normalized so
  that x^((q^m − 1)/3) and the residue symbol (A/P)₃ = A^((q^d − 1)/3) mod P map to
  the same power of ω for every m. `char_sums` sums χ₃(P(x)) over F_{p^m}, `lpolys`
  turns those into L(u, (·/P)₃) by Newton's identities (cubic reciprocity makes
  (A/P)₃ = (P/A)₃ for monic A and P since (q − 1)/3 is even), and `jacobi` gives
  Λ_P = Σ_f χ₃(f² − B(α)) for every prime of degree d from one FFT correlation.
- `cubictwist.py`. `cubefree` lists Meisner and Södergren's family: D = D₁D₂²,
  D₁ and D₂ squarefree, coprime and prime to B, deg D₁D₂ = N, 3 | deg D.
  `orthogonal_family` builds L(Ẽ_D, u) for y² = x³ + BD² from point counts, and
  `unitary_family` builds L(E ⊗ χ_D, u) over Z[ω] for any E. `hecke_split`
  writes L(Ẽ_D, u) = H(πu)·H̄(π̄u) with H the L-function of χ₃η(BD²) and π the
  Jacobi sum −Σ_f χ₃(f² − 1), checked coefficient by coefficient for every twist
  with N = 2 and both B.
- `weight(q, N, d, L, bad)`: Σ_D ξ(D) over the family for ξ = (·/P)₃ (or the
  principal character mod P, or the trivial one for the family size), as the
  coefficient of a product over primes in two variables, filtered mod 3 over the
  cube roots of unity, with prime sums from L(u, ξ) by Möbius inversion over degree.
- `exact_traces(E, N, n)`: the exact family mean of Tr Θⁿ, and the diagonal alone.
- `funcfield.traces` has a fast path for j = 0 curves: a_x is one table lookup in
  −Σ_X η(X³ + c), computed by a correlation, where the old route summed cubics for
  every x. The first exact run at n = 6 over F_7 was still on that step after
  several minutes; with the lookup the whole N = 3, n = 6 run takes 11 s.
- `gf.evaluate` evaluates many polynomials at many field elements, shared by the
  quadratic and cubic character sums. `plot.plot_cubic`, docs/img/cubic.png.

Checks:

- Cubic reciprocity on pairs of primes of degree up to 3, the symbol against the
  field index, multiplicativity.
- L(u, (·/P)₃) against direct sums over monic A for P of degree 3 and 4, and the
  Riemann hypothesis for it: roots on |u| = 7^(−1/2), plus u = 1 exactly when 3 | d.
- |Λ_P|² = q^d and −(Λ_P + Λ̄_P) = a_P from point counts, for every P of degree up
  to 3 and three B; Λ_P = 0 when P | B.
- `cubefree` against a brute-force scan of monic D; `weight` against Σ_D (D/P)₃
  over every D for N = 2, 3 and primes of degree 1 to 3; family sizes for N up to 4.
- L(Ẽ_D, u) from `orthogonal_family` equals `lpoly` on the twisted curve, with the
  degree from the conductor; for E ⊗ χ_D the power sum one past the degree matches
  the L-polynomial, the leading coefficient has norm q^(2M), all roots on the circle.
- `exact_traces` equals the brute-force means as exact fractions, for two choices
  of B at N = 2, 3 and for the Legendre curve twisted by χ_D.

Results:

- |λ_P| = 1 for every P ∤ B, because Λ_P is χ₃(−B(α))η(−B(α))·J(χ₃, η). Over F_7
  with B = t² + 1, (m/q^m)·Σ|λ_P|² is 1.000, 0.816, 0.980, 0.980, 0.9996 for
  m = 1..5, not the 1/2 of Corollary 1.9 in arXiv:2110.00102.
- With that, the exact means for y² = x³ + (t² + 1)D² over F_7 at N = 12 are 0, 0,
  0.0481, 0, 0, −0.0048 for n = 1..6. Theorem 1.6 and Conjecture 1.10 say η₂(n),
  1 at even n. The family is CM: L(Ẽ_D) is a product of two conjugate Hecke
  L-functions, and the zeros of the 1,430 twists with deg rad D = 4 are flat on
  [0, π] with no orthogonal bump at either end. Theorem 1.7's 3 | n term gives
  0.0583 at n = 3 against 0.0481 exact, the gap being the share of D prime to P.
- Root number +1 for all 1,430 of them, central order 0, 2 or 4 (1271, 152, 7).
- Both families share a mean formula, because W(P) = Σ_D (D/P)₃ is real
  (D₁D₂² ↦ D₂D₁² conjugates χ_D). For the Legendre curve twisted by χ_D the
  means at N = 12 are 0 except 0.0357 at n = 6, the unitary picture.
- For B = t the means vanish unless 6 | n: t ↦ ct permutes the family and
  rotates each degree-n term by ψ(c)ⁿ with ψ sextic.
- The off-diagonal part at n = 6 drops from 0.63 at N = 2 to 7.5e−5 at N = 9.

Design notes:

- Everything in Z[ω] stays exact. Writing values as a + bω with ω² = −1 − ω gives
  a unique form, so dividing by k in Newton's identities either works exactly or
  is a bug, and it raises.
- The mod 3 condition on deg D is what makes the family awkward: deg D = deg D₁ +
  2 deg D₂ is not the generating variable. Tracking deg D₁ with an extra variable
  x and averaging over x³ = 1 turns it into three ordinary Euler products. The
  degree character x^(deg R) is then just another character in the prime sums.
- The cost is the L-polynomials of the primes of degree n (19,594 over F_7 at
  n = 6), each from character sums over F_{7^m} with m < n, and then a few hundred
  Eisenstein operations per prime. N = 12 at n = 6 takes 49 s.

Next: sextic and quartic twists of the CM curves with the Hecke L-functions split
out coefficient by coefficient, then BSD for the rank 1 odd quadratic twists.

## 2026-11-21: Sextic and quartic twists over F_q(t)

Built:

- `cmtwist.py`. `Gauss`, an exact Gaussian integer, beside `Eis`. `jacobi` and
  `frobenius` give J(χ₃, η) and J(χ₄, η) over F_{p^m} and the Frobenius π of
  y² = x³ + 1 or y² = x³ + x in the normalization of the residue symbols.
  `hecke_sums` and `hecke` build H(u) = ∏_P (1 − χ̄_P(c)u^(deg P))^(−1) from
  character sums over F_{p^m}, with the place at infinity when n | deg c, and
  `split` multiplies H(πu)·H̄(π̄u) back into an integer L-polynomial.
- `powerfree` lists the full twist family (D monic, n-th-power-free, prime to B);
  `family_traces` gives brute-force means of Tr Θⁿ from point counts.
- `exact_traces` computes the same means from one Euler product per place:
  Σ_D ψ(D)u^(deg D) = L(u, ψ)·∏_{R | B}(1 − ψ(R)u^(deg R))·(1 − qu^n)/∏_{R | BP}(1 − u^(n deg R)),
  with L(u, (·/P)_n^j) from `char_lpoly` by n-th power reciprocity, including its
  sign (−1)^(j((q − 1)/n) deg A deg P). `limit_traces` is the deg D → ∞ limit in
  closed form.
- `cubic.index` and `cubic.root` take the order (3, 4 or 6), with χ₆² = χ₃ in the
  existing cubic normalization; `newton` and `logderiv` work over either ring.
- `funcfield.j1728_traces`: a_x for y² = x³ + cx from one correlation, used by
  `traces` and so by `lpoly` for every j = 1728 curve.
- `plot.plot_cm`, docs/img/cm.png.

Checks:

- Hasse-Davenport: frobenius over F_{p^m} equals π^m for m ≤ 3, and |J|² = p^m,
  over F_7, F_13 (sextic) and F_5, F_13 (quartic).
- π + π̄ against point counts of y² = x³ + 1 and y² = x³ + x.
- H(πu)H̄(π̄u) equals `lpoly` of the twisted curve for ten curves, among them
  c with repeated factors and c of degree 6 or 4 (good reduction at infinity).
- L(u, (·/P)_n^j) against direct sums over monic A of degree below d, every j.
- `powerfree` against a scan of monic D; `family_size` against its length.
- `exact_traces` equals `family_traces` as fractions in eight cases.
- The diagonal at deg D = 11, 12 matches `limit_traces` to 1e−6, and is nonzero
  exactly where expected.

Results:

- Over F_7 with B = t² + 1 the exact means for n = 1..6 are 0, 0, 0, −0.00001, 0,
  0.01459 at deg D = 9 and 0.57143, −0.04082, −0.05831, 0.03915, −0.01404, 0.01702
  at deg D = 10, both equal to the closed-form limit to five places (143/9804 at
  n = 6). When 6 | deg BD the place at infinity is good with the same Frobenius
  for every twist, and that shared factor stays in the mean forever: 4/7 at n = 1.
- max over n ≤ 6 of |exact − limit| goes from 0.94 at deg D = 2 to 6.8e−11 at
  deg D = 14, roughly q^(−N).
- Quartic over F_5, B = t² + 1: means at deg D = 12 vanish except 0.05385 (n = 4)
  and 0.05829 (n = 8); at deg D = 10 the mean of Tr Θ is −0.4 = −tr(1 + 2i)/5.
- Central orders are even, since L(E, 1/q) = |H(π/q)|²: 15,036 / 1,399 / 29 at
  orders 0 / 2 / 4 among the 16,464 sextic twists with deg D = 5 over F_7, and
  8,283 / 1,604 / 65 among the 9,952 quartic twists with deg D = 6 over F_5.

Design notes:

- One π for the whole family is what makes this clean. The local Jacobi sum at a
  degree d place is a Jacobi sum over F_{q^d}, and Hasse-Davenport turns it into
  a power of the one over F_q. So the family only varies through the residue
  symbol χ̄_P(BD), and every mean reduces to character sums of D mod P.
- Taking every sixth-power-free D (not just squarefree D) makes the Euler product
  simpler: 1 + ψ + ... + ψ⁵ telescopes to (1 − ψ⁶u^(6d))/(1 − ψu^d), and ψ⁶ is
  principal, so the numerator is a zeta function in u⁶.
- The infinity term is a fixed character value χ̄(lead B), which a test pins to
  −tr(π)/q at n = 1.

Next: BSD for the rank 1 odd quadratic twists, with generators from the elliptic
surface and Shioda heights, or the second moment of the Legendre twists against
Bui, Florea, Keating and Roditty-Gershon.

## 2026-11-23: No Siegel zeros below 10^6, and certified Dirichlet zeros

Built:

- `siegel.py`. `constants(r)` recomputes φ and E of Lu, Zaman and Zhao
  (arXiv:2602.03626, Theorem 6.3 and Corollary 6.4) from the arcs θ_k, the Jensen
  integrals A and B, the convexity constants C₂, C₄, C₈ and the J₀ bound 1.912.
  `bound(q, k, c)` is the right side of their criterion with β = 1 − c/log q.
- `fundamental(X)` sieves all fundamental discriminants with |d| ≤ X. `scan` runs
  the prime sum for many d at once, one Legendre table per prime, switching to
  Euler's criterion when few d are left. `character_table` builds χ_d on residues
  mod |d| as a product of local characters (Legendre symbols, χ₋₄, χ₈), and
  `scan_one` sums one d over millions of primes in doubling chunks.
- `resum` redoes a partial sum in Arb. `positive_on` is a direct check that
  L(σ, χ_d) > 0 on an interval: Arb point values plus |L′(σ)| ≤ φ(q)/(eσ).
- `verify(X)` chains three passes (λ = 1.6, 1.3, 3.5) and the direct check.
- `lcertified.py`. `isolate` finds sign changes of Hardy's Z_χ in Arb balls on
  [−T, T], `certify` adds Turing's method with Booker's bound for χ and χ̄ on
  [T, T + 10], and `Certificate.count` gives the certified N(T, χ).
- `selfdual.turing_bound(q, mu, t1, t2)`, the Booker bound without a SelfDual.
- `plot.plot_siegel`, `plot.plot_bmor`, docs/img/siegel.png and docs/img/lzeros.png.

Checks:

- φ and E at λ = 1.6, 1.3, 1.2, 1.1 round up to the paper's Table 1 exactly
  (0.226748 / 1.161302 at λ = 1.6), and φ → 1/4 as r → 0.
- `fundamental(10^6)` has 607,925 entries, 6/π² of 10^6 to 0.04%, and matches
  `is_fundamental` below 3000. Vectorized Kronecker symbols, both paths, and the
  residue tables match `characters.kronecker`; the tables are multiplicative and
  sum to 0.
- The prime weights summed at σ = 2 equal −ζ′/ζ − L′/L from mpmath. For six d the
  full sum at σ = 1 + r stays below 1/r + φ log q + E, which is Theorem 2.1 with no
  real zero.
- The five tightest clearings of pass 1 and three of pass 3 re-summed in Arb at
  128 bits: all above the bound, float within 1e−13 of the ball.
- L(1, χ_d) from Arb equals 2πh/(w√|d|) for five imaginary fields.
- Certified first zeros of L(s, χ₋₄) and L(s, χ₋₃) within 1e−11 of 6.020948904697597
  and 8.039737155681; counts equal the float argument principle for five
  characters; dropping two zeros raises Turing's missing count by exactly 2.

Results:

- No real zero in [1 − 1/(5 log q), 1] for any quadratic character of conductor
  3 ≤ q ≤ 10^6. Pass 1 clears 604,807 discriminants (median 1,743 primes), pass 2
  3,090 (median 275,149, at most 4,861,102 for d = 41), pass 3 the last 28, all
  with |d| ≤ 232 (d = −3 needs 1,080,519 primes). 207 s in total.
- Small r stalls on small |d|: for d = −163 at λ = 1.3 the full sum is 15.2 against
  a bound of 9.73, but five million primes only reach 8.90 because the tail decays
  like N^(−r)/r. At λ = 3.5 it clears after 72,327 primes. Large |d| go the other
  way: d = −991027 clears at λ = 1.3 after 3.6 million primes and never at 3.5.
- All 2,115 primitive characters with q ≤ 150 (up to conjugation) have every zero
  with |γ| ≤ min(2πe⁶/q − 2, 60) on the line and simple: 89,264 zeros, Turing
  missing count at most 0.982, 446 s on 15 processes.
- Against Bennett, Martin, O'Bryant and Rechnitzer: the largest ratio to their
  Theorem 1.1 bound is 0.605 (χ₋₃, T = 11.4), to their conjectured ℓ/log(2 + ℓ)
  0.929 (the real character mod 7, T = 11.1), and N = 0 in all 278 sampled cases
  with ℓ ≤ 1.567. At q = 3 that clause runs to T = 8.036 and the first zero is at
  8.0397.

Design notes:

- The prime-sum criterion only works because every term is nonnegative: χ(p) is
  ±1 or 0, so each prime contributes 2 log p/(p^σ − 1), log p/(p^σ − 1) or
  2 log p/(p^(2σ) − 1). That makes partial sums monotone and early stopping sound,
  and it is also why vectorizing over d is easy: the weight table has three rows.
- Two layouts for two regimes. Most d clear in a few thousand primes, so pass 1
  loops over primes with the whole d array; the survivors need millions of
  primes, so later passes loop over d with a table of χ_d mod |d| and one gather
  over the prime array.
- Arb's ball evaluation of L(s, χ) near s = 1 goes through Hurwitz zeta and its
  pole, so a ball touching 1 returns nan. The direct check uses exact points and a
  derivative bound instead.
- The Turing check counts both signs of γ at once, which is how BMOR define
  N(T, χ). Its main term has no root-number constant, so non-real characters need
  no special case.

Next: the two-level density of the odd twists from the ratios conjecture, or the
second moment of the Legendre twists against Bui, Florea, Keating and
Roditty-Gershon.

## 2026-11-25: The second moment of the odd-degree twists

- `funcfield.twisted_legendre`: y² = x(x − t)(x − t²), with a fast trace path
  (χ(t) times the Legendre traces). Its twists by odd-degree D are additive at ∞,
  so the L-polynomial is exactly the Dirichlet series over monic f that Bui,
  Florea, Keating and Roditty-Gershon (arXiv:1902.00568) work with. The plain
  Legendre twists are multiplicative at ∞ for odd deg D and don't fit.
- `bfkrg.py`: the CFKRS recipe for the first moment, the second moment and the
  mean of L′(1/2) over the odd twists. `h2` is the diagonal Euler product with the
  pole at xy = 1 removed, normalized by the Sym² factors so it converges like
  q^(−d); `recipe` takes the limit of the four shifted terms in closed form,
  (N + 1)H₁ − 2∂ₓH₁ + ε₀((N + 1)H_M − 2∂ₓH_M), with complex-step derivatives.
  `root_number` checks ε_D = ε₀χ_D(M) on every twist.
- `plot.plot_bfkrg`, docs/img/bfkrg.png.

Checks:

- Coefficients of the raw Euler product up to x³y³ equal a brute-force sum over
  pairs of monic f, h over F_5 (both N₀ = 1 and N₀ = t − 1) to 1e−9.
- Dividing out and multiplying back the Sym² factors returns the raw product to
  1e−9 at (0.3, 0.2); the closed-form limit matches R(α, β) at shifts of 1e−6.
- ε_D = −χ(D(1)) on all 45,220 twists over F_5 with deg D ≤ 7.

Results:

- Over F_5, g = 0..3 (3, 71, 1,739 and 43,407 twists): first-moment gap
  0.129, 0.049, 3.3e−3, 1.1e−4; second-moment gap 0.62, 0.15, 0.099, 0.016
  (0.46% at g = 3); L′ gap 1.59, 0.091, 6.8e−4, 3.1e−3.
- The recipe's slope is 4(H₁ + ε₀H_M) = 0.651 per unit g over F_5, which is
  2 c₂(M) L(Sym²E, 1)³ in the paper's notation. Theorem 1.2 as stated has
  c₂(M) L(Sym²E, 1)³ g, half that; the end of their Section 6 has X = 2g − 100 log g
  in place of g. The stated term is 0.98 at g = 3, the exact mean 3.446.
- At g = 1 the recipe is above the exact second moment by 7%, 3.2% and 2.9% for
  q = 13, 17, 29. As q → ∞ it tends to 1 and N + 1, half the O⁻(7) moments
  (Monte Carlo 2.02 and 16.4).

Design notes:

- A(x, y) at y = 0 is the first-moment series, so the first moment and L′ come
  out of the same `h2` with no separate code.
- The derivative is a complex step at h = 1e−30. Every local factor is rational
  in x, and the log-sum over places keeps the imaginary part from cancelling.
- g = 3 over F_5 takes 534 s, almost all in `gf.character_sums` at F_{5^8}.
  g = 4 would need F_{5^10} and about 600 times as long, so the exact data stop
  at g = 3 unless the enumeration gets a new idea.

Next: the two-level density of the odd twists from the ratios conjecture, or BSD
for the rank 1 odd twists with heights from Shioda's formula.

## 2026-11-26: Rank 1 generators, Néron-Tate heights, Brauer-Siegel

- `heights.py`: the twists y² = x(x − D)(x − tD) as a `Model` with exact x-only
  arithmetic (doubling, translation by 2-torsion), the local Néron height at every bad
  place through the duplication formula, Shioda's height ⟨P, P⟩ = 2χ + 2(P·O) −
  Σ contr_v, the explicit 2-Selmer classes (a GF(2) kernel of the matrix `bsd.py`
  already builds), a search for points class by class, and `rank_one`, which proves
  the minimal point is a generator and reads |Sha| off BSD.
- `brauer.py`: |Sha| · Reg = L* q^(χ−1) |tors|² / τ for every twist and the ratio
  BS = log(|Sha| Reg) / log H, scanned over whole families.
- `plot.plot_brauer`, docs/img/brauer.png.

Checks:

- Rational surface (deg D = 1, fibers I₀* + 3 I₂, trivial lattice D₄ ⊕ A₁³): every
  rank 1 twist over F_5, F_7, F_11, F_13 has generator height 1/2 = 16/32, as Oguiso and
  Shioda's table gives, and |Sha| = 1.
- The duplication-formula contributions are always in Shioda's table and positive
  exactly when P reduces to the singular point. ⟨2P⟩ = 4⟨P⟩, ⟨4P⟩ = 16⟨P⟩, and
  translation by E[2] keeps the height. δ(P + T) = δ(P)δ(T), δ(2P) = 1.
- The vectorized search returns exactly the brute-force point set on two twists over
  F_3 at (P·O) ≤ 1, and the generator is minimal across every non-torsion class, not
  only the one searched.
- |Sha| = 1 for all 61 proven generators with dim Sel₂ = 3, and |Sha| = 4 for all 11
  rank 1 twists with dim Sel₂ = 5 (one over F_7 at deg D = 3, ten over F_5 at deg 4).
- BS in rank 0 equals log |Sha| / log H with |Sha| from `bsd.arith`; in rank 1 it
  equals log(|Sha| ⟨P, P⟩) / log H from the search.

Results:

- Proven generators: all rank 1 twists at deg D = 1 (q = 5 to 13), deg 2 over F_5
  (8 of 8), deg 3 over F_3 (5 of 5); 11 of 16 at deg 4 over F_3 with (P·O) ≤ 4 and
  23 of 37 at deg 3 over F_5 with (P·O) ≤ 3. Heights run from 1/2 to 12.
- BS over F_3, F_5, F_7 up to 7,385 and 8,677 twists per degree: mean 0.626 over F_3
  at deg D = 9 and 0.514 over F_5 at deg 6, minimum exactly 0 at every degree past
  the first (rank 0, |Sha| = 1), share of such twists among rank 0 falling 1.0, 0.60,
  0.40, 0.30 over F_3 at deg 3, 5, 7, 9. Below zero only at deg 1 (Reg = 1/2) and
  one twist over F_7 at deg 3 with |Sha| · Reg = 3/4.

Design notes:

- Every component group here is killed by 2 (I₂, I₀*, I₂*), so 2P always lies on
  the identity component and one step of duplication gives the exact local height.
  The model refuses fiber types outside that table instead of guessing.
- The generator proof uses parity: a point in a class outside δ(E[2]) is mG + T
  with m odd, so only m ≥ 3 has to be excluded, by height ⟨P⟩/9 against the lower
  bound 2χ + 2(B + 1) − Σ max contr_v for points outside the search box. With m = 2
  allowed the bound was ⟨P⟩/4 and many more twists needed a bigger box.
- One class per coset is enough: G + T′ for the right T′ sits in the same class as P.
- The filter evaluates both square conditions at 24 Frobenius-orbit representatives
  of F_(q^m), so a survivor that isn't a point is rare and the exact square root in
  F_q[t] only runs a handful of times per class.
- Cost is about q^(χ + 2B) and BSD predicts heights up to 57/2 at deg 3 over F_5,
  so brute force ends around there. The Brauer-Siegel data say the same thing from
  the other side: Reg grows like a positive power of H.

Next: a conic parametrization of the first quadric of each 2-covering, which would
make the search cost about q^(P·O) instead of q^(2(P·O)), or the two-level density
of the odd twists from the ratios conjecture.

## 2026-11-27: Rank 2 and 3 twists, Mordell-Weil lattices

- `mordellweil.py`: the group law on the twists (y from an exact square root, the chord
  rule on polynomials), the height pairing ⟨P, Q⟩ = (⟨P + Q⟩ − ⟨P⟩ − ⟨Q⟩)/2, exact Gram
  determinants, a search over one Selmer class per coset of δ(E[2]), greedy successive
  minima, Lagrange-style reduction, and `solve`, which proves the basis and reads |Sha|
  off BSD for ranks 1 to 3.
- `plot.plot_lattices`, docs/img/lattices.png.

Checks:

- `add` reduces correctly: at every good fiber t = t₀ where both points and their sum
  are integral, x(P + Q)(t₀) equals the chord rule on E_(t₀)(F_q), over more than 20
  fibers in the test families. Adding a 2-torsion point gives exactly
  `Model.translate`.
- Parallelogram law ⟨P + Q⟩ + ⟨P − Q⟩ = 2⟨P⟩ + 2⟨Q⟩ on every rank 2 basis, and
  |⟨P, Q + T⟩| = |⟨P, Q⟩| for each T in E[2].
- Reg · |Sha| equals `brauer.ratio(t).sha_reg` for every solved twist.
- `solve` on the rank 1 twists over F_5 at deg 2 gives the same generator heights and
  |Sha| = 1 as `rank_one`.
- `reduce` takes a basis skewed by two steps back to the same reduced Gram matrix.

Results:

- 88 of the 101 rank 2 and rank 3 twists in eight families proven (q = 7, 11, 13 at
  χ = 2; q = 3, 5 at χ = 3; q = 3 at χ = 4), every one with |Sha| = 1 exactly and
  dim Sel₂ = rank + 2. 86 by the index bound, 2 by successive minima, 70 at
  (P·O) ≤ 1.
- Four rank 3 lattices: Reg 3/4 over F_7 (a scaled A₂ next to a line), 13/8 twice
  over F_13, 66 over F_3 at deg D = 6.
- Reduced rank 2 shapes all sit in the fundamental domain; six hexagonal, two square.
- Rank 2 regulators run from 5/4 on the K3 surfaces to 71 at χ = 4.
- Unproven: 6 over F_5 at deg D = 4 and 7 over F_3 at deg D = 6, past (P·O) = 3.

Design notes:

- The y sign of each lifted point is whatever the square root returns, so `add` gives
  P + Q or P − Q. Determinants and the parallelogram law don't care, and `reduce`
  tries both signs.
- Two proofs of saturation. The successive minima argument needs every point up to the
  r-th minimum inside the box; the index bound n² ≤ γ_r^r Reg / λ^r (Siksek) only needs
  a lower bound λ for all heights, plus 2-saturation from the Selmer classes to rule
  out n = 2. The second is what makes the search cheap: bound 1 instead of 2 for the
  slow F_13 twists, 54 s to under a second each.
- Rank 4 is refused on purpose: there the successive minima can span an index 2
  sublattice (D₄), so the minima rule would need an extra check.

Next: the conic parametrization of the 2-coverings to push the box further (the six
unproven twists over F_5 at deg 4 and the seven over F_3 at deg 6 need (P·O) ≥ 4), or
the two-level density of the odd twists from the ratios conjecture.

## 2026-12-01: Searching on the conic, and the F_q(t) twists in the browser

- `conic.py`: conics over F_q(t). Lagrange's descent for ax² + by² = z² (square roots
  mod each prime by Tonelli-Shanks in F_q[t]/P, CRT, then a′ = (r² − b)/a of smaller
  degree), `solve` for aX² + bY² + cZ² = 0, `reduce_point`, the projection
  parametrization Φ = Q(d)P₀ − 2B(P₀, d)d, resultants of binary quadratic forms, a
  residue tree giving the discs of P¹(O_P) where v_P(gcd Φ) is constant, the same tree
  at ∞ for the degree bound, and weak Popov reduction for the lattice of each disc
  class.
- `heights.conic_points`: the Selmer-class search run on the first quadric of the
  2-covering, d₁U₁² − d₂U₂² = (e₂ − e₁)w², with the second quadric as the filter.
  `heights.box_points` is the old search, `heights.search_size` counts both, and
  `heights.points` takes the box unless it has more than four times as many
  candidates.
- `plot.plot_search`, docs/img/search.png.
- `web/js/funcfield.js` and `web/js/twists.js`: the Legendre twists over F_q(t) in
  the browser, with L-polynomials, eigenangles, Kodaira fibers, Tamagawa numbers and
  |Sha| · Reg for one twist and rank counts with the |Sha| distribution for the whole
  family.

Checks:

- The conic search returns exactly the box's points in every Selmer class of 12
  twists (F_5 deg 2 at B = 2, F_3 deg 3 at B = 2, F_3 deg 4 at B = 3), and both equal
  the brute-force point set on two twists over F_3.
- For random conics over F_3 and F_5 and every primitive (s, r) of degree ≤ 2, the
  deepest disc containing (s : r) gives exactly v_P of the gcd of the three values.
  The bound max_i(deg Φ_i − β_i) ≥ 2 max(deg s, deg r) − ρ holds for every pair and is
  attained.
- Descent solutions satisfy ax² + by² = z² for random a, b over F_3 to F_11, and the
  insoluble 2x² + ty² = z² over F_3 is refused.
- The JS port gives the same L-polynomials, root numbers, ranks, χ, fibers and
  |Sha| · Reg as Python on 25 twists, eigenangles within 1e-9 of numpy's roots, and the
  same rank counts on four whole families (F_3 deg 6, F_5 deg 4, F_7 deg 3, F_13 deg 2).

Benchmarks (D = t⁴ + 2t³ + t² + t + 2 over F_3, four classes, one core):

| B | box candidates | conic candidates | box | conic |
|---|---|---|---|---|
| 3 | 64,720 | 9,848 | 0.14 s | 0.12 s |
| 5 | 5,306,392 | 88,694 | 11.8 s | 0.97 s |
| 8 | 3.9e9 | 2,276,736 | | 24 s |
| 9 | 3.5e10 | 7,184,499 | | 77 s |

Results:

- Rank 1 over F_3 at deg D = 4: 13 of 16 generators proven (was 11), two new ones of
  height 20 at (P·O) = 8. The other three have |Sha| · Reg = 28, 28, 32 with
  dim Sel₂ = 3, which forces |Sha| = 1 and (P·O) ≥ 11.
- Rank 1 over F_5 at deg D = 3: 27 of 37 (was 23), new heights 25/2 at (P·O) = 5 and
  33/2 at (P·O) = 7.
- Rank 2 over F_5 at deg D = 4: 32 of 34 (was 28), new ones at (P·O) ≤ 4, Reg up to 96.
- Ranks 2 and 3 over F_3 at deg D = 6: 18 of 20 (was 13), Reg 191 at (P·O) = 6 and
  239 at (P·O) = 7.
- |Sha| = 1 for every new generator and basis.

Design notes:

- The common factor κ = gcd Φ(s, r) is what makes a single degree bound weak: it can
  have degree near deg(abc), and a bound that allows it everywhere would add a
  factor q^(deg κ) to the search. It is only large on residue discs, and on a disc the
  congruence it imposes has index q^(deg κ) too, so splitting by disc class costs
  about the same per class as the generic case.
- At ∞ the analysis uses one ρ for all of P¹(O_∞). Splitting at ∞ as well would
  make the count intrinsic, but conditions on leading coefficients are not lattices.
- The base point from the descent can be large (weight 17 against a Holzer-style 10
  on one class). The walk along small (s, r) fixes most classes; a proper Mordell
  reduction would fix the rest.
- A conic candidate costs about 11 μs against 2.2 μs for a box candidate, so
  `points` keeps the box until it has more than four times as many candidates.
- Selmer ranks are not in the browser: `bsd.local_image` finds local images by a
  random search, which is not worth porting as is.

Next: a second 2-descent on the quartic y² = g(s, r) that the conic leaves behind, which
would halve the exponent again and reach the generators at (P·O) ≥ 11, or the
two-level density of the odd twists from the ratios conjecture.

## 2026-12-01: The two-level density of the odd twists

Built `pairs.py`: the ratios conjecture with two numerators and two denominators for
the quadratic twists of 11a3, turned into the pair density of zeros, and the first
zero from Bonferroni bounds on the counting function.

- `j_terms` assembles ⟨L'/L(1/2 + α₁) L'/L(1/2 + α₂)⟩ from the four subsets of the
  recipe. The zeta-like pieces come in as callables returning value, log derivative
  and its derivative, so the same code runs with ζ and L(sym² E) or with the
  random-matrix z(u) = 1/(1 − e^(−u)).
- `Line`: Chebyshev series of (s − 1)ζ(s) and L(sym² E, s) on Re s = 1, using
  f(1 − iy) = conj f(1 + iy) to halve the evaluations; derivatives from the series,
  the pole of ζ handled analytically.
- `family_locals`, `log_a`, `one_sums`, `two_sums`: the family-averaged Euler factors
  with χ_d(p) ∈ {−1, 0, 1} weighted p/2(p + 1), 1/(p + 1), p/2(p + 1) and the bad prime
  fixed by η = χ_d(11); closed forms per prime for ∂₁∂₂ log A, the two mixed S terms
  and A(−α; α).
- `pair_model`: primes up to 50 summed exactly per twist, primes up to 10⁴ in a
  128 × 256 Chebyshev fit in (t₁, t₂) and a 1D fit for the one-level pieces.
  `densities` gives W₁ and W₂ for one twist in its unfolded x; `bonferroni` gives the
  bounds on P(first ≤ s).
- `plot.plot_pairs`: the predicted W₂ with the observed pairs, the conditional density
  given a zero in [0.8, 1.2), and the first-zero CDF against the bands.

Checks:

- With the random-matrix pieces the code returns the SO(2N + 1) two-level density
  det[K] with K = S_2N(θ − φ) − S_2N(θ + φ) to 2e-13 at N = 2, 4, 7.
- Closed-form derivatives against central differences of the Euler product (1e-7),
  log A(α; α) = 0 to 1e-13, one-level pieces equal to `twist_arithmetic` to 1e-12, the
  mixed derivative independent of η.
- Bonferroni bounds bracket the SO(7) Fredholm gap at four points and are exact for
  SO(3).
- The fitted model against a direct sum over all 1,229 primes for three twists: W₁ to
  5e-11, W₂ to 2e-9. W₁ against the existing one-level code (P = 10⁵) to 2e-4, the
  difference being the prime cutoff.

Results (842 odd twists with 5 ≤ d ≤ 6000, zeros recomputed to x = 3.5 in 258 s):

- Pair counts on 0.25 cells: χ² 53.2 on 61 cells against the ratios W₂, 549.2 against
  the SO(odd) limit.
- First zero: the Bonferroni band from the ratios W₁ and W₂ is at most 0.003 wide up
  to s = 1.3 and stays within 0.019 of the empirical CDF (KS critical 0.047). SO(odd)
  at N → ∞ is off by 0.15, the SO(2N_eff + 1) mixture by 0.118.
- P(first > 1.28): data 4.4%, ratios 3.6% to 3.8%, SO(odd) band up to 7.6%, N_eff
  mixture 14.4%. The narrow first zero is in the arithmetic of the pair correlation.

Design notes:

- The swapped terms only see the derivative of the vanishing factor
  1/ζ(1 + γ_k − α_k), which is −1. That is the whole reason the four terms are
  short; the S₁ term needs ∂α₂ log A at a point where the first variable is −α₁,
  which is a new Euler product, not a one-level piece.
- J(it₁, −it₂) has 1/δ² terms from ℓ' and from the SO-type term that cancel at
  t₁ = t₂, and the 1/δ terms only cancel through the real part. Every piece must be
  consistent: with a 1e-3 Chebyshev tolerance W₂ was off by 50 next to the
  diagonal. With one prime cutoff for every piece and 1e-7, the error is 2e-9.
- Fitting the whole Euler product failed: p = 2 has x = 2^(−1/2), and the harmonics
  e^(ikt log 2) decay like 0.7^k. Splitting at p = 50 leaves an analytic remainder of
  size 0.02 that the 2D fit handles.
- The grids put x₁ at midpoints and x₂ at nodes (j + 1)h, so no evaluation is closer
  than h/2 to the diagonal, and the double integral is still second order.
- Small conductors (d = 8, 29, 61) get negative W₁ near x = 0.35 from the existing
  one-level formula, and W₂ inherits it. The family average is still a good fit, but
  per twist these are not densities of anything.


## 2026-12-01: Prime races in the browser

Built `web/js/race.js` and `web/js/races.js`: the Rubinstein-Sarnak picture of
`bias.py` as a page section, with the zeros computed in the browser.

- `raceTerms` takes one character per conjugate pair mod q with χ(a) ≠ χ(b) and its
  primitive inducing character (`inducing` matches values on the units mod q).
- `race` collects the zeros below |γ| = 200 with `lZeros`, the coefficients
  −2(χ̄(a) − χ̄(b)), and a tail variance from the density of zeros instead of the
  L'/L(1, χ) sum.
- `bias` and `pdf` are Gil-Pelaez and Fourier inversion on Π J₀(r t)·e^(−V t²/4).
- `observedRace` sieves to x and returns φ(q)(θ(x; a) − θ(x; b))/√x, the exact
  prime-power term φ(q)(P(x; a) − P(x; b))/√x, and the share of log x where
  π(x; a) > π(x; b).
- The section: seven races, x up to 10⁵, 10⁶ or 10⁷, the explicit formula with a
  zero slider and a play button, and the limiting density with the lead shaded.

Checks (node, 75 tests in all):

- δ for (3; 2, 1), (4; 3, 1), (5; 2, 1), (8; 3, 1), (12; 11, 1) within 7e-6 of
  Fiorilli-Martin at T = 200 (test tolerance 2e-5); δ(a, b) + δ(b, a) = 1.
- The pdf integrates to 1 and its positive part to δ.
- Explicit formula against the θ race for mod 4 on 300 ≤ x ≤ 10⁵: mean error 0.026,
  mean absolute error 0.16 with 122 zeros and 0.09 with 667.
- Lead shares equal to `bias.observed_density` to 1e-12 (0.93028 for mod 4 and
  0.80838 for mod 12 up to 10⁶).

Design notes:

- My first version put the asymptotic bias N(b) − N(a) in place of the prime powers
  and was off by 0.31 on average: at x = 300 the squares of primes below 17 add up to
  1.50 for mod 4, not 2. Using the exact prime-power term makes the formula exact up
  to the zeros and shows the bias arriving.
- The observed share first used the sign of the θ race. The classical statement is
  about counts, and the two differ at finite x (0.931 for the θ race against 0.941
  for the counts, mod 4 up to 10⁷).
- Each race takes about 90 ms in node, zeros and sieve to 10⁷ included, so there is no
  worker.
- I could not open the page in a browser this run; the module is syntax-checked and
  every function behind the plots is covered by the node tests.

Then the heat flow, `web/js/heat.js` and `web/js/heatflow.js`:

- `phi` and `contour` tabulate e^(tu²)Φ(u) on Im u = π/8 − δ, `ht` evaluates H_t and its
  derivatives at complex z as in `heat._evaluate`, `htLine` is the real-line case with
  one complex rotation per node, `realZeros` and `newton` find the zeros.
- The section sweeps t over [−0.1, 0.1] for x in [1119, 1139] and shows the pair at
  2γ = 1128.32 and 1129.01 meeting at t_c = −0.0614 and leaving as 1128.71 ± iy.
- Tests: H_t and H_t' against `heat.py` to 1e-9 relative at six real points and one
  complex one, `htLine` against `ht` to 1e-12, H₀ even, the seven zeros in the window to
  1e-7, the pair at t = −0.06 and the complex pair at t = −0.07 to 1e-8.
- The first version called `ht` with complex arithmetic in arrays: 175 ms per frame.
  The real-line sum without allocations takes 13 ms, plus 16 ms for the table, and
  frames are cached by t.

Next: the three-level term, which would make the first-zero Bonferroni band two-sided
past s = 1.3, or the second descent on the quartic the conic search leaves behind.

## 2026-12-02: Murmurations of level 1 eigenforms

Murmurations of level 1 Hecke eigenforms in the weight aspect, `murmur.py`.

What it computes: for weights k in one class mod 4 with |k − K| ≤ H, the sum over all
eigenforms of λ_f(p) = a_f(p)/p^((k−1)/2) for every prime p up to 2N, N the analytic
conductor (e^ψ(K/2)/2π)², and the log p weighted bin averages of ε·√N times the mean,
against the measure ν that Bober, Booker, Lee and Lowry-Duda (arXiv:2310.07746) proved
is the limit under GRH.

Design notes:

- No eigenforms are computed. The Eichler-Selberg formula gives Σ_f λ_f(p) as a sum
  over t² < 4p of H(4p − t²) sin((k − 1)φ_t)/√(4p − t²), and over a weight window in
  steps of 4 the sines sum to a Dirichlet kernel, sin((k₀ − 1 + 2(J − 1))φ)
  sin(2Jφ)/sin(2φ). The whole window is one vectorized pass over the (p, t) pairs:
  21 million pairs, 1.9 s for weights 3700 to 4300.
- Hurwitz class numbers up to 4P come from counting reduced forms: for each (a, b) the
  discriminants 4ac − b² form an arithmetic progression in c, so each (a, b) is one
  strided numpy slice. Weight ½ on (a, 0, a) and ⅓ on (a, a, a).
- p = 2, t = ±2 lands on sin(2φ) = 0 exactly (φ = π/4), so the kernel needs the
  l'Hôpital limit there. A test covers it.
- ν has two forms. The Dirichlet side is a sum of point masses at y = (q/a)² with q
  squarefree; truncating at q ≤ Q and putting back the missing q as their mean
  density μ(q)²/(2ζ(2)φ(q)σ(q)) makes the error tiny (1e−8 between Q = 1000 and
  3000). The Fourier side, ½ Σ c(t) ∫ cos(2πt/√y) dy with c(t) built on the Artin
  constant, uses Fejér weights and the closed form of the integral through Ci; it
  converges like 1/T and agrees with the Dirichlet side to 2e−5 at T = 6000.
- My first test asserted density ½ on [2.5, 3.5] and got 0.06. The ½ is the t = 0
  term, and it is the local density only as y → 0 (0.4991 on [0.0005, 0.001]); above
  y = 1 a small q has no atoms at all because a ≥ 1 forces y ≤ q².
- At finite K the atoms smear because the window mixes conductors: weight k has its
  own N_k, and with H/K = 7.5% the atom at y = 1 spreads over 0.85 to 1.15. The
  finite-window prediction averages ν(E·N/N_k)/(|E|·N/N_k)·√(N/N_k) over the window
  with weights dim S_k. It has no free parameter.

Checks (17 tests, 6 s):

- Hurwitz table against `hecke.hurwitz` for n ≤ 2500; window sums against exact
  `hecke.trace` (k up to 98, p ≤ 80) and the weight 36 eigenvalues to 1e−12.
- Artin constant against the product over primes below 10⁶ to 1e−7.
- Atom at y = 1 equal to 6/π² to 1e−3; endpoint atoms count half.
- Data against the finite-window prediction, bins of 0.1 on [0.2, 2]: largest error
  0.09 at K = 1000 (H = 100), 0.03 and 0.05 for the two classes at K = 4000 (H = 300),
  on values from 0.02 to 3.05. Both classes give the same curve once multiplied by the
  root number (−1)^(k/2).

Cowan's ratios-conjecture paper (arXiv:2408.12723) states the twist case only as an
averaged explicit-formula identity, so the murmuration density for the quadratic twists
of 11a3 still has to be derived from Huynh-Miller-Morrison's lemmas before the twist data
means anything.

Next: the harmonic-weight version from the Petersson formula, where averaging J_(k−1)
over k ≡ r mod 4 collapses through the Bessel generating function, and the twist family.

## 2026-12-03: Murmurations with harmonic weights

Level 1 murmurations again, now with each eigenform weighted by its Petersson weight
ω_f, in `harmonic.py`.

What it computes: for a window of even weights (sharp, one class mod 4, or Kuan and
Lesesvre's Gaussian e^(−(k−K)²/M²)), the log p weighted average of Σ_f ω_f ε_f λ_f(p)
over p/N in each bin, times √N, straight from Petersson's formula. ε_f = i^k cancels the
i^(−k) in the formula, so the data is 2π Σ_c S(1, p; c)/c times a sum of J_(k−1)(4π√p/c)
over the window.

Design notes:

- No scipy. One Miller backward recurrence per (p, c) gives every order in the window,
  seeded above max(x, ν) + 12x^(1/3) + 40 and normalized by J₀ + 2ΣJ₂ₙ = 1. Values are
  sorted by x and run in chunks of 4096 so each chunk starts near its own top. For
  x ≪ ν the descent grows past 10²⁵⁰, so the recurrence rescales on the fly; a test
  with orders up to 3001 at x = 50 covers that path.
- The c sum stops by the Debye bound J_ν(ν sech α) ≤ e^(ν(tanh α − α)) times the total
  window weight, at 1e−18. For y ≤ 40 that is c ≤ 6 or 7. A test shows a tighter cut
  changes nothing.
- The limit is atomic. S(1, p; c) averages to μ(c)²/φ(c) over primes and J_ℓ(x) has mass
  1 at x = ℓ, so every (c, k) puts mass c(k − 1)μ(c)²/(4πφ(c)) at p = (c(k − 1)/4π)².
  In y = p/N that is ν_h = Σ_(c squarefree) (c/φ(c)) δ at c²: nothing below 1, no atom
  at 16. The finite-window prediction is the same atoms placed weight by weight, with no
  free parameter.
- Kuan and Lesesvre (arXiv:2507.11418v1, Theorem 1) give 1/(√A + √B) for every E =
  [A, B] in p/K². That number is the mean of ν_h, since Σ_(c ≤ X) μ(c)²c/φ(c) ~ X. With
  their Gaussian at K = 4000, M = 100, the data gives 0 on [0.002, 0.005] (the constant
  is 8.66), 15.82 on [0.005, 0.01] (5.86) and 2.27 on [0.05, 0.25] (1.38). The atoms
  predict 0, 15.91 and 2.28.
- The natural-weight atoms at (q/a)² come back from the harmonic formula through
  1/ω_f ∝ L(1, sym² f) = ζ(2)Σλ_f(n²)/n: the average of S(n², p; c) is
  μ(c)c_c(n²)/φ(c), and summing (c, n) = (qd, ad) over d gives the old masses to 1e−6
  (6/π² at y = 1 is Σ μ(d)/d²).
- `murmur._arith` became `murmur.arith` since both modules use it.

Checks (24 tests, 5 s):

- Bessel window sums against mpmath to 1e−15 at x from 5 to 1000.
- ω_Δ = 2.84028737516750 from ‖Δ‖² to 1e−13; weights 24, 30, 36, 46 against eigenforms
  weighted by 2π²/((k − 1)L(1, sym² f)) to 1e−12 at the first 30 primes.
- Data against the finite-window prediction, bins of 0.1 on [0.2, 2]: largest error
  0.050, 0.029, 0.029 at weights 3700 to 4300 (k ≡ 0, k ≡ 2, both), 0.096 at 900 to
  1100. Gaussian window within 1% on two intervals.
- Cumulative data at weights 1950 to 2050 within 0.2 of the staircase 1, 3, 4.5, 5.75,
  8.75 up to y = 40, and below 1e−5 at y = 0.9.

Next: the level aspect. At weight 2 Petersson only converges conditionally, so Zubrilina's
case needs traces of T_p W_N; at weight k ≥ 4 the Atkin-Lehner twisted Petersson formula
converges absolutely and its limit should be the smooth 2π Σ μ(c)²/(cφ(c)) J_(k−1)(4π√y/c).

## 2026-12-04: Murmurations in the level aspect

Fixed weight, growing level, with both natural weights (Zubrilina's theorem) and harmonic
weights (the Atkin-Lehner twisted Petersson formula). Three new modules: `newforms.py`,
`atkin.py` and `zubrilina.py`.

What got built:

- `newforms.trace(k, n, N)`: Tr T_n on the new space of S_k(Γ₀(N)) for prime N, from
  Eichler-Selberg with H_N(D) = (1 + (−D/N))(H(D) − H(D/N²)) + (N + 1)H(D/N²) and the
  level 1 trace subtracted twice for old forms.
- `newforms.trace_w(k, n, N)`: Tr T_n W_N for squarefree N from Popa's Theorem 4
  (arXiv:1706.02691) with ℓ = N. For (n, N) = 1 the hyperbolic sum is empty and only
  t ≡ 0 mod N survives; even N picks up a −H(D/4) term. W_N has trace 0 on old forms,
  so this is the newform trace as it stands.
- `newforms.dimension(k, N)`: new dimension for squarefree N, Möbius-style with
  (−2)^ω(N/M) over the full dimensions of the divisors.
- `newforms.eigensystems`: eigenforms from traces only. G = Tr(T_m T_n) = AAᵀ, and the
  same matrix with T_q inserted gives A⁻ᵀ diag(a_f(q)) Aᵀ; eigenvectors give A, then
  every a_f(n) and η_f is a d × d solve. Three primes with coefficients 1, 3, 7 so the
  eigenvalues separate.
- `atkin.twisted`: Σ_f ω_f ε_f √p λ_f(p) = 2π√(p/N) Σ_((c,N)=1) S(1, pN̄; c)/c ·
  J_(k−1)(4π√(p/N)/c), vectorized over (N, p) pairs with one Kloosterman row per c.
  Limit density 2π√y Σ μ(c)²J_(k−1)(4π√y/c)/(cφ(c)): smooth, no atoms, since the order
  is fixed.
- `zubrilina.py`: α, β, γ, ν(r), M_k(y), and vectorized Tr(T_p W_N) over a Hurwitz table.

Design notes:

- The first natural-weight run used prime levels and came out damped by up to 30%. The
  constants in Zubrilina's theorem average over squarefree N, so the local factors at
  small primes are different when q never divides N. Switching to squarefree levels
  needed the trace for composite N, which turned out to be the same formula plus the
  even-N term. Prime levels stay in the comparison as a finding: fit 0.819.
- Bessel J at fixed order comes from `harmonic.bessel_sums` with a one-order window.
  The first draft of `atkin.density` summed c to 4000 for every pair and took 80 s; the
  tail is O(c^(−ν−2)), so c ≤ 300 agrees to 1.3e−7 at weight 4 and 7e−12 at weight 6.
- The first cutoff used |S| ≤ 2c and asked for c ≈ 1700 at weight 6; with the Weil bound
  and d(c) ≤ 4c^(1/3) it is 281. Weight 4 would need tens of thousands, so it is not
  used for harmonic data.
- Class numbers come from `murmur.hurwitz_table`, which enumerates all reduced forms:
  cost ~M^(3/2), 2.7 s at 4·10⁶ and 56 s at 1.6·10⁷. That caps the natural-weight levels
  near 1400 for y ≤ 2.5. The harmonic side has no class numbers and runs at levels to
  2000 in 4 to 7 s.
- `hecke._chebyshev` became `hecke.gegenbauer`, since it is p_(k−2)(t, n) and both
  modules use it.

Checks (53 tests, ~18 s):

- Level 11 against 11a, level 37 against 37a and 37b, levels 14, 15, 26 against 14a, 15a,
  26a + 26b: every a_p from point counts on the curves, p < 60 or < 50.
- Tr T₁ against the closed-form dimension, prime N ≤ 43 and 101, weights 2 to 24.
- H_N(D) against a brute-force count of projective roots over reduced forms.
- One-dimensional spaces (4, 5), (6, 5), (4, 7), (8, 3), (12, 3): multiplicative, Hecke
  relation at p², Ramanujan bound.
- Twisted Petersson against eigensystems with weights solved from the plain Petersson
  formula: 1e−10 at weight 6, 1e−14 at weights 8 and 10 (dimension 8 at level 11).
- Vectorized Tr(T_p W_N) equal to the exact Fraction version at odd and even levels.
- Production run, bins of 0.05 on [0, 2.5]: natural k = 2 over 246 squarefree levels in
  [1000, 1400] rms 0.052, max 0.195, fit 0.994; k = 6 rms 0.011; harmonic k = 6, 8, 10
  over the 135 primes in [1000, 2000] rms 0.017, 0.0054, 0.0010.

Next: the prime-level version of Zubrilina's constants, so the primes-only data has its own
prediction; then weight 2 with harmonic weights, where Petersson converges only
conditionally and the c sum needs smoothing.

## 2026-12-04: Prime levels and fast class numbers

Zubrilina's density only fits squarefree levels; restricted to primes the data sat 18% low.
This entry derives the density for prime levels and replaces the reduced-form class number
table with one that costs O(M log M), which pushes the natural-weight runs from levels
near 1400 to 2600.

What got built:

- `hurwitz.py`: `table(M)` returns H(D) for every D ≤ M. Three theta products give
  H(8k + 3), H(16k + 4) and H(16k + 8) (∇³, ∇(q²)θ² and ∇(q²)²θ by FFT), every
  D ≡ 0 mod 4 follows from H(4^e D₀) = H(D₀)(1 + (2 − χ(2))(2^e − 1)), and D ≡ 7 mod 8
  comes from the Kronecker-Hurwitz relation at even n. There the odd t terms are
  ∇·U with U_j = H(8j + 7), so U is a power series division by ∇, done exactly mod
  998244353 with python-flint's `inverse_series_trunc`. The even t terms need H(4m) with
  7 mod 8 parts at a quarter of the index, so the solve runs in stages [J, 4J).
- `zubrilina.density(k, y, prime=True)` and `zubrilina.murmuration(..., prime=True)`:
  α = 2πA with A Artin's constant, β = 2π, γ = 12 and
  ν(r) = Π_(q | r) q(q − 1)/(q² − q − 1).
- `plot.plot_prime_levels` and docs/img/prime_level.png.
- python-flint moved from the optional extras into the core dependencies, since the
  murmuration code now needs it.

Design notes:

- The prime-level constants come from writing H(D)π/√D as a product of local factors
  λ_q(D), which depend only on the q-adic class of D, and averaging each one over
  D = N²(4u − r²) with u = p/N uniform on the q-adic units. For q ∤ r the unit 4u − r²
  never hits the class −r² mod q, which is a class where the character is +1, and that
  is where 1 − 1/(q(q − 1)) and so Artin's constant come from. q = 2 needs classes mod 8
  but lands on the same formula (2/3 and 4/3). Running the same averages over squarefree
  N reproduces Zubrilina's α, β and ν(r) factor by factor, which I checked by hand before
  trusting the prime version.
- First attempt at the table used the 62-bit modulus 2^62 − 57: the series inverse at
  length 5·10⁶ took 8.6 s. 998244353 takes 4.7 s, and the largest 24·H(8j + 7) below
  4·10⁷ is 324,240, so the symmetric lift is safe with a wide margin.
- r₃ alone can not do it: r₃ vanishes on 4^a(8b + 7), and Mosunov and Jacobson
  (arXiv:1502.07953) also handle Δ ≡ 1 mod 8 separately. The theta products are
  Gauss's theorem split by how many of the three squares are odd.
- Memory is now the limit, not time: 10⁸ takes 47 s, but levels near 10⁴ need
  D ≈ 10⁹, which is 8 GB as a dense table. That needs a segmented lookup from the base
  arrays instead of a full table.

Checks (new tests: 16 in test_hurwitz, 33 in test_zubrilina, 1 in test_plot):

- `table12` equals `hecke.hurwitz` (exact fractions) for every D ≤ 3000 and at random D
  near 10⁶ that land in the late stages; equals the old reduced-form enumeration for every
  D ≤ 2·10⁵; h(−D) = 3, 3, 5, 7, 5, 5, 5, 11, 13, 9, 15 for D = 23 ... 239.
- The Kronecker-Hurwitz relation at odd n ≤ 4000, which the construction never uses.
- Local averages against brute force over the units mod q^a for q = 2, 3, 5, 7 and six
  values of r; global averages of πH(D)/√D over prime pairs against ζ(2)·A·ν(r), within
  0.4% for r = 0 to 3.
- Timings, old enumeration against `hurwitz.table`: 3.1 s vs 1.2 s at 4·10⁶, 52.8 s vs
  5.6 s at 1.6·10⁷, 363 s vs 19.3 s at 4·10⁷.
- Production, bins of 0.05 on [0, 2.5]: the 75 primes in [2000, 2600] against the
  prime density give fit 0.986, 1.004, 0.998 and rms 0.056, 0.030, 0.015 at k = 2, 4, 6
  (against Zubrilina's density: 0.831, 0.780, 0.813). The 245 squarefree levels in
  [2000, 2400] at k = 2: rms 0.027, fit 0.998 (it was 0.052 at [1000, 1400]).

Next: harmonic weights at weight 2 and 4 in the level aspect, where the Kloosterman sum
needs smoothing; a segmented class number lookup for levels near 10⁴.

## 2026-12-04: The Bogomolny-Keating pair correlation at height 10^12

Built:

- `bogomolny.py`. `r2(u, t)` is the pair correlation at height t from Bogomolny and
  Keating (1996), in the form Conrey and Snaith derive from the ratios conjecture
  (arXiv:math/0509480, Theorem 4.2): (ζ'/ζ)'(1 + ir), |ζ(1 + ir)|², and the Euler products
  A(ir) and B(ir) over the primes below 10⁶. `lam()` is the constant Λ of Bogomolny,
  Bohigas, Leboeuf and Monastra, `n_eff(t)` their effective matrix size L/√(12Λ).
- `measure(n0, count)`: blocks of zeros from `zeros_fast` in a process pool, pooled into
  the pair-correlation histogram, the spacing histogram and the number variance, with
  standard errors from the scatter between blocks.
- `number_variance` integrates any R₂ on a grid; `gue_number_variance` is the closed form.
- `cue_spacing(s, N)` (Fredholm determinant of the CUE kernel) and `spacing_correction`,
  the 1/N² term of CUE against GUE by Richardson extrapolation from N = 40 and 80.
- `plot_bogomolny` and docs/img/bogomolny.png. The web page's statistics section now draws the
  Bogomolny-Keating curve on the pair correlation and a new chart of the residual from
  2,000,000 zeros with error bars; `site.py` computes it (62 s for the whole build).

Design notes:

- Every piece of R₂ near u = 0 is huge: the ζ terms are ±1/r² and the e^(−irL) term
  cancels them to leave something of order u². The first version lost 5% at
  u = 3·10⁻⁴, L = 460. Two fixes: subtract the poles in mpmath before rounding, and write
  e^(−irL)A(ir) − 1 as expm1(log A − irL). That still left the error, and the cause was
  numpy's complex `log1p`, which is log(1 + z) and has no small-z care; log A was off by
  5e-6 relative. A three-line log1p (half log1p of 2Re z + |z|² plus an atan2) fixed it.
- The constant-term identity that makes R₂(0) = 0 is d₀ + s₀ = A₂ + B(0), where
  A(α) = 1 + A₂α² + ...: the ζ parts give −0.18755 and +0.18755, and A₂ = −B(0) since
  log A starts at −α² Σ log²p/(p − 1)². The u² coefficient then comes out as
  (π²/3)(1 − 12(s₀ + B(0))/L² + ...), so Λ = γ₀² + 2γ₁ + Σ log²p/(p − 1)² = 1.573136.
  There is also a −24A₃/L³ term, which is why the curvature only reaches Λ within a few
  percent at L ~ 100 and needs L ~ 700 for 1%.
- My first closed form for the GUE number variance was off by exactly cos(2πℓ)/π²;
  integrating Montgomery's curve numerically caught it.
- CUE at N_eff = 2.78 is not usable as a full ensemble: its kernel has period N, so the
  gap probability is only meaningful for s < N, and the full CUE overshoots the zeros
  badly. The claim is only to order 1/N², so the plotted prediction is
  p_GUE + q(s)/N_eff² with q extracted at large N. q matches N²(p_N − p_GUE) to 0.006
  at N = 10 and 0.0015 at N = 20, and integrates to 0 with zero first moment.
- The prediction grid is the slow part: three mpmath ζ derivatives per point at 30 digits.
  The 3,100 points for the 10¹² prediction took 33 s.

Checks (22 new tests in test_bogomolny, test_site extended):

- `r2` against an independent 40-digit mpmath evaluation of Conrey and Snaith's own
  product (1 − p^(−1−α))(1 − 2/p + p^(−1−α))/(1 − 1/p)²: 1e-7 relative at L = 20 and
  460, u from 3·10⁻⁴ to 1.8.
- R₂(0) = 0 at t = 10⁶, 10¹², 10¹⁰⁰; Λ = 1.57314; the curvature at t = 10³⁰⁰ gives Λ to
  1%; `r2` → Montgomery to 1e-3 at t = 10³⁰⁰.
- CUE with N = 2 against the exact spacing law sin²(πs/2): 7e-11. N = 400 against GUE:
  3e-6. Unit mass and unit mean at N_eff(10¹²).
- Production: 9,999,971 zeros from n = 10¹² in 248 s and 1,999,992 from n = 10⁶ in 44 s
  on 15 workers. χ² over 150 bins of the pair correlation: 1335 against Montgomery and
  167 against Bogomolny-Keating at 10¹²; 3294 and 164 at 10⁶. Mean residual on
  0.3 < u < 0.9: −0.0056 measured, −0.0056 predicted at 10¹²; −0.0127 and −0.0122 at 10⁶.
- Number variance at 19 window lengths up to 48: the Bogomolny-Keating integral matches
  the 10¹² data to 2e-4 everywhere (0.5122 vs 0.5120 at ℓ = 12, 0.4251 vs 0.4250 at
  ℓ = 40, GUE 0.720). At 10⁶ it follows the swing 0.476 → 0.343 between ℓ = 28 and 32.
- Spacings: χ² over 150 bins on s < 3 is 3941 for GUE and 2375 with the 1/N_eff²
  correction at 10¹². At 10⁶ (N_eff = 2.78) the correction makes it worse, 22426
  against 7429: the expansion overshoots and puts the peak at s = 1.2 where the data
  peak at 1.0.

Next: the 1/N_eff³ and 1/N_eff⁴ terms of the spacing (or the spacing straight from the
Bogomolny-Keating R₂ through the n-level correlations), so the 10⁶ data are explained
too; zeros near 10¹⁶ with the band-limited evaluator to watch the correction shrink.

## 2026-12-05: A kernel for the zeros, and zeros near 10^16

Built:

- `bogomolny.q_const()`, Q = Σ log³p/(p − 1)², and `kappa()` = Q/(√3 Λ^(3/2)), the
  coefficient of the N⁻³ term in the Bogomolny-Keating pair correlation.
- `rz_beta(t)` = 1 + κ/N_eff, the stretch Bornemann, Forrester and Mays (arXiv:1608.04638,
  section 4.3) put inside the leading correction of the sine kernel:
  K = sinc(x) + πx sin(πβx)/(6N²).
- `kernel_gap(s, k)`, a Fredholm determinant on [0, s] for any difference kernel, now
  shared by `cue_gap`. `rz_gap_slope(s, beta)` is the derivative of the gap probability
  along the correction, −det(I − K) tr((I − K)⁻¹L), on the same Gauss-Legendre grid.
- `spacing_correction(s, beta=1.0)` is the second s-derivative of a Chebyshev interpolant
  of that slope. At β = 1 it is the CUE 1/N² term and replaces yesterday's Richardson
  extrapolation (they agree to 6e-6). `rz_spacing(s, t)` = p_GUE + r_β/N².
- `plot_kernel_spacing` and docs/img/kernel.png. The web page's statistics section has a new
  chart of the spacing residual against both corrections, computed by `site.py`.
- Two tests pin zeros near n = 10¹⁴ and n = 10¹⁶ to mpmath's `findroot` on `siegelz`.

Design notes:

- I derived the N⁻³ term instead of copying it. Writing the kernel as
  sinc + L/N² + M/N³, R₂ = 1 − K² gets −2 sinc·M/N³, and with M from the β-stretch,
  M = κπ²x² cos(πx)/6, that is −κπ s sin(2πs)/(6N³). Fitting that shape to
  (r2 − CUE expansion)·N³ at t = 10⁵⁰ ... 10³⁰⁰ and Richardson-extrapolating in 1/N gives
  κ = 0.67747; the closed form is 0.67758. In terms of L = log(t/2π) the stretch is
  β = 1 + 2Q/(ΛL).
- The first-order derivative of the determinant is exact, so no finite difference in ε.
  The only numerical derivative left is the double s-derivative of a degree-70 Chebyshev
  interpolant, same as the GUE and CUE spacings.
- The next order does not exist as a kernel. At s = 1 sinc vanishes, so any symmetric
  kernel gives 1 − R₂(1) = K(1)² ≥ 0, with K(1) = O(N⁻³). The exact R₂ has
  (R₂(1) − 1)N⁴ = 3.20 at t = 10²⁰⁰ and 10³⁰⁰: the zeros over-populate distance one. That
  is a test now. The O(N⁻⁴) spacing needs the three-point function.
- Full Fredholm determinant of the stretched kernel versus its first-order expansion:
  χ² 1735 against 1755 at 10⁶, identical at 10¹⁶. I kept only the expansion, which is
  what the theory claims.
- `zeros_fast` reaches 10¹⁶ unchanged. A window there sums 17.6 million terms; 20,000
  zeros take 39 s single-threaded and a 200,000-zero block peaks at 1.5 GB, so 12 workers
  fit in memory. 10²⁰ would need 1.5·10⁹ terms per window, which this numpy design
  cannot hold.

Checks (10 new tests in test_bogomolny, test_multieval and test_plot; test_site extended):

- Q from the primes below 10⁶ plus the integral tail is 2.3158464, as Bornemann,
  Forrester and Mays quote. κ from the exact `r2` within 1e-3 of the closed form.
- `rz_gap_slope` against a central difference in ε to 1e-6 relative.
  CUE(N) − GUE − r₁/N² scales as 0.55/N⁴ at N = 20 and 40. The stretched correction
  starts as −β(π²/3)s², integrates to zero and has zero first moment.
- mpmath: Z near two zeros at n = 10¹⁶ to 8 digits; zeros near 10¹⁴ and 10¹⁶ to
  1.6·10⁻¹³ and 1.3·10⁻¹⁴.
- Production, 150 spacing bins on s < 3, χ² for GUE / CUE to 1/N² / rescaled kernel:
  10⁶ (2.0M zeros, N_eff 2.79): 9020 / 26135 / 1755; 10⁹ (4.0M, 4.12): 5033 / 5471 / 476;
  10¹² (10M, 5.63): 3941 / 2375 / 264; 10¹⁴ (4.0M, 6.65): 1183 / 562 / 210;
  10¹⁶ (10M, 7.68): 1481 / 502 / 155.
- Pair correlation, mean residual on 0.3 < u < 0.9, data / Bogomolny-Keating:
  −0.01266 / −0.01219 at 10⁶ down to −0.00329 / −0.00337 at 10¹⁶.
- Number variance at ℓ = 0.5 ... 32: within 2e-4 of the Bogomolny-Keating integral at
  every height from 10⁹ up. The peak moves out with height: Σ² tops out at 0.435 near
  ℓ = 8 at 10⁶ and is still 0.543 at ℓ = 16 at 10¹⁶ (GUE 0.627).

Next: the three-point function from the ratios conjecture and the spacing law to
O(N⁻⁴) through the inclusion-exclusion series; zeros near 10²⁰ need a main sum that is
not held in memory at once.

## 2026-12-05: Class numbers to 10^9 and murmurations at levels near 10^4

Built:

- `hurwitz.eichler(K)`: 4σ(n) − 6λ(n) at n = 8k + 7, from a sieve over odd d ≤ √n that
  only touches that residue class (n ≡ 7 mod 8 is never a square, so each d < √n pairs
  with a distinct cofactor e ≡ 7d mod 8).
- The 7 mod 8 class numbers now come from Eichler's relation for odd n,
  Σ_s H(n − s²) = σ(n)/3 − λ(n)/2, instead of the Kronecker-Hurwitz relation. At
  n = 8k + 7 it reads θ(q²)·U = σ/3 − λ/2 − 2∇(q⁴)·H₃, one division by θ(q²) with no
  stages and no H(4m) terms. θ(q²) has only even powers, so even and odd k are two
  half-length divisions.
- `series_divide(R, S, B)`: blocked power series division. One flint inverse of length
  B = 2²³; each block's carry from earlier blocks is a float FFT, exact because S is 0/1/2
  and the quotient is a small integer.
- `hurwitz.Table`: four int32 base series (12H at 8k + 3, 16k + 4, 16k + 8, 8k + 7), 3M/8
  entries, 1.5 bytes per D. `h12(D)` writes D = 2^v·u and picks the base class from the
  parity of v and u mod 8, with the 4^e factor in closed form. `table(M)` returns it;
  `table12(M)` is the dense view for tests.
- `zubrilina.murmuration` computes dim S_k^new(N) once per level instead of once per
  (N, p) pair.
- `plot_deep_levels` and docs/img/deep_levels.png.

Design notes:

- The old construction solved Kronecker-Hurwitz at even n, which needs H(4m) for m up to
  2k, so the 7 mod 8 values fed back into their own right side and the table was filled
  in stages [J, 4J), each one assembling a dense table and convolving it with θ. Eichler's
  relation at n ≡ 7 mod 8 only sees 8k + 7 and 8k + 3 values, which removes the feedback.
- flint's `inverse_series_trunc` segfaults (stack overflow) on Windows between 2·10⁷ and
  3·10⁷ coefficients. Blocking avoids it and also drops the Python int lists of 6·10⁷
  entries the single-shot version needed.
- The product with ∇(q⁴) only couples indices in the same class mod 4, so it runs as four
  quarter-length FFTs.
- The 10⁹ peak (11.3 GB) is the ∇³ FFT at length 2²⁸. Stored size is 1.40 GB.

Checks (6 new tests in test_hurwitz, 1 in test_plot):

- Exact against reduced forms (D ≤ 3000, all D ≤ 2·10⁵, D = d·4^e up to 5·10⁴); the
  Kronecker-Hurwitz relation, no longer used in the construction, at every n ≤ 4000;
  Eichler's relation at every odd n < 20,000 although only 7 mod 8 went in; the sieve
  against `divisor_sums`; blocked division with B = 1, 7, 64, 1000.
- At 10⁹: Kronecker-Hurwitz exact at 50 random n with 4n near 10⁹.
- Dense and compact tables give the same checksum over 10⁷ random lookups at
  4·10⁶ ... 10⁸. Build 28.2 s against 41.5 s at 10⁸, peak 1.84 GB against 4.94 GB,
  storage 0.14 GB against 0.75 GB. 10⁹: 582 s.
- Murmurations, bins of 0.05 on [0, 2.5]: weight 2 squarefree rms 0.052 at [1000, 1400]
  (same as before), 0.015 at [4000, 4400], 0.019 at [6000, 6400], 0.011 at [9600, 10000];
  primes against the prime density 0.090 at [1000, 2000], 0.029 at [9000, 10000].
  Weight 4 primes near 10⁴: 0.015, fit 1.0005. Weight 6 squarefree near 10⁴: 0.006.
  The worst bins sit at y > 1.4 in 12 of 15 bands, not at the cusps.

Next: harmonic murmurations at weight 2 and 4 in the level aspect with a smoothed c sum;
the three-point function of the zeros from the ratios conjecture.

## 2026-12-05: Certified zeros of the twists of 11a3

Built `ecertified.py`: every zero of L(E_d, s) with 0 < γ ≤ 6.5 proven on the line and
simple for all 3,345 twists of 11a3 with 5 ≤ |d| ≤ 6000, with the central order
certified too. That covers every zero behind the one- and two-level densities.

- `Rule(L, t2)`: Λ(1/2 + it) = G + w conj G with G(t) = ∫₀^∞ e^(itu) e^u f(e^u) du and
  f(v) = Σ aₙ e^(−nv/A). This is the incomplete gamma formula after u = nv/A, and it
  moves all the t dependence into e^(itu), so f is evaluated once per twist at the
  nodes (Arb `arb_poly` Horner in C, about 6 ms per node at degree 1.6·10⁵).
  Gauss-Legendre panels of length ≤ 1 on [0, log V]; error from Trefethen's
  Bernstein-ellipse bound with semi-minor axis 1, |aₙ| ≤ d(n)√n ≤ √3 n, closed-form
  q-series and u tails. Nodes and weights are Arb balls (`legendre_p_root`).
- `moment(k)` with the same bounds and |u|ᵏ ≤ Rᵏ on the ellipse; `central()` returns
  the order at 1/2, using Rouché on |t| = 10⁻⁸ when the first moment of the right
  parity is not bounded away from 0.
- `isolate`: signs on a float grid from the same nodes, proven at the flip points,
  starting from the central sign at t = r. `certify` adds Turing with Booker's bound
  (`selfdual.turing`, gamma shifts (1/2, 3/2), central order k), doubling the grid
  until complete, and bisects the intervals below T to 10⁻¹⁰.
- `certify_family` over a process pool, `matches` against float zeros.
- `plot_ecertified`, rendered to `docs/img/ecertified.png`.

Checks (21 tests in test_ecertified):

- LMFDB zeros of 11a (six) and 37a (three) inside intervals under 10⁻¹⁰ wide.
- Λ from the balls against `elliptic.hardy_z` to 1e-9 at four twists; the balls showed
  the old float code is the one that is off (4e-10 at t = 11.3, d = 89).
- μ₀, μ₁ against A L⁽ᵏ⁾(1/2)/2 from `elliptic.central` to 1e-10.
- The rank 3 twist d = −824 has μ₁ ∋ 0 at 192 and 256 bits; d = −47 (rank 2) and −824
  certify with central order 2 and 3 and match the float zeros.
- Dropping one zero raises Turing's missing count by exactly 1.

Results (595 s on 14 processes, after 78 s for a shared a_p table to 2¹⁹):

- 155,387 zeros isolated below t = 16.5, complete below 6.5 in every twist. Largest
  bound on missed zeros 0.890 (odd), 0.932 (even). Median 0.96 s per twist.
- Central order: 1 for 1,675 odd twists, 3 for six (d = −4399, −1799, −1007, −824,
  1393, 5777); 0 for 1,470 even, 2 for 194. For d > 0 that is 2 of 842 odd twists of
  order 3 and 119 even twists of order 2, both as the float code had them.
- The 10,422 float zeros with x ≤ 3.5 match the certified ones one to one and all
  sit inside their intervals.

Design notes:

- The first family run gave six odd twists a spurious zero next to t = 0, and d = −1007
  failed Turing. They were the rank 3 twists, and μ₁ came out as 6·10⁻¹³ ± 10⁻³⁰,
  changing sign when the tolerance changed. The cause was panel geometry formed in
  floats, `arb(hi + lo) / 2`: neighbouring panels overlapped or left gaps of 10⁻¹⁶,
  invisible to every error bound. Building lo and hi as balls first, and starting the
  u tail at exp(U) of the last edge, fixed it; the test runs the rank 3 moment at two
  precisions so it cannot come back.
- Turing's method only bounds missed zeros, it never notices an extra one. The
  spurious central zero passed it. The parity of the central order and Rouché are
  what make the center rigorous.
- Rouché instead of giving up: a rank 3 moment can never be shown to be 0, but on
  |t| = 10⁻⁸ the lower moments contribute 10⁻³⁸ against 10⁻²⁰ from μ₃, so the disc
  holds exactly three zeros and Turing can take k = 3.
- Booker's bound needs t1 ≥ 6.4 for these gamma shifts, so every twist is certified
  to 6.5 even where x = 3.5 is at t ≈ 1.5.
- `elliptic._coefficients` costs Σ_{p<M} p because each aₚ counts points; at M = 2¹⁹
  that is 18 minutes per process. The family script builds the aₚ in parallel once and
  hands the table to the workers.

Next: certified zeros for the higher-weight twists from hecke.py; the three-point
function of the zeros from the ratios conjecture.

## 2026-12-06: Restricted support, the explicit formula against the ratios conjecture

Built `restricted.py`: exact family means of the one-, two- and three-level sums of
the twists of 11a3 from the Weil explicit formula, for test functions with compactly
supported Fourier transform, compared with the ratios conjecture from `pairs.py` and
with the SO(even) and SO(odd) limits.

- `Spline(k, σ)`: f(x) = sinc(2σx/k)^k, f̂ the centered cardinal B-spline of order k
  scaled to [−σ, σ], from the two-term recursion on a ladder of shifts (O(k²) per
  point, no cancellation; the truncated-power formula loses everything at k = 24).
  `power(m)` is (mk, mσ), so h^m stays in the family.
- `gamma_term` and `prime_term`: Σ_γ h(γ) for h(t) = f(t log A/π) is
  f̂(0) + (2/log A) ∫₀^∞ f(x) Re ψ(1 + iπx/log A) dx minus
  (1/log A) Σ s_m(p) χ_d(p)^m log p · p^(−m/2) f̂(m log p / 2 log A), with s_m from
  s_m = λ_p s_(m−1) − s_(m−2) at good primes and λ₁₁^m at 11. `PrimeTable` holds the
  aₚ once; `prime_term` refuses a support the table cannot reach.
- `exact`: power sums P_m = (Σ h^m − forced)/2 into Newton's identities.
  `so_sums`: the same identities on the eigenvalues of √h K √h (Nyström, 24-point
  Gauss-Legendre panels); `so_closed`: the closed forms for 2σ ≤ 1.
- `ratio_sums`: W₁, W₂ from `pairs.densities` on Gauss-Legendre panels in the
  unfolded x, 12 nodes per unit in x₁ and 13 in x₂, plus the tail past x = 10
  (linear scale) with W = 1.
- `family`: a process pool with the prime table and model handed to each worker
  once through the initializer, not pickled per task.
- `elliptic.eta11`: aₙ of 11a from η(z)²η(11z)², two pentagonal series and two FFT
  products (`hurwitz.conv`); `_coefficients` uses it for conductor 11 and keeps
  point counting (`point_counts`) for everything else. 2²⁴ coefficients in 3.8 s.
- `pairs.Cheb2` and `_cheb2` did their tensor contractions with three-operand
  `einsum`, which numpy runs as one naive loop: 2.55 s per 150 × 160 evaluation and
  4.1 s per fit step. Two matmuls do the same in 1 ms and 1.5 ms (4e-12 apart).
- `plot.plot_restricted`, rendered to `docs/img/restricted.png`.

Checks (20 tests in test_restricted, 2 in test_elliptic):

- Explicit formula against zeros from `zeros_below` for d = 89, −47 (rank 2), −824
  (rank 3) at σ = 1 and 1.25: 1e-10 (5e-13 in practice).
- S₂, S₃ against brute-force sums over zeros, with the half-counted central pair of
  d = −47.
- f̂ against a direct Fourier integral to 1e-10 at (8, 1/2), (16, 2), (24, 3/2); B-spline
  orders 2 and 3 in closed form; Newton against permutations.
- SO sums against the closed forms, S₁ = (f̂(0) ± f(0)/2)/2 and
  tr A² = ∫₀^σ f̂²(1 − u) du ± f(0)²/4 for σ ≤ 1/2, to 1e-9 (1e-12 in practice).
- Ratios quadrature with flat densities equals half the gamma term, S₂ = S₁².
- η product equals point counts for 11a1, 11a2, 11a3 to 2¹³; Weil bound and point
  counts at the last primes below 2²².

Results (400 ≤ |d| ≤ 6000: 1,558 even, 1,568 odd; central orders 0, 1, 2, 3 in 1,374,
1,562, 184, 6 twists; σ from 1/4 to 1; k = 8):

- S₁: the ratios conjecture is within 0.0045 of the exact mean at every σ ≤ 1 in both
  families. The SO limit is off by 0.17 to 0.27.
- S₂ (σ ≤ 1/2, where the table reaches A^(4σ)): ratios within 0.035, SO off by 0.63
  to 1.41.
- S₃ (σ ≤ 1/3): no ratios formula yet. At σ = 1/3 the exact means are 9.451 (even)
  and 4.774 (odd) against SO limits 13.342 and 7.176.
- The ratios residual has opposite sign for even and odd twists and shrinks with
  the conductor: S₁ at σ = 1/2 is off by −0.0062 and +0.0065 for |d| < 2000, by
  −0.0020 and +0.0016 above.
- Doubling the quadrature and moving the tail cut to x = 11.5 changes the ratios
  numbers by under 1e-3.
- Run time: 68 min on 13 processes for the explicit formula while the model fit
  (1,206 s under that load, 322 s alone) ran next to it; 29 min for the ratios side.

Design notes:

- The central zeros decide the even comparison. Dropping the 184 rank 2 pairs leaves
  S₂ 0.25 to 0.73 below the ratios curve; counting one zero on each side of the center
  brings it to within 0.035, and the same convention fixes S₁. That is the convention
  the half-line densities inherit from the full-line ratios formula, and it is just
  (Σ h^m − forced)/2 in the power sums.
- The forced zero comes from the root number, not from `central`, so a rank 3 odd
  twist still has two extra central zeros in the sums.
- The test function is scaled linearly in t (x = t log A/π), not in the unfolded
  θ(t)/π that `pairs.py` uses, because the Fourier support only means something on
  a linear scale. The ratios integrals change variables with t_of_x.
- `pair_model` at T = 13 did not converge with 256 Chebyshev nodes per side; T = 6.5
  did, and limits the family to |d| ≥ 400, where x = 10 sits at t ≤ 5.9.
- The table of 2²⁴ coefficients sets the reach: support 1.03 at d = 6000, so S₂ stops
  at σ = 1/2 and S₃ at 1/3, exactly the ranges where the Katz-Sarnak, Hughes-Miller
  and Mason-Snaith theorems apply. Past them only the ratios curve exists.

Next: the three-level ratios formula, which would explain the S₃ gap and close the
first-zero Bonferroni band; certified zeros for the higher-weight twists.

## 2026-12-06: Sha and the low zeros at a fixed central value

Built `sha.py`: the full BSD quotient for the even quadratic twists of 11a3 with odd
d, and a stratified permutation test of Wachs's claim (arXiv:2603.04604) that
|Sha| ≥ 4 moves the low zeros at a fixed L-value.

- `real_period(c4, c6)`: the AGM on the roots of 4x³ − g₂x − g₃. Δ > 0 gives two
  components and 2π/M(√(e₁ − e₃), √(e₁ − e₂)); Δ < 0 uses Cremona and Thongjunthug's
  π/M(Re a₀, |a₀|) with a₀ = √(e₁ − e₃), Im e₃ < 0. `period(L)` twists c₄, c₆ by d², d³,
  which stays minimal for d ≡ 1 mod 4 (unramified at 2, v_p(Δ) = 6 at p | d).
- `tamagawa`: I₀* at p | d, so c_p = 1 + #roots of the 2-division cubic mod p. At
  the multiplicative primes the twist keeps I_n and is split when χ_d(p)a_p = 1.
- `torsion_bound`: gcd of p + 1 − χ_d(p)a_p over good p ≤ 400. Only trusted when it
  is 1; 11a2 and 11a3 share point counts but not torsion, so `bsd` asks otherwise.
- `bsd`: L(E_d, 1) from `elliptic.central`, raises if the quotient misses an integer
  by more than 10⁻⁶. `Bsd.n = |Sha|·∏c_p` is L(E_d, 1)·√|d| divided by a constant
  per sign.
- `family`: zeros below x = 4 for every rank 0 even twist with 5 ≤ |d| ≤ X, largest
  |d| first so the pool does not end on one slow task. d = −3 is too small for
  `elliptic.t_of_x`.
- `compare`: weighted (n_a n_b / m) difference of means inside each stratum, null
  from per-stratum relabeling (argsort of uniforms, vectorized over draws), p from
  |D*| ≥ |D|. `sha_test` builds strata (sign, half-octave of |d|) with or without n.
- `profile`: x₁ minus its (sign, |d|) stratum mean, grouped by (sign, n) cells of at
  least 20 twists, against L(E_d, 1)·√|d|. `plot.plot_sha` draws it with the test
  results, rendered to `docs/img/sha.png`.

Checks (28 tests in test_sha, 1 in test_plot):

- Ω for 11a3, 11a1, 37a1 against LMFDB to 1e-13; M(1, √2) to 1e-15.
- Ω(E_d)√d = Ω(E) for d > 0; Ω(E_d)√|d| constant for d < 0 (2.9176332...).
- BSD for 11a3 and 11a1 (torsion 5, c₁₁ = 1 and 5): |Sha| = 1.
- Isogeny: the twists of 11a1 and 11a3 have period ratio 1 (d < 0) or 5 (d > 0,
  where 11 splits and c₁₁ is 5 for 11a1), and |Sha|·Ω·∏c_p agrees to 1e-9.
- Every Sha a square to |d| ≤ 1200, rank 2 twists −47 and −103 return no Sha.
- Permutation test: finds a planted 0.4 shift, mean p in (0.3, 0.7) under the null,
  confounded labels significant pooled and not once stratified.

Results:

- 5,558 even twists with odd |d| ≤ 30000, 5,057 of rank 0 (BSD census 200 s). |Sha|
  is a square in all 5,057: 1 (1,703), 9 (987), 4 (663), 25 (622), 49 (270), largest
  1,521. ∏c_p is 1, 4 or 16, never 2 or 8: one root mod p happens exactly when
  (−11/p) = −1, the root number of E_d is ∏_{p|d}(−11/p), so an even sign pairs them.
- Zeros for 5,056 twists took 110 min on 14 processes (Chebyshev interpolation of Z
  dominates; ~40 s per twist at |d| = 30000 on a loaded machine).
- |Sha| ≥ 4 against |Sha| < 4 with |d| fixed: x₁ +0.290 ± 0.007, x₂ − x₁ −0.190 ±
  0.011, x₃ − x₂ −0.011 ± 0.013. With n fixed too: +0.001 ± 0.020 (p = 0.95), −0.000 ±
  0.051, −0.005 ± 0.063. The |Sha| ≥ 16 split: +0.283 ± 0.007 against +0.006 ± 0.035.
- So the shift is the central value. x₁ rises from −0.25 to +0.36 around its stratum
  mean as L(E_d, 1)·√|d| goes from 3 to 1,200, and the Sha groups lie on one curve
  where they overlap (n = 16, both signs).
- The fixed-value side rests on 46 twists with |Sha| = 1 and ∏c_p = 16; it rules out a
  Sha effect above 0.04 in x₁.

Next: even d (Tate's algorithm at 2, the −4, ±8 twists), and the same test against
the excised orthogonal model's conditional first-zero law at a given |Λ(1)|, so the
x₁ curve in the left panel gets a prediction instead of only a comparison.

## 2026-12-07: the first zero given the central value, and Tate's algorithm

Committed the Sha work from the day before (it was left in the tree when that run
stopped), then built two things on top of it.

`conditional.py`: a parameter-free SO(2N) prediction of the first zero of each
rank 0 twist given its central value, after the excised orthogonal model
(Dueñez, Huynh, Keating, Miller and Snaith, arXiv:1107.4426).

- Compare ranks, not values. Inside each (sign, half-octave of |d|) stratum the
  twists are ordered by L(E_d, 1), the rank 2 twists take the bottom slots, and the
  twist in slot k gets the percentile slice [k/m, (k + 1)/m) of Λ_A(1) under Haar
  SO(2N). The prediction is the mean of Nθ₁/π over that slice. This needs no
  arithmetic factor and no cut-off: the excision is the observed share of rank 2.
- `ladder(n, size)`: matrices sorted by Λ(1) with the cumulative sum of the first
  angle, so a slice mean is two lookups. N is N_eff = (log A_d − γ)/(2r₁) per twist
  from the ratios work, interpolated linearly between integer sizes.
- `euler(E, d, X)`: the partial Euler product P_X at the center, for ranking by
  L/P_X (the hybrid Euler-Hadamard split of Gonek, Hughes and Keating).

Results on the 5,053 odd-d twists with N_eff ≥ 1 (N_eff 2.64 to 5.33):

- Ranked by L(E_d, 1), χ² over deciles is 1824; by L/P₃ it is 1420, and the lower
  six deciles agree with the model within 0.015 (0.061 against 0.055 at the
  bottom, 0.344 against 0.358 in the sixth). L/P_X with X from 3 to 30 gives the
  same picture; X = 1000 over-divides (χ² 5722).
- The top decile does not fit: 0.747 against 0.913, and SO(2N) gives 0.83 to 0.95 in
  that slice for every N from 1 to 7, so it is not an N_eff problem.
- The excised mean is 0.402 against the data's 0.365; plain SO(2N_eff) gives 0.369.
- Residual x₁ − prediction still differs by Sha (−0.042 ± 0.003 with P₃), in the
  direction of the top-decile excess where large Sha lives.

`tate.py`: Tate's algorithm (Silverman, Advanced Topics IV.9.4) over Z, exact.
Cubic classified by discriminant mod p plus a Taylor shift at each root (safe in
characteristic 2 and 3); the I_n* loop alternates y and x quadratics with Cremona's
mx/my bookkeeping; non-minimal models are divided by π and restarted. `sha.period`
and `sha.tamagawa` now use it for every d, and `even_twists(..., even=True)` adds
d ≡ 0 mod 4.

- At 2, the twists of 11a3 are II* (4 ∥ d, u = 2, v₂(Δ) = 12) or II (8 | d, u = 4,
  v₂(Δ) = 6), both with c₂ = 1, so Ω·√|d| doubles at 8 | d.
- Conductor from Ogg equals 11d² for every fundamental |d| ≤ 3000. Known curves:
  32a2 III c₂ = 2, 27a1 IV* c₃ = 3 (both confirmed by computing L(E, 1) and the
  BSD quotient in a scratch script: 2.0000 and 3.0000). 14a1 twisted by χ₋₄ and χ₈
  gives I₁₀* and I₁₄* at 2 with conductors 112 and 448.
- BSD census for even d ≤ 30000: 2,792 even twists, 2,503 of rank 0, all quotients
  integral, every |Sha| a square: 1 (856), 9 (515), 4 (407), 25 (263), 16 (192).
  ∏c_p is now 1, 2, 4, 8 or 16: the 2-part of χ_d enters the root number.

- Even-d zeros: 59 min on 14 processes. Sha ≥ 4 shifts x₁ by +0.330 ± 0.010 with |d|
  fixed and +0.002 ± 0.011 (p = 0.84) with the value fixed too (52 against 272
  twists); gaps likewise vanish. The conditional model gives χ² 517, same top-decile
  excess (0.763 against 0.913). P₃ does nothing here since χ_d(2) = 0.

Next: replace Λ(1) by the hybrid model's Z_X directly (characteristic polynomials
of reduced size, as in the Gonek-Hughes-Keating moment conjecture) and see whether
the top decile closes; the conditional law of the second zero.

## 2026-12-22: Streaming Odlyzko-Schönhage, zeros near 10^21 and 10^22

Built:

- `segmented.py`: `SegmentedWindow(t0, u_lo, u_hi, workers=...)` is a `ZWindow` whose
  main sum is never held in memory. 1 ≤ n ≤ N is cut into blocks [n₀, n₀ + L) with
  L ≤ n₀/W, W = max(8U, N/8192). Each block becomes R moments μ_r = Σ b_n log(n/c)^r
  about its center c, and the band-limited grid is Σ_r (−iu)^r/r! G_r(u) with G_r one
  NUFFT over the block centers. Workers take slices of n and return only their R arrays.
- Phases t₀ log n/2π mod 1: per block, the Taylor coefficients in j that exceed 2⁻⁸ are
  computed in python-flint ball arithmetic, reduced mod 1 and stored as 32-bit limbs; a
  vectorized Horner on uint64 with carries evaluates them exactly mod 1 for every j in the
  block (`plan`, `anchors`, `horner`, `phase`). The smaller terms go through doubles.
- `zeros_near(n_lo, n_hi)`: zeros by Gram blocks around the exact Gram point
  `gram_exact((n_lo + n_hi)//2)`, with offsets from an integer center.
- `odlyzko.py`: parses Odlyzko's zero tables and recomputes them (`python -m
  zeta_explorer.odlyzko data/zeros5 --workers 15`).
- `bogomolny.measure(..., segmented=True)` runs each chunk through `zeros_near`.
- `plot_segmented` and docs/img/segmented.png.
- Small refactors the new window needed: `riemann_siegel.rs_series` (the remainder from
  a, z and the parity of N, with coefficients trimmed below 1e-18), `BandSum.empty` and
  `multieval.gram_offsets`. `gram.good_gram` reduces n₀ mod 2 first so indices near
  10²² don't overflow int64.

Design notes:

- The block expansion converges like (U/2W)^r/r!. With W ≥ 8U, R stays between 6 and 11
  from 10¹⁶ to 10²², and the NUFFT runs over 7.6·10⁴ centers at 10¹⁶, 2.0·10⁶ at 10²⁰ and
  1.9·10⁷ at 10²², about 770 terms per center at the top.
- Bits for the exact part: reduced degree k times log₂L plus 64. At 10²² that is a cubic
  in j and four limbs. Only the top two limbs are turned into a double.
- The Gram block finder used to borrow from one block back, then extend forward. Near
  n = 10²⁰ + 126,977 one Gram interval holds three zeros (gaps 0.057) and the block two
  points later has none, so it failed. `_merges` now yields every (back, ahead) pair up to
  four each way, smallest union first.
- This work was started on 2026-12-16 and left uncommitted by an interrupted run; I
  reviewed it, kept it and finished it today.

Checks (34 new tests in test_segmented, test_odlyzko, test_spacing, test_bogomolny,
test_plot):

- Multi-limb Horner against Python integers mod 2^128; phases against mpmath within 3e-16
  turns for t₀ up to 1.37·10²¹ and n₀ up to 1.4·10¹⁰; block moments against the direct
  block sum to 1e-12; the window against `ZWindow` (3e-12 at 10⁶, 10¹⁰, 10¹²), against
  `siegelz`, across a jump in N, and with one versus two workers; `gram_exact(10**22)`;
  zeros near 10¹² against Odlyzko and near 10¹⁶ against an mpmath root.
- Odlyzko's tables: all 10,000 zeros from 10²¹ + 1 and from 10²² + 1, max difference
  1.98e-8 and 1.94e-8, RMS 6.5e-9, 84% of differences in [0, 1e-8): his eight decimals are
  truncated. A second 10²¹ run with another center, oversample 3 and tol 1e-14 agrees with
  the first to 1.8e-10.
- Timing, 10⁴ zeros per window on 15 processes: 2.4 s at 10¹⁴, 2.9 s at 10¹⁶, 6.0 s at
  10¹⁸, 32.0 s at 10²⁰, 75.8 s at 10²¹ (4.79·10⁹ terms), 241.7 s at 10²² (1.48·10¹⁰).
  20,000 zeros near 10¹⁶ in one process: 6.3 s, against 32.2 s for `zeros_fast`.
- Production with `measure(segmented=True)` on 14 processes: 9,999,963 zeros near 10²⁰
  in 2403 s and 1,999,996 near 10²² in 3078 s. Spacing χ² over 150 bins (GUE / CUE to
  1/N² / rescaled kernel): 769 / 231 / 135 at 10²⁰ (N_eff 9.74), 268 / 172 / 163 at 10²²
  (N_eff 10.78). Pair correlation mean residual on 0.3 < u < 0.9, data / Bogomolny-Keating:
  −0.00210 / −0.00221 (se 0.00034) and −0.00150 / −0.00184 (se 0.00075). Σ²(ℓ) within 2e-4
  of the Bogomolny-Keating integral at all seven ℓ at both heights.

Next: one window near zero number 10²⁴, Gourdon's height (1.4·10¹¹ terms, about ten
times 10²², so roughly 40 minutes); then the three-point function from the ratios
conjecture.

## 2026-12-23: a front page and an index

The README had grown to 5,317 lines, so it is now a front page and the write-ups moved,
unchanged, to 23 pages in `docs/` with an index. Figures moved to `docs/img/`.
