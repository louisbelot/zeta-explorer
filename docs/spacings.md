# Spacings and random matrices

## Zero spacings and random matrices

![Spacing histogram and pair correlation of 100,000 zeros near t = 5 million](img/spacing.png)

Montgomery conjectured in 1973 that the pair correlation of the zeros, measured in
units of the mean spacing, is 1 − (sin πu/πu)². Dyson recognized it as the pair
correlation of eigenvalues of large random Hermitian matrices (GUE), and Odlyzko's
computations from 1987 on confirmed it numerically.

`zeros_between(n_lo, n_hi)` finds every zero between two good Gram points. It
evaluates Z at the Gram points, samples each Gram block more finely until it has as
many sign changes as the block has intervals, then refines every bracket at once
with a vectorized Illinois method on z_rs. Between n = 10⁷ and 10⁷ + 100,000 it
finds exactly 100,000 zeros in 18 s. That count matters for the statistics: a
missed pair of close zeros would hide exactly the small spacings the plot is
about. The zeros are unfolded with x = θ(γ)/π, which makes the mean spacing 1.

The GUE curve is the exact sine-kernel answer, not the Wigner surmise. The
probability of no eigenvalue in an interval of length s is the Fredholm
determinant E(s) = det(I − K) with K(x, y) = sin π(x − y)/(π(x − y)) on [0, s].
Following Bornemann (2010), Gauss-Legendre quadrature with 40 nodes turns it into
an ordinary 40×40 determinant, and the error falls exponentially with the node
count (20 and 60 nodes agree to 1e-12). The spacing density is p(s) = E''(s); E
is entire, so the code interpolates it with a degree-80 Chebyshev series on
[0, 6] and differentiates the series twice. Checks: p(s) matches
π²s²/3 − 2π⁴s⁴/45 + π⁶s⁶/315 for small s, the derivatives agree with 30-digit
mpmath to 3e-10, p integrates to 1 with mean 1, and the variance comes out
0.17999 (the Wigner surmise gives 3π/8 − 1 = 0.1781). An independent check
samples 300 random 120×120 GUE matrices: the KS distance between their bulk
spacings and the sine-kernel CDF is 0.0044, against 0.28 for Poisson.

The zeros fit GUE well, but not perfectly, and the gap shrinks with height. For
100,000 consecutive zeros starting at five heights (the last two from
`zeros_fast`, which takes 11 s for the n = 10⁷ row against 18 s for
`zeros_between`, and gives the same numbers; at 10⁹ and 10¹² the range between
the outermost good Gram points holds 99,997 and 99,998 zeros):

| first zero | t range | spacing variance | KS distance to GUE | R₂ − Montgomery, 0.3 < u < 0.9 |
|---|---|---|---|---|
| n = 10⁵ | 74,924 to 139,503 | 0.1636 | 0.0174 | −0.012 |
| n = 10⁶ | 600,271 to 654,852 | 0.1668 | 0.0138 | −0.013 |
| n = 10⁷ | 4,992,382 to 5,038,615 | 0.1693 | 0.0110 | −0.013 |
| n = 10⁹ | 371,870,206 to 371,905,313 | 0.1725 | 0.0081 | −0.010 |
| n = 10¹² | 267,653,395,649 to 267,653,421,320 | 0.1763 | 0.0045 | −0.007 |
| GUE | | 0.1800 | 0 | 0 |

The zeros are more regular than GUE at these heights: smaller variance, a taller
peak in the histogram, and slightly fewer close pairs. The variance and the KS
distance move toward GUE as t grows. The dip in the pair correlation barely moves
up to 10⁷, then halves by 10¹². This is the finite-height
effect Bogomolny, Keating and coauthors explained by matching the zeros at height
t to unitary matrices of effective size log(t/2π)/√(12Λ), where Λ ≈ 1.573, which is
only about 3 at t = 5·10⁶. It decays like 1/log² t, so it is still visible in
Odlyzko's data near zero number 10²³.

## The Bogomolny-Keating correction

![Pair correlation, spacings and number variance of 10 million zeros from n = 10¹² and 2 million from n = 10⁶](img/bogomolny.png)

The dip in the table above is not noise. At a finite height the primes leave a mark on
the pair correlation of size 1/log²(t/2π). Bogomolny and Keating (1996) derived it from
the Hardy-Littlewood conjecture on prime pairs, and Conrey and Snaith (2007, Theorem 4.2)
got the same formula from the ratios conjecture. With L = log(t/2π) and r = 2πu/L, the
density of pairs at distance u mean spacings is

    R₂(u) = 1 + (2/L²) Re[ (ζ'/ζ)'(1 + ir) + e^(−irL) |ζ(1 + ir)|² A(ir) − B(ir) ]

    A(ir) = Π_p (1 − (1 − p^(−ir))² / (p − 1)²)
    B(ir) = Σ_p (log p / (p^(1+ir) − 1))²

The first two terms carry 1/r² poles that cancel, and as L → ∞ what is left is
Montgomery's 1 − (sin πu/πu)². `bogomolny.r2(u, t)` evaluates it: ζ and its first two
derivatives at 1 + ir in mpmath with the poles subtracted before rounding to doubles,
the Euler products over the primes below 10⁶ in numpy, and e^(−irL)A(ir) − 1 through an
expm1 of log A − irL. Near u = 0 the naive version loses everything. numpy's complex
`log1p` is log(1 + z) underneath, so log A came out with a relative error of 5e-6 and
R₂(3·10⁻⁴) was wrong by 5% at L = 460; a hand-written log1p fixed it. The result
agrees with a 40-digit mpmath evaluation of Conrey and Snaith's own product form to
1e-7 at L = 20 and 460, from u = 3·10⁻⁴ to 1.8.

Two checks come from the literature. R₂(u) → 0 at u = 0 for every L, which needs the
constant terms of the four pieces to cancel exactly (they do: −0.18755 + 0.18755 for
the ζ parts, A''(0)/2 = −B(0) for the products). And the u² coefficient is
(π²/3)(1 − 12Λ/L² + O(L⁻³)) with Λ = γ₀² + 2γ₁ + Σ_p log²p/(p − 1)². `bogomolny.lam()`
gives 1.573136, the Λ = 1.57314 of Bogomolny, Bohigas, Leboeuf and Monastra (2006),
and the curvature of `r2` at t = 10³⁰⁰ reproduces it to 1%.

`bogomolny.measure(n0, count)` splits the range into blocks, finds the zeros of each
block with `zeros_fast` in a process pool, and returns the pooled pair-correlation
histogram, the spacing histogram and the number variance, with standard errors from
the scatter between blocks. 10⁷ zeros from n = 10¹² took 248 s on 15 workers, 2·10⁶
from n = 10⁶ took 44 s. Against the 150 bins of width 0.02 on 0 ≤ u ≤ 3:

| zeros | χ² against Montgomery | χ² against Bogomolny-Keating | R₂ − Montgomery on 0.3 < u < 0.9, data / prediction |
|---|---|---|---|
| 9,999,971 from n = 10¹² | 1335 | 167 | −0.0056 / −0.0056 |
| 1,999,992 from n = 10⁶ | 3294 | 164 | −0.0127 / −0.0122 |

The top panels bin by five. Montgomery's curve is off by up to 0.01 at 10¹² and 0.033
at 10⁶, and the prediction follows every wiggle. The period-1 oscillation is the
factor e^(−irL), and its envelope comes from |ζ(1 + ir)|²A(ir), where each prime p
contributes a period of L/log p in u. For n = 10⁶ the zeros
run from t = 6.3·10⁵ to 1.6·10⁶, so the prediction is averaged over five heights.

The number variance Σ²(ℓ), the variance of the count of zeros in a window of ℓ mean
spacings, is the second integral of R₂: Σ²(ℓ) = ℓ − 2∫₀^ℓ (ℓ − u)(1 − R₂(u)) du. For
GUE it grows like log ℓ/π² forever (`gue_number_variance`, the closed form with Si and
Ci; integrating Montgomery's curve with `number_variance` reproduces it to 1e-6). The
zeros cannot do that. Berry (1988) showed the log growth stops on the scale of the
shortest prime period, L/log 2 mean spacings, which is 37 at 10¹². The data level off
at 0.512 near ℓ = 12 and then fall to 0.425 at ℓ = 40, where GUE says 0.720.
Integrating the Bogomolny-Keating R₂ out to u = 50 matches all 19 window lengths to
2e-4 at 10¹², and at 10⁶ it follows the swing from 0.476 at ℓ = 28 down to 0.343 at
ℓ = 32.

The spacing distribution is not a function of R₂ alone, so Bogomolny, Bohigas, Leboeuf
and Monastra matched the zeros to unitary matrices instead: to order 1/N², the zeros
at height t look like CUE matrices of size N_eff = L/√(12Λ), which is 5.63 at 10¹².
`cue_spacing(s, N)` is the CUE gap probability as a Fredholm determinant of the kernel
sin πx/(N sin(πx/N)), the same Bornemann quadrature as the GUE case; for N = 2 it
matches the exact law sin²(πs/2) to 1e-10. `spacing_correction` is the exact 1/N²
term: the CUE kernel is sinc(x) + L(x)/N² + O(N⁻⁴) with L(x) = πx sin(πx)/6, and the
derivative of the gap probability along L is −det(I − K) tr((I − K)⁻¹L) on the
quadrature grid, interpolated in s and differentiated twice. It agrees with Richardson
extrapolation from N = 40 and 80 to 6e-6. At 10¹² it brings χ² over 150
spacing bins from 3941 (GUE) to 2375 and has the right shape. At 10⁶, where N_eff is
2.8, the expansion overshoots and puts the peak at s = 1.2 instead of 1.0 (χ² 22426
against 7429 for plain GUE), so this correction needs heights where N_eff is well above 3.

## One order further: a kernel for the zeros

![Spacing residuals at n = 10⁶ and 10¹⁶ against the CUE correction and the rescaled kernel, χ² against height, and the pair-correlation correction against log(t/2π)](img/kernel.png)

The CUE picture fails at 10⁶ because it is only right to order 1/N². Expanding the
Bogomolny-Keating R₂ one step further gives a term the CUE does not have:

    R₂(s) = 1 − sinc²(s) − sin²(πs)/(3N²) − κ π s sin(2πs)/(6N³) + O(N⁻⁴)

with κ = Q/(√3 Λ^(3/2)) and Q = Σ_p log³p/(p − 1)². `bogomolny.q_const()` gives
2.315626 from the primes below 10⁶, and adding the tail ∫ log²x/x² dx past 10⁶ lands on
the 2.3158464 that Bornemann, Forrester and Mays (2017) quote. Rather than trust the
expansion, the test suite extracts the N⁻³ coefficient from the exact `r2` at t = 10²⁰⁰
and 10³⁰⁰ and Richardson-extrapolates in 1/N: it lands within 2e-4 of κ = 0.67758.

Bornemann, Forrester and Mays absorb that term into the kernel. If the zeros are a
determinantal process to this order, their kernel is sinc(x) + L(x)/N² + M(x)/N³ with
2 sinc(x) M(x) matching the new term, and M is exactly what you get from stretching the
argument of L: L_β(x) = πx sin(πβx)/6 with β = 1 + κ/N = 1 + 2Q/(Λ log(t/2π)). So the
spacing prediction is the same Fredholm machinery with a stretched correction,
p_GUE(s) + r_β(s)/N², accurate to O(N⁻⁴). `rz_beta(t)`, `spacing_correction(s, beta)`
and `rz_spacing(s, t)` implement it. β is 1.243 at 10⁶ and 1.088 at 10¹⁶.

To test it I measured spacings at five heights, all with `bogomolny.measure`. The 10¹⁶
run is new: `zeros_fast` has to sum 17.6 million terms there, and 10⁷ zeros took 602 s on
12 workers (1.5 GB each). Before trusting it I compared Z near two zeros at n = 10¹⁶
with mpmath's `siegelz` (8 digits, about a minute per value), and ran mpmath's
`findroot` on `siegelz` at 30 digits from one zero near n = 10¹⁴ and one near 10¹⁶: they
agree with `zeros_fast` to 1.6·10⁻¹³ and 1.3·10⁻¹⁴, and both are now tests. χ² over the 150 bins of width
0.02 on 0 < s < 3:

| zeros from | count | N_eff | β | GUE | CUE to 1/N² | rescaled kernel |
|---|---|---|---|---|---|---|
| n = 10⁶ | 1,999,994 | 2.79 | 1.243 | 9020 | 26135 | 1755 |
| n = 10⁹ | 3,999,989 | 4.12 | 1.165 | 5033 | 5471 | 476 |
| n = 10¹² | 9,999,971 | 5.63 | 1.120 | 3941 | 2375 | 264 |
| n = 10¹⁴ | 3,999,997 | 6.65 | 1.102 | 1183 | 562 | 210 |
| n = 10¹⁶ | 9,999,976 | 7.68 | 1.088 | 1481 | 502 | 155 |
| n = 10²⁰ | 9,999,963 | 9.74 | 1.070 | 769 | 231 | 135 |
| n = 10²² | 1,999,996 | 10.78 | 1.063 | 268 | 172 | 163 |

The CUE correction is worse than nothing at 10⁶ and 10⁹ because its peak sits to the
right of the data (s = 1.2 against 1.05 at 10⁶); the stretch moves it back. At 10¹⁶ the rescaled kernel is at
χ² ≈ 1 per bin. What remains at low heights is the O(N⁻⁴) error, 1/N⁴ = 0.017 at 10⁶.
Running the full Fredholm determinant of the stretched kernel instead of its first-order
expansion changes nothing visible (1735 against 1755 at 10⁶, 173.3 against 173.2 on a
smaller 10¹⁶ sample).

The kernel picture cannot be pushed to N⁻⁴. A determinantal R₂ is 1 − K(s)², and at
s = 1, where sinc vanishes, K(1) is O(N⁻³), so R₂(1) − 1 would have to be O(N⁻⁶). The
exact Bogomolny-Keating R₂ has R₂(1) − 1 ≈ +3.2/N⁴ at t = 10²⁰⁰ and 10³⁰⁰: the zeros
are more likely than independent points to sit exactly one spacing apart, something no
determinantal process with a real symmetric kernel can do. The next order of the
spacing law needs the three-point function, not a better kernel.

The bottom-right panel follows the pair correlation itself up the same five heights.
The average of R₂ − Montgomery over 0.3 < u < 0.9 (data / prediction, standard error
about 0.0005):

| zeros from | log(t/2π) | data | Bogomolny-Keating |
|---|---|---|---|
| n = 10⁶ | 12.1 | −0.01266 | −0.01219 |
| n = 10⁹ | 17.9 | −0.00870 | −0.00865 |
| n = 10¹² | 24.5 | −0.00561 | −0.00561 |
| n = 10¹⁴ | 28.9 | −0.00435 | −0.00430 |
| n = 10¹⁶ | 33.4 | −0.00329 | −0.00337 |
| n = 10²⁰ | 42.3 | −0.00210 | −0.00221 |
| n = 10²² | 46.8 | −0.00150 | −0.00184 |

The last two rows come from the streaming evaluator below; their standard errors are
0.00034 and 0.00075 (the 10²² run has only 2·10⁶ zeros).

The dotted leading-order line 4Λ⟨sin²πu⟩/L² only meets the curve near 10¹⁶; below that
the L⁻³ term pulls it down by a factor of 2.5 at 10⁶.

The number variance saturates later as t grows, as Berry predicted: the scale is the
shortest prime period L/log 2, 17 mean spacings at 10⁶ and 48 at 10¹⁶. Σ²(ℓ) from the
same runs, against the Bogomolny-Keating integral (standard errors 1e-4 or less except
at 10⁶, where they reach 0.0025 at ℓ = 32):

| zeros from | Σ²(4) | Σ²(8) | Σ²(16) | Σ²(32) | prediction at ℓ = 16 / 32 |
|---|---|---|---|---|---|
| n = 10⁶ | 0.4284 | 0.4344 | 0.3746 | 0.3425 | 0.3749 / 0.3399 |
| n = 10⁹ | 0.4436 | 0.4790 | 0.4552 | 0.4061 | 0.4553 / 0.4062 |
| n = 10¹² | 0.4534 | 0.4988 | 0.5061 | 0.4456 | 0.5061 / 0.4456 |
| n = 10¹⁴ | 0.4583 | 0.5058 | 0.5290 | 0.4663 | 0.5292 / 0.4663 |
| n = 10¹⁶ | 0.4624 | 0.5112 | 0.5431 | 0.5083 | 0.5431 / 0.5083 |
| n = 10²⁰ | 0.4684 | 0.5191 | 0.5609 | 0.5516 | 0.5609 / 0.5516 |
| n = 10²² | 0.4708 | 0.5224 | 0.5667 | 0.5685 | 0.5667 / 0.5685 |
| GUE | 0.4863 | 0.5567 | 0.6269 | 0.6972 | |

From 10⁹ up every one of the seven window lengths (0.5 to 32) is within 2·10⁻⁴ of the
prediction, 10²² included. At 10²² Σ² is still rising at ℓ = 32 (the shortest prime
period there is 68 mean spacings). At 10⁶ the largest gaps are 7·10⁻⁴ at ℓ = 8 and
0.0026 at ℓ = 32, each about one standard error.

---

[All write-ups](README.md) · Next: [Large values and moments](values.md)
