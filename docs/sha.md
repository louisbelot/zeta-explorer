# Sha and the first zero

## Sha and the low zeros, at a fixed central value

![First zero of the even twists of 11a3 against L(E_d, 1)·√|d|, split by |Sha|, and the stratified differences with and without fixing the central value](img/sha.png)

Wachs (arXiv:2603.04604) reports that curves with |Sha| ≥ 4 have their first zero
higher and their next zeros closer together than curves with |Sha| = 1, at a fixed
L-value. A quadratic twist family is a clean place to test that, because BSD pins
the central value down exactly. For a rank 0 twist E_d of 11a3,

L(E_d, 1) = |Sha(E_d)| · ∏ c_p · Ω(E_d) / |E_d(Q)_tors|²,

and every factor on the right can be computed independently of L. `sha.py` does it
for the odd fundamental discriminants d ≡ 1 mod 4 (even d needs Tate's algorithm
at 2, two sections down):

- Ω(E_d) from the AGM on the roots of 4x³ − (c₄d²/12)x − c₆d³/216, with Cremona and
  Thongjunthug's start values when the discriminant is negative (every twist of
  11a3 has Δ < 0).
- c_p = 1 + #{roots of 4x³ + b₂x² + 2b₄x + b₆ mod p} at each p | d, where E_d is
  additive of type I₀*. At the multiplicative primes of E the twist keeps I_n, and
  c_p is n when χ_d(p)a_p = 1 (split) and 1 or 2 otherwise.
- The torsion from the gcd of #E_d(F_p) = p + 1 − χ_d(p)a_p. It is 1 for every
  twist here; for the curve itself the gcd is only a bound (11a2 has none, 11a3
  has 5), so `bsd` then asks for it.

L(E_d, 1) comes from `elliptic.central`, and `bsd` refuses any twist where the
quotient is not an integer to 10⁻⁶.

Over the 5,558 even twists with odd |d| ≤ 30000, 5,057 have L(E_d, 1) ≠ 0, and |Sha| is a
perfect square in every one of them: 1 (1,703 twists), 9 (987), 4 (663), 25 (622),
up to 1,521 = 39² at the far end. Nothing in the code knows about squares. The Waldspurger
value n = |Sha| · ∏ c_p = L(E_d, 1)·√|d| / κ_± is a square too, where
κ_± = Ω(E_d)·√|d| is one constant per sign (6.3460 for d > 0, 2.9176 for d < 0), and so the
Tamagawa product is always 1, 4 or 16: c_p = 2 means the cubic has one root mod p,
which happens exactly when (−11/p) = −1, and an even sign forces an even number of
such primes.

Then the zeros: the three to five unfolded zeros below 4, x_j = γ_j log(A)/π of each of
the 5,056 twists with 5 ≤ |d| ≤ 30000 (d = −3 has too small a conductor for
`low_zeros`), 110 minutes on 14 processes. The comparison is a stratified permutation
test: inside each stratum the mean of |Sha| ≥ 4 minus the mean of |Sha| < 4, weighted
by n_a n_b / (n_a + n_b), against 4,000 relabelings within the strata.

| statistic | strata: sign, half-octave of \|d\| | strata: also n = L(E_d, 1)·√\|d\|/κ_± |
|---|---|---|
| x₁ | +0.290 ± 0.007 (z = 44) | +0.001 ± 0.020 (p = 0.95) |
| x₂ − x₁ | −0.190 ± 0.011 (z = −17) | −0.000 ± 0.051 (p = 1.0) |
| x₃ − x₂ | −0.011 ± 0.013 (p = 0.42) | −0.005 ± 0.063 (p = 0.93) |

With only the conductor fixed, the effect Wachs describes is there and very large:
the first zero sits 0.29 higher and the first gap is 0.19 shorter. Once the central
value is fixed as well it is gone, and the 2σ band excludes any |Sha| shift larger
than 0.04 in x₁, a seventh of the raw effect. The left panel shows why. The first
zero rises steadily with L(E_d, 1)·√|d| (from −0.25 to +0.36 around the stratum
mean), and |Sha| ≥ 4 simply lives at larger central values. Where both groups share
a value, at n = 16 (|Sha| = 1 with ∏ c_p = 16 against |Sha| = 4 or 16, the points
near 47 and 102 for the two signs), they sit on the same curve. This is what the excised orthogonal model
predicts: the low zeros respond to the value of the characteristic polynomial at 1,
not to how BSD splits that value into Sha and local factors.

The fixed-value test has less data, since only 46 twists with |Sha| = 1 share a
stratum with a larger Sha. The |Sha| ≥ 16 split gives the same answer: +0.283 ± 0.007
in x₁ with |d| fixed, +0.006 ± 0.035 (p = 0.87) with the value fixed.

Checks (28 tests in `test_sha`, one in `test_plot`):

- Ω against LMFDB for 11a3 (6.3460465213977671), 11a1 and 37a1 (Δ > 0, two real
  components) to 10⁻¹³, and the AGM against Gauss's constant M(1, √2).
- Ω(E_d)·√d = Ω(E) for d > 0, and Ω(E_d)·√|d| constant over d < 0.
- BSD for 11a3 and 11a1 themselves: |Sha| = 1, with L(E, 1) = 0.2538418608559107.
- Isogeny invariance: twists of 11a3 and 11a1 have different periods (ratio 1 or 5)
  and different c₁₁, and |Sha|·Ω·∏ c_p agrees to 10⁻⁹ in every one.
- The rank 2 twists d = −47 and −103 get no Sha and a double zero at the center.
- The permutation test finds a planted shift, gives a mean p near 1/2 under the null,
  and loses a confounder once it is stratified on.

```python
from zeta_explorer.elliptic import Curve, EllipticL
from zeta_explorer.sha import bsd

bsd(EllipticL(Curve(0, -1, 1, 0, 0), -67))
# Bsd(d=-67, value=3.2080106791641763, omega=0.35644563101824195, tamagawa=1,
#     torsion=1, sha=9)
```

## The first zero given the central value: a prediction from SO(2N)

The left panel of the Sha figure only compares groups. The excised orthogonal model
of Dueñez, Huynh, Keating, Miller and Snaith (arXiv:1107.4426) says more: it models
L(E_d, 1) by Λ_A(1) = ∏(2 − 2 cos θ_j) for A in SO(2N), so it predicts the whole curve
of the first zero against the central value. `conditional.py` turns that into a
prediction with no fitted constant.

The trick is to compare ranks instead of values, which removes the arithmetic
factor and the normalization of Λ(1). Inside each stratum (sign, half-octave of
|d|) the m even twists are ordered by central value, and the rank 2 twists, whose
L(E_d, 1) vanishes, take the bottom slots. The twist in slot k owns the percentile
slice [k/m, (k + 1)/m), and the prediction for its first zero is the mean of
N θ₁/π over the matrices whose Λ(1) falls in the same slice of the SO(2N) law. The
excision is then automatic: the bottom 9% of the matrices (the share of even twists
with rank 2) go with the twists that have no rank 0 zeros to compare. N is each
twist's N_eff = (log A_d − γ)/(2r₁) from the ratios section, between 2.64 and 5.33
(5% to 95%), and a non-integer N interpolates linearly between SO(2⌊N⌋) and
SO(2⌊N⌋ + 2). `ladder(n, size)` sorts 10⁶ Haar matrices per N by Λ(1) and keeps the
cumulative sum of the first angle, so any slice mean costs two lookups (110 s for
N = 1 to 7).

![First zero against the percentile of the central value, data and SO(2N_eff), and the same per (sign, n) cell against L(E_d, 1)·√|d|](img/conditional.png)

For the 5,053 rank 0 twists with odd |d| ≤ 30000 and N_eff ≥ 1, by decile of the
percentile:

| decile | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| x₁, ranked by L(E_d, 1) | 0.098 | 0.119 | 0.180 | 0.236 | 0.304 | 0.369 | 0.422 | 0.471 | 0.530 | 0.682 |
| x₁, ranked by L(E_d, 1)/P₃ | 0.061 | 0.099 | 0.158 | 0.215 | 0.280 | 0.344 | 0.406 | 0.487 | 0.582 | 0.747 |
| SO(2N_eff), same slice | 0.055 | 0.100 | 0.160 | 0.222 | 0.287 | 0.358 | 0.435 | 0.529 | 0.653 | 0.913 |
| s.e. of the data | 0.004 | 0.002 | 0.002 | 0.002 | 0.003 | 0.003 | 0.003 | 0.004 | 0.004 | 0.006 |

The first row has the right trend but too little contrast at both ends. Part of
L(E_d, 1) is the Euler factor at small primes, which moves with χ_d(2) and χ_d(3)
and has nothing to do with the zeros; the hybrid Euler-Hadamard product of Gonek,
Hughes and Keating models the zeros by Z_X = L/P_X and leaves P_X to arithmetic.
Ranking by L(E_d, 1)/P₃, with P_X = ∏_{p≤X} (1 − χ_d(p)a_p/p + χ_d(p)²/p)⁻¹, brings the
lower six deciles within 0.015 of the model. Other cut-offs:

| ranked by | χ², 10 deciles | χ², without the top | top decile, data | mean residual of Sha ≥ 4 |
|---|---|---|---|---|
| L(E_d, 1) | 1824 | 589 | 0.682 | −0.081 ± 0.005 |
| L/P₃ | 1420 | 516 | 0.747 | −0.042 ± 0.003 |
| L/P₇ | 1513 | 607 | 0.751 | −0.037 ± 0.003 |
| L/P₃₀ | 1436 | 510 | 0.743 | −0.028 ± 0.003 |
| L/P₁₀₀₀ | 5722 | 785 | 0.511 | +0.053 ± 0.007 |

P₁₀₀₀ divides out far more than the central value carries (the partial Euler
product does not converge at s = 1), and the ranking falls apart. Between 3 and 30
the answer hardly moves.

The model does not get the top: the data's mean first zero in the highest decile
is 0.75, the model's 0.91, and that holds at every N from 1 to 7 (the top-decile
slice mean of SO(2N) is 0.95 at N = 2 and 0.83 at N = 7). A large Λ(1) in a small
orthogonal matrix forces every angle away from 1; a large L(E_d, 1) moves the first
zero of E_d much less. The excised mean is also off: 0.402 against the data's
0.365, while the unexcised SO(2N_eff) mean (0.369) is close. This is the same
excess that made DHKMS fit a cut-off well below the arithmetic one.

On the right the same predictions are grouped like the Sha figure, by (sign, n)
cells, each centered on its stratum mean: the model tracks the data within 0.03
up to L(E_d, 1)·√|d| ≈ 240 and runs above it after that (0.43 against 0.36 in the
last cell, at 1,244).
The residual x₁ minus the prediction still separates |Sha| ≥ 4 from |Sha| < 4
(−0.042 ± 0.003 with P₃), but in the direction of the top-decile excess, where the
large Sha twists live; with the central value fixed exactly the Sha test above
already finds nothing.

Checks (17 tests in `test_conditional`, one in `test_plot`):

- SO(2): Λ(1) = 2 − 2 cos θ is monotone in θ, so every slice mean is the midpoint
  of the slice to 2·10⁻³.
- The ladder mean at N = 2, 3, 4 against ∫₀ᴺ E(0; s) ds from the Fredholm
  determinant of the SO(2N) kernel, to 5·10⁻³.
- Slice means rise with the percentile and average back to the full mean.
- N_eff against `ratios.twist_effective_n`; P₃ by hand (2 for d = 5, 0.4 for
  d = −15) and the factor 1/(1 + 1/11) at the bad prime for d = 13.
- Slices put the rank 2 twists at the bottom and tile each stratum of the real
  family to |d| ≤ 1500.

## Tate's algorithm, and the twists with even d

The BSD quotient needs the period and the Tamagawa numbers of a minimal model. For
odd d the obvious twist y² = x³ + b₂d x² + 8b₄d² x + 16b₆d³ is minimal away from 2 and
the local data have closed forms, but at 2 the model is not minimal once 4 | d, and
nothing simple says what the reduction is. `tate.py` is Tate's algorithm as in
Silverman's Advanced Topics, IV.9.4: move the singular point to the origin, then
walk the cases I_n, II, III, IV, I₀*, I_n*, IV*, III*, II* by valuations of the
a-invariants, and divide by π when every test passes (the model was not minimal).
Every step is exact integer arithmetic. The cubic T³ + a₂,₁T² + a₄,₂T + a₆,₃ is
classified by its discriminant mod p and a Taylor shift at each root, which works
in characteristic 2 and 3 where derivative tests do not. The I_n* subprocedure
alternates a quadratic in y and a quadratic in x, translating by the double root
each time, as in Cremona's implementation. `sha.period` and `sha.tamagawa` now go
through it for every d.

For the twists of 11a3 the answer at 2 is clean: the reduction is good for odd d,
type II* with c₂ = 1 when 4 ∥ d (the model drops by u = 2 and keeps v₂(Δ) = 12), and
type II with c₂ = 1 when 8 | d (u = 4, v₂(Δ) = 6). So Ω(E_d)·√|d| is one of four
constants: 6.3460 (d > 0) or 2.9176 (d < 0) for odd d and 4 ∥ d, and twice that
when 8 | d.

The even-d family to |d| ≤ 30000 has 2,792 twists with sign +1 and 2,503 of rank
0. Every BSD quotient is an integer and every |Sha| a square: 1 (856), 9 (515), 4
(407), 25 (263), 16 (192), up to 361. The Tamagawa product is now 1, 2, 4, 8 or 16
(1,133 twists have 2): the 2-part of χ_d enters the root number, so the parity
argument that ruled out odd counts of c_p = 2 for odd d no longer applies.

Zeros below x = 4 for all 2,503 took 59 minutes on 14 processes, and both results
above replicate. With strata (sign, half-octave of |d|, 4 ∥ d or 8 | d):

| statistic | same \|d\| | same \|d\| and n |
|---|---|---|
| x₁ | +0.330 ± 0.010 | +0.002 ± 0.011 (p = 0.84) |
| x₂ − x₁ | −0.255 ± 0.015 | +0.003 ± 0.050 (p = 0.95) |
| x₃ − x₂ | −0.077 ± 0.018 | −0.004 ± 0.061 (p = 0.95) |

The fixed-value comparison has 52 twists with |Sha| < 4 against 272. For the
conditional model the even twists give χ² 517 over deciles, the same shape: 0.074
against 0.056 at the bottom, 0.353 against 0.358 in the sixth decile, 0.763 against
0.913 at the top. Dividing by P₃ hardly changes anything (χ² 498), which is what it
should do: χ_d(2) = 0 for even d, so the factor that helped the odd twists is 1.

Checks (23 tests in `test_tate`, four new ones in `test_sha`):

- The conductor from Ogg's formula equals 11d², the conductor of χ_d squared times
  11, for every fundamental d with |d| ≤ 600, odd or even.
- 32a2 (y² = x³ − x) is type III with c₂ = 2, conductor 32; 27a1 is IV* with
  c₃ = 3; 36a1 and 14a1 have conductors 36 and 14. Those two Tamagawa numbers are
  the ones BSD needs: L(32a, 1)·4²/Ω = 2 and L(27a, 1)·3²/Ω = 3.
- At odd p | d the type is I₀* and c_p = 1 + #roots of the 2-division cubic mod p,
  the closed form the odd-d code used before; the 27 earlier BSD tests pass
  unchanged through Tate's path.
- A model of 11a1 scaled by u = 3 comes back with the c₄, c₆ and c₁₁ = 5 of the
  minimal one.
- The I_n* loop: the twist of 11a1 by −11 is I₅*; 14a1, multiplicative at 2,
  becomes I₁₀* and I₁₄* at 2 after twisting by χ₋₄ and χ₈, with conductors 112 and
  448 (f₂ = 2f(χ)), and its I₃ fiber at 7 is split exactly when χ_d(7) = 1.
- Even d: Ω·√|d| doubles at 8 | d, |Sha| is a square for every rank 0 twist to
  |d| ≤ 1500, and |Sha|·Ω·∏c_p agrees between the twists of 11a1 and 11a3.

---

[All write-ups](README.md) · Next: [Curves over F_q(t)](function-fields.md)
