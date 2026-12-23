# Many values at once

## Many values of Z at once

![Accuracy and cost of Z from the direct sum and from a NUFFT window](img/multieval.png)

Every value of Z costs about √(t/2π) terms: 399 at t = 10⁶, 206,393 near the
10¹²th zero. Odlyzko and Schönhage (1988) noticed that the main sum
F(t) = Σ n^(−1/2) e^(−it log n) is the same Dirichlet polynomial for every t in a
window, so its values on an evenly spaced grid can come out of one FFT and
everything in between can be interpolated. `ZWindow(t_lo, t_hi)` is a simplified
version of that.

The grid comes first. With a center t₀ and a spacing δ,
F(t₀ + jδ) = Σ b_n e^(−ij·δ log n) where b_n = n^(−1/2) e^(−it₀ log n). That is a
type-1 nonuniform FFT: arbitrary frequencies δ log n, integer outputs j. `nufft`
does it by Gaussian gridding (Dutt-Rokhlin, Greengard-Lee): spread each term onto
a 2x oversampled grid with a periodic Gaussian, run one FFT, and divide out the
Gaussian's Fourier coefficients e^(−τk²). With w grid points on each side and
τ = πw/(3m²), aliasing costs e^(−2πw/3) and cutting the Gaussian off costs
e^(−3πw/4), both relative to Σ|b_n|, so w = 15 is enough for 1e-13. The tests
compare it with the direct sum at three sizes and three tolerances.

Then interpolation. Multiplied by e^(iβt) with β = ½ log N, F has its spectrum in
[−β, β]. The grid samples at δ = π/α with α = 2β, twice the Nyquist rate. A sinc
of bandwidth α times a Gaussian e^(−ε²u²/2) rebuilds F from the K nearest samples
on each side. Two errors compete: the Gaussian smears the sinc's spectrum, which
lets in e^(−(α − β)²/2ε²) from the aliased copies, and stopping the sum at
distance L = Kδ loses e^(−ε²L²/2). Choosing ε² = (α − β)/L makes both
e^(−(α − β)L/2) = e^(−πK/4), so K = 36 gives 1e-12, and every Z(t) costs 73
multiply-adds whatever t is.

Precision turned out to matter as much as speed. At t = 10¹², t·log n is about
10¹³ radians, and in doubles that has an absolute error near 10⁻³. That is why the
direct sum is off by 3.5e-3 up there (left panel). The window only needs
t₀ log n mod 2π and θ(t₀) once, so those come from mpmath at about 36 digits, and
everything else works with the offset u = t − t₀:

```
θ(t₀ + u) − θ(t₀) = (u/2)·log(t₀/2π) + (t/2)·log1p(u/t₀) − u/2 + (Stirling tail difference)
```

All of those terms are moderate in size. Zeros and Gram points come back as
offsets too, because a double near 2.7·10¹¹ only resolves 6e-5. N goes up by one
each time t passes 2πk², so the grid uses the largest N in the window and the
extra term is subtracted directly for points below the jump.

On this machine, once the window is built, each Z costs 2.6 μs at any height. The
direct sum costs 7.4 μs at t = 10⁶, 795 μs at 10¹⁰ and 7.7 ms at 10¹². Building the
window takes 0.07 s at 10¹⁰ and 0.6 s at 10¹², half of it for the phases.
Against mpmath's `siegelz`, the window's error stays between 8e-14 and 3e-13 from
t = 10⁴ to 10¹², while the direct sum's grows from 1e-11 to 3.5e-3.

The check that convinced me was Odlyzko's published table of zeros number
10¹² + 1 to 10¹² + 10⁴. `zeros_fast(10**12 - 2, 10**12 + 10**4 + 2)` finds all of
them in 1.5 s with the same numbering, and the largest difference from his values
is 2.8e-9 (RMS 7e-10; his file promises 1e-8).

Up there Gram blocks start breaking Rosser's rule. The block
[g_(10¹²+13452), g_(10¹²+13454)) has no zeros at all: Z reaches 98 inside it, and
its two zeros sit in the previous block, which is a single Gram interval holding
three. The block finder now deals with that. When a block still comes up short
after sampling it 1024 times more finely, it is merged with the block before it,
then with the blocks after it, until the union has as many sign changes as Gram
intervals. In 100,000 Gram intervals from n = 10¹² that happened 4 times; from
n = 10⁹, never. 20.1% of the Gram points near 10¹² are bad, against 17.5% near
10⁹.

The phases t₀ log n mod 2π used to be one mpmath call per n, 400,000 of them at
10¹², and that was most of every window's setup. n^(−it) is completely
multiplicative, so only the primes need mpmath: `log_phases` sieves the smallest
prime factor p of each n and sets φ(n) = φ(p) + φ(n/p) mod 2π, one Ω(n) level at a
time. Done in plain doubles that would add up to Ω(n) roundings, so the phases are
kept as double-double pairs (Knuth's two-sum) and only rounded at the end. The
result is bit-for-bit the same array as before. At t₀ = 10¹² + 500 it takes 0.32 s
instead of 2.22 s (33,776 primes up to 398,942 instead of every n).

## Streaming the main sum: zeros near 10²²

![Differences from Odlyzko's tables near 10²¹ and 10²², cost per window against the number of terms, pair correlation near 10²⁰ and 10²², and spacings near 10²⁰](img/segmented.png)

`ZWindow` holds every coefficient b_n at once. Near zero number 10²⁰ that is 1.56·10⁹
complex numbers, 25 GB before the NUFFT grid, so 10¹⁶ was as high as it went.
`segmented.py` follows what Odlyzko and Schönhage actually did and never forms the
whole sum.

Cut 1 ≤ n ≤ N into blocks [n₀, n₀ + L) with L ≤ n₀/W. With c the block's center and
d = log(n/c), so |d| ≤ L/(2n₀) ≤ 1/(2W):

```
Σ_block b_n e^(−iu log n) = e^(−iu log c) Σ_r (−iu)^r/r! μ_r,    μ_r = Σ_block b_n d^r
```

The series converges like (U/2W)^r/r! for |u| ≤ U, so each block is replaced by R
moments and the grid values come from R nonuniform FFTs over the block centers. With W =
max(8U, N/8192) a window of 10⁴ zeros near 10²⁰ needs R = 7 and 2.0·10⁶ blocks for
1.56·10⁹ terms; near 10²² it is R = 6 and 1.9·10⁷ blocks for 1.48·10¹⁰ terms. Workers
take slices of n, keep at most 16,384 terms at a time and send back only their R grid
arrays.

The hard part is the phase. At t₀ = 1.37·10²¹ and n near 10¹⁰, t₀ log n/2π is about
5·10²¹ turns and the fraction is all that matters, so doubles are useless and one mpmath
call per n (10¹⁰ of them) is far too slow. Inside a block,

```
t₀ log(n₀ + j)/2π = t₀ log n₀/2π + Σ_k (−1)^(k+1) t₀ j^k / (2π k n₀^k)
```

and only the first few coefficients are larger than 2⁻⁸ for j < L: k ≤ 3 at 10²². Those
are computed once per block in ball arithmetic (python-flint), reduced mod 1, and stored
as fixed-point fractions split into 32-bit limbs. Horner's rule in j then runs on uint64
arrays with explicit carries, exactly mod 1, for all L values of j at once; the bits
needed are 3·log₂L + 64, four limbs. The tail k > 3 is small enough for doubles. Against
mpmath at 50 digits the phases are within 3e-16 turns at t₀ = 1.37·10²¹, for blocks from
n₀ = 5 to 1.4·10¹⁰.

`odlyzko.py` reads his tables and recomputes them. Near zero number 10²¹ (4.79·10⁹ terms)
one window of 10,010 zeros takes 76 s on 15 processes; near 10²² (1.48·10¹⁰ terms) it
takes 242 s. Every one of the 10,000 zeros in each table is found with the same number,
and the largest differences are 1.98e-8 and 1.94e-8. 84% of the differences fall in
[0, 1e-8), so his eight decimals look truncated rather than rounded (top left). The rest
is not ours: a second run at 10²¹ with a different center, 3x oversampling and a tolerance
of 1e-14 agrees with the first to 1.8e-10. His files promise 1e-6.

```
python -m zeta_explorer.odlyzko data/zeros5 --workers 15
zeros 10,000,000,000,000,000,000,001 to 10,000,000,000,000,000,010,000
14,771,211,197 terms in 304.3 s
max |ours - table| 1.94e-08, in [0, 1e-8): 84.0%
```

(Wall time varies between runs; the first one took 242 s.)

(zeros4 and zeros5 are the 10²¹ and 10²² files from Odlyzko's
[tables page](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/); put them in `data/`.)

The cost is linear in the number of terms from 10¹⁸ up (top right), and the same blocks
make lower heights cheaper too: 20,000 zeros near 10¹⁶ take 6.3 s in one process against
32.2 s for `zeros_fast`, because the NUFFT runs over 7.6·10⁴ block centers instead of
1.76·10⁷ terms.

Going up exposed a weakness in the Gram block finder. The Gram interval from
g(10²⁰ + 126,977) to the next Gram point holds three zeros 0.057 apart, and the Gram block
that starts two points later has none. The finder used to borrow from one block back only, then fail. It now
tries every union of up to four blocks behind and four ahead, smallest first.

With that, `bogomolny.measure(..., segmented=True)` took 9,999,963 zeros near 10²⁰
in 40 minutes and 1,999,996 near 10²² in 51 minutes on 14 processes. The residuals from
GUE keep following the Bogomolny-Keating corrections that far up (bottom row, and the
10²⁰ and 10²² rows in the tables of the next two sections).

## Hiary's amortized method

![Cost per point of the direct sum, Hiary's BLFI and the NUFFT window](img/blfi.png)

Hiary (Math. Comp. 80, 2011, arXiv:1002.2443) gets to many values in a short
interval without any FFT. His claim: any ⌊T^(1/4)⌋ points in [T, T + T^(1/4)] in an
average of T^(1/4+o(1)) operations each. `BLFIWindow(t_lo, t_hi)` follows the paper.

The main sum F(t) = Σ_(n≤n₂) n^(−1/2) e^(it log n) is cut at M = ⌈T^(1/4)⌉. The
terms below M are summed directly. Above it, dyadic levels [2ˡM, 2ˡ⁺¹M) are each
split into M blocks of length 2ˡ, and what is left of the range takes blocks of the
top length. A block starting at v factors as

```
Σ_(k<K) (v + k)^(−1/2) e^(it log(v + k)) = e^(it log v) · F_v(t),
F_v(t) = Σ_(k<K) (v + k)^(−1/2) e^(it log(1 + k/v))
```

and since K/v ≤ 1/M on every block, every F_v has its spectrum inside [0, 1/M].
That is the whole trick: F_v changes on a scale of M, so it can be stored on a
grid of spacing about M and interpolated. Centered by e^(−it/2M), the spectrum fits
in [−τ, τ] with τ = 1/2M, and the paper's formula with β = 3τ, λ = 2τ, ε = τ is

```
G(t) = (λ/β) Σ_j G(jπ/β) · sinc(λ(t − jπ/β)) · Ĥ(t − jπ/β),
Ĥ(u) = (c/sinh c) · sinh√(c² − ε²u²) / √(c² − ε²u²)
```

Ĥ is the Fourier transform of a Kaiser-Bessel bump of width ε, which is what lets
the smoothed indicator be exactly 1 on the spectrum and 0 past the Nyquist band.
Keeping only |t − jπ/β| < c/ε costs at most 6·sup|G|·e^(−c). Summed over all
blocks, sup|G| adds up to at most 2√n₂, so c = log(24√n₂/tol) keeps Z within tol.

All blocks share the same grid, which matters more than the paper lets on. The
table is one matrix (blocks × grid), and for a batch of points the block sums
become a single matrix product: A · table, where A[i, v] = e^(it_i log v), then
weighted by the kernel and summed. At t = 10¹² with M = 1,000 there are 8,559
blocks instead of 398,942 terms, the grid has 65 samples 2,094 apart, and c = 32.7.

The first version was accurate to 1.4e-12 at 10¹², worse than the NUFFT window,
whatever the tolerance. The culprit was u·log v for an offset u of a few hundred:
the product is around 6,500 radians and a double near 6,500 is only good to 9e-13.
`spin` fixes that without extra transcendentals. log v is split into a head on a
2⁻¹⁶ grid and a tail of at most 2⁻¹⁷, u is rounded to the same grid, and the head
product is then exact in a double (21 + 32 bits). It is reduced mod 2π with a
34-bit 2π and a correction, the way libm does Cody-Waite reduction, and only the
small reduced angle goes to cos and sin. That brought the error at 10¹² to 1.1e-13.

Against mpmath's `siegelz` the default window (tol = 1e-10) is off by 2.5e-13 at
10⁴, 3.3e-13 at 10⁸, 7.3e-13 at 10¹⁰ and 1.1e-13 at 10¹². The tolerance is honest
but loose: asking for 1e-2, 1e-6 and 1e-8 at 10⁸ gives 6e-6, 3e-9 and 9e-12.

The chart uses Hiary's setting. After setup the direct sum costs T^0.49 per point
and BLFI T^0.28, the predicted T^(1/4) times the growing number of dyadic levels.
At 10¹² one value costs 7.6 ms directly and 0.32 ms from BLFI; with setup spread
over the 1,000 points it is 1.06 ms. The NUFFT window is never slower (3 μs per
point, 0.62 ms with setup), which Hiary expected: his own rough extrapolation put BLFI about 485 times behind Gourdon's Odlyzko-Schönhage run
of 2·10⁹ zeros. What BLFI buys is simplicity. There is no FFT and no rational function
evaluation, the precomputation is a direct O(c√T) evaluation, and the cost per
point does not depend on how long the window is.

```python
from zeta_explorer.blfi import BLFIWindow
win = BLFIWindow(1e12, 1e12 + 1000)   # t0 = 1e12 + 500, 8559 blocks, 65 grid samples
win.z([0.0, 250.0])                   # [-0.30336436, -2.95095492], as mpmath
win.zeta(0.0)                         # ζ(1/2 + i·t0) = 0.25632826+0.16225215j
```

---

[All write-ups](README.md) · Next: [Spacings and random matrices](spacings.md)
