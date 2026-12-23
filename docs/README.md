# zeta-explorer: write-ups

Each page has the formulas, how they were checked and what the numbers say.
Figures are in [`img/`](img).

## Computing zeta

- [Zeta and Z from scratch](zeta.md): Theta, the Riemann-Siegel formula, zeta anywhere in the plane, zeros and Gram points.
- [Proving the zero count](counting-zeros.md): Turing's method, then the same in ball arithmetic, and Platt's zeros near the 10¹¹th.
- [Many values at once](fast-zeta.md): Odlyzko and Schönhage's method up to zero number 10²², and Hiary's without an FFT.

## The zeros of zeta

- [Spacings and random matrices](spacings.md): GUE statistics, and the corrections that come from the primes.
- [Large values and moments](values.md): The distribution of log|ζ|, its moments, and the maximum in a short interval.
- [Lehmer pairs, Li and Jensen](positivity.md): Near misses, and two criteria equivalent to RH checked as far as they go.
- [The de Bruijn-Newman constant](de-bruijn-newman.md): Zeros under the heat flow, and Polymath's proof that Λ ≤ 0.22 recomputed.

## Primes

- [Primes from zeros](explicit-formula.md): π(x) rebuilt from the first 1,000 zeros.
- [Prime races](prime-races.md): Chebyshev's bias and the densities of who leads.
- [Two conjectures that fail](mertens.md): Mertens' bound disproved with a lattice, and where π(x) first beats li(x).

## L-functions

- [Dirichlet L-functions](dirichlet.md): Characters, large conductors, certified zeros, and a function that breaks RH.
- [Quadratic fields](quadratic-fields.md): Class numbers from Dedekind zeta functions, and no Siegel zeros below 10⁶.
- [Low-lying zeros](low-lying.md): The symplectic prediction, the ratios conjecture's corrections, and the lowest zero.
- [Modular forms](modular-forms.md): Ramanujan's Δ, Sato-Tate, symmetric powers and symmetric squares.
- [Murmurations](murmurations.md): Averages of Hecke eigenvalues that oscillate, by weight and by level.

## Elliptic curves

- [Curves and their twists](elliptic-curves.md): Point counts to L-functions, and the lowest zeros of twists of rank 0, 1 and 2.
- [Zero densities of the twists](twist-densities.md): The ratios conjecture for twists, two-level densities, and certified zeros.
- [Sha and the first zero](sha.md): |Sha| from BSD for thousands of twists, and what decides where the first zero sits.

## Function fields

- [Curves over F_q(t)](function-fields.md): Exact L-polynomials, BSD, Selmer groups, and generators up to rank 3.
- [Moments over F_q(t)](function-field-moments.md): First and second moments, exactly, against the conjectures.
- [Cubic, quartic and sextic twists](higher-twists.md): Cubic residue symbols, and the CM curves split into Hecke L-functions.

## Reference

- [Usage](usage.md): Installing, and an example for each part of the API.
- [In the browser](browser.md): How the web page works and how it is tested against Python.
