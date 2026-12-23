# zeta-explorer

[![tests](https://github.com/louisbelot/zeta-explorer/actions/workflows/tests.yml/badge.svg)](https://github.com/louisbelot/zeta-explorer/actions/workflows/tests.yml)

The Riemann zeta function and its relatives, computed from the formulas and
checked against the literature. The Riemann Hypothesis says every non-trivial zero
of ζ(s) sits on the line Re(s) = 1/2. This repo finds those zeros, proves none were
missed up to a height, and compares them with what random matrices and the primes
predict.

**[Explore it in your browser](https://louisbelot.github.io/zeta-explorer/)**: pan
around the phase portrait, or build the primes one zero at a time.

![Phase portrait of zeta over the critical strip](docs/img/domain.png)

ζ(σ + it) for −5 ≤ σ ≤ 6 and 0 ≤ t ≤ 60. The colour is the argument of ζ, so every
zero is a point where all the colours meet.

## Some results

- **All 138,069 zeros up to height 100,000** are on the critical line, with the
  count proved complete by Turing's method. Up to 30,000 the proof has no
  floating-point step in it. [Proving the zero count](docs/counting-zeros.md)
- **Zeros near number 10²²** match Odlyzko's published table to 2·10⁻⁸, in about four
  minutes on a desktop. [Many values at once](docs/fast-zeta.md)
- **Mertens' conjecture is false**, rederived here from 4,521 zeros at 2048 bits and a
  lattice reduction. [Two conjectures that fail](docs/mertens.md)
- **Λ ≤ 0.22** for the de Bruijn-Newman constant, following Polymath 15 and
  recomputing each step. [The de Bruijn-Newman constant](docs/de-bruijn-newman.md)
- **|Sha| is a perfect square** in all 7,560 rank 0 quadratic twists of the elliptic
  curve 11a3 up to |d| = 30,000, computed from Birch and Swinnerton-Dyer with nothing
  in the code that knows about squares. [Sha and the first zero](docs/sha.md)

## Quick start

```bash
pip install "zeta-explorer[plot] @ git+https://github.com/louisbelot/zeta-explorer"
```

```python
from zeta_explorer.zeros import find_zeros
from zeta_explorer.zeta import zeta
from zeta_explorer.turing import verify_zeros
from zeta_explorer.plot import plot_domain

find_zeros(10, 30)   # [14.134725141734695, 21.022039638771552, 25.01085758014569]
zeta(2 + 3j)         # (0.7980219851462759-0.1137443080529385j)
verify_zeros(10_000)
# Verification(n=10143, g_n=10000.881777216977, zeros=10144, blocks_after=2)
plot_domain().savefig("domain.png")
```

More examples are in [Usage](docs/usage.md).

## Write-ups

| Topic | Pages |
|---|---|
| Computing zeta | [Zeta and Z from scratch](docs/zeta.md) · [Proving the zero count](docs/counting-zeros.md) · [Many values at once](docs/fast-zeta.md) |
| The zeros of zeta | [Spacings and random matrices](docs/spacings.md) · [Large values and moments](docs/values.md) · [Lehmer pairs, Li and Jensen](docs/positivity.md) · [The de Bruijn-Newman constant](docs/de-bruijn-newman.md) |
| Primes | [Primes from zeros](docs/explicit-formula.md) · [Prime races](docs/prime-races.md) · [Two conjectures that fail](docs/mertens.md) |
| L-functions | [Dirichlet L-functions](docs/dirichlet.md) · [Quadratic fields](docs/quadratic-fields.md) · [Low-lying zeros](docs/low-lying.md) · [Modular forms](docs/modular-forms.md) · [Murmurations](docs/murmurations.md) |
| Elliptic curves | [Curves and their twists](docs/elliptic-curves.md) · [Zero densities of the twists](docs/twist-densities.md) · [Sha and the first zero](docs/sha.md) |
| Function fields | [Curves over F_q(t)](docs/function-fields.md) · [Moments over F_q(t)](docs/function-field-moments.md) · [Cubic, quartic and sextic twists](docs/higher-twists.md) |
| Reference | [Usage](docs/usage.md) · [In the browser](docs/browser.md) |

The [index](docs/README.md) has a line on each page, and [DEVLOG.md](DEVLOG.md)
is the history.

## Layout

| Folder | Contents |
|---|---|
| `src/zeta_explorer` | the Python package, one module per topic |
| `tests` | checks against mpmath, LMFDB and published tables |
| `web` | the browser page, plain JavaScript with no build step |

```bash
pip install -e ".[dev]"
pytest
ruff check .
cd web && npm test
```

## License

MIT
