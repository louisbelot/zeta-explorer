from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from zeta_explorer import bogomolny as bk
from zeta_explorer.multieval import zeros_fast
from zeta_explorer.riemann_siegel import rs_coefficients
from zeta_explorer.spacing import (
    first_zeros,
    gue_spacing,
    gue_spacing_cdf,
    ks_distance,
    montgomery,
    pair_correlation,
    wigner_surmise,
)

RS_TOL = 1e-18


def rs_data(tol: float = RS_TOL) -> list[list[float]]:
    out = []
    for c in rs_coefficients():
        ascending = c[::-1]
        size = np.abs(ascending) * 0.5 ** np.arange(len(ascending))
        keep = np.flatnonzero(size > tol)
        out.append(ascending[: keep[-1] + 1].tolist() if len(keep) else [0.0])
    return out


def zeros_data(n: int) -> dict:
    gamma = first_zeros(n)
    return {"count": n, "gamma": [round(float(g), 10) for g in gamma]}


def spacing_data(
    n0: int, count: int, pair_count: int, bins: int = 50, s_max: float = 3.5
) -> dict:
    win, u = zeros_fast(n0, n0 + count)
    x = win.unfold(u)
    gaps = np.diff(x)
    hist, edges = np.histogram(gaps, bins=bins, range=(0, s_max), density=True)
    s = np.linspace(0, s_max, 141)
    r_mid, r = pair_correlation(x, u_max=3.0, bins=bins)
    uu = np.linspace(0, 3.0, 121)
    m = bk.measure(n0, pair_count, chunk=-(-pair_count // 20), bins=bins, ells=(1,))
    t = float(m["t"].mean())
    mont = montgomery(uu)
    pred = bk.r2(uu, t)
    N, beta = bk.n_eff(t), bk.rz_beta(t)
    mids = (m["gap_edges"][1:] + m["gap_edges"][:-1]) / 2
    keep = mids < 3
    sg = np.linspace(0, 3, 121)
    gap_res = m["gap_density"] - bk.bin_average(m["gap_edges"], gue_spacing)
    return {
        "n0": n0,
        "count": len(u),
        "t0": win.t0,
        "ks": ks_distance(gaps, gue_spacing_cdf),
        "spacing": {
            "edges": edges.round(6).tolist(),
            "density": hist.round(6).tolist(),
            "s": s.round(6).tolist(),
            "gue": gue_spacing(s).round(6).tolist(),
            "wigner": wigner_surmise(s).round(6).tolist(),
            "poisson": np.exp(-s).round(6).tolist(),
        },
        "pair": {
            "u": r_mid.round(6).tolist(),
            "r": r.round(6).tolist(),
            "uu": uu.round(6).tolist(),
            "montgomery": mont.round(6).tolist(),
            "bk": pred.round(6).tolist(),
        },
        "residual": {
            "count": m["zeros"],
            "u": ((m["edges"][1:] + m["edges"][:-1]) / 2).round(6).tolist(),
            "r": (m["density"] - bk.bin_average(m["edges"], montgomery)).round(6).tolist(),
            "err": m["err"].round(6).tolist(),
            "uu": uu.round(6).tolist(),
            "bk": (pred - mont).round(6).tolist(),
        },
        "gaps": {
            "n_eff": round(N, 4),
            "beta": round(beta, 4),
            "s": mids[keep].round(6).tolist(),
            "r": gap_res[keep].round(6).tolist(),
            "err": m["gap_err"][keep].round(6).tolist(),
            "sg": sg.round(6).tolist(),
            "cue": (bk.spacing_correction(sg) / N**2).round(6).tolist(),
            "kernel": (bk.spacing_correction(sg, beta) / N**2).round(6).tolist(),
        },
    }


def build(
    out: Path,
    n_zeros: int = 10_000,
    spacing_n0: int = 10**12,
    spacing_count: int = 40_000,
    pair_count: int = 2_000_000,
) -> list[str]:
    out.mkdir(parents=True, exist_ok=True)
    files = {
        "rs.json": rs_data(),
        "zeros.json": zeros_data(n_zeros),
        "spacing.json": spacing_data(spacing_n0, spacing_count, pair_count),
    }
    for name, data in files.items():
        (out / name).write_text(json.dumps(data, separators=(",", ":")))
    return sorted(files)


def main() -> None:
    p = argparse.ArgumentParser(description="write the data files for the web page")
    p.add_argument("out", type=Path, nargs="?", default=Path("web/data"))
    p.add_argument("--zeros", type=int, default=10_000)
    p.add_argument("--spacing-n0", type=int, default=10**12)
    p.add_argument("--spacing-count", type=int, default=40_000)
    p.add_argument("--pair-count", type=int, default=2_000_000)
    args = p.parse_args()
    for name in build(args.out, args.zeros, args.spacing_n0, args.spacing_count, args.pair_count):
        print(args.out / name)


if __name__ == "__main__":
    main()
