from __future__ import annotations

import argparse
import re
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from zeta_explorer.segmented import zeros_near

_BASE = re.compile(r"gamma\s*-\s*(\d+)")
_FIRST = re.compile(r"numbered\s+10\^(\d+)\s*\+\s*1\b")
_VALUE = re.compile(r"\s*\d+\.\d+\s*")


@dataclass(frozen=True)
class Table:
    first: int
    base: int
    offsets: np.ndarray


def parse(text: str) -> Table:
    base = _BASE.search(text)
    first = _FIRST.search(text)
    if base is None or first is None:
        raise ValueError("not an Odlyzko zeros table")
    vals = [float(s) for s in text.splitlines() if _VALUE.fullmatch(s)]
    return Table(10 ** int(first.group(1)) + 1, int(base.group(1)), np.array(vals))


def compare(table: Table, **window) -> dict:
    count = len(table.offsets)
    clock = time.perf_counter()
    win, u = zeros_near(table.first - 6, table.first + count + 4, **window)
    seconds = time.perf_counter() - clock
    k = table.first - win.first
    gamma = (win.t0_int - table.base) + u[k:k + count]
    d = gamma - table.offsets
    return {
        "first": table.first,
        "terms": win.n,
        "seconds": seconds,
        "gamma": gamma,
        "diff": d,
        "max": float(np.abs(d).max()),
        "truncated": float(np.mean((d >= 0) & (d < 1e-8))),
    }


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="recompute an Odlyzko zeros table")
    p.add_argument("table", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args(argv)
    r = compare(parse(args.table.read_text()), workers=args.workers)
    print(f"zeros {r['first']:,} to {r['first'] + len(r['diff']) - 1:,}")
    print(f"{r['terms']:,} terms in {r['seconds']:.1f} s")
    print(f"max |ours - table| {r['max']:.2e}, in [0, 1e-8): {r['truncated']:.1%}")


if __name__ == "__main__":
    main()
