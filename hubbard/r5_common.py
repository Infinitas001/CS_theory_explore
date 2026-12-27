"""Frozen geometry, sources, and table conventions for round 05."""

import csv
from pathlib import Path

import numpy as np

from .moment import bond

ROOT = Path(__file__).resolve().parents[1]
R5 = ROOT / "rounds" / "05"


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def design():
    for r in read(R5 / "design.csv"):
        yield r["case"], r["lattice"], float(r["U"]), float(r["T"]), float(r["fill"])


def sources(h):
    if h.name == "square":
        forms = {"d": h.source(), "s_ext": abs(h.source())}
    elif h.name == "ring":
        forms = {"cos": h.source()}
    else:
        raise ValueError(h.name)
    k = h.n // 2
    a, b = bond(h), bond(h, k, k + 1)
    forms.update(bond=a, plus=(a + b) / np.sqrt(2.0), minus=(a - b) / np.sqrt(2.0))
    return forms


def write(path, rows):
    def fmt(x):
        return f"{x:.15g}" if isinstance(x, (float, np.floating)) else x

    with path.open("x", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: fmt(x) for k, x in r.items()})
