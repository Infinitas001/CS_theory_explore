"""Compute conditional bond first-moment intervals from Mazurenko Fig. 4b."""

import csv
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "experiments" / "mazurenko_fig4b.csv"


def rows():
    # Coordinates in PDF points from top left, arXiv:1612.08436v1 page 5.
    x0, x25 = 196.50467, 283.08902  # lower axis, hole doping
    x90, x75 = 209.71112, 273.09088  # upper axis, single occupancy
    y0, y30 = 157.90607, 86.38371  # sign-corrected nearest-neighbor spin
    with DATA.open(encoding="utf-8", newline="") as f:
        lines = csv.reader(f)
        next(lines)
        for values in lines:
            left, right, top, bottom = map(float, values)
            x, y = (left + right) / 2, (top + bottom) / 2
            doping = round(0.25 * (x - x0) / (x25 - x0), 7) + 0.0
            singles = 0.90 - 0.15 * (x - x90) / (x75 - x90)
            c = 0.30 * (y0 - y) / (y0 - y30)
            ds = 0.15 * (right - left) / (2 * (x75 - x90))
            dc = 0.30 * (bottom - top) / (2 * (y0 - y30))
            # Conservative envelope |Cov(n_i,n_j)| <= 1 - singles.
            low = (3 * c - (1 - singles)) / 2
            high = (3 * c + (1 - singles)) / 2
            cost = (3 * dc + ds) / 2
            yield {
                "hole_doping": doping,
                "singles": singles,
                "minus_C1": c,
                "bar_singles": ds,
                "bar_C1": dc,
                "low": low,
                "high": high,
                "low_1bar": low - cost,
                "high_1bar": high + cost,
                "low_2bar": low - 2 * cost,
                "high_2bar": high + 2 * cost,
            }


def observables(model):
    """Fixed half filling on a bipartite cluster. Each observable is diagonal."""
    diagonal = {}
    for k, sector in model.sectors.items():
        a = np.asarray(sector.states)
        up = np.array([(a >> i) & 1 for i in (0, 1)])
        down = np.array([(a >> (i + model.n)) & 1 for i in (0, 1)])
        m, density = up - down, up + down
        op = np.array([-m[0] * m[1], m[0] ** 2, (density[0] - 1) * (density[1] - 1)])
        diagonal[k] = op @ (sector.vectors**2)

    def thermal(t):
        _, _, probabilities = model.ensemble(1.0, t)
        c, s, cov = sum(diagonal[k] @ p for k, p in probabilities.items())
        return np.array([c, s, cov, (3 * c - cov) / 2])

    return thermal


if __name__ == "__main__":
    import sys

    data = list(rows())
    writer = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator="\n")
    writer.writeheader()
    for row in data:
        writer.writerow({k: f"{v:.7f}" for k, v in row.items()})
