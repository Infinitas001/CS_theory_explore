"""R4 control: flip the relative sign of two bonds with no shared site."""

import argparse
import csv
import os
import sys
from itertools import groupby

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.ed import Hubbard
from hubbard.moment import bond, measure

from .archive import ROUNDS


def compare(model, t, n, nodes=96):
    """Direct calculation of (B_01 ± B_opposite)/sqrt(2) on a 4- or 6-cycle."""
    if model.name not in ("square", "ring"):
        raise ValueError("Requires an even cycle")
    k = model.n // 2
    first, other = bond(model), bond(model, k, k + 1)
    state = model.ensemble(n, t)
    grid = model.green_grid(*state[1:], t, nodes)
    result = {"lattice": model.name, "U": model.u, "T": t, "fill": n}
    records = []
    for name, sign in (("plus", 1), ("minus", -1)):
        f = (first + sign * other) / np.sqrt(2)
        row = measure(model, f, t, state, grid, last_index=0)[0]
        for key in ("m1_normal", "m1_C", "m1_B", "chi", "bubble", "delta"):
            result[f"{key}_{name}"] = row[key]
        records.append(row)
    same = ["spin", "charge_quarter", "m0", "m1_normal"]
    if model.name == "ring":
        same.extend(["m1_C", "m1_B"])
    plus, minus = records
    np.testing.assert_allclose([plus[k] for k in same], [minus[k] for k in same], atol=2e-11, rtol=0)
    result["cross_delta"] = (plus["delta"] - minus["delta"]) / 2
    a, b = plus["delta"], minus["delta"]
    result["opposite"] = int(a * b < 0 and min(abs(a), abs(b)) > 1.0e-9)
    return result


def scan(nodes=96):
    with (ROUNDS / "04" / "moments.csv").open(encoding="utf-8", newline="") as src:
        # Use only the grid identifiers, never the stored response columns.
        points = [
            (r["lattice"], float(r["U"]), float(r["T"]), float(r["fill"]))
            for r in csv.DictReader(src)
            if r["source"] == "bond" and r["lattice"] in ("square", "ring")
        ]
    for (shape, u), group in groupby(points, key=lambda p: p[:2]):
        model = Hubbard(shape, u)
        for _, _, t, n in group:
            yield compare(model, t, n, nodes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, default=96, choices=(96, 128))
    args = parser.parse_args()
    writer = None
    for row in scan(args.nodes):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.13g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )


if __name__ == "__main__":
    main()
