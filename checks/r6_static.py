"""Exploratory finite-cluster search for violations of the static sign conjecture."""

import csv
import os
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from .r5_ward import SQUARE
from .r6_moments import network
from .r6_weak import static


def trials():
    rng = np.random.default_rng(10331)
    for i in range(850):
        if i < 600:
            edges = SQUARE
            colors = "0101"
        else:
            edges = [(j, k) for j in range(2) for k in range(2, 5)]
            colors = "00111"
        u = 10 ** rng.uniform(-1.8, 0.9)
        t = 10 ** rng.uniform(-1.6, -0.05)
        w = 10 ** rng.uniform(-0.8, 0.3, len(edges))
        if i % 2:
            w *= rng.choice([-1, 1], len(w))
        yield i, edges, colors, u, t, w


def result(i, edges, colors, u, t, w):
    h = network(edges, u, w)
    d, p = static(h, colors, t, 96)

    def values(mat):
        return [np.linalg.eigvalsh(mat[np.ix_(p == k, p == k)]) for k in (-1, 1)]

    cross, same = values(d)
    # Check the quadrature for large bandwidth / T, marginal signs, and a fixed subset.
    check = i % 31 == 0 or min(cross[0], -same[-1]) < 1e-7 or (u + abs(w).sum()) / t > 200
    if check:
        fine, _ = static(h, colors, t, 160)
        err = abs(fine - d).max()
        d = fine
        cross, same = values(d)
    return dict(
        sample=i,
        graph="square" if len(colors) == 4 else "K23",
        signed_draw=i % 2,
        U=u,
        T=t,
        **{f"hop{j}": v if j < len(w) else "" for j, v in enumerate([*w, 0.0, 0.0][:6])},
        nodes=160 if check else 96,
        quad_diff=err if check else "",
        cross_min=cross[0],
        cross_max=cross[-1],
        same_min=same[0],
        same_max=same[-1],
        mixed_max=abs(d[np.ix_(p == -1, p == 1)]).max(),
    )


if __name__ == "__main__":
    writer = None
    for trial in trials():
        row = result(*trial)
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.16g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
