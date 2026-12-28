"""Discrete-time Ward identities: individual HS configurations and full Fock trace."""

import csv
import os
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.dqmc import DQMC, Square
from hubbard.qmc_analysis import finite_ward

from .r6_dqmc import fock


def random_field(length, u, t, m, seed):
    sim = DQMC(length, u, t, m, 4, seed)
    graph = sim.graph
    x, y = sim.displaced()
    down = graph.eps[:, None] * y.transpose(0, 2, 1) * graph.eps
    _, legs = graph.channels(x, y)
    e, v = np.linalg.eigh(-graph.adj)
    z = graph.adj[0].sum()
    f = -graph.adj / np.sqrt(graph.n * z)
    h = (v * (np.sinh(sim.dt * e) / sim.dt)) @ v.T / np.sqrt(graph.n * z)

    def chi(a, b):
        return sim.dt * np.einsum("tij,tij->", a @ x @ b, down)

    g, leading, lower, hf, hh = finite_ward(graph, sim.dt, legs[0])
    return {
        "size": length,
        "U": u,
        "T": t,
        "slices": m,
        "seed": seed,
        "hf": chi(h, f),
        "pred_hf": hf,
        "hf_error": abs(chi(h, f) - hf),
        "hh": chi(h, h),
        "pred_hh": hh,
        "hh_error": abs(chi(h, h) - hh),
        "ff": chi(f, f),
        "kinetic": g,
        "ff_minus_g": chi(f, f) - g,
        "ff_minus_O2": chi(f, f) - leading,
        "stationary_remainder": chi(f, f) - lower,
        "fh_minus_hf": chi(f, h) - chi(h, f),
    }


def scalar_fock(slices):
    obs, legs = fock(7.2, 0.25, slices)
    dt = 4.0 / slices
    g, leading, lower, _, _ = finite_ward(Square(2), dt, legs[0])
    ratio = 2 * dt / np.tanh(2 * dt)
    return obs[5], g * ratio, obs[5] - leading, obs[5] - lower


def scan():
    for m in (20, 32, 40, 64, 80):
        measured, exact, _, slack = scalar_fock(m)
        if abs(measured - exact) > 1e-10 or slack <= 0:
            raise ArithmeticError("full Fock transfer failed")
    for l in (2, 4, 6, 8):
        for m in (40, 64, 80):
            for seed in range(5):
                r = random_field(l, 7.2, 0.25, m, 9250 + seed)
                if max(r["hf_error"], r["hh_error"]) > 1e-8:
                    raise ArithmeticError(r)
                yield r


if __name__ == "__main__":
    writer = None
    for row in scan():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.13g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
