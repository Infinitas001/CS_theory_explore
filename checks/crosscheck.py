"""Repeat R3 with an independent Fock implementation, then test its Eq. (22)."""

import csv
import os
from functools import lru_cache

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.ed import Hubbard

from . import ROOT


@lru_cache(maxsize=1)
def model(lattice, interaction):
    return Hubbard(lattice, interaction)


def read_rows(name):
    with (ROOT / "rounds" / "03" / name).open(encoding="utf-8", newline="") as f:
        return [{key: float(x) for key, x in row.items()} for row in csv.DictReader(f)]


def compare_clusters(rows):
    names = {(2, 2): "square", (6, 1): "ring", (3, 2): "prism"}
    errors, shifts = [], []
    for row in rows:
        name = names[row["nx"], row["ny"]]
        h = model(name, row["U"])
        n, t = row["fill"], row["T"]
        variance, low = h.normal_ratios(n, t, mu=row["mu"])
        observed = [variance.min(), low.max()]
        target = [row["minVarianceRatio"], row["maxLowRatio"]]
        np.testing.assert_allclose(observed, target, atol=1e-9, rtol=1e-10, err_msg=str(row))
        errors.append(np.abs(np.subtract(observed, target)))
        mu = h.chemical_potential(n, t)
        if abs(mu - row["mu"]) > 1e-11:
            if name != "prism" or n != 1:
                raise AssertionError(f"Unexpected chemical potential shift: {row}")
            variance, low = h.normal_ratios(n, t, mu=mu)
            print(
                f"{name} U={h.u} n={n} T={t}  mu: {row['mu']:.13g} -> {mu:.13g}, "
                f"R_max: {target[1]:.13g} -> {low.max():.13g}",
                flush=True,
            )
        shifts.append(abs(mu - row["mu"]))
        if (variance.min() < 1, low.max() > 1) != (target[0] < 1, target[1] > 1):
            raise AssertionError(f"Changed exclusion result: {row}")
    return np.max(errors, axis=0), max(shifts)


def compare_pairs(rows):
    errors = []
    for row in rows:
        h = model("square", row["U"])
        mu, c, b = h.response(row["fill"], row["T"], h.source())
        c, b = c[:3, :3], b[:3, :3]
        delta = c - b
        diff = []
        for label, matrix in zip("CBD", [c, b, delta]):
            target = [row[f"{label}{i}{j}"] for i, j in zip(*np.triu_indices(3))]
            observed = matrix[np.triu_indices(3)]
            np.testing.assert_allclose(
                observed,
                target,
                rtol=0,
                atol=1e-9,
                err_msg=f"{label}, U={h.u}, n={row['fill']}, T={row['T']}",
            )
            diff.append(np.max(np.abs(observed - target)))
        r = delta.sum(1)
        residual = r[1] + 2 * r[2] - 2 * mu * r.sum() / h.u
        np.testing.assert_allclose(residual, 0, atol=1e-9)
        errors.append([*diff, abs(residual)])
    return np.max(errors, axis=0)


def mixed_source(lattice, u, n=0.85, t=0.125, nodes=64):
    h = model(lattice, u)
    mu, c, b = h.response(n, t, h.source(), nodes=nodes)
    delta = c - b
    r = delta[:3, :3].sum(1)
    kinetic = delta[3, :3].sum()
    without = u * (r[1] + 2 * r[2]) - 2 * mu * r.sum()
    residual = without + 2 * kinetic
    np.testing.assert_allclose(residual, 0, atol=1e-9)
    if lattice == "square":
        np.testing.assert_allclose(kinetic, 0, atol=1e-13)
    if u == 0:  # Wick's theorem for c, not term by term for composite a and b.
        np.testing.assert_allclose(r.sum(), 0, atol=1e-10)
    return {
        "lattice": lattice,
        "U": u,
        "fill": n,
        "T": t,
        "nodes": nodes,
        "mu": mu,
        "chi": c[:3, :3].sum(),
        "bubble": b[:3, :3].sum(),
        "delta0": r[0],
        "delta1": r[1],
        "delta2": r[2],
        "kinetic": kinetic,
        "off_diagonal": r.sum() - np.trace(delta[:3, :3]),
        "omitted_residual": without,
        "residual": residual,
    }


def main():
    rows = read_rows("round3_pair_channels.csv")
    print(
        f"{len(rows)} pair rows, max |difference| for C B D, max |Eq.21 residual|",
        compare_pairs(rows),
        flush=True,
    )
    rows = read_rows("round3_clusters.csv")
    errors, shift = compare_clusters(rows)
    print(
        f"{len(rows)} cluster rows at archived mu, max |difference| for V_min R_max",
        errors,
        "max |mu shift| with charge balance",
        shift,
        flush=True,
    )
    samples = [mixed_source("square", u) for u in (0, 1, 4)]
    for u in (0, 4, 8):
        samples.append(mixed_source("ring", u))
    fine = mixed_source("ring", 4, nodes=96)
    coarse = next(x for x in samples if x["lattice"] == "ring" and x["U"] == 4)
    for key in ("bubble", "delta0", "delta1", "delta2", "kinetic", "off_diagonal"):
        np.testing.assert_allclose(fine[key], coarse[key], atol=1e-10, rtol=0)
    if abs(fine["omitted_residual"]) < 0.1:
        raise AssertionError("The control is insensitive to the missing kinetic term")
    for row in [*samples, fine]:
        print(" ".join(f"{k}={v:.12g}" if isinstance(v, float) else f"{k}={v}" for k, v in row.items()))


if __name__ == "__main__":
    main()
