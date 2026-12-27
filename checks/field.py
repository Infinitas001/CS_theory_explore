"""Check two R4 examples using explicit pair fields and fermion Matsubara sums.

The solver is independent of hubbard.ed and hubbard.moment. The only inputs from
the main calculation are chemical potentials, verified here from the density.
"""

import csv
import os
from math import pi, sqrt

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.special import logsumexp

from .archive import ROUNDS


def annihilator(length, bit):
    """Orbitals in interleaved order: 0↑, 0↓, 1↑, 1↓, ..."""
    columns = [s for s in range(4**length) if s & (1 << bit)]
    signs = [(-1) ** (s & ((1 << bit) - 1)).bit_count() for s in columns]
    rows = np.array(columns) - (1 << bit)
    return coo_matrix((signs, (rows, columns)), shape=(4**length,) * 2, dtype=float).tocsr()


def system(length, u, mu):
    c = [annihilator(length, k) for k in range(2 * length)]
    n = np.array([(a.T @ a).diagonal() for a in c])
    imbalance = n[::2].sum(axis=0) - n[1::2].sum(axis=0)
    number = n.sum(axis=0)
    kinetic = -sum(a.T @ c[(i + 2) % len(c)] for i, a in enumerate(c))
    local = u * (n[::2] * n[1::2]).sum(axis=0) - mu * number
    grand = kinetic + kinetic.T + diags(local)

    def singlet(i):
        return (c[2 * i + 3] @ c[2 * i] + c[2 * i + 1] @ c[2 * i + 2]) / sqrt(2)

    sources = [(singlet(0) + sign * singlet(length // 2)) / sqrt(2) for sign in (1, -1)]
    return grand, sources, number, imbalance, c[::2]


def blocks(labels):
    return {label: np.flatnonzero(labels == label) for label in np.unique(labels)}


def field_response(grand, source, imbalance, t):
    """T log Z(h) = T log Z(0) + h² C(0) + O(h⁴), at fixed mu."""
    steps = (0.0, 0.006, 0.003, 0.0015)
    eigen = [[] for _ in steps]
    field = source + source.T
    for indices in blocks(imbalance).values():
        k = grand[indices][:, indices].toarray()
        pair = field[indices][:, indices].toarray()
        for group, h in zip(eigen, steps, strict=True):
            group.append(np.linalg.eigvalsh(k - h * pair))
    free = np.array([t * logsumexp(-np.concatenate(g) / t) for g in eigen])
    curved = (free[1:] - free[0]) / np.square(steps[1:])
    coarse, fine = (4 * curved[1:] - curved[:-1]) / 3
    return fine, abs(coarse - fine)


def green(grand, number, imbalance, operators, t, count):
    """Calculate G_{0j}(iw) for each separation, without time quadrature."""
    width = len(operators)
    # At zero field, diagonalize in simultaneous (N, N_up-N_down) blocks.
    stride = 2 * width + 1
    groups = blocks(number * stride + imbalance)
    states = {i: np.linalg.eigh(grand[g][:, g].toarray()) for i, g in groups.items()}
    log_z = logsumexp(np.concatenate([-e / t for e, _ in states.values()]))
    weights = {i: np.exp(-e / t - log_z) for i, (e, _) in states.items()}
    density = sum(p.sum() * number[groups[i][0]] for i, p in weights.items()) / width
    omega = (2 * np.arange(count) + 1) * pi * t
    size = width // 2 + 1
    g = np.zeros((size, count), dtype=complex)
    normalization = np.zeros(size)
    for hi, (e_hi, v_hi) in states.items():
        lo = hi - stride - 1
        if lo not in states:
            continue
        e_lo, v_lo = states[lo]
        energy = (e_hi - e_lo[:, None]).ravel()
        amps = np.array(
            [(v_lo.T @ (op[groups[lo]][:, groups[hi]] @ v_hi)).ravel() for op in operators[:size]]
        )
        spectral = amps * amps[0] * (weights[hi] + weights[lo][:, None]).ravel()
        normalization += spectral.sum(axis=1)
        for start in range(0, energy.size, 4096):
            sl = slice(start, start + 4096)
            g += spectral[:, sl] @ (1 / (1j * omega - energy[sl, None]))
    np.testing.assert_allclose(normalization, np.eye(size)[0], atol=1e-11, rtol=0)
    return density, g


def evaluate(length, u, mu, t, count=256):
    grand, sources, number, imb, ops = system(length, u, mu)
    density, g = green(grand, number, imb, ops, t, count)
    channel = 2 * t * np.sum(abs(g) ** 2, axis=1)
    local, opposite = channel[:2].sum(), channel[-2:].sum()
    bound = 1 / (2 * pi**2 * t * count)
    for sign, source in zip((1, -1), sources, strict=True):
        chi, drift = field_response(grand, source, imb, t)
        yield density, chi, drift, local + sign * opposite, bound


def main():
    with (ROUNDS / "04" / "moments.csv").open(encoding="utf-8", newline="") as f:
        mu = {
            (r["lattice"], float(r["fill"])): float(r["mu"])
            for r in csv.DictReader(f)
            if r["source"] == "bond" and float(r["U"]) == 6 and float(r["T"]) == 0.125
        }
    print("L,sign,n,mu,chi_field,change_Richardson,bubble_256,bubble_tail_bound,delta_truncated")
    for length, shape, fill in ((4, "square", 0.65), (6, "ring", 0.75)):
        chemical = mu[shape, fill]
        for name, values in zip(("plus", "minus"), evaluate(length, 6, chemical, 0.125), strict=True):
            n, chi, drift, bubble, bound = values
            if abs(n - fill) > 1e-10 or drift > 1e-6 or abs(chi - bubble) <= bound + 1e-6:
                raise AssertionError("Density, field extrapolation, or sign margin failed")
            print(
                ",".join(
                    [
                        str(length),
                        name,
                        *(f"{x:.13g}" for x in (n, chemical, chi, drift, bubble, bound, chi - bubble)),
                    ]
                ),
                flush=True,
            )


if __name__ == "__main__":
    main()
