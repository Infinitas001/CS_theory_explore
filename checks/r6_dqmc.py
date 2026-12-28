"""Exact four-site tests of the imaginary-time and auxiliary-field conventions."""

import itertools
import math
import os

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import expm

from hubbard.dqmc import DQMC, OBS


def fock(u, temp, slices, continuous=False):
    """Whole 256-state Fock matrices. Compute static and dynamic observables.

    Sites are row-major 0,1,2,3. This route neither decouples the interaction
    nor uses Green matrix updates or the ED Hamiltonian generator.
    """
    dim = 256
    n = np.arange(dim)
    c = np.zeros((8, dim, dim))
    for i in range(8):
        active = n[n & (1 << i) != 0]
        phase = 1 - 2 * (np.bitwise_count(active % (1 << i)) % 2).astype(float)
        c[i, active ^ (1 << i), active] = phase
    up, down = c[:4], c[4:]
    count = np.array([((n >> i) & 1) for i in range(8)])
    spin, density = count[:4] - count[4:], count[:4] + count[4:]
    v = u * np.sum((density - 1) ** 2, axis=0) / 2  # constant per site dropped
    h = np.zeros((dim, dim))
    pair = np.zeros((2, dim, dim))
    for i, j in ((0, 1), (2, 3), (0, 2), (1, 3)):
        for f in (up, down):
            h -= f[i].T @ f[j] + f[j].T @ f[i]
        bond = (down[j] @ up[i] + down[i] @ up[j]) / math.sqrt(8)
        pair[0] += bond
        pair[1] += bond * (1 if j == i + 1 else -1)
    dt = 1 / (slices * temp)
    if continuous:
        e, vecs = np.linalg.eigh(h + np.diag(v))
        ev = np.exp(-dt * (e - e.min()))
    else:
        k = expm(-dt * h / 2)
        ev, vecs = np.linalg.eigh((k * np.exp(-dt * v)) @ k)
        if ev.min() <= 0:
            raise ArithmeticError("test time step too large")
    z = np.sum(ev**slices)
    # These two sites are a nearest-neighbor pair in D4.
    p = (vecs**2) @ (ev**slices / z)
    cz = -p @ (spin[0] * spin[1])
    static = [
        p @ spin[0] ** 2,
        cz,
        cz,
        p @ ((density[0] - 1) * (density[1] - 1)),
        -np.sum(vecs * (h @ vecs) * (ev**slices / z)) / 16,
    ]
    mat = vecs.T @ np.concatenate([up, pair]) @ vecs
    tau = np.arange(slices)
    w1 = ev[None, :] ** (slices - tau[:, None])
    w2 = ev[None, :] ** tau[:, None] / z
    calc = lambda t: np.sum((w1 @ t) * w2, axis=1)
    corr = np.array([calc(m**2) for m in mat[-2:]])
    greens = np.array([calc(mat[0] * mat[i]) for i in (0, 1, 3)]).T
    chi = corr.sum(axis=1) * dt
    if continuous:
        gap = abs(e[:, None] - e)
        kernel = np.full_like(gap, 1 / temp)
        np.divide(-np.expm1(-gap / temp), gap, out=kernel, where=gap > 0)
        kernel *= np.maximum(ev[:, None], ev) ** slices / z
        chi = np.sum(mat[-2:] ** 2 * kernel, axis=(1, 2))
    return np.r_[static, chi, corr[:, slices // 2], corr[:, 0]], greens


def fields(u=2.2, temp=1.25):
    """Sum all 256 HS configurations, including the PH prefactor."""
    model = DQMC(2, u, temp, 2, 1, 432)
    result = np.zeros(len(OBS))
    gs = np.zeros((2, 3))
    z = 0.0
    for signs in itertools.product([-1.0, 1.0], repeat=8):
        model.signs[:] = np.reshape(signs, (2, 4))
        a, b = model.chunks()
        w = math.exp(-model.lam * sum(signs)) * np.linalg.det(np.eye(4) + b @ a) ** 2
        stat, legs = model.measure(rotate=False)
        z += w
        result += w * stat
        gs += w * legs
    return result / z, gs / z


if __name__ == "__main__":
    for got, expected in zip(fields(), fock(2.2, 1.25, 2), strict=True):
        print(f"full trace vs 256 fields: {abs(got - expected).max():.4g}")
        np.testing.assert_allclose(got, expected, atol=2e-13, rtol=0)
    print(",".join(("L", "slices", *OBS)))
    for slices in (20, 32, 40, 48, 64, 80, 0):
        values, _ = fock(7.2, 0.25, slices or 64, continuous=not slices)
        print(f"2,{slices}," + ",".join(f"{x:.12g}" for x in values))
