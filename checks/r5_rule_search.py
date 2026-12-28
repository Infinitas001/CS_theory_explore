"""Optional derivation of the R5 nodes. No spectral or model data are read.

The nonlinear search and LP locate a candidate; the integer certificate in
hubbard.time_rule is the proof, independent of optional solver versions.
"""

import os

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.optimize import least_squares, linprog

from hubbard.time_rule import RULES, U_SCALE, W_SCALE, Rule


def find(p):
    n = np.unique(np.r_[np.arange(1, 51), np.geomspace(50, 20000, 160).round()])
    k = p - 1

    def res(x):
        rates = np.exp(x[:k])
        weights = x[k:]
        block = np.exp(-rates[:, None] * n)
        return (1 / (2 * n + 1) - weights @ block) / (2 * n)

    def jac(x):
        rates = np.exp(x[:k])
        weights = x[k:]
        block = np.exp(-rates[:, None] * n)
        return np.concatenate(((rates * weights)[:, None] * block / 2, -block / (2 * n))).T

    start = np.r_[np.linspace(1, -(p * 0.95), k), np.exp(-np.arange(k) * 0.75) * 0.4]
    for j in (1, 2, 3, 5):
        scale = 2 / np.max(abs(res(start)))
        fit = least_squares(
            lambda x, j=j, scale=scale: (res(x) * scale) ** j,
            start,
            jac=lambda x, j=j, scale=scale: jac(x) * (scale * j * (res(x) * scale) ** (j - 1))[:, None],
            gtol=1e-12,
            xtol=1e-14,
            ftol=1e-14,
            max_nfev=1500,
        )
        start = fit.x
    nodes = np.sort(np.round(np.exp(-np.exp(start[:k]) / 2), 9))
    mat = np.vstack([nodes ** (2 * i) / (2 * i) for i in n])
    rhs = 1 / (2 * n * (2 * n + 1))
    check = -np.ones((len(n), 1))
    result = linprog(
        [0.0] * k + [1.0],
        np.block([[mat, check], [-mat, check]]) * 1.0e6,
        np.r_[rhs, -rhs] * 1.0e6,
        bounds=(0, None),
        method="highs",
    )
    if not result.success:
        raise ArithmeticError(result.message)
    return Rule(
        tuple(round(float(v) * U_SCALE) for v in nodes),
        tuple(round(float(v) * W_SCALE) for v in result.x[:k]),
        RULES[p].error,
    )


if __name__ == "__main__":
    for p in (2, 4, 6, 8):
        candidate = find(p)
        print(p, candidate, "matches archived" if candidate == RULES[p] else "variant", flush=True)
        candidate.certify()
