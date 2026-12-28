"""Independent dense real-space and full-complex FFT checks of the R7 coefficient."""

import csv
import os
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.integrate import quad_vec

from hubbard.dqmc import Square
from hubbard.weak_square import response

from .r6_weak import coefficients


def realspace(size, beta):
    graph = Square(size)
    s, d = graph.forms
    m = np.eye(graph.n).reshape(size, size, -1)

    def translate(axis):
        return (np.roll(m, 3, axis=axis) + np.roll(m, -3, axis=axis)).reshape(graph.n, graph.n)

    d3 = (translate(1) - translate(0)) / (2 * size)
    forms = np.array([s, d, d3])
    linear, _, gram = coefficients(-graph.adj, forms, np.full(3, -1), 1 / beta, 112)
    if abs(linear).max() > 1e-20:
        raise ArithmeticError("onsite projection in the odd sublattice sector")
    return gram


def direct(size, beta):
    """No cosine/parity restriction or time-reflection fold."""
    k = np.arange(size) * (2 * np.pi / size)
    a, b = np.cos(k), np.cos(3 * k)
    f = np.array([a[:, None] + a, a[:, None] - a, b[:, None] - b])
    e = -2 * f[0]
    zero = abs(e) < 1e-12
    e[zero] = 0.0

    def integrand(t):
        g1 = np.exp(-t * e - np.logaddexp(-beta * e, 0.0))
        g2 = np.exp(t * e - np.logaddexp(beta * e, 0.0))
        r = np.full_like(e, (beta - 2 * t) / 4)
        np.divide(g1 - g2, 2 * e, out=r, where=~zero)
        a = np.fft.ifft2(g1) * np.fft.ifft2(f * r)
        a = a.reshape(3, -1)
        return (a @ a.conj().T).real

    val, err = quad_vec(integrand, 0, beta, epsabs=1e-12, epsrel=1e-12)
    return val, err


def compare(size, beta):
    r = response(size, beta, 48)
    q = np.diag([r["Q_s"], r["Q_d"], r["Q_3"]])
    q[2, 1] = q[1, 2] = r["Q_d3"]
    a, e = direct(size, beta)
    b = realspace(size, beta)
    return {
        "L": size,
        "beta": beta,
        "Q_s": q[0, 0],
        "Q_d": q[1, 1],
        "Q_3": q[2, 2],
        "Q_d3": q[1, 2],
        "direct_error": abs(a - q).max(),
        "integration_error": e,
        "dense_error": abs(b - q).max(),
    }


if __name__ == "__main__":
    writer = None
    for length in (4, 6, 8, 10):
        for beta in (1, 4, 12, 32):
            row = compare(length, beta)
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(
                {k: f"{v:.14g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
            )
            if max(row["dense_error"], row["direct_error"]) >= 1e-9:
                raise ArithmeticError(row)
