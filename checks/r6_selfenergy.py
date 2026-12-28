"""At half filling compare the static Ward identity with an independent Dyson sum."""

import csv
import os
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.ed import Hubbard
from hubbard.normal import greens

from .r5_ward import full_matrix, one_body


def matsubara(h, state, temp, count):
    mu, energy, prob = state
    e = np.diag(h.fourier @ h.hopping @ h.fourier.conj().T).real
    iw = 1j * np.pi * temp * (2 * np.arange(count) + 1)
    g = np.zeros((count, h.n), dtype=complex)
    for hi, lo, src, dst in h.transitions():
        v = h.single(src, dst).reshape(h.n, -1)
        spectral = abs(h.fourier @ v) ** 2 * (prob[lo][:, None] + prob[hi]).ravel()
        gap = (energy[hi] - energy[lo][:, None]).ravel()
        # Restrict memory, retain all nonzero transitions.
        for start in range(0, len(gap), 4096):
            sl = slice(start, start + 4096)
            g += (1 / (iw[:, None] - gap[sl])) @ spectral[:, sl].T
    sigma = iw[:, None] + mu - e - 1 / g
    centered = sigma.real - h.u / 2
    weight = abs(g) ** 2
    c = 2 * temp / h.n
    z = -h.hopping[0].sum()
    series = c / z * (weight * e * centered).sum(axis=1)
    square = c * np.sum(weight * centered**2)
    np.testing.assert_allclose(centered[:, : h.n // 2], -centered[:, h.n // 2 :], atol=2.0e-9, rtol=0)
    return series, square


def check(h, temp, count):
    state = h.ensemble(1.0, temp)
    g = one_body(h, state[2])[0, 1]
    b = full_matrix(h, temp, *state[1:])[h.n :, h.n :]
    uniform = b.sum() / len(b)
    x, w = np.polynomial.legendre.leggauss(96)
    data = greens(h, state, temp, 0.5 * (x + 1))[0]
    form = -h.hopping / np.linalg.norm(h.hopping)

    def bubble(f):
        y = f @ data
        return w @ np.einsum("tij,tji->t", y, y) / (2 * temp)

    b0 = bubble(np.eye(h.n) / np.sqrt(h.n))
    bs = bubble(form)
    z = -h.hopping[0].sum()
    series, square = matsubara(h, state, temp, count)
    estimate = series.sum()
    sigma_rms = np.sqrt(square / b0)
    floor = np.sqrt(z) * abs(g - bs) / np.sqrt(bs * b0)
    if abs(uniform - g) > 1.0e-10 or sigma_rms < floor - 1.0e-9:
        raise ArithmeticError((g, uniform, sigma_rms, floor))
    return {
        "lattice": h.name,
        "U": h.u,
        "T": temp,
        "positive_modes": count,
        "g": g,
        "chi_s": uniform,
        "B0": b0,
        "B_s": bs,
        "delta_s": uniform - bs,
        "dyson_half": series[: count // 2].sum(),
        "dyson_full": estimate,
        "residual": abs(estimate - (uniform - bs)),
        "slope": (g - bs) / bs,
        "sigma_floor": floor,
        "sigma_rms_cut": sigma_rms,
    }


def scan():
    for u in (0.0, 1.0, 2.0, 4.0, 7.2, 10.0, 16.0):
        h = Hubbard("square", u)
        for temp in (0.125, 0.25, 0.5, 1.0):
            yield check(h, temp, 1024)
    yield check(Hubbard("ring", 7.2), 0.25, 256)


if __name__ == "__main__":
    writer = None
    for row in scan():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.13g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
