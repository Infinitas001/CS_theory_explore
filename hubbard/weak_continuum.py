"""Continuous seven-variable check of the d-wave U^2 coefficient.

All kernels at finite temperature, logarithmic sampling in |cos x|,|cos y|.
No momentum mesh, no asymptotic replacement in the sampling weights.
See rounds/07/continuum.md for the probability densities and normalization.
"""

import argparse
import os
import tempfile
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.stats import qmc

from .r5_common import ROOT, write

CASES = tuple(np.log([4.0, 16.0, 64.0, 256.0])) + (10.0, 20.0, 40.0, 80.0, 160.0, 320.0, 512.0)


def tail_sample(level, r, z):
    """Importance density flat between r and level, exponential on either side."""
    left = -np.expm1(-r)
    norm = left + level - r + 1
    u = norm * z
    v = u - left
    s = r + v
    inv = norm.copy()
    below = v < 0
    a = u[below] + np.exp(-r[below])
    s[below] = r[below] + np.log(a)
    inv[below] /= a
    above = v > level - r
    a = norm[above] - u[above]
    s[above] = level - np.log(a)
    inv[above] /= a
    return s, inv


def thermal(w, tau, beta):
    return np.exp(-tau * w) * (-np.expm1(-(beta - 2 * tau) * w)) / (1 + np.exp(-beta * w))


def integrand(logbeta, points):
    """Return importance-weighted integrand and the folded time coordinate."""
    if not 0 <= logbeta <= 540:
        raise ValueError("log beta outside the tested numerical range")
    beta = np.exp(logbeta)
    level = logbeta + np.log(4.0)
    rmax = np.log1p(2 * beta)
    r = rmax * points[:, 0]
    tau = 0.25 * np.expm1(r)
    mass = -np.expm1(-np.exp(r))
    x = -np.log1p(-mass * points[:, 1])
    s = r - np.log(x)
    a = s * np.sin(np.pi * points[:, 2] / 2) ** 2
    b = s * np.cos(np.pi * points[:, 2] / 2) ** 2
    # (pi sqrt(ab)) / sqrt((1-exp(-2a))(1-exp(-2b))).
    jac = np.pi * np.sqrt(a / (-np.expm1(-2 * a)) * b / (-np.expm1(-2 * b)))
    weight = mass * np.exp(x) * thermal(4 * np.exp(-s), tau, beta) * jac
    pa, pb = np.arcsin(np.exp(-a)), np.arcsin(np.exp(-b))

    def transfer(j):
        sq, inv = tail_sample(level, r, points[:, j])
        aq = sq * points[:, j + 1]
        bq = sq * (1 - points[:, j + 1])
        factor = inv * sq * thermal(4 * np.exp(-sq), tau, beta)
        return np.arcsin(np.exp(-aq)), np.arcsin(np.exp(-bq)), factor

    a1, b1, w1 = transfer(3)
    a2, b2, w2 = transfer(5)

    # Sum analytically over signs of cos x,cos y of both transfers.
    def shifted(p, u, v):
        return [np.sin(p + j * u + k * v) for j in (-1, 1) for k in (-1, 1)]

    px, py = shifted(pa, a1, a2), shifted(pb, b1, b2)
    total = 0.0
    for u in px:
        for v in py:
            w = 4 * u * v
            total += np.sign(w) * thermal(abs(w), tau, beta)
    value = rmax * weight * w1 * w2 * total / (32 * np.pi**6)
    return value, r / level


def trial(logbeta, seed, power):
    # Scramble with 52 bits. Keep points strictly interior at square-root endpoints.
    net = qmc.Sobol(7, scramble=True, bits=52, seed=seed)
    n = 2**power
    result = []
    raw = np.zeros(3)
    for i, x in enumerate(np.array_split(net.random_base2(power) + 2.0**-53, 8), 1):
        val, t = integrand(logbeta, x)
        if not np.isfinite(val).all():
            raise ArithmeticError((logbeta, seed))
        raw += np.array([val.sum(), val @ t, abs(val).sum()])
        if i in (2, 8):
            a, b, c = raw / (n * i / 8)
            result.append(
                {
                    "logbeta": logbeta,
                    "seed": seed,
                    "points": n * i // 8,
                    "Q_d": a,
                    "Q_time": b,
                    "Q_abs": c,
                }
            )
    return result


def summary(rows):
    out = []
    for level, n in sorted({(r["logbeta"], r["points"]) for r in rows}):
        data = [r for r in rows if r["logbeta"] == level and r["points"] == n]
        values = np.array([[r[k] for k in ("Q_d", "Q_time", "Q_abs")] for r in data])
        mean, time, ab = values.mean(axis=0)
        err = values[:, 0].std(ddof=1) / np.sqrt(len(values))
        jack = values.sum(axis=0) - values
        se_time = (jack[:, 1] / jack[:, 0]).std() * np.sqrt(len(data) - 1)
        factor = 480 * np.pi**6 / level**6
        out.append(
            {
                "logbeta": level,
                "points": n,
                "replicas": len(data),
                "Q_d": mean,
                "se": err,
                "signed_fraction": mean / ab,
                "ratio": factor * mean,
                "se_ratio": factor * err,
                "ratio_log4b": mean * 480 * np.pi**6 / (level + np.log(4.0)) ** 6,
                "mean_time": time / mean,
                "se_time": se_time,
            }
        )
    return out


def run(folder, full):
    rows = []
    for j, level in enumerate(CASES if full else (np.log(16.0), 80.0)):
        for i in range(12 if full else 4):
            rows.extend(trial(level, 283000 + j * 100 + i, 16 if full else 12))
        row = summary(rows)[-1]
        print(*(f"{row[k]:.7g}" for k in ("logbeta", "Q_d", "se", "ratio", "mean_time")), flush=True)
    write(folder / "continuum_raw.csv", rows)
    write(folder / "continuum.csv", summary(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="all production scrambles and temperatures")
    root = ROOT / "runs"
    root.mkdir(exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="r7-cont-", dir=root))
    print(folder, flush=True)
    run(folder, parser.parse_args().full)
