"""Second-order *vertex part* in the nearest-neighbor half-filled square lattice.

Uniform singlets with unit Brillouin-zone mean square on even L >= 8.
Fourier conventions and order of limits are given in rounds/07/. The real
type-I cosine transform here is the periodic Fourier transform of an even
function, restricted to the closed first quadrant. All sums include the
discrete zero-energy lines (derivative limit at epsilon = 0).
"""

import argparse
import os
import tempfile
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.fft import dctn
from scipy.special import roots_legendre

from .r5_common import ROOT, write


def even_fourier(values):
    length = 2 * (values.shape[0] - 1)
    return dctn(values, type=1, workers=1) / length**2


def response(length, beta, nodes, radial=False):
    if length % 2 or length < 4 or beta <= 0 or nodes < 2:
        raise ValueError("even length >=4, positive beta and at least two nodes required")
    half = length // 2
    x = np.arange(half + 1)
    mult = np.full(x.shape, 2.0)
    mult[[0, -1]] = 1.0
    weight = mult[:, None] * mult
    k = x * np.pi / half
    a, b = np.cos(k), np.cos(3 * k)
    s = a[:, None] + a
    d = a[:, None] - a
    h = b[:, None] - b
    e = -2 * s
    e[x[:, None] + x == half] = 0.0
    energy = abs(e)
    # R_f = f (g(e)-g(-e))/(2e), with 0<=tau<=beta/2.
    denom = 1 + np.exp(-beta * energy)

    def factor(tau):
        out = -np.expm1(-(beta - 2 * tau) * energy)
        np.divide(out, 2 * energy, out=out, where=energy != 0.0)
        out[energy == 0.0] = (beta - 2 * tau) / 2
        return out * np.exp(-tau * energy) / denom

    bare = factor(0.0) * weight / length**2
    result = {
        "L": length,
        "beta": beta,
        "nodes": nodes,
        "B0": bare.sum(),
        "B_s": (s * s * bare).sum(),
        "B_d": (d * d * bare).sum(),
        "B_3": (h * h * bare).sum(),
        "B_d3": (d * h * bare).sum(),
        "B_zero": (0.5 * (d - h) ** 2 * bare).sum(),
    }
    t, r = roots_legendre(nodes)
    amax = np.log1p(beta / 2)
    half_integral = np.expm1(0.5 * amax * (1 + t))
    kernels = np.zeros((4, half + 1, half + 1))
    for tau, w in zip(half_integral, r * amax * (1 + half_integral), strict=True):
        f = factor(tau)
        g = even_fourier(e * f)
        rr = even_fourier(d * f)
        br = even_fourier(h * f)
        # g is the odd sublattice component. R_s=-g/2, R_d and R_3
        # have odd parity, so only g_odd contributes to either product.
        factor2 = w * weight * g**2
        kernels[0] += factor2 * g**2 / 4
        kernels[1] += factor2 * rr**2
        kernels[2] += factor2 * br**2
        kernels[3] += factor2 * rr * br
    qs, qd, q3, qd3 = kernels.sum(axis=(1, 2))
    # Group separations by the periodic Chebyshev distance (number of lattice spacings).
    shell = np.maximum(x[:, None], x)
    grouping = np.array([np.bincount(shell.ravel(), m.ravel()) for m in kernels])
    result.update(
        Q_s=qs,
        Q_d=qd,
        Q_3=q3,
        Q_d3=qd3,
        Q_zero=(qd + q3 - 2 * qd3) / 2,
        d_over_s=qd / qs,
        d_slope=qd / result["B_d"],
        s_slope=qs / result["B_s"],
        coherence=qd3 / np.sqrt(qd * q3),
        d_nn=grouping[1, 1] / qd,
        d_r3=grouping[1, :4].sum() / qd,
        d_r7=grouping[1, :8].sum() / qd,
        s_nn=grouping[0, 1] / qs,
    )
    if radial:
        return result, grouping
    return result


def run(folder, full, first=False):
    bulk, checks, shells = [], [], []
    for beta in (1, 2, 4, 8, 16, 32, 64, 128, 256) if full else (2, 8, 32):
        l = max(64 if first else 128, 12 * beta)
        lo = l // 2 if first else max(64, 8 * beta)
        rows = []
        for length, nodes in [(lo, 48), (l, 32), (l, 48)]:
            info, grp = response(length, beta, nodes, radial=True)
            rows.append(info)
            print(
                beta,
                length,
                nodes,
                *(f"{info[k]:.10g}" for k in ("Q_d", "Q_s", "d_nn", "coherence")),
                flush=True,
            )
        bulk.append(rows[-1])
        for key in (
            "B_s",
            "B_d",
            "B_3",
            "B_d3",
            "B_zero",
            "Q_s",
            "Q_d",
            "Q_3",
            "Q_d3",
            "Q_zero",
            "d_nn",
            "d_r3",
            "d_r7",
        ):
            a, b, c = [info[key] for info in rows]
            checks.append(
                {
                    "beta": beta,
                    "L": l,
                    "metric": key,
                    "coarse": a,
                    "low_order": b,
                    "fine": c,
                    "grid_rel": abs(a - c) / max(1e-15, abs(c)),
                    "quad_rel": abs(b - c) / max(1e-15, abs(c)),
                }
            )
        for radius, values in enumerate(grp.T):
            shells.append(
                dict(
                    beta=beta,
                    L=l,
                    radius=radius,
                    **dict(zip(("Q_s", "Q_d", "Q_3", "Q_d3"), values, strict=True)),
                )
            )
    for name, data in (("square", bulk), ("convergence", checks), ("shells", shells)):
        write(folder / f"{name}.csv", data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="all production grids, up to 3072 x 3072")
    parser.add_argument("--first", action="store_true", help="replay the first, coarser grid check")
    root = ROOT / "runs"
    root.mkdir(exist_ok=True)
    path = Path(tempfile.mkdtemp(prefix="r7-grid-", dir=root))
    print(path, flush=True)
    args = parser.parse_args()
    run(path, args.full, args.first)
