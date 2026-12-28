"""Verify source-space equations of motion by direct static matrices and Peierls fluxes."""

import csv
import os
import sys
from math import sqrt

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.special import logsumexp

from hubbard.ed import Hubbard, diagonalize, remove

PATH = [(0, 1), (1, 2), (2, 3)]
SQUARE = PATH + [(3, 0)]
TRIANGLE = [(0, 1), (1, 2), (2, 0)]
RING = [(i, (i + 1) % 6) for i in range(6)]
LADDER = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]


class Graph(Hubbard):
    """Additional graphs; real, unit, distinct undirected hopping links."""

    def __init__(self, edges, u):
        self.name = "custom"
        self.u = u
        self.edges = edges
        self.n = max(max(e) for e in edges) + 1
        self.sectors = diagonalize(self.n, self.edges, u)
        self.hopping = np.zeros((self.n, self.n))
        for i, j in edges:
            self.hopping[i, j] = self.hopping[j, i] = -1


def one_body(h, probs):
    rho = np.zeros((h.n, h.n))
    for hi, _, src, dst in h.transitions():
        c = h.single(src, dst)
        rho += (c * probs[hi]).reshape(h.n, -1) @ c.reshape(h.n, -1).T
    return rho


def full_matrix(h, t, energy, prob):
    """Kubo inner products among all onsite and all hopping-bond singlet sources."""
    size = h.n + len(h.edges)
    result = np.zeros((size, size))
    pairs = [(i, i, i, 1.0) for i in range(h.n)]
    for e, (i, j) in enumerate(h.edges, h.n):
        pairs.extend([(e, i, j, 1 / sqrt(2)), (e, j, i, 1 / sqrt(2))])
    for hi, lo, src, dst in h.transitions(pairs=True):
        op = np.zeros((size, len(dst.states), len(src.states)))
        for c, s in enumerate(src.states):
            for k, i, j, weight in pairs:
                up = remove(s, i)
                if up is not None:
                    down = remove(up[0], j + h.n)
                    if down is not None:
                        op[k, dst.rows[down[0]], c] += weight * up[1] * down[1]
        elements = (dst.vectors.T @ op @ src.vectors).reshape(size, -1)
        de = energy[hi] - energy[lo][:, None]
        a, b = prob[lo][:, None], prob[hi]
        slope = np.divide(a - b, de, out=(a + b) / (2 * t), where=abs(de) > 1.0e-8)
        result += (elements * slope.ravel()) @ elements.T
    return result


def geometry(h, rho):
    w = np.zeros((len(h.edges), h.n))
    for idx, (i, j) in enumerate(h.edges):
        w[idx, [i, j]] = sqrt(2) * h.hopping[i, j]
    kinetic = np.diag([-rho[i, j] / h.hopping[i, j] for i, j in h.edges])
    return w, kinetic


def grand_twist(h, mu, t, x):
    """Second derivative of the grand potential under a bond phase, at fixed mu."""
    phases = np.array([-((-1) ** i) * w / 2 for (i, _), w in zip(h.edges, x, strict=True)])
    if any((i + j) % 2 == 0 for i, j in h.edges):
        raise ValueError("use only the even cycles in label order")
    fields = np.array([0.0, 0.02, 0.01, 0.005])
    eigen = [[] for _ in fields]
    for key, block in h.sectors.items():
        count = sum(key)
        diagonal = h.u * block.doubles - mu * count
        row, col, sign, alpha = [], [], [], []
        for c, state in enumerate(block.states):
            for (i, j), phase in zip(h.edges, phases, strict=True):
                for off in (0, h.n):
                    out = remove(state, j + off)
                    if out is None or state >> (i + off) & 1:
                        continue
                    y = out[0] | (1 << (i + off))
                    row.append(block.rows[y])
                    col.append(c)
                    sign.append(-out[1] * remove(y, i + off)[1])
                    alpha.append(phase)
        for a, group in zip(fields, eigen, strict=True):
            m = np.diag(diagonal).astype(complex)
            m[row, col] = np.array(sign) * np.exp(1j * a * np.array(alpha))
            m[col, row] = m[row, col].conj()
            group.append(np.linalg.eigvalsh(m))
    omega = np.array([-t * logsumexp(-np.concatenate(es) / t) for es in eigen])
    curves = 2 * (omega[1:] - omega[0]) / fields[1:] ** 2
    coarse, fine = (4 * curves[1:] - curves[:-1]) / 3
    return fine, abs(fine - coarse)


def verify(h, t, fill, twist=False):
    """Use mu=U/2 when fill is None, even for nonbipartite graphs."""
    if fill is None:
        mu = h.u / 2
        e = {k: b.energy - mu * sum(k) for k, b in h.sectors.items()}
        logz = logsumexp(np.concatenate([-v / t for v in e.values()]))
        n = sum(sum(k) * np.exp(-v / t - logz).sum() for k, v in e.items()) / h.n
        state = h.ensemble(n, t, mu=mu)
    else:
        n = fill
        state = h.ensemble(n, t)
    mu, energy, prob = state
    rho = one_body(h, prob)
    w, kin = geometry(h, rho)
    c = full_matrix(h, t, energy, prob)
    count = h.n
    a, mix, b = c[:count, :count], c[:count, count:], c[count:, count:]
    z = h.u - 2 * mu
    l = np.diag(1 - 2 * np.diag(rho))
    r1 = b @ w + z * mix.T - kin @ w
    r2 = mix @ w + z * a - l
    r3 = w.T @ b @ w - (w.T @ kin @ w - z * l + z**2 * a)
    err = max(abs(m).max() for m in [r1, r2, r3])
    bound = kin @ w @ np.linalg.pinv(w.T @ kin @ w + z * l, rcond=1e-10) @ w.T @ kin
    lower = np.linalg.eigvalsh(b - bound).min()
    if err > 2e-9 or lower < -2.0e-9:
        raise ArithmeticError(f"static identities failed: {err}, {lower}")
    equal = np.ones(len(w)) / np.sqrt(len(w))
    alternating = equal * (-1.0) ** np.arange(len(w))
    curvature = drift = gap = float("nan")
    if twist:
        curvature, drift = grand_twist(h, mu, t, alternating)
        gap = alternating @ (kin - b) @ alternating - curvature
        if abs(z) < 1.0e-10 and max(abs(gap), drift) > 5e-7:
            raise ArithmeticError("flux curvature failed")
    return {
        "U": h.u,
        "T": t,
        "fill": n,
        "mu": mu,
        "sites": count,
        "bonds": len(w),
        "nullity": len(w) - np.linalg.matrix_rank(w),
        "residual": err,
        "lower_slack": lower,
        "omitted_field": abs((b - kin) @ w).max(),
        "transverse_rank": np.linalg.matrix_rank(b - kin, tol=1.0e-9),
        "kinetic": equal @ kin @ equal,
        "uniform": equal @ b @ equal,
        "alt": alternating @ b @ alternating,
        "curvature": curvature,
        "drift": drift,
        "flux_gap": gap,
    }


def scan():
    for name, edges, fill, twist in [
        ("tree", PATH, None, False),
        ("tree", PATH, 0.75, False),
        ("triangle", TRIANGLE, None, False),
        ("triangle", TRIANGLE, 1.0, False),
        ("square", SQUARE, None, True),
        ("square", SQUARE, 0.85, True),
        ("ring", RING, None, True),
        ("ladder", LADDER, None, False),
        ("ladder", LADDER, 0.85, False),
        ("diagonal", SQUARE + [(0, 2)], None, False),
    ]:
        h = Graph(edges, 4.0)
        yield {"graph": name, **verify(h, 0.25, fill, twist)}


if __name__ == "__main__":
    writer = None
    for row in scan():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.13g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
