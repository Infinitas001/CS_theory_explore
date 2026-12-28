"""All real off-site singlet sources: R6 signed matrix and nonlocal self-energy tests."""

import csv
import os
import tempfile
from itertools import combinations
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.special import logsumexp

from hubbard.ed import remove
from hubbard.moment import bond, correlations
from hubbard.r5_common import ROOT

from .r5_ward import LADDER, PATH, RING, SQUARE, Graph


def network(edges, u, weights=None):
    """Optional signed inhomogeneous hoppings. Build again from number-state signs."""
    h = Graph(edges, u)
    if weights is None:
        return h
    h.hopping[:] = 0.0
    for (i, j), w in zip(edges, weights, strict=True):
        h.hopping[i, j] = h.hopping[j, i] = -w
    for b in h.sectors.values():
        mat = np.diag(u * b.doubles)
        for col, x in enumerate(b.states):
            for i, j in edges:
                for off in (0, h.n):
                    first = remove(x, i + off)
                    if first is None or (x >> (j + off)) & 1:
                        continue
                    y = first[0] | (1 << (j + off))
                    row = b.rows[y]
                    mat[col, row] = mat[row, col] = first[1] * remove(y, j + off)[1] * h.hopping[i, j]
        b.energy, b.vectors = np.linalg.eigh(mat)
    return h


def electronic(h, energy, prob, temp, nodes=96):
    """Lehmann G_0 through G_3, endpoints, and full imaginary-time one-body matrix."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    s = (x + 1) / 2
    zinv = max(p.max() for p in prob.values())
    m = np.zeros((4, h.n, h.n))
    endpoints = np.zeros_like(m)
    gt = np.zeros((nodes, h.n * h.n))
    for hi, lo, src, dst in h.transitions():
        v = h.single(src, dst).reshape(h.n, -1)
        gap = (energy[hi] - energy[lo][:, None]).ravel()
        wt = (prob[lo][:, None] + prob[hi]).ravel()
        for mat in m:
            mat += (v * wt) @ v.T
            wt *= gap
        shape = (len(prob[lo]), len(prob[hi]))
        for i, p in enumerate([prob[lo][:, None], prob[hi]]):
            a = np.broadcast_to(p, shape).ravel()
            endpoints[i] += (v * a) @ v.T
            endpoints[i + 2] += (v * (a * gap)) @ v.T
        left = np.exp(-np.outer(1 - s, energy[lo] / temp))
        right = np.exp(-np.outer(s, energy[hi] / temp))
        for j in range(0, shape[0], 24):
            factors = (left[:, j : j + 24, None] * right[:, None, :]).reshape(nodes, -1)
            b = v[:, j * shape[1] : (j + 24) * shape[1]]
            gt += factors @ (b[:, None] * b[None, :]).reshape(h.n * h.n, -1).T
    np.testing.assert_allclose(m[0], np.eye(h.n), rtol=0, atol=2.0e-11)
    s2 = m[3] - m[2] @ m[1] - m[1] @ m[2] + m[1] @ m[1] @ m[1]
    return s2, endpoints, gt.reshape(-1, h.n, h.n) * zinv, w / (2 * temp)


def bubble(forms, endpoints, gt, weights):
    g0, gb, a0, ab = endpoints

    # tr(F_a G F_b G) and its two endpoint derivatives.
    def contract(x, y):
        return np.einsum("aij,bji->ab", forms @ x, forms @ y)

    first = 2 * (contract(a0, g0) - contract(ab, gb))
    static = sum(w * contract(g, g) for w, g in zip(weights, gt, strict=True))
    return first, static


def pairs(h, links, energy, prob, temp):
    """C moment and static matrix from transitions. No spin/charge estimators."""
    first = np.zeros((len(links), len(links)))
    static = np.zeros_like(first)
    for hi, lo, src, dst in h.transitions(pairs=True):
        op = np.zeros((len(links), len(dst.states), len(src.states)))
        for col, state in enumerate(src.states):
            for idx, (i, j) in enumerate(links):
                for a, b in ((i, j), (j, i)):
                    up = remove(state, a)
                    if up is None:
                        continue
                    dn = remove(up[0], h.n + b)
                    if dn is not None:
                        op[idx, dst.rows[dn[0]], col] += up[1] * dn[1]
        m = (dst.vectors.T @ op @ src.vectors).reshape(len(links), -1) / np.sqrt(2)
        gap = (energy[hi] - energy[lo][:, None]).ravel()
        diff = (prob[lo][:, None] - prob[hi]).ravel()
        first += (m * (gap * diff)) @ m.T
        stable = np.full_like(gap, 1 / temp)
        np.divide(-np.expm1(-abs(gap) / temp), abs(gap), where=gap != 0, out=stable)
        stable *= np.maximum(prob[hi], prob[lo][:, None]).ravel()
        static += (m * stable) @ m.T
    return first, static


def diagonal(h, prob):
    """All number and spin correlations by number-state probabilities."""
    nn = np.zeros((h.n, h.n))
    c = np.zeros_like(nn)
    n = np.zeros(h.n)
    for key, block in h.sectors.items():
        states = np.array(block.states)
        v = (states >> np.arange(2 * h.n)[:, None]) & 1
        spin = v[: h.n] - v[h.n :]
        charge = v[: h.n] + v[h.n :]
        wt = (block.vectors**2) @ prob[key]
        n += charge @ wt
        c -= (spin * wt) @ spin.T
        nn += (charge * wt) @ charge.T
    return c, nn - np.outer(n, n)


def dimer_floor(u, temp, z):
    """Perfect matching plus convexity of T log Z. t=1, mu=U/2."""
    h = Graph([(0, 1)], u)
    logz2 = logsumexp(
        np.concatenate([(sum(k) * u / 2 - v.energy) / temp for k, v in h.sectors.items()])
    )
    logz1 = np.log(2) + np.logaddexp(0.0, 0.5 * u / temp)
    return temp * (logz2 - 2 * logz1) / (4 * z)


def inspect(h, colors, temp, fill, strict, identity):
    state = h.ensemble(fill, temp)
    mu, energy, prob = state
    links = list(combinations(range(h.n), 2))
    forms = np.stack([bond(h, i, j) for i, j in links])
    opp = np.array([colors[i] != colors[j] for i, j in links])
    s2, ends, gt, w = electronic(h, energy, prob, temp)
    g = ends[1]
    b1, b = bubble(forms, ends, gt, w)
    c1, chi = pairs(h, links, energy, prob, temp)
    m = (c1 - b1) / h.u
    delta = chi - b
    spin, cov = diagonal(h, prob)
    pred = -0.75 * h.u**2 * h.hopping * (spin - cov)
    off = ~np.eye(h.n, dtype=bool)
    err = abs(s2 - pred)[off].max()
    diag_pred = np.array([(3 * spin[i, j] - cov[i, j]) / 2 for i, j in links])
    diag_err = abs(diag_pred - m.diagonal()).max()
    # Positive Gram matrix on the cross-sublattice source subspace.
    v = np.einsum("eij,ij->ei", forms, g)
    lower = 4 * (v @ v.T)

    def eig(mat, select):
        return np.linalg.eigvalsh(mat[np.ix_(select, select)])

    ep = eig(m, opp)
    en = eig(m, ~opp)
    ep_slack = eig(m - lower, opp)
    mix = abs(m[np.ix_(opp, ~opp)]).max()
    stat = eig(delta, opp)
    stat2 = eig(delta, ~opp)
    # Independently recompute one combination mixing both blocks using R4.
    vec = np.random.default_rng(2846).normal(size=len(forms))
    vec /= np.linalg.norm(vec)
    f = np.einsum("a,aij->ij", vec, forms)
    err_full = abs(vec @ m @ vec + 2 * sum(correlations(h, prob, f)))
    if max(err_full, diag_err) > 1.0e-9:
        raise ArithmeticError("R4 moment mismatch")
    if identity and (err > 1.0e-8 or mix > 1.0e-9 or ep_slack.min() < -1.0e-9 or en.max() > 1.0e-9):
        raise ArithmeticError("sign or self-energy constraint failed")
    if strict and (ep.min() <= 1e-9 or en.max() >= -1e-9):
        raise ArithmeticError("unresolved strict sign")
    summary = {
        "sites": h.n,
        "U": h.u,
        "T": temp,
        "n": fill,
        "mu": mu,
        "inside": int(identity),
        "strict": int(strict),
        "ab": sum(opp),
        "same": sum(~opp),
        "plus_min": ep.min(),
        "minus_max": en.max(),
        "gram_slack": ep_slack.min(),
        "mix": mix,
        "diag_err": diag_err,
        "r4_error": err_full,
        "sigma2_err": err,
        "static_opp_min": stat.min(),
        "static_opp_max": stat.max(),
        "static_same_min": stat2.min(),
        "static_same_max": stat2.max(),
    }
    entries = []
    for a, (i, j) in enumerate(links):
        entries.append(
            {
                "i": i,
                "j": j,
                "opp": int(opp[a]),
                "tij": -h.hopping[i, j],
                "g": g[i, j],
                "c": spin[i, j],
                "Cnn": cov[i, j],
                "moment": m[a, a],
                "kinetic_floor": lower[a, a],
                "sigma2": s2[i, j],
                "sigma2_pred": pred[i, j],
                "chi": chi[a, a],
                "bubble": b[a, a],
                "delta": delta[a, a],
            }
        )
    if identity:
        for r in entries:
            if r["opp"] and min(r["c"] + r["Cnn"], r["c"] - r["Cnn"] - 4 * r["g"] ** 2) < -1.0e-9:
                raise ArithmeticError("charge inequality failed")
    block = []
    for a, (i, j) in enumerate(links):
        for k in range(a, len(links)):
            l, p = links[k]
            block.append(
                {
                    "ij": f"{i}-{j}",
                    "kl": f"{l}-{p}",
                    "opp_i": int(opp[a]),
                    "opp_k": int(opp[k]),
                    "moment": m[a, k],
                    "gram": lower[a, k],
                    "chi": chi[a, k],
                    "bubble": b[a, k],
                }
            )
    return summary, entries, block


def cases():
    for u in (1.0, 4.0, 7.2, 14.0):
        for t in (0.25, 1.0):
            yield "square", SQUARE, None, "0101", u, t, 1.0, True, True
    for name, links, colors in [
        ("path", PATH, "0101"),
        ("star", [(0, 1), (0, 2), (0, 3)], "0111"),
        ("ring", RING, "010101"),
        ("ladder", LADDER, "010101"),
    ]:
        yield name, links, None, colors, 5.0, 0.32, 1.0, True, True
    yield (
        "signed",
        SQUARE + [(0, 4), (2, 4)],
        [1.0, -0.85, 1.2, 0.6, 1.4, 0.7],
        "01011",
        6.0,
        0.5,
        1.0,
        True,
        True,
    )
    yield "separate", [(0, 1), (2, 3)], None, "0101", 4.0, 0.25, 1.0, False, True
    for n in (0.50, 0.70, 0.90):
        yield "doped", SQUARE, None, "0101", 6.0, 0.25, n, False, False
    yield "diagonal", SQUARE + [(0, 2)], None, "0101", 4.0, 0.25, 1.0, False, False


def run(folder):
    tables = {"moments": [], "links": [], "matrix": []}
    for idx, (graph, edges, weights, colors, u, t, n, strict, ok) in enumerate(cases(), 1):
        h = network(edges, u, weights)
        summary, entries, block = inspect(h, colors, t, n, strict, ok)
        ids = {"case": f"M{idx:02d}", "graph": graph}
        tables["moments"].append({**ids, **summary})
        for key, rows in (("links", entries), ("matrix", block)):
            tables[key].extend({**ids, **r} for r in rows)
        print(
            ids["case"],
            graph,
            *(
                f"{summary[x]:.5g}"
                for x in (
                    "plus_min",
                    "minus_max",
                    "mix",
                    "sigma2_err",
                    "static_opp_min",
                    "static_same_max",
                )
            ),
            flush=True,
        )
    for stem, rows in tables.items():
        with (folder / f"{stem}.csv").open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow(
                    {
                        k: f"{v:.15g}" if isinstance(v, (np.floating, float)) else v
                        for k, v in row.items()
                    }
                )


if __name__ == "__main__":
    (ROOT / "runs").mkdir(exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="r6-mom-", dir=ROOT / "runs"))
    print(folder, flush=True)
    run(folder)
