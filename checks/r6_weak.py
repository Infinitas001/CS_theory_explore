"""Verify the weak-U expansion of the *static* susceptibility minus full GG."""

import csv
import os
import sys
from itertools import combinations

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.special import expit, roots_legendre

from hubbard.moment import bond

from .r5_ward import PATH, SQUARE
from .r6_moments import bubble, electronic, network, pairs


def form_space(h, colors):
    links = list(combinations(range(h.n), 2))
    forms = np.stack([bond(h, i, j) for i, j in links])
    parity = np.array([1 if colors[i] == colors[j] else -1 for i, j in links])
    return links, forms, parity


def coefficients(hopping, forms, parity, t, nodes=96):
    """dχ/dU and 1/2 d²χ/dU² at U=0 for delta=χ−B; chemical potential follows U/2."""
    e, q = np.linalg.eigh(hopping)
    beta = 1 / t

    def g(x):
        return np.exp(-e * x - np.logaddexp(0.0, -beta * e))

    f = q.T @ forms @ q

    def legs(x):
        denom = e[:, None] + e
        ga = g(x)
        # Divided difference with the derivative at epsilon_a=-epsilon_b.
        lim = ga * (beta * expit(-beta * e) - x)
        ratio = np.broadcast_to(lim[:, None], denom.shape).copy()
        np.divide(ga[:, None] - g(beta - x), denom, out=ratio, where=abs(denom) > 1e-10)
        return q @ (f * ratio) @ q.T

    onsite = np.diagonal(legs(0.0), axis1=1, axis2=2)
    direct = -onsite @ onsite.T
    ladder = np.zeros_like(direct)
    crossed = np.zeros_like(direct)
    grid, weights = roots_legendre(nodes)
    for x, w in zip((grid + 1) * beta / 2, weights * beta / 2, strict=True):
        free = (q * g(x)) @ q.T
        ladder += w * onsite @ (free**2) @ onsite.T
        a = (free * legs(x)).reshape(len(forms), -1)
        crossed += w * a @ a.T
    second = ladder - crossed * parity[:, None] * (parity[:, None] == parity)
    return direct, second, crossed


def static(h, colors, t, nodes=96):
    links, forms, parity = form_space(h, colors)
    state = h.ensemble(1.0, t, mu=h.u / 2)
    _, ends, gt, w = electronic(h, *state[1:], t, nodes)
    _, b = bubble(forms, ends, gt, w)
    _, c = pairs(h, links, *state[1:], t)
    return c - b, parity


def expansion(edges, weights, colors, t, step):
    def model(u):
        return network(edges, u, weights)

    h = model(0.0)
    _links, forms, parity = form_space(h, colors)
    d1, d2, gram = coefficients(h.hopping, forms, parity, t)
    m0 = static(h, colors, t)[0]
    prev = None
    for eps in (step, step / 2, step / 4):
        pos, neg = (static(model(u), colors, t)[0] for u in (eps, -eps))
        c = np.array([(pos - neg) / (2 * eps), (pos + neg - 2 * m0) / (2 * eps**2)])
        result = c if prev is None else (4 * c - prev) / 3
        prev = c
        plus = np.ix_(parity == -1, parity == -1)
        same = np.ix_(parity == 1, parity == 1)
        yield {
            "T": t,
            "step": eps,
            "extrapolated": int(eps != step),
            "D0_err": abs(m0).max(),
            "D1_err": abs(result[0] - d1).max(),
            "D2_err": abs(result[1] - d2).max(),
            "D1_opp": abs(d1[plus]).max(),
            "D2_opp_min": np.linalg.eigvalsh(d2[plus]).min(),
            "gram_same_min": np.linalg.eigvalsh(gram[same]).min(),
            "gram_opp_min": np.linalg.eigvalsh(gram[plus]).min(),
        }


def scan():
    for graph, edges, weights, colors in (
        ("square", SQUARE, None, "0101"),
        ("path", PATH, None, "0101"),
        ("pi", SQUARE, [1.0, 1.0, 1.0, -1.0], "0101"),
        ("star", [(0, 1), (0, 2), (0, 3)], None, "0111"),
        ("unequal", SQUARE, [0.3, -1.7, 0.75, 0.5], "0101"),
    ):
        for t in (0.25, 0.75):
            for r in expansion(edges, weights, colors, t, 0.04):
                yield {"graph": graph, **r}


if __name__ == "__main__":
    writer = None
    for row in scan():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.12g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
