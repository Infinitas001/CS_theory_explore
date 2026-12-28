"""Post-hoc checks of the thermal identity and translated energy windows."""

import csv
import os
import sys
from dataclasses import dataclass

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.ed import Hubbard, remove
from hubbard.kms import Thermal
from hubbard.r5_common import design, sources
from hubbard.time_rule import RULES


@dataclass
class Direct:
    curve: np.ndarray
    static: np.ndarray
    window: np.ndarray
    low_static: np.ndarray


def transitions(h, forms):
    """Charge-changing matrix elements, independently of any current routine."""
    f = np.array(list(forms.values()))
    edges = np.argwhere((f != 0).any(axis=0)).tolist()
    for hi, lo, src, dst in h.transitions(pairs=True):
        ope = np.zeros((len(f), len(dst.states), len(src.states)))
        for col, state in enumerate(src.states):
            for i, j in edges:
                up = remove(state, i)
                if up is None:
                    continue
                down = remove(up[0], j + h.n)
                if down is None:
                    continue
                ope[:, dst.rows[down[0]], col] += f[:, i, j] * up[1] * down[1]
        yield hi, lo, (dst.vectors.T @ ope @ src.vectors) ** 2


def direct(elements, state, temp, s, width):
    _, energy, prob = state
    size = elements[0][2].shape[0]
    out = Direct(np.zeros((len(s), size)), np.zeros(size), np.zeros(size), np.zeros(size))
    inv = max(v.max() for v in prob.values())
    for hi, lo, square in elements:
        e, g = energy[lo], energy[hi]
        left = np.exp(-np.outer(1 - s, e / temp))
        right = np.exp(-np.outer(s, g / temp))
        out.curve += inv * np.einsum("pti,ti->tp", left @ square, right)
        diff = abs(e[:, None] - g)
        delta = np.full_like(diff, 1 / temp)
        np.divide(-np.expm1(-diff / temp), diff, out=delta, where=diff > 0)
        delta *= np.maximum(prob[lo][:, None], prob[hi])
        select = diff <= width
        out.static += np.sum(square * delta, axis=(1, 2))
        out.low_static += np.sum(square * (select * delta), axis=(1, 2))
        out.window += np.sum(square * (select * prob[hi]), axis=(1, 2))
    return out


def all_cases():
    yield from design()
    for i, t in enumerate(
        (
            0.5,
            0.35,
            0.25,
            0.18,
            0.16,
            0.15,
            0.14,
            0.13,
            0.125,
            0.115,
            0.1,
            0.09,
            0.08,
            0.065,
            0.04,
            0.02,
            0.01,
            0.005,
        )
    ):
        yield f"S{i + 1:02d}", "square", 10.0, t, 0.7
    for i, params in enumerate(((0.0, 0.35, 0.9), (3.0, 0.18, 1.0), (8.0, 0.125, 1.0))):
        yield f"P{i + 1:02d}", "square", *params


def scan():
    s = np.unique(
        np.r_[
            np.linspace(0.0, 1.0, 19),
            [(1 + sign * x) / 2 for x, _ in RULES[6].samples() for sign in (-1, 1)],
        ]
    )
    prev = None
    for case, shape, u, t, n in all_cases():
        if (shape, u) != prev:
            h = Hubbard(shape, u)
            forms = sources(h)
            neutral = Thermal(h, forms)
            elements = list(transitions(h, forms))
            prev = shape, u
        state = h.ensemble(n, t)
        field = u - 2 * state[0]
        pred = neutral.evaluate(state, t, s)
        ordinary, mixed, mag = neutral.static(state, t)
        no_cut = np.full_like(pred.total, np.nan)
        if field / t < 150:
            no_cut = neutral.evaluate(state, t, s, cut=False).total
        for mult in (1, 3):
            width = t * mult
            target = direct(elements, state, t, s, width)
            j, cap, paired = neutral.window(state, t, field, width)
            upper = np.minimum(cap, h.n / 2 * j)
            np.testing.assert_allclose(target.curve, pred.total, atol=2e-9, rtol=0)
            np.testing.assert_allclose(target.window, paired, atol=2e-10, rtol=0)
            np.testing.assert_allclose(target.static, ordinary + mixed, atol=2e-9, rtol=0)
            if np.any(target.window > upper + 2e-10):
                raise ArithmeticError((case, cap, paired))
            for i, name in enumerate(forms):
                yield {
                    "case": case,
                    "source": name,
                    "lattice": shape,
                    "U": u,
                    "T": t,
                    "fill": n,
                    "field": field,
                    "b": field / t,
                    "width_over_T": mult,
                    "times": len(s),
                    "curve_error": abs(pred.total[:, i] - target.curve[:, i]).max(),
                    "uncut_error": abs(no_cut[:, i] - target.curve[:, i]).max(),
                    "chi_ref": target.static[i],
                    "ordinary": ordinary[i],
                    "mixed": mixed[i],
                    "cancellation": (ordinary[i] + mag[i]) / target.static[i],
                    "static_error": abs(ordinary[i] + mixed[i] - target.static[i]),
                    "W_pair": target.window[i],
                    "W_rebuilt": paired[i],
                    "W_current": j[i],
                    "cap_size": h.n / 2 * j[i],
                    "cap_weighted": cap[i],
                    "frac_low_chi": target.low_static[i] / target.static[i],
                }


if __name__ == "__main__":
    writer = None
    for row in scan():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.14g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
