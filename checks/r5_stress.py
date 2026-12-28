"""Push the R5 post-hoc filters beyond the original temperature range."""

import csv
import os
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.casimir import transform
from hubbard.ed import Hubbard
from hubbard.moment import bond
from hubbard.neutral import Neutral
from hubbard.time_rule import RULES

from .r5_ward import LADDER, Graph, full_matrix


def scan():
    rule = RULES[6]
    u, w = np.array(rule.samples()).T
    times = np.r_[(1 - u) / 2, (1 + u) / 2]
    for shape, U, n in (("square", 10, 0.70), ("ladder", 6, 0.82)):
        if shape == "square":
            h = Hubbard(shape, U)
            forms = {"d": h.source()}
            temperatures = (
                0.50,
                0.35,
                0.25,
                0.18,
                0.16,
                0.15,
                0.14,
                0.13,
                0.125,
                0.115,
                0.10,
                0.09,
                0.08,
                0.065,
            )
        else:
            h = Graph(LADDER, U)
            horizontal = sum(bond(h, i, j) for i, j in LADDER[:4]) / 2
            vertical = sum(bond(h, i, j) for i, j in LADDER[4:]) / np.sqrt(3)
            forms = {
                "equal": (horizontal + vertical) / np.sqrt(2),
                "contrast": (horizontal - vertical) / np.sqrt(2),
            }
            temperatures = (0.32, 0.16)
        neutral = Neutral(h, forms)
        for t in temperatures:
            state = h.ensemble(n, t)
            traces = neutral.trace(t, times)
            classified = neutral.transfer(t, state[0], times, traces, 1)
            baseline, amp = transform(h, state, t, times, forms)
            fixed, _ = transform(h, state, t, times, forms, filtered=True)
            b = full_matrix(h, t, *state[1:])[h.n :, h.n :]
            for col, (name, f) in enumerate(forms.items()):
                v = np.array([np.sqrt(2) * f[i, j] for i, j in h.edges])

                def quad(data, col=col, t=t):
                    return (w @ (data[:6, col] + data[6:, col])) / (2 * t)

                ref = quad(classified)
                yield {
                    "lattice": shape,
                    "source": name,
                    "U": U,
                    "T": t,
                    "fill": n,
                    "field_over_T": (U - 2 * state[0]) / t,
                    "chi_direct": v @ b @ v,
                    "classified": ref,
                    "quadrature_error": abs(ref - v @ b @ v),
                    "unfiltered_error": abs(quad(baseline) - ref),
                    "sum_abs": quad(amp),
                    "filtered_error": abs(quad(fixed) - ref),
                }


if __name__ == "__main__":
    writer = None
    for row in scan():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(
            {k: f"{v:.13g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
        )
