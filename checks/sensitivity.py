"""Local sensitivity of the R4 three-pole counterexample, selected after the scan."""

import csv
import os
import runpy
import sys
from itertools import product

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.ed import Hubbard
from hubbard.moment import measure

from .archive import ROUNDS, SCRIPTS, verify
from .spectral import spectrum


def scan():
    verify()
    legacy = runpy.run_path(str(ROUNDS / "03" / SCRIPTS["03"]))
    for u in (11.5, 12.0, 12.5):
        h = Hubbard("square", u)
        for t, n in product((0.115, 0.125, 0.135), (0.63, 0.65, 0.67)):
            state = h.ensemble(n, t)
            green = h.green_grid(*state[1:], t, 96)
            row, _, c, b = measure(h, h.source(), t, state, green, last_index=2)
            delta = c - b
            _, m1, c_old, b_old = spectrum(legacy, u, t, n, [0, 1, 2])
            error = max(abs(delta - (c_old - b_old)))
            moment_error = abs(m1 - row["m1_normal"])
            if max(error, moment_error) > 1e-10:
                raise AssertionError(f"Independent methods disagree at {(u, t, n)}")
            keep = tuple(np.sign(delta)) == (-1, 1, -1) and m1 > 0
            yield [
                u,
                t,
                n,
                *delta,
                m1,
                int(keep),
                min(abs(delta)) if keep else 0.0,
                error,
                moment_error,
            ]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "U",
            "T",
            "fill",
            "d_l0",
            "d_l1",
            "d_l2",
            "m1",
            "same_pattern",
            "minimax_floor",
            "method_diff_delta",
            "method_diff_m1",
        ]
    )
    for record in scan():
        writer.writerow([f"{x:.13g}" for x in record])
