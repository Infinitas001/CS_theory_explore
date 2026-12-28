"""Post-hoc precision test of the unprojected two-operator identity."""

import csv
import os
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from hubbard.casimir import transform
from hubbard.ed import Hubbard
from hubbard.r5_common import R5, design, read, sources
from hubbard.time_rule import RULES


def scan():
    predicted = {(r["case"], r["source"]): r for r in read(R5 / "prediction.csv")}
    rule = RULES[6]
    u, w = np.array(rule.samples()).T
    s = np.r_[(1 - u) / 2, (1 + u) / 2]
    old = None
    for case, shape, U, t, n in design():
        if (shape, U) != old:
            h = Hubbard(shape, U)
            old = shape, U
        forms = sources(h)
        state = h.ensemble(n, t)
        value, magnitude = transform(h, state, t, s, forms)
        fixed, mag_fixed = transform(h, state, t, s, forms, filtered=True)
        for i, name in enumerate(forms):
            a = predicted[case, name]
            ref = float(a["delta6"]) + float(a["bubble"])

            def quad(x, i=i, t=t):
                return w @ (x[:6, i] + x[6:, i]) / (2 * t)

            b = quad(value)
            absolute = quad(magnitude)
            yield {
                "case": case,
                "source": name,
                "field_over_T": (U - 2 * state[0]) / t,
                "classified": ref,
                "combined": b,
                "absolute_error": abs(b - ref),
                "sum_abs": absolute,
                "cancellation": absolute / ref,
                "filtered": quad(fixed),
                "error_filtered": abs(quad(fixed) - ref),
                "cancellation_filtered": quad(mag_fixed) / ref,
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
