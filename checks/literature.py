"""Check figure readouts, stress-test R1, and confront finite clusters with Fig. 4b."""

import csv
import os

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.optimize import brentq

from hubbard.ed import Hubbard
from hubbard.experiment import observables, rows

from . import ROOT


def raman():
    with (ROOT / "experiments" / "bohm_fig3b.csv").open(encoding="utf-8", newline="") as f:
        d = np.array([list(map(float, row)) for row in list(csv.reader(f))[1:]])
    x, tc, width, p, q, green, orange = d.T
    raw = (253.3826 - np.array([green, orange])) / (253.3826 - 157.4656)
    np.testing.assert_array_equal(raw.round(2), [p, q])
    b = 1 + p + q
    bound = tc[0] * b[0] / b[1:]
    rho = tc[1:] / bound
    stress = (tc[1:] - width[1:] / 2) * (b[1:] - 0.04) / ((tc[0] + width[0] / 2) * (b[0] + 0.04))
    return x, raw, bound, rho, stress


def main():
    x, raw, bound, rho, stress = raman()
    print("Boehm Fig.3b  x,p,q\n", np.column_stack((x, raw.T)))
    print("R1 central ceilings [K] (x=0.40,0.43,0.48)", bound)
    print("Required rho/rho0, central", rho, "joint stress", stress)
    data = list(rows())
    for key in ("low", "low_1bar", "low_2bar"):
        print(f"Fig.4b {key} positive", sum(r[key] > 0 for r in data), "of", len(data))
    half = data[0]
    print(
        "Half filling: c, s, m1/U interval",
        *(half[key] for key in ("minus_C1", "singles", "low", "high")),
    )
    for geo in ("square", "ring"):
        grid = []
        for u in (7.0, 7.2, 7.4):
            predict = observables(Hubbard(geo, u))
            grid.extend(predict(t) for t in (0.23, 0.25, 0.27))
            if u == 7.2:
                print(geo, "c,s,cov,m1/U at U=7.2, T=.25", predict(0.25))
                t = brentq(lambda x, predict=predict: predict(x)[0] - half["minus_C1"], 0.1, 1.0)
                print(geo, "retuned T for observed c", t, "then c,s,cov,m1/U", predict(t))
        print(geo, "3x3 grid min", np.min(grid, axis=0), "max", np.max(grid, axis=0))


if __name__ == "__main__":
    main()
