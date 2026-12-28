"""Convert Zhu et al. arXiv:2507.14868v1 Fig. 5 to conditional uniform-bond responses."""

import csv
import sys

import numpy as np
from scipy.special import expit

from hubbard.r5_common import ROOT, read


def cubic(length, t=0.25):
    """Half-filled simple cubic tight-binding model. |hopping|=kB=1."""
    k = np.cos(2 * np.pi * np.arange(length) / length)
    e = -2 * (k[:, None, None] + k[None, :, None] + k[None, None, :])
    g = (expit(-e / t) * k[:, None, None]).mean()
    # Unit Frobenius norm: |f(k)|²=e(k)²/(6*volume).
    kernel = np.divide(np.tanh(e / (2 * t)), 2 * e, out=np.full_like(e, 1 / (4 * t)), where=e != 0)
    return 2 * g, (kernel * e**2 / 6).mean()


def convert():
    for row in read(ROOT / "experiments" / "zhu_fig5.csv"):
        x, y, y_sim, x_lda, y_lda = (
            float(row[k]) for k in ("x_blue", "y_blue", "y_DQMC_curve", "x_LDA", "y_LDA")
        )
        u = (x - 355.34317) * 20 / (546.64740 - 355.34317)

        def g(value):
            return 0.3 * (217.17461 - value) / (217.17461 - 81.21293)

        if abs(u - round(u / 2) * 2) > 0.05 or (np.isfinite(x_lda) and abs(x - x_lda) > 0.4):
            raise ValueError("tick mismatch")
        yield {
            "U_over_t": 2 * round(u / 2),
            "g1_observed": g(y),
            "g1_DQMC_curve": g(y_sim),
            "g1_LDA_curve": g(y_lda),
            "chi_from_g1": g(y) / 2,
            "chi_DQMC": g(y_sim) / 2,
        }


if __name__ == "__main__":
    rows = list(convert())
    free, bubble = cubic(8)
    np.testing.assert_allclose(2 * bubble, free, atol=1e-14, rtol=0)
    np.testing.assert_allclose(rows[0]["g1_DQMC_curve"], free, atol=0.0003, rtol=0)
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    for r in rows:
        writer.writerow({k: f"{v:.8g}" for k, v in r.items()})
