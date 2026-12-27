"""Short checks of historical claims. No full parameter scans or new files."""

import csv
import math
import os
import runpy
import unittest
from statistics import median

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.optimize import brentq

from .archive import ROOT, ROUNDS, SCRIPTS, verify
from .literature import raman
from .reproduce import check_log


def table(number, filename):
    with (ROUNDS / number / filename).open(encoding="utf-8", newline="") as f:
        return [
            {k: v if k in {"grid", "source", "lattice"} else float(v) for k, v in row.items()}
            for row in csv.DictReader(f)
        ]


class HistoricalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        verify()
        cls.r1, cls.r2, cls.r3 = (runpy.run_path(str(ROUNDS / n / name)) for n, name in SCRIPTS.items())

    def test_logs(self):
        for n in SCRIPTS:
            check_log(n, (ROOT / "verification" / f"{n}.txt").read_text(encoding="utf-8"))

    def test_phase_stiffness_and_subleading_mode(self):
        self.assertAlmostEqual(2 * 0.08617333262 * 300 / math.pi, 16.46, places=2)
        slopes = []
        for eta in (0.20, 0.96):
            eps = 1.0e-7
            _, vector = np.linalg.eigh([[1, eps], [eps, eta]])
            slopes.append(vector[1, -1] / (vector[0, -1] * eps))
        np.testing.assert_allclose(slopes, [1.25, 25.0], rtol=1e-9)

    def test_binding_can_change_sign_without_losing_d(self):
        binding, weights = self.r1["binding"], self.r1["weights"]
        self.assertAlmostEqual(brentq(binding, 4, 6), 4.58399938, places=6)
        self.assertLess(binding(8), -0.12)
        self.assertGreater(weights(8)[1], 0.67)

    def test_four_regions_and_diagonal_counterexample(self):
        one, p, q, ratio = self.r1, 0.86, 0.54, 1.10
        for sign in (-1, 1):
            args = one["inverse"](p, q, ratio, sign)
            eigen, r = one["leading"](one["four"](*args))
            np.testing.assert_allclose(eigen, [-2.40, q, p, 1.0])
            self.assertAlmostEqual(r, ratio)
            np.testing.assert_allclose(
                one["strain_prediction"](p, q, r, args), one["strain_numerical"](args), atol=1e-7
            )
        a_sum = math.sqrt(1.8 * 2.3)
        diff = math.sqrt(0.8 * 0.6 - p * q)
        ev, r = one["leading"](one["four"]((a_sum + diff) / 2, (a_sum - diff) / 2, 0.8, 0.95, u=0.35))
        np.testing.assert_allclose(ev[1:], [q, p, 1])
        self.assertLess(r, (1 + q) / (1 + p))
        self.assertAlmostEqual(r, 0.78260869565)

    def test_raman_and_common_cutoff(self):
        cap = self.r1["cap"](np.inf, self.r1["graph_cap"](0.86, 0.54))
        self.assertAlmostEqual(14 * cap / 0.08617333262, 34.8677167, places=5)
        x, raw, ceilings, central, stress = raman()
        np.testing.assert_allclose(np.vstack([x, raw.round(2)]), self.r1["DATA"][:, [0, 3, 4]].T)
        np.testing.assert_allclose(ceilings, [36.79, 34.63, 33.45], atol=0.005)
        self.assertTrue((central > 1).all() and (stress < 1).all())

    def test_static_and_normal_fixed_pairing_changes(self):
        r = self.r2
        for j, (name, v) in enumerate(r["CASES"].items()):
            mats = r["graphs"](v)
            np.testing.assert_allclose(sum(mats), 2 * r["W0"])
            largest, _, z = r["full"](38.6, mats, [14, 80], 32, True)
            lam = r["levels"](38.6, v, m=32)
            self.assertAlmostEqual(largest, max(lam))
            collapsed = r["levels"](38.6, v, m=32, slow=80)
            if j == 0:
                normal, equal = z, collapsed
            np.testing.assert_allclose(z, normal, atol=1e-12)
            np.testing.assert_allclose(collapsed, equal, atol=1e-12)
            self.assertEqual(r["MODE"][np.argmax(lam)], ["s+-", "s+-", "d1", "d2"][j], name)

    def test_four_modes_equal_moments_distinct_symmetry(self):
        r = self.r3
        a, b = r["weights_4"]()
        e, t = r["EPS"], r["T0"]
        dyn = e**2 / (e**2 + (2 * math.pi * r["KB"] * t) ** 2)
        self.assertGreater(abs(dyn @ (a - b)), 0.3)
        for j in (2, 1):
            c = brentq(lambda z, j=j: r["l4"](t, 64, j, z) - 1, 0, r["ELL"])
            y = np.full(3, (r["ELL"] - c) / 2)
            y[j] = c
            self.assertAlmostEqual(r["full4"](64, y), 1, places=9)
            self.assertEqual(np.argmax(r["states4"](t, 64, y)), 2 - j)

    def test_transfer_and_poles_on_the_same_grid(self):
        transfer = table("02", "round2_transfer.csv")
        band = table("03", "round3_band.csv")
        self.assertEqual((len(transfer), len(band)), (36, 72))
        old = {(r["fill"], r["T"], r["Stoner"]): r for r in band if r["grid"] == "old"}
        better = 0
        for r in transfer:
            row = old[r["filling"], r["kBT_over_t"], r["Uchi0_max"]]
            self.assertAlmostEqual(row["ref"], r["Lambda_reference"], places=10)
            better += row["error3"] < r["err_r8_pct"]
        self.assertEqual(better, 35)
        for name, target in zip(("shared", "static8", "r8"), (18.0771, 12.9693, 1.65447)):
            self.assertAlmostEqual(median(r[f"err_{name}_pct"] for r in transfer), target, 4)
        for group, target in [("old", 0.1007394), ("new", 0.1698829)]:
            vals = [r["error3"] for r in band if r["grid"] == group]
            self.assertEqual(len(vals), 36)
            self.assertAlmostEqual(median(vals), target, 6)
        self.assertTrue(all(r["lower"] <= r["ref"] <= r["upper"] < 1 for r in band))
        self.assertEqual([sum(r[k] for r in band) for k in ("change2", "change3")], [1, 0])

    def test_exclusions_and_duplicated_clusters(self):
        plaquette = table("03", "round3_plaquette.csv")
        clusters = table("03", "round3_clusters.csv")
        self.assertEqual((len(plaquette), len(clusters)), (165, 45))
        valid = {(r["U"], r["T"], r["fill"]): r for r in plaquette if r["U"] > 0}
        small = [r for r in clusters if r["nx"] == r["ny"] == 2]
        self.assertEqual((len(valid), len(small)), (150, 15))
        for r in small:
            ref = valid[r["U"], r["T"], r["fill"]]
            for k in ("minVarianceRatio", "maxLowRatio"):
                self.assertAlmostEqual(r[k], ref[k], places=7)
        var = {k for k, r in valid.items() if r["minVarianceRatio"] < 1}
        low = {k for k, r in valid.items() if r["maxLowRatio"] > 1}
        self.assertEqual((len(var), len(low), len(var | low)), (49, 16, 52))
        ratios = [r["minVarianceRatio"] for r in clusters if r["U"] == 8 and r["fill"] == 0.85]
        np.testing.assert_allclose(ratios, [0.36475746, 0.36684702, 0.53429275], atol=1e-7)

    def test_two_different_percentages(self):
        rows = table("03", "round3_pair_channels.csv")
        self.assertEqual(len(rows), 150)
        self.assertLess(max(abs(r["residual"]) for r in rows), 4.22e-13)
        (example,) = (r for r in rows if (r["U"], r["fill"], r["T"]) == (4, 0.85, 0.125))
        weighted = (example["delta1"] + 2 * example["delta2"]) / example["delta"]
        offdiag = 2 * (example["D01"] + example["D02"] + example["D12"]) / example["delta"]
        self.assertAlmostEqual(weighted * 100, 38.96, places=2)
        self.assertAlmostEqual(offdiag * 100, 34.88, places=2)
