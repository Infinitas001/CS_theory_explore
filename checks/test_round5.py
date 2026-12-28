"""Published numbers, exact algebra, and known failure modes of round five."""

import hashlib
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

from hubbard.casimir import dual, transform
from hubbard.ed import Hubbard
from hubbard.forecast import replay, sample
from hubbard.kms import Thermal
from hubbard.neutral import Neutral, branches, cg2, slice_for
from hubbard.r5_common import R5, ROOT, read, sources, write
from hubbard.time_rule import RULES

from .r5_experiment import convert, cubic
from .r5_kms import direct, transitions
from .r5_reference import PREDICTION_SHA
from .r5_score import score
from .r5_ward import PATH, SQUARE, TRIANGLE, Graph, verify
from .reproduce import compare_csv


class FifthRoundTests(unittest.TestCase):
    def test_certificates_and_negative_controls(self):
        for n, rule in RULES.items():
            rule.certify()
            self.assertEqual(len(rule.samples()), n)
            self.assertAlmostEqual(sum(w for _, w in rule.samples()), 1)
        with self.assertRaises(ValueError):
            replace(RULES[6], error=1).certify()
        with self.assertRaises(ValueError):
            replace(RULES[2], w=(0,)).certify()
        with self.assertRaises(ValueError):
            RULES[6].estimate([1.0, 2.0], 1.0, 1.0)
        with self.assertRaisesRegex(ValueError, "tail"):
            RULES[8].certify(steps=500)

    def test_frozen_replay_and_score(self):
        self.assertEqual(
            hashlib.sha256((R5 / "prediction.csv").read_bytes()).hexdigest(), PREDICTION_SHA
        )
        tables = score()
        tables["prediction"] = replay(R5)
        with tempfile.TemporaryDirectory() as folder:
            for name, rows in tables.items():
                path = Path(folder) / (name + ".csv")
                write(path, rows)
                compare_csv(R5 / path.name, path)
        main = [r for r in tables["scores"] if r["method"] == "delta6"]
        self.assertEqual(len(main), 108)
        self.assertTrue(all(r["true_sign"] == r["decided_sign"] != 0 for r in main))
        self.assertLess(max(r["abs_error"] / r["bound"] for r in main), 0.373)
        fourth = [
            (r["case"], r["source"])
            for r in tables["scores"]
            if r["method"] == "delta4" and r["decided_sign"] == 0
        ]
        self.assertEqual(fourth, [("H07", "s_ext")])
        for method, expected in (("ratio", 29), ("vertex", 26), ("delta4", 41), ("delta6", 48)):
            a = [r for r in tables["ranking"] if r["method"] == method]
            self.assertEqual(len(a), 48)
            self.assertEqual(sum(r["pred_order"] == r["true_order"] for r in a), expected)
        for kind, eps, expected in (("abs_budget", 1e-12, 73), ("rel_budget", 0.01, 105)):
            self.assertEqual(sum(r[kind] > eps for r in tables["noise"]), expected)

    def test_no_pair_transition_in_predictor(self):
        h = Hubbard("square", 3.0)
        forms = sources(h)
        normal = h.transitions

        def check(pairs=False):
            self.assertFalse(pairs)
            return normal()

        with (
            patch.object(h, "pair_terms", side_effect=AssertionError),
            patch.object(h, "transitions", side_effect=check),
            patch.object(h, "bubble_grid", side_effect=AssertionError),
        ):
            m = Neutral(h, forms)
            info, traces = sample("H01", h, 0.18, 0.7, m, forms)
            self.assertEqual(len(info), 5)
            self.assertEqual(len(traces), 33 * 10)
            target = read(R5 / "normal.csv")[0]
            for k in ("bubble", "m1_C", "m1_delta"):
                self.assertAlmostEqual(info[0][k], float(target[k]), places=10)

    def test_multiplet_coefficients(self):
        for n in (2, 4, 6, 10):
            self.assertEqual(len(branches(n)), 3 * n - 2)
            for j, k in branches(n):
                self.assertGreater(cg2(j, k, slice_for(j, k), 0), 0.0)
                m = np.arange(-j, j + 1, 2)
                for b in (0.0, 0.02, 2.0, 12.0):
                    w = np.exp(-b * (m + j) / 2)
                    j0 = np.array([cg2(j, k, x, 0) for x in m])
                    rem = np.array([cg2(j, k, -x, 1) for x in m])
                    self.assertLessEqual(w @ rem, min(n / 2 * (w @ j0), w @ ((1 - m / 2) * j0)) + 1e-12)
            dual(n)
            dual(n, True)

    def test_broken_symmetry_is_rejected(self):
        h = Hubbard("square", 3.0)
        for mode in (Neutral, Thermal):
            with self.assertRaises(ValueError):
                mode(h, {"onsite": np.eye(4)})
            with self.assertRaises(ValueError):
                mode(Graph(TRIANGLE, 4.0), {})

    def test_neutral_transfer_vs_direct_time_history(self):
        times = np.array([0.0, 0.1, 0.41, 0.5, 0.85, 1.0])
        for u, n, t in [(0.0, 0.9, 0.25), (4.0, 1.0, 0.25), (4.0, 0.8, 0.35), (10.0, 0.7, 0.005)]:
            h = Hubbard("square", u)
            forms = sources(h)
            state = h.ensemble(n, t)
            ref = direct(list(transitions(h, forms)), state, t, times, 3 * t)
            m = Neutral(h, forms)
            one = Thermal(h, forms)
            trace = m.trace(t, times)
            value = m.transfer(t, state[0], times, trace, 1)
            candidate = one.evaluate(state, t, times)
            np.testing.assert_allclose(value, ref.curve, atol=5e-11, rtol=0)
            np.testing.assert_allclose(candidate.total, ref.curve, atol=5e-11, rtol=0)
            np.testing.assert_allclose(
                one.static(state, t)[:2].sum(axis=0), ref.static, atol=5e-10, rtol=0
            )
            if n == 1.0:
                np.testing.assert_allclose(candidate.ordinary, value, atol=1e-12)
            if t >= 0.25:
                combined, _ = transform(h, state, t, times, forms, True)
                np.testing.assert_allclose(combined, value, atol=1e-10, rtol=0)

    def test_derivative_at_fixed_window(self):
        h = Hubbard("square", 3.0)
        forms = sources(h)
        one = Thermal(h, forms)
        t = 0.35
        state = h.ensemble(0.7, t)
        field = h.u - 2 * state[0]
        m = (0.7 - 1) * h.n / 2
        a, cap, r = one.window(state, t, field, 3 * t)
        eps = 1.0e-4

        def signal(delta):
            z = {k: p * np.exp(-delta * (sum(k) - h.n) / 2) for k, p in state[2].items()}
            den = sum(w.sum() for w in z.values())
            p = {k: w / den for k, w in z.items()}
            # The neutral spectrum stays fixed when mu changes.
            return one.window((state[0] - 0.5 * t * delta, state[1], p), t, field, 3 * t)[0]

        np.testing.assert_allclose(
            (1 - m) * a + (signal(eps) - signal(-eps)) / (2 * eps), cap, atol=2e-9, rtol=0
        )
        self.assertTrue(np.all(r <= cap + 1e-12))
        self.assertGreater(max(cap - r), 0.2)

    def test_kms_archive_and_loose_cap(self):
        rows = read(ROOT / "verification" / "r5_kms.csv")
        self.assertEqual(len(rows), 426)
        for row in rows:
            self.assertLess(float(row["curve_error"]), 2e-9)
            self.assertLess(float(row["static_error"]), 2e-9)
            self.assertAlmostEqual(float(row["W_pair"]), float(row["W_rebuilt"]), places=11)
            self.assertLessEqual(float(row["W_pair"]), float(row["cap_weighted"]) + 1e-11)
        example = next(
            r for r in rows if (r["case"], r["source"], r["width_over_T"]) == ("H01", "minus", "3")
        )
        self.assertGreater(float(example["cap_weighted"]) / float(example["W_pair"]), 2e5)

    def test_geometry_and_flux(self):
        tree = verify(Graph(PATH, 4.0), 0.25, None, False)
        square = verify(Graph(SQUARE, 4.0), 0.25, None, True)
        wrong = verify(Graph(SQUARE, 4.0), 0.25, 0.85, True)
        self.assertEqual(tree["transverse_rank"], 0)
        self.assertEqual(square["transverse_rank"], 1)
        self.assertAlmostEqual(square["curvature"], square["uniform"] - square["alt"], places=7)
        self.assertGreater(abs(wrong["flux_gap"]), 0.05)
        triangle = Graph(TRIANGLE, 4.0)
        self.assertGreater(triangle.chemical_potential(1, 0.25), 2.4)

    def test_zhu_conversion(self):
        g, chi = cubic(8)
        rows = list(convert())
        self.assertEqual(len(rows), 11)
        self.assertAlmostEqual(g, 2 * chi, places=13)
        self.assertAlmostEqual(rows[0]["g1_DQMC_curve"], g, places=3)
        self.assertAlmostEqual(rows[4]["chi_from_g1"], 0.10219342, places=7)
