"""Disjoint bonds, static polarization identities, and a separate field check."""

import csv
import unittest
from math import pi

from hubbard.ed import Hubbard

from . import ROOT
from .disjoint import compare
from .field import evaluate
from .test_legacy import table


class DisjointTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        saved = table("..", "verification/disjoint.csv")
        if len(saved) != 183:
            raise ValueError("Expected one disjoint-bond row for each of 183 thermodynamic points")
        cls.results = {(r["lattice"], r["U"], r["T"], r["fill"]): r for r in saved}
        cls.reference = {
            (r["lattice"], r["U"], r["T"], r["fill"], r["source"]): r
            for r in table("04", "moments.csv")
        }

    def test_polarization(self):
        keys = {k[:4] for k in self.reference if k[-1] == "bond"}
        self.assertEqual(keys, set(self.results))
        self.assertEqual(len(keys), 183)
        count = {"ring": 0, "square": 0}
        for key, r in self.results.items():
            ref = self.reference[(*key, "bond")]
            for name in ("plus", "minus"):
                self.assertAlmostEqual(r[f"m1_normal_{name}"], ref["m1_normal"], delta=2e-11)
                self.assertAlmostEqual(
                    r[f"m1_C_{name}"] - r[f"m1_B_{name}"], ref["m1_normal"], delta=2e-11
                )
                self.assertAlmostEqual(
                    r[f"chi_{name}"] - r[f"bubble_{name}"], r[f"delta_{name}"], delta=2e-11
                )
            for label in ("delta", "chi", "bubble"):
                mean = (r[f"{label}_plus"] + r[f"{label}_minus"]) / 2
                self.assertAlmostEqual(mean, ref[label], delta=2e-11)
                if key[0] == "square":
                    d, s = (self.reference[(*key, src)][label] for src in ("d", "s_ext"))
                    self.assertAlmostEqual(r[f"{label}_plus"], (d + s) / 2, delta=2e-11)
            if key[0] == "ring":
                for k in ("m1_C", "m1_B"):
                    self.assertAlmostEqual(r[f"{k}_plus"], r[f"{k}_minus"], delta=2e-11)
            a, b = r["delta_plus"], r["delta_minus"]
            self.assertAlmostEqual((a - b) / 2, r["cross_delta"], delta=2e-11)
            if key[1] == 0:
                self.assertLess(max(abs(a), abs(b)), 1e-10)
            else:
                self.assertGreater(min(abs(a), abs(b)), 1e-9)
                self.assertEqual(r["opposite"], int(a * b < 0))
                count[key[0]] += int(a * b < 0)
        self.assertEqual(count["square"], 43)
        self.assertEqual(count["ring"], 4)

    def test_field_and_frequency_tail(self):
        with (ROOT / "verification" / "field.csv").open(encoding="utf-8", newline="") as f:
            saved = list(csv.DictReader(f))
        self.assertEqual(
            [(r["L"], r["sign"]) for r in saved],
            [(l, s) for l in ("4", "6") for s in ("plus", "minus")],
        )
        for row in saved:
            shape, n = ("square", 0.65) if row["L"] == "4" else ("ring", 0.75)
            ref = self.results[(shape, 6, 0.125, n)]
            ch = row["sign"]
            self.assertAlmostEqual(float(row["n"]), n, delta=1e-11)
            self.assertAlmostEqual(float(row["chi_field"]), ref[f"chi_{ch}"], delta=1e-6)
            bound = float(row["bubble_tail_bound"])
            self.assertAlmostEqual(bound, 1 / (2 * pi**2 * 0.125 * 256), delta=1e-13)
            self.assertLess(abs(float(row["bubble_256"]) - ref[f"bubble_{ch}"]), bound)
            truncated = float(row["delta_truncated"])
            self.assertAlmostEqual(
                truncated, float(row["chi_field"]) - float(row["bubble_256"]), delta=1e-12
            )
            self.assertGreater(abs(truncated), bound + 1e-6)
            self.assertGreater(truncated * ref[f"delta_{ch}"], 0)

    def test_recompute_square_both_ways(self):
        key = ("square", 6, 0.125, 0.65)
        mu = self.reference[(*key, "bond")]["mu"]
        direct = compare(Hubbard("square", 6), 0.125, 0.65)
        for name, result in zip(("plus", "minus"), evaluate(4, 6, mu, 0.125), strict=True):
            n, chi, drift, bubble, bound = result
            self.assertAlmostEqual(n, 0.65, delta=1e-10)
            self.assertLess(drift, 1e-6)
            self.assertAlmostEqual(chi, direct[f"chi_{name}"], delta=1e-6)
            self.assertLess(abs(bubble - direct[f"bubble_{name}"]), bound)
            self.assertAlmostEqual(
                direct[f"delta_{name}"], self.results[key][f"delta_{name}"], delta=1e-11
            )
