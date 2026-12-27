"""Physical invariants and counterexamples introduced during migration."""

import math
import unittest
from decimal import Decimal, localcontext
from itertools import groupby, product

import numpy as np

from hubbard.ed import Hubbard
from hubbard.experiment import rows
from hubbard.moment import bond, correlations, measure

from .crosscheck import mixed_source
from .literature import observables
from .test_legacy import table


def key(row):
    return tuple(row[k] for k in ("lattice", "source", "U", "T", "fill"))


def matrix(row, prefix):
    result = np.zeros((4, 4))
    for i, j in zip(*np.triu_indices(4)):
        result[i, j] = result[j, i] = row[f"{prefix}{i}{j}"]
    return result


class FourthRoundTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.moments = table("04", "moments.csv")
        cls.static = {key(r): r for r in cls.moments}
        cls.freq = {k: list(g) for k, g in groupby(table("04", "frequencies.csv"), key)}

    def test_all_contractions(self):
        self.assertEqual(len(self.static), 539)
        self.assertEqual(len(self.moments), len(self.static))
        e = np.array([1.0, 1.0, 1.0, 0.0])
        signs = 0
        for ids, r in self.static.items():
            c, b = matrix(r, "C"), matrix(r, "B")
            a = c - b
            v = np.array([0, r["U"], 2 * r["U"], 2]) - 2 * r["mu"] * e
            pred = -2 * r["U"] * (r["spin"] + r["charge_quarter"])
            val = np.array(
                [e @ a @ e, v @ a @ e, v @ a @ v, v @ c @ v, v @ b @ v, v @ c @ e, v @ b @ e]
            )
            target = [r["delta"], 0.0, pred, r["m1_C"], r["m1_B"], r["m0"], r["m0"]]
            np.testing.assert_allclose(val, target, atol=2e-10, rtol=0, err_msg=str(ids))
            for k in ("m1_normal", "m1_direct", "m1_matrix"):
                self.assertAlmostEqual(r[k], pred, delta=1e-10)
            if r["U"]:
                signs += pred * r["delta"] < 0
                self.assertGreater(abs(pred * r["delta"]), 1e-11)
        self.assertEqual(signs, 88)

    def test_compare_with_150_preexisting_matrices(self):
        old = table("03", "round3_pair_channels.csv")
        for r in old:
            new = self.static["square", "d", r["U"], r["T"], r["fill"]]
            for label in ("C", "B"):
                for i, j in zip(*np.triu_indices(3)):
                    col = label + str(i) + str(j)
                    self.assertAlmostEqual(new[col], r[col], delta=1e-9)
            # Equation (6) uses the old table only.
            m1 = r["U"] ** 2 * (r["D11"] + 4 * r["D12"] + 4 * r["D22"]) - 4 * r["mu"] ** 2 * r["delta"]
            self.assertAlmostEqual(m1, new["m1_normal"], delta=2e-8)

    def test_square_interference(self):
        for (shape, src, u, t, n), d in self.static.items():
            if shape == "square" and src == "d":
                ext = self.static[shape, "s_ext", u, t, n]
                single = self.static[shape, "bond", u, t, n]
                self.assertAlmostEqual(
                    (ext["m1_normal"] + d["m1_normal"]) / 2, single["m1_normal"], delta=1e-10
                )
        d = self.static["square", "d", 4, 0.125, 0.85]
        s = self.static["square", "s_ext", 4, 0.125, 0.85]
        self.assertLess(d["m1_normal"], s["m1_normal"])
        self.assertGreater(d["delta"], 20 * s["delta"])

    def test_frequencies_and_wick_control(self):
        self.assertEqual(set(self.static), set(self.freq))
        flips = []
        for ids, data in self.freq.items():
            self.assertEqual([r["l"] for r in data], list(range(17)))
            self.assertAlmostEqual(self.static[ids]["delta"], data[0]["delta_even"], delta=1e-11)
            for r in data:
                self.assertAlmostEqual(r["nu"], 2 * math.pi * r["T"] * r["l"], delta=1e-10)
                self.assertAlmostEqual(r["chi_even"] - r["bubble_even"], r["delta_even"], delta=2e-11)
            values = np.array([r["delta_even"] for r in data])
            if not ids[2]:
                self.assertLess(np.max(abs(values)), 1e-10)
            elif (
                np.count_nonzero(np.diff(np.signbit(np.r_[values, self.static[ids]["m1_normal"]]))) >= 3
            ):
                flips.append(ids)
        self.assertEqual(flips, [("square", "d", 12, 0.125, 0.65)])
        zero = mixed_source("square", 0)
        self.assertGreater(abs(zero["off_diagonal"]), 0.04)
        self.assertAlmostEqual(zero["chi"], zero["bubble"], delta=1.0e-12)

    def test_three_pole_obstruction(self):
        tail = table("04", "tail.csv")
        self.assertEqual(len(tail), 133)
        h = Hubbard("square", 12.0)
        state = h.ensemble(0.65, 0.125)
        g = h.green_grid(*state[1:], 0.125, 96)
        r, _, chi, gg = measure(h, h.source(), 0.125, state, g)
        self.assertAlmostEqual(r["m1_normal"], tail[0]["m1"], delta=1e-10)
        np.testing.assert_allclose(chi - gg, [x["delta_even"] for x in tail[:17]], atol=1e-11, rtol=0)
        delta = np.array([x["delta_even"] for x in tail])
        self.assertEqual(np.flatnonzero(np.diff(np.signbit(delta))).tolist(), [0, 1, 69])
        self.assertGreater(min(abs(delta[:3])), 0.00483)
        self.assertAlmostEqual(tail[-1]["nu2_delta"], r["m1_normal"], delta=0.0001)

    def test_local_sensitivity(self):
        points = table("..", "verification/sensitivity.csv")
        grid = set(product((11.5, 12, 12.5), (0.115, 0.125, 0.135), (0.63, 0.65, 0.67)))
        self.assertEqual(len(points), len(grid))
        self.assertEqual({(p["U"], p["T"], p["fill"]) for p in points}, grid)
        for point in points:
            a, b, c = (point[f"d_l{i}"] for i in range(3))
            keep = a < 0 < b and c < 0 < point["m1"]
            self.assertEqual(keep, point["same_pattern"])
            self.assertEqual(keep, point["fill"] in (0.63, 0.65))
            self.assertAlmostEqual(point["minimax_floor"], min(-a, b, -c) if keep else 0, delta=1e-12)
            self.assertLess(max(point["method_diff_delta"], point["method_diff_m1"]), 6e-14)
            ids = ("square", "d", point["U"], point["T"], point["fill"])
            if ids in self.static:
                self.assertAlmostEqual(point["m1"], self.static[ids]["m1_normal"], delta=1e-11)
                expected = [r["delta_even"] for r in self.freq[ids][:3]]
                np.testing.assert_allclose([a, b, c], expected, atol=1e-11, rtol=0)

    def test_bond_reduction(self):
        h = Hubbard("square", 7.2)
        _, _, p = h.ensemble(1.0, 0.25)
        c, s, cov, expected = observables(h)(0.25)
        spin, charge = correlations(h, p, bond(h))
        self.assertAlmostEqual(-2 * (spin + charge), expected)
        self.assertAlmostEqual(4 * charge, cov)
        self.assertLessEqual(abs(cov), 1.0 - s)
        self.assertGreater(c, 0.4)
        with self.assertRaises(ValueError):
            correlations(h, p, np.eye(h.n))

    def test_cold_atom_readout(self):
        points = list(rows())
        self.assertEqual(len(points), 8)
        self.assertEqual(sum(r["low_1bar"] > 0 for r in points), 8)
        self.assertEqual(sum(r["low_2bar"] > 0 for r in points), 7)
        for r, saved in zip(points, table("04", "bond_bounds.csv"), strict=True):
            for k in r:
                self.assertAlmostEqual(r[k], saved[k], delta=5.1e-8)
        self.assertLess(points[0]["high_1bar"], 0.48)

    def test_prism_plateau_high_precision(self):
        """Resolve the density plateau without changing the archived R3 numbers."""
        h = Hubbard("prism", 12.0)
        mu = h.chemical_potential(1.0, 0.125)
        (row,) = (
            r
            for r in table("03", "round3_clusters.csv")
            if r["nx"] == 3 and (r["U"], r["fill"]) == (12.0, 1.0)
        )
        # Independent 50-digit Gibbs sum over the binary64 eigenenergies.
        with localcontext() as ctx:
            ctx.prec = 50
            z = {}
            for k, sector in h.sectors.items():
                q = sum(k)
                z[q] = z.get(q, Decimal(0)) + sum((-8 * Decimal(float(e))).exp() for e in sector.energy)

            def density_error(m):
                weights = {q: a * (8 * Decimal(m) * q).exp() for q, a in z.items()}
                return sum((q - 6) * w for q, w in weights.items()) / (6 * sum(weights.values()))

            self.assertLess(abs(density_error(mu)), Decimal("1e-24"))
            self.assertGreater(abs(density_error(row["mu"])), Decimal("1e-18"))
        self.assertAlmostEqual(mu, 6.170822961419, delta=1e-10)
        self.assertGreater(abs(mu - row["mu"]), 0.0006)
