"""Exercise the public read-only entry point without site packages."""

import subprocess
import sys
import unittest

from . import ROOT


def lookup(*args):
    return subprocess.run(
        [sys.executable, "-S", "-m", "hubbard", *args],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )


class LookupTests(unittest.TestCase):
    def test_channel_comparison(self):
        result = lookup()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("0.52156659", result.stdout)
        self.assertIn("0.020669686", result.stdout)
        self.assertIn("bond", result.stdout)
        self.assertIn("prism", lookup("--list").stdout)
        self.assertIn("cos", lookup("--lattice", "ring", "--source", "cos").stdout)

    def test_frequency_example(self):
        result = lookup("--u", "12", "--fill", ".65", "--source", "d", "--frequencies")
        self.assertEqual(result.returncode, 0, result.stderr)
        data = [line.split() for line in result.stdout.splitlines() if line.strip()[:1].isdigit()]
        delta = {int(r[0]): float(r[-1]) for r in data}
        self.assertEqual(list(delta), [*range(17), 69, 70, 4096])
        self.assertTrue(delta[0] < 0 < delta[1] and delta[2] < 0)
        self.assertTrue(delta[69] < 0 < delta[70])

    def test_no_interpolation_or_source_fallback(self):
        for args in (("--fill", ".67"), ("--lattice", "ring", "--source", "d")):
            result = lookup(*args)
            self.assertEqual(result.returncode, 2)
            self.assertIn("--list", result.stderr)
            self.assertFalse(result.stdout)

    def test_disjoint(self):
        result = lookup("--disjoint", "--u", "6", "--fill", ".65")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("0.068285584", result.stdout)
        self.assertIn("-0.051277471", result.stdout)
        self.assertEqual(lookup("--disjoint", "--frequencies").returncode, 2)
        self.assertEqual(lookup("--disjoint", "--lattice", "prism").returncode, 2)
