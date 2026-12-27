"""R4 check using the R3 Fock ordering, X-orbital spectrum and no tau quadrature."""

import argparse
import csv
import os
import runpy
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from .archive import ROUNDS, SCRIPTS, verify


def transform(energy, first, last, t, frequencies):
    """Even part and high-frequency moment for transitions, including degeneracies."""
    gap = np.abs(energy).ravel()
    weights = np.full_like(gap, 1 / t)
    np.divide(-np.expm1(-gap / t), gap, out=weights, where=gap > 0)
    weights *= np.maximum(first, last).ravel()
    sq = gap**2
    vals = [weights.sum() if nu == 0 else weights @ (sq / (sq + nu**2)) for nu in frequencies]
    return np.array(vals), weights @ sq


def spectrum(legacy, u, t, fill, indices, merge=True):
    energies, number, _, operators, _, pair = legacy["transitions"](u)
    mu, energy, p = legacy["state"](energies, number, t, fill)
    nu = 2 * np.pi * t * np.asarray(indices)
    i, j, z = pair
    chi, m1_c = transform(energy[j] - energy[i], z * p[i], z * p[j], t, nu)
    # The X and Y Green functions coincide by symmetry. The d source has norm 1.
    i, j, z = operators[1]
    w, plus, minus = energy[j] - energy[i], z * p[i], z * p[j]
    if merge:
        # Group numerical degeneracies, retaining the weighted mean energy.
        _, group = np.unique(w.round(10), return_inverse=True)
        plus, minus, ws = (np.bincount(group, weights=v) for v in (plus, minus, w * (plus + minus)))
        w = ws / (plus + minus)
    bubble = np.zeros_like(nu)
    m1_b = 0.0
    for start in range(0, len(w), 128):
        sl = slice(start, start + 128)
        b, moment = transform(w[sl, None] + w, plus[sl, None] * plus, minus[sl, None] * minus, t, nu)
        bubble += b
        m1_b += moment
    return mu, m1_c - m1_b, chi, bubble


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", action="store_true", help="print all frequencies as a table")
    args = parser.parse_args()
    verify()
    legacy = runpy.run_path(str(ROUNDS / "03" / SCRIPTS["03"]))
    params = (12.0, 0.125, 0.65)
    idx = [*range(129), 256, 512, 1024, 4096]
    mu, m1, chi, gg = spectrum(legacy, *params, idx)
    _, check, chi0, gg0 = spectrum(legacy, *params, idx[:3], merge=False)
    np.testing.assert_allclose([m1, *chi[:3], *gg[:3]], [check, *chi0, *gg0], atol=2e-11, rtol=0)
    delta = chi - gg
    nu = 2 * np.pi * params[1] * np.array(idx)
    np.testing.assert_allclose(nu[-1] ** 2 * delta[-1], m1, atol=1e-4, rtol=0)
    if list(np.sign(delta[:3])) != [-1, 1, -1] or m1 <= 0:
        raise AssertionError("Three-pole exclusion no longer established")
    if args.csv:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(["l", "nu", "chi_even", "bubble_even", "delta_even", "nu2_delta", "m1"])
        for j, l in enumerate(idx):
            values = (nu[j], chi[j], gg[j], delta[j], nu[j] ** 2 * delta[j], m1)
            writer.writerow([l, *(f"{x:.14g}" for x in values)])
        return
    print("square, d, (U,T,n) =", params, "mu =", mu)
    print("First moment (C-B) =", m1, "unmerged =", check)
    print("Max |change| in GG at l=0,1,2 without merging =", max(abs(gg[:3] - gg0)))
    print("l  nu  Re(C)  Re(GG)  Re(C-GG)  nu^2 Re(C-GG)")
    flips = np.flatnonzero(np.signbit(delta[:-1]) != np.signbit(delta[1:]))
    for j, l in enumerate(idx):
        if l <= 4 or l in (8, 16, 32, 64, 128) or l > 128 or j in flips or j - 1 in flips:
            print(l, *(f"{x:.13g}" for x in (nu[j], chi[j], gg[j], delta[j], nu[j] ** 2 * delta[j])))
    print("Lower bound on max error (first 3, m1>0, at most 3 poles):", min(abs(delta[:3])))


if __name__ == "__main__":
    main()
