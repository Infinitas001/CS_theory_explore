"""Single-electron and equal-time inputs to the fifth round. No pair transitions."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from .moment import correlations
from .neutral import stagger


def greens(h, state, t, s):
    """-G(beta*s) for 0 <= s <= 1 and the first derivatives at both ends."""
    _, energy, p = state
    n = h.n
    g = np.zeros((len(s), n * n))
    derivative = np.zeros((2, n, n))
    inv_z = max(a.max() for a in p.values())
    for hi, lo, src, dst in h.transitions():
        c = h.single(src, dst).reshape(n, -1)
        gap = energy[hi] - energy[lo][:, None]
        for end, prob in enumerate((p[lo][:, None], p[hi])):
            derivative[end] += (c * (prob * gap).ravel()) @ c.T
        left = np.exp(-np.outer(1 - s, energy[lo] / t))
        right = np.exp(-np.outer(s, energy[hi] / t))
        width = len(energy[hi])
        # Limit memory use in a 400 × 300 sector.
        for j in range(0, len(energy[lo]), 24):
            kernel = (left[:, j : j + 24, None] * right[:, None, :]).reshape(len(s), -1)
            x = c[:, j * width : (j + 24) * width]
            g += kernel @ (x[:, None] * x[None, :]).reshape(n * n, -1).T
    return inv_z * g.reshape(-1, n, n), derivative


def free_green(h, n, t, s):
    energy, v = np.linalg.eigh(h.hopping)
    mu = brentq(lambda m: 2 * expit((m - energy) / t).mean() - n, -100.0, 100.0)
    scaled = (energy - mu) / t
    weight = np.exp(-np.outer(s, scaled) - np.logaddexp(0, -scaled))
    return np.einsum("ix,tx,jx->tij", v, weight, v)


def normal_inputs(h, forms, state, t, n, fractions, nodes=96):
    """Bubble, physical current bubble, and independent equal-time moments."""
    gl, w = np.polynomial.legendre.leggauss(nodes)
    x = (gl + 1) / 2
    s = np.r_[0.0, 1.0, x, fractions]
    values, (a0, ab) = greens(h, state, t, s)
    g0, gb = values[:2]
    np.testing.assert_allclose(g0 + gb, np.eye(h.n), atol=1e-10, rtol=0)
    np.testing.assert_allclose(2 * np.trace(gb) / h.n, n, atol=1e-10)
    g = values[2 : 2 + nodes]
    sampled = values[2 + nodes :]
    bare = free_green(h, n, t, x)
    sub = stagger(h)
    weights = w / (2 * t)

    def bubble(form, grid):
        y = form @ grid
        return weights @ np.einsum("tij,tji->t", y, y)

    result = {}
    for name, f in forms.items():
        spin, charge = correlations(h, state[2], f)
        integral = bubble(f, g)
        noninteracting = bubble(f, bare)
        m1_b = 2 * np.trace(f @ a0 @ f @ g0 - f @ ab @ f @ gb)
        m1_d = -2 * h.u * (spin + charge)
        # i*epsilon*F/sqrt(2) per spin. Both spins contribute. s is symmetric.
        y = (sub[:, None] * f) @ sampled
        bj = -np.einsum("tij,tji->t", y, y[::-1])
        if m1_b + m1_d < -1e-10:
            raise ArithmeticError("Negative energy-weighted sum")
        result[name] = {
            "bubble": integral,
            "free_bubble": noninteracting,
            "spin": spin,
            "charge_quarter": charge,
            "m1_B": m1_b,
            "m1_delta": m1_d,
            "m1_C": m1_b + m1_d,
            "current_bubble": bj,
        }
    return result
