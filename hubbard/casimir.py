"""Can two neutral operators replace an eta-resolved trace?

Here we keep particle number but deliberately do NOT classify energy eigenvectors
by eta². The contraction of the three traces is exact algebraically. Finite
precision at large |U-2mu|/T is a separate, potentially severe, issue.
"""

from fractions import Fraction
from functools import lru_cache

import numpy as np

from .neutral import branches, cg2, current, eta_squared, stagger


def labels(n):
    # t=0 at m=0 is redundant. t=1,2 vanish when |m|>(n/2 - 1).
    return [(-m, 0) for m in range(1, n + 1)] + [(-m, t) for m in range(n - 1) for t in (1, 2)]


def factor(m, t, d, filtered):
    if not filtered or t == 0:
        return d**t
    r = 1 - Fraction(m, 2)
    return (d * (d + (r if t == 1 else -r)) / (2 * r * r)) ** 2


def design(n, filtered=False):
    """Pure spin algebra. Angular momentum labels are all doubled."""
    return np.array(
        [
            [
                cg2(j, k, m, 0) * factor(m, t, (k * (k + 2) - j * (j + 2)) / 8, filtered)
                for j, k in branches(n)
            ]
            for m, t in labels(n)
        ]
    )


@lru_cache(maxsize=8)
def dual(n, filtered=False):
    """Solve A^T v_m = CG_+(m)^2 over rationals, before thermal factors.

    In particular exact zeros stay zero. Evaluate the resulting polynomial,
    never an ill-conditioned inverse with Boltzmann factors already inside.
    """
    ms = range(-n, n - 1)
    cols = branches(n)
    if n > 32:
        raise ValueError("use small clusters for this implementation")

    # The input matrices are rational polynomials in doubled spin labels.
    def cg(j, k, m, q):
        if abs(m) > j or abs(m + 2 * q) > k or (j - m) % 2:
            return Fraction()
        if k == j:
            if q:
                return Fraction((j - m) * (j + m + 2), 2 * j * (j + 2))
            return Fraction(m * m, j * (j + 2))
        if k > j:
            if q:
                return Fraction((j + m + 2) * (j + m + 4), 4 * (j + 2) * (j + 1))
            return Fraction((j + 2) ** 2 - m * m, 2 * (j + 2) * (j + 1))
        if q:
            return Fraction((j - m) * (j - m - 2), 4 * j * (j + 1))
        return Fraction(j * j - m * m, 2 * j * (j + 1))

    a = []
    for j, k in cols:
        d = Fraction(k * (k + 2) - j * (j + 2), 8)
        a.append(
            [cg(j, k, m, 0) * factor(m, t, d, filtered) for m, t in labels(n)]
            + [cg(j, k, m, 1) for m in ms]
        )
    size = len(a)
    for k in range(size):
        pivot = next(i for i in range(k, size) if a[i][k])
        a[k], a[pivot] = a[pivot], a[k]
        a[k] = [v / a[k][k] for v in a[k]]
        for i in range(size):
            if i != k and a[i][k]:
                a[i] = [x - a[i][k] * y for x, y in zip(a[i], a[k], strict=True)]
    v = np.array([r[size:] for r in a], dtype=float)
    target = np.array([[cg2(j, k, m, 1) for m in ms] for j, k in cols])
    np.testing.assert_allclose(design(n, filtered).T @ v, target, atol=1e-10, rtol=0)
    if filtered:
        for (m, t), row in zip(labels(n), v, strict=True):
            if any(y != 0 and i < m - 2 * (t == 2) for i, y in zip(ms, row, strict=True)):
                raise ArithmeticError("unexpected amplification path")
    return v


def coefficients(n, field_over_t, s, filtered=False):
    """Dual coefficients for physical fixed-N contributions, for hole doping."""
    if field_over_t < -1.0e-9:
        raise ValueError("for electron doping reflect m or use particle-hole symmetry first")
    out = []
    for (m, _), row in zip(labels(n), dual(n, filtered), strict=True):
        power = (np.arange(-n, n - 1) - m) / 2
        keep = row != 0
        out.append(np.exp(-field_over_t * (s[:, None] + power[keep])) @ row[keep])
    return np.asarray(out)


def canonical(h, state, t, s, forms, filtered=False):
    """Grand-weighted neutral traces, summed within each fixed N sector."""
    _, energy, prob = state
    n = h.n
    sub = stagger(h)
    g = min(p.min() for p in energy.values())
    if abs(g) > 1e-10:
        raise ValueError("expected shifted grand energies")
    inv = max(p.max() for p in prob.values())
    result = {label: np.zeros((len(s), len(forms))) for label in labels(n)}
    for sect, block in h.sectors.items():
        m = sum(sect) - n
        if m > 0:
            continue
        c = eta_squared(n, block.states, m)
        e = energy[sect] / t
        l = np.exp(-np.outer(1 - s, e))
        r = np.exp(-np.outer(s, e))
        vec = block.vectors
        for col, f in enumerate(forms.values()):
            a = current(block, sub[:, None] * f / np.sqrt(2))
            b = (a @ c - c @ a) / 2
            j = vec.T @ (a @ vec)
            if filtered:
                # Form the filtered operators in the occupation basis
                # BEFORE squaring the transition matrix elements.
                z = (b @ c - c @ b) / 2
                radius = 1 - m / 2
                plus = vec.T @ ((z + radius * b) / (2 * radius**2)) @ vec
                minus = -plus.T
                products = j * j, plus**2, minus**2
            else:
                y = vec.T @ b @ vec
                products = j * j, j * y, y * y
            for power, value in enumerate(products):
                if (m, power) in result:
                    result[m, power][:, col] += inv * ((l @ value) * r).sum(axis=1)
    return np.stack(list(result.values()))


def transform(h, state, t, s, forms, filtered=False):
    coeff = coefficients(h.n, (h.u - 2 * state[0]) / t, s, filtered)
    traces = canonical(h, state, t, s, forms, filtered)
    terms = coeff[:, :, None] * traces
    return terms.sum(axis=0), np.abs(terms).sum(axis=0)
